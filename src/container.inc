static constexpr u8 GNC_CONTAINER_TAG = 0x10u;
static constexpr u8 GNC_FORMAT_MAJOR = 1u;
static constexpr u8 GNC_FORMAT_MINOR = 0u;
static constexpr u64 GNC_SUPPORTED_INCOMPAT = REQUIRE_NATIVE_PANEL;
static constexpr u64 GNC_COMPAT_FLAG_CRC32 = 1ull << 0;
static constexpr u64 GNC_COMPAT_FLAG_ALIGNED = 1ull << 1;

u32 compute_gnc_crc32(const u8* data, size_t len) {
    u32 actual = 0;
    size_t rem = len, off = 0;
    while (rem > 0) {
        uInt chunk = static_cast<uInt>(std::min<size_t>(rem, 0x40000000u));
        actual = static_cast<u32>(::crc32(actual, data + off, chunk));
        off += chunk;
        rem -= chunk;
    }
    return actual;
}

void append_gnc_crc32(std::vector<u8>& out) {
    u32 actual = compute_gnc_crc32(out.data(), out.size());
    out.push_back(static_cast<u8>(actual & 0xFFu));
    out.push_back(static_cast<u8>((actual >> 8) & 0xFFu));
    out.push_back(static_cast<u8>((actual >> 16) & 0xFFu));
    out.push_back(static_cast<u8>((actual >> 24) & 0xFFu));
}

bool check_gnc_crc32(const u8* data, size_t len) {
    if (len < 9) return false;
    u32 expected = static_cast<u32>(data[len - 4]) | (static_cast<u32>(data[len - 3]) << 8) |
                   (static_cast<u32>(data[len - 2]) << 16) | (static_cast<u32>(data[len - 1]) << 24);
    return compute_gnc_crc32(data, len - 4) == expected;
}

void verify_gnc_crc32(const u8* data, size_t len) {
    if (len < 9) throw GncCorruptError("Truncated GNC archive (missing CRC32 trailer)");
    if (!check_gnc_crc32(data, len)) {
        throw GncCorruptError("GNC CRC32 integrity check failed (archive corrupted)");
    }
}

// Wrap any Mode 1/2/3 payload in the canonical self-describing GNC v1.x container:
//   [magic 'G','N','C',0] [0x10] [major=1] [minor=0] [required feature mask]
//   [compat_flags=1 (CRC32)] [ext_len=0 (skippable TLV)] [payload_len] [payload] [crc32]
std::vector<u8> wrap_gnc_container(const std::vector<u8>& payload, const std::vector<u8>& ext_tlv = {},
                                   u64 extra_compat_flags = 0ull, u64 required = 0ull) {
    std::vector<u8> out;
    out.reserve(payload.size() + ext_tlv.size() + 32);
    out.insert(out.end(), {'G', 'N', 'C', 0, GNC_CONTAINER_TAG, GNC_FORMAT_MAJOR, GNC_FORMAT_MINOR});
    put_vint(out, required);
    put_vint(out, GNC_COMPAT_FLAG_CRC32 | extra_compat_flags); // compat_flags (bit 0 = CRC32, bit 1 = trusted MSA)
    put_vint(out, ext_tlv.size());
    if (!ext_tlv.empty()) out.insert(out.end(), ext_tlv.begin(), ext_tlv.end());
    put_vint(out, payload.size());
    out.insert(out.end(), payload.begin(), payload.end());
    append_gnc_crc32(out);
    return out;
}

constexpr u64 GNC_TLV_SEEK_TABLE = 1ull;
constexpr u64 GNC_TLV_INTERVAL_INDEX = 2ull;
constexpr u64 GNC_TLV_BLOCK_INDEX = 3ull;
constexpr u64 GNC_TLV_PREDICTED_INDEX = 4ull;
constexpr u64 GNC_TLV_MASK_INDEX = 5ull;
constexpr size_t DEFAULT_K = 21, DEFAULT_S = 1000;

struct ContainerSlice {
    const u8* payload_ptr = nullptr;
    size_t payload_len = 0;
    const u8* seek_tlv_ptr = nullptr;
    size_t seek_tlv_len = 0;
    const u8* interval_ptr = nullptr;
    size_t interval_len = 0;
    u8 format_major = 1;
    u8 format_minor = 0;
    bool is_versioned = false;
    bool has_crc32 = false;
    bool crc32_verified = false;
    bool is_aligned_trusted = false;
    u64 incompat_flags = 0;
    u64 compat_flags = 0;
    size_t num_extensions = 0;
};

ContainerSlice unwrap_gnc_container(const u8* data, size_t len, bool require_crc_check) {
    if (len < 5 || std::memcmp(data, "GNC\0", 4) != 0) {
        throw GncCorruptError("Invalid GNC archive magic header");
    }
    ContainerSlice cs;
    u8 tag = data[4];
    if (tag == GNC_CONTAINER_TAG) {
        cs.is_versioned = true;
        if (len < 12) throw GncCorruptError("Truncated GNC container header");
        cs.format_major = data[5];
        cs.format_minor = data[6];
        if (cs.format_major == 0 || cs.format_major > GNC_FORMAT_MAJOR) {
            throw GncFormatError("Unsupported GNC format version " + std::to_string(cs.format_major) + "." +
                                 std::to_string(cs.format_minor) + " (this binary supports v1.x); please upgrade GNC");
        }
        size_t pos = 7;
        cs.incompat_flags = get_vint(data, len, pos);
        if ((cs.incompat_flags & ~GNC_SUPPORTED_INCOMPAT) != 0) {
            char fbuf[32];
            std::snprintf(fbuf, sizeof(fbuf), "0x%llx", static_cast<unsigned long long>(cs.incompat_flags));
            throw GncFormatError(std::string("Archive requires unsupported GNC format feature bits ") + fbuf + " (format v" +
                                 std::to_string(cs.format_major) + "." + std::to_string(cs.format_minor) +
                                 "); please upgrade GNC");
        }
        cs.compat_flags = get_vint(data, len, pos);
        cs.has_crc32 = ((cs.compat_flags & GNC_COMPAT_FLAG_CRC32) != 0);
        cs.is_aligned_trusted = ((cs.compat_flags & GNC_COMPAT_FLAG_ALIGNED) != 0);
        u64 ext_len64 = get_vint(data, len, pos);
        if (ext_len64 > len - pos) throw GncCorruptError("Truncated GNC extension section");
        size_t ext_end = pos + static_cast<size_t>(ext_len64);
        // Validate and cleanly skip optional forward-compatible TLV extension records
        while (pos < ext_end) {
            u64 etag = get_vint(data, ext_end, pos);
            u64 tlen64 = get_vint(data, ext_end, pos);
            if (tlen64 > ext_end - pos) throw GncCorruptError("Truncated GNC TLV extension record");
            if (etag == GNC_TLV_SEEK_TABLE) {
                cs.seek_tlv_ptr = data + pos;
                cs.seek_tlv_len = static_cast<size_t>(tlen64);
            } else if (etag == GNC_TLV_INTERVAL_INDEX || etag == GNC_TLV_BLOCK_INDEX ||
                       etag == GNC_TLV_PREDICTED_INDEX || etag == GNC_TLV_MASK_INDEX) {
                if (cs.interval_ptr) throw GncCorruptError("duplicate interval index");
                cs.interval_ptr = data + pos;
                cs.interval_len = static_cast<size_t>(tlen64);
            }
            pos += static_cast<size_t>(tlen64);
            ++cs.num_extensions;
        }
        u64 plen64 = get_vint(data, len, pos);
        size_t crc_bytes = cs.has_crc32 ? 4u : 0u;
        if (plen64 > len - pos || (len - pos - static_cast<size_t>(plen64)) != crc_bytes) {
            throw GncCorruptError("GNC container payload length mismatch or unexpected trailing bytes");
        }
        if (require_crc_check && cs.has_crc32) {
            verify_gnc_crc32(data, len);
            cs.crc32_verified = true;
        }
        if ((cs.incompat_flags & REQUIRE_NATIVE_PANEL) && (plen64 < 5 || data[pos + 4] != 3 || cs.is_aligned_trusted))
            throw GncCorruptError("Invalid native panel flags");
        cs.payload_ptr = data + pos;
        cs.payload_len = static_cast<size_t>(plen64);
        return cs;
    }
    if (tag == 1 || tag == 2 || tag == 3) {
        // Backward-compatible legacy unversioned Mode 1/2/3 archive (with or without CRC32 trailer)
        cs.is_versioned = false;
        cs.format_major = 1;
        cs.format_minor = 0;
        if (len >= 9 && check_gnc_crc32(data, len)) {
            cs.has_crc32 = true;
            cs.crc32_verified = true;
            cs.payload_ptr = data;
            cs.payload_len = len - 4;
        } else {
            cs.has_crc32 = false;
            cs.crc32_verified = false;
            cs.payload_ptr = data;
            cs.payload_len = len;
        }
        return cs;
    }
    throw GncCorruptError("Unsupported GNC container tag or mode");
}

struct SeekRecEntry {
    u64 rec_len = 0;
    u64 op_start = 0, len_start = 0, off_start = 0, sc_start = 0, snp_start = 0;
    u64 lit_start = 0, lit_len = 0, tp_start = 0;
    i64 exp_fwd = 0, exp_rc = 0;
    bool ref0_only = false;
    // Derived in memory, never serialized.
    u64 arena_before = 0;
    bool retained = false;
};

static std::vector<SeekRecEntry> index_records(size_t num_recs, const std::vector<u8>& ops, const std::vector<u8>& lens,
                                               const std::vector<u8>& offs, const std::vector<u8>& scs,
                                               const std::vector<u8>& tps, u64 arena_limit = 0, u64 expected_lit = UINT64_MAX,
                                               u64 expected_snps = UINT64_MAX) {
    if (num_recs > ops.size()) throw GncCorruptError("missing record terminators");
    std::vector<SeekRecEntry> entries(num_recs);
    size_t op = 0, len = 0, off = 0, sc = 0, tp = 0;
    u64 snps = 0, lit = 0, arena = 0;
    i64 fwd = 0, rev = 0;
    for (size_t r = 0; r < num_recs; ++r) {
        auto& e = entries[r];
        e.op_start = op;
        e.len_start = len;
        e.off_start = off;
        e.sc_start = sc;
        e.snp_start = snps;
        e.lit_start = lit;
        e.tp_start = tp;
        e.exp_fwd = fwd;
        e.exp_rc = rev;
        e.ref0_only = r != 0;
        e.arena_before = arena;
        for (;;) {
            if (op == ops.size()) throw GncCorruptError("missing record terminator");
            const auto kind = ops[op++];
            if (kind == OP_END_REC) break;
            const auto n = get_vint(lens.data(), lens.size(), len);
            if (!n || n > (1ull << 34) - e.rec_len) throw GncCorruptError("invalid run length");
            if (kind == OP_LIT) {
                lit += n;
            } else if (kind == OP_TANDEM) {
                const auto period = get_vint(tps.data(), tps.size(), tp);
                if (!period || period > e.rec_len) throw GncCorruptError("invalid tandem period");
            } else {
                const bool rc = kind == OP_COPY_RC || kind == OP_COPY_RC_SNP;
                if (!rc && kind != OP_COPY_FWD && kind != OP_COPY_FWD_SNP) throw GncCorruptError("unknown copy");
                auto& pred = rc ? rev : fwd;
                const auto delta = zigzag_dec(get_vint(offs.data(), offs.size(), off));
                if (delta < -pred || delta > INT64_MAX - pred) throw GncCorruptError("bad copy delta");
                const u64 pos = pred + delta;
                if (rc ? n > pos : n > INT64_MAX - pos) throw GncCorruptError("bad copy span");
                pred = rc ? pos - n : pos + n;
                const u64 end = rc ? pos : pos + n;
                if (expected_lit != UINT64_MAX && end > arena) throw GncCorruptError("copy outside arena");
                if (end > entries[0].rec_len) e.ref0_only = false;
                if (kind == OP_COPY_FWD_SNP || kind == OP_COPY_RC_SNP) {
                    const auto edits = get_vint(scs.data(), scs.size(), sc);
                    if (edits > n) throw GncCorruptError("bad copy edits");
                    snps += edits;
                }
            }
            e.rec_len += n;
            if (!r && n <= arena_limit - arena) arena += n;
        }
        e.lit_len = lit - e.lit_start;
        e.retained = !r || (e.rec_len && e.rec_len <= arena_limit - arena);
        if (r && e.retained) arena += e.rec_len;
    }
    if (op != ops.size() || (expected_lit != UINT64_MAX && lit != expected_lit) ||
        (expected_snps != UINT64_MAX && snps != expected_snps))
        throw GncCorruptError("inconsistent structural counts");
    return entries;
}

static std::vector<u8> build_seek_table_tlv(const u8* core_ptr, size_t core_len) {
    if (core_len < 6 || std::memcmp(core_ptr, "GNC\0", 4) != 0 || core_ptr[4] != 1) return {};
    size_t pos = 5;
    u64 num_recs = get_vint(core_ptr, core_len, pos);
    (void)get_vint(core_ptr, core_len, pos); // total_lit
    (void)get_vint(core_ptr, core_len, pos); // total_snps
    (void)get_vint(core_ptr, core_len, pos); // max_arena
    (void)get_vint(core_ptr, core_len, pos); // codec_flags
    if (pos + 2 > core_len) return {};
    pos += 2; // lit_codec_id, has_lc
    u64 comp_lit_sz = get_vint(core_ptr, core_len, pos);
    u64 comp_alts_sz = get_vint(core_ptr, core_len, pos);

    const auto headers = read_stream_headers<8>(core_ptr, core_len, pos);
    if (comp_lit_sz > core_len - pos || comp_alts_sz > core_len - pos - comp_lit_sz) return {};
    pos += static_cast<size_t>(comp_lit_sz + comp_alts_sz);

    // Only need streams 0 (ops), 1 (lens), 2 (offs), 3 (snp_cnts), 6 (tandem_p)
    constexpr std::array<bool, 8> want{true, true, true, true, false, false, true, false};
    const auto z_dec = read_streams(core_ptr, core_len, pos, headers, &want);

    const auto& ops = z_dec[0];
    const auto& lens = z_dec[1];
    const auto& offs = z_dec[2];
    const auto& scs = z_dec[3];
    const auto& tps = z_dec[6];

    const auto entries = index_records(num_recs, ops, lens, offs, scs, tps);
    std::vector<u8> raw_tbl;
    raw_tbl.reserve(static_cast<size_t>(num_recs) * 24 + 16);
    put_vint(raw_tbl, num_recs);
    for (const auto& e : entries) {
        put_vint(raw_tbl, e.rec_len);
        put_vint(raw_tbl, e.op_start);
        put_vint(raw_tbl, e.len_start);
        put_vint(raw_tbl, e.off_start);
        put_vint(raw_tbl, e.sc_start);
        put_vint(raw_tbl, e.snp_start);
        put_vint(raw_tbl, e.lit_start);
        put_vint(raw_tbl, e.lit_len);
        put_vint(raw_tbl, e.tp_start);
        put_vint(raw_tbl, zigzag_enc(e.exp_fwd));
        put_vint(raw_tbl, zigzag_enc(e.exp_rc));
        raw_tbl.push_back(e.ref0_only ? 1u : 0u);
    }

    auto comp_tbl = zstd_compress_buf(raw_tbl.data(), raw_tbl.size(), 9, 1, false);
    std::vector<u8> val;
    val.reserve(comp_tbl.size() + 16);
    put_vint(val, raw_tbl.size());
    val.insert(val.end(), comp_tbl.begin(), comp_tbl.end());

    std::vector<u8> tlv;
    tlv.reserve(val.size() + 16);
    put_vint(tlv, GNC_TLV_SEEK_TABLE);
    put_vint(tlv, val.size());
    tlv.insert(tlv.end(), val.begin(), val.end());
    return tlv;
}

static bool parse_seek_table_tlv(const ContainerSlice& cs, std::vector<SeekRecEntry>& out) {
    out.clear();
    if (!cs.seek_tlv_ptr || cs.seek_tlv_len == 0) return false;
    size_t p = 0;
    u64 raw_sz64 = get_vint(cs.seek_tlv_ptr, cs.seek_tlv_len, p);
    if (raw_sz64 > (1ULL << 30)) return false;
    auto raw = zstd_decompress_buf(cs.seek_tlv_ptr + p, cs.seek_tlv_len - p, static_cast<size_t>(raw_sz64));
    size_t rp = 0;
    u64 n = get_vint(raw.data(), raw.size(), rp);
    if (n > (1ULL << 26)) return false;
    out.resize(static_cast<size_t>(n));
    for (u64 i = 0; i < n; ++i) {
        auto& e = out[static_cast<size_t>(i)];
        e.rec_len = get_vint(raw.data(), raw.size(), rp);
        e.op_start = get_vint(raw.data(), raw.size(), rp);
        e.len_start = get_vint(raw.data(), raw.size(), rp);
        e.off_start = get_vint(raw.data(), raw.size(), rp);
        e.sc_start = get_vint(raw.data(), raw.size(), rp);
        e.snp_start = get_vint(raw.data(), raw.size(), rp);
        e.lit_start = get_vint(raw.data(), raw.size(), rp);
        e.lit_len = get_vint(raw.data(), raw.size(), rp);
        e.tp_start = get_vint(raw.data(), raw.size(), rp);
        e.exp_fwd = zigzag_dec(get_vint(raw.data(), raw.size(), rp));
        e.exp_rc = zigzag_dec(get_vint(raw.data(), raw.size(), rp));
        if (rp >= raw.size()) return false;
        e.ref0_only = (raw[rp++] != 0);
    }
    return true;
}

std::vector<u8> encode_gnc(const FastaData& fd, const GncOptions& opt) {
    std::vector<u8> inner;
    if (opt.aligned_contract) {
        if (!should_try_aligned_panel(fd, true)) {
            throw std::runtime_error("--aligned requires >=2 equal-length ACGTN sequences");
        }
        inner = encode_aligned_panel(fd, opt);
    } else if (opt.allow_aligned_panel && should_try_aligned_panel(fd, false)) {
        auto a2 = encode_aligned_panel(fd, opt);
        if (fd.total_bases <= 4000000) {
            auto a1 = encode_synteny_dag(fd, opt);
            inner = (a1.size() <= a2.size()) ? std::move(a1) : std::move(a2);
        } else {
            inner = std::move(a2);
        }
    } else {
        inner = encode_synteny_dag(fd, opt);
    }
    std::vector<u8> ext;
    if (opt.write_seek_index && inner.size() >= 5 && inner[4] == 1) {
        ext = build_seek_table_tlv(inner.data(), inner.size());
    }
    u64 extra_compat = (opt.aligned_contract && inner.size() >= 5 && inner[4] == 2) ? GNC_COMPAT_FLAG_ALIGNED : 0ull;
    return wrap_gnc_container(inner, ext, extra_compat);
}

std::vector<std::string> decode_gnc(const u8* data, size_t len, std::vector<std::vector<u8>>* lc = nullptr) {
    if (len < 5 || std::memcmp(data, "GNC\0", 4) != 0) {
        throw std::runtime_error("Invalid GNC archive header");
    }
    u8 mode = data[4];
    size_t pos = 5;
    if (mode == 1) return decode_synteny_dag(data, len, pos, lc);
    if (mode == 2 || mode == NATIVE_PANEL) return decode_aligned_panel(data, len, pos);
    throw std::runtime_error("Unsupported GNC mode");
}
