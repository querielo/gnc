static std::vector<u8> write_structural(StreamBundle& sb, size_t num_recs, size_t total_bases, const GncOptions& opt,
                                        bool has_lc, std::vector<u8> s_exc = {}, std::vector<u8>* exceptions = nullptr) {
    auto& acgt_idx = sb.lit_raw;
    const bool prepacked = !s_exc.empty();
    const auto literal_count = prepacked ? total_bases : acgt_idx.size();
    if (!prepacked) split_literals_acgt(acgt_idx, s_exc);

    u8 lit_codec_id = 0;
    std::vector<u8> comp_lit;
    std::vector<u8> comp_alts;
    u8 alt_codec_id = 0;
    int lvl_meta = opt.max_mode ? 22 : std::min(opt.zstd_level + 3, 12);

    std::vector<u8> snp_gaps_vint;
    snp_gaps_vint.reserve(sb.snp_gaps_u32.size() * 2);
    for (u32 g : sb.snp_gaps_u32) put_vint(snp_gaps_vint, g);

    std::vector<u8> lc_rle;
    if (has_lc && !sb.lc_xor_raw.empty()) {
        u8 cur_val = 0;
        size_t i = 0, nn = sb.lc_xor_raw.size();
        while (i < nn) {
            size_t j = i;
            while (j < nn && sb.lc_xor_raw[j] == cur_val) ++j;
            put_vint(lc_rle, j - i);
            i = j;
            cur_val ^= 1u;
        }
    }

    const std::array<const std::vector<u8>*, 8> z_streams = {&sb.ops,        &sb.lens, &sb.offs,     &sb.snp_cnts,
                                                             &snp_gaps_vint, &s_exc,   &sb.tandem_p, &lc_rle};
    std::array<std::vector<u8>, 8> z_comp;
    auto compress_stream = [&](size_t i) {
        // Indexed queries seek within the original literal-exception bytes.
        if (opt.interval_index && i == 5) return;
        const auto& stream = *z_streams[i];
        const int level = opt.interval_index && i == 4 ? 1 : lvl_meta;
        if (!stream.empty()) z_comp[i] = zstd_compress_buf(stream.data(), stream.size(), level, 1, opt.max_mode);
    };
    u8 gap_codec_id = 0;
    std::vector<u8> comp_gaps_rc;

    auto do_literals = [&]() {
        if (opt.packed) {
            lit_codec_id = 3;
            comp_lit = prepacked ? std::move(acgt_idx) : pack_acgt_2bit(acgt_idx);
            return;
        }
        if (acgt_idx.size() >= 1024) {
            const bool use_chunked = ((opt.threads > 1 || opt.write_seek_index) && acgt_idx.size() >= 262144u);
            if (use_chunked) {
                int n_ch = (opt.threads > 1)
                               ? opt.threads
                               : static_cast<int>(std::min<size_t>(8u, std::max<size_t>(2u, acgt_idx.size() / 262144u)));
                lit_codec_id = opt.max_mode ? 4 : 5;
                comp_lit = encode_chunked_literals(acgt_idx, opt.max_mode, n_ch);
            } else {
                BinRangeEncoder rc;
                rc.out.reserve(acgt_idx.size() / 4 + 64);
                if (opt.max_mode) {
                    lit_codec_id = 2;
                    DnaNeuralMixer model(acgt_idx.size());
                    for (u8 b : acgt_idx) model.encode_base(rc, b);
                } else {
                    lit_codec_id = 1;
                    DnaOrder6Model model;
                    for (u8 b : acgt_idx) model.encode_base(rc, b);
                }
                if (rc.safe) {
                    rc.finish();
                    comp_lit = std::move(rc.out);
                }
            }
            if (comp_lit.empty()) {
                auto packed = pack_acgt_2bit(acgt_idx);
                auto zpacked = zstd_compress_buf(packed.data(), packed.size(), opt.max_mode ? 19 : 9, 1, false);
                if (zpacked.size() < packed.size()) {
                    lit_codec_id = 0;
                    comp_lit = std::move(zpacked);
                } else {
                    lit_codec_id = 3;
                    comp_lit = std::move(packed);
                }
            } else if (acgt_idx.size() < 524288) {
                std::vector<u8> lit2 = pack_acgt_2bit(acgt_idx);
                auto z2 = zstd_compress_buf(lit2.data(), lit2.size(), opt.max_mode ? 19 : 9, 1, false);
                if (z2.size() < comp_lit.size()) {
                    lit_codec_id = 0;
                    comp_lit = std::move(z2);
                }
            }
            if (comp_lit.size() > (acgt_idx.size() + 3) / 4) {
                lit_codec_id = 3;
                comp_lit = pack_acgt_2bit(acgt_idx);
            }
        } else if (!acgt_idx.empty()) {
            std::vector<u8> lit2 = pack_acgt_2bit(acgt_idx);
            comp_lit = zstd_compress_buf(lit2.data(), lit2.size(), 12, 1, false);
            if (comp_lit.size() >= lit2.size()) {
                lit_codec_id = 3;
                comp_lit = std::move(lit2);
            } else {
                lit_codec_id = 0;
            }
        }
    };

    auto do_alts = [&]() {
        comp_alts = encode_snp_alts_rc(sb.snp_alts_raw);
        if (!sb.snp_alts_raw.empty()) {
            const int level = opt.interval_index ? 1 : lvl_meta;
            auto z_alts = zstd_compress_buf(sb.snp_alts_raw.data(), sb.snp_alts_raw.size(), level, 1, opt.max_mode);
            if (z_alts.size() < comp_alts.size()) {
                alt_codec_id = 1;
                comp_alts = std::move(z_alts);
            }
        }
    };

    if (opt.threads > 1 && total_bases >= (1u << 19)) {
        std::thread th_lit(do_literals);
        std::thread th_alt(do_alts);
        std::thread th_gap_rc([&]() {
            if (!sb.snp_gaps_u32.empty()) comp_gaps_rc = encode_snp_gaps_rc(sb.snp_gaps_u32);
        });
        std::vector<std::thread> ths;
        for (size_t i = 0; i < z_streams.size(); ++i)
            if (!z_streams[i]->empty()) ths.emplace_back(compress_stream, i);
        th_lit.join();
        th_alt.join();
        th_gap_rc.join();
        for (auto& t : ths) t.join();
    } else {
        do_literals();
        do_alts();
        for (size_t i = 0; i < z_streams.size(); ++i) compress_stream(i);
        if (!sb.snp_gaps_u32.empty()) comp_gaps_rc = encode_snp_gaps_rc(sb.snp_gaps_u32);
    }

    if (!sb.snp_gaps_u32.empty()) {
        size_t z_sz =
            (!snp_gaps_vint.empty() && z_comp[4].size() < snp_gaps_vint.size()) ? z_comp[4].size() : snp_gaps_vint.size();
        if (comp_gaps_rc.size() < z_sz) {
            gap_codec_id = 1;
        }
    }

    std::vector<u8> out;
    out.insert(out.end(), {'G', 'N', 'C', 0, 1});
    put_vint(out, num_recs);
    put_vint(out, literal_count);
    put_vint(out, sb.snp_alts_raw.size());
    put_vint(out, sb.arena_limit);
    put_vint(out, static_cast<u64>(alt_codec_id) | (static_cast<u64>(gap_codec_id) << 1));
    out.push_back(lit_codec_id);
    out.push_back(has_lc ? 1 : 0);
    put_vint(out, comp_lit.size());
    put_vint(out, comp_alts.size());

    std::array<bool, 8> use_zstd{};
    for (size_t i = 0; i < 8; ++i) {
        if (i == 4 && gap_codec_id == 1) {
            use_zstd[i] = false;
            put_vint(out, comp_gaps_rc.size());
            put_vint(out, comp_gaps_rc.size());
            out.push_back(0);
        } else {
            use_zstd[i] = !z_comp[i].empty() && (z_comp[i].size() < z_streams[i]->size());
            put_vint(out, z_streams[i]->size());
            put_vint(out, use_zstd[i] ? z_comp[i].size() : z_streams[i]->size());
            out.push_back(use_zstd[i] ? 1 : 0);
        }
    }

    out.insert(out.end(), comp_lit.begin(), comp_lit.end());
    out.insert(out.end(), comp_alts.begin(), comp_alts.end());
    for (size_t i = 0; i < 8; ++i) {
        if (i == 4 && gap_codec_id == 1) {
            out.insert(out.end(), comp_gaps_rc.begin(), comp_gaps_rc.end());
        } else {
            const auto& src = use_zstd[i] ? z_comp[i] : *z_streams[i];
            out.insert(out.end(), src.begin(), src.end());
        }
    }
    if (exceptions) *exceptions = std::move(s_exc);
    return out;
}

static std::vector<u8> build_interval_index(StreamBundle&&, size_t, std::vector<u8>&&);

// The match index and reference arena are gone before entropy coding starts.
std::vector<u8> encode_synteny_dag(const FastaData& fd, const GncOptions& opt,
                                   const std::vector<std::vector<u8>>* lc_in = nullptr, int mismatch_penalty = 6,
                                   std::vector<u8>* index = nullptr) {
    auto parse = !fd.seqs.empty() && fd.seqs.front().size() >= 15000000 ? parse_records<20> : parse_records<16>;
    auto sb = parse(fd, opt, lc_in, mismatch_penalty);
    std::vector<u8> exceptions;
    const auto count = fd.seqs.size();
    auto core = write_structural(sb, count, fd.total_bases, opt, lc_in != nullptr, {}, &exceptions);
    if (index) *index = build_interval_index(std::move(sb), count, std::move(exceptions));
    return core;
}

struct StreamHeader {
    size_t raw, stored;
    bool compressed;
};

template <size_t N> static auto read_stream_headers(const u8* data, size_t len, size_t& pos) {
    std::array<StreamHeader, N> headers;
    for (auto& h : headers) {
        const u64 raw = get_vint(data, len, pos);
        const u64 stored = get_vint(data, len, pos);
        if (raw > (1ULL << 34) || raw > SIZE_MAX || stored > len) throw std::runtime_error("corrupt stream size");
        if (pos >= len) throw std::runtime_error("truncated stream header");
        const u8 flag = data[pos++];
        if (flag > 1) throw std::runtime_error("invalid stream zstd flag");
        if (!flag && stored != raw) throw std::runtime_error("uncompressed stream size mismatch");
        h = {static_cast<size_t>(raw), static_cast<size_t>(stored), flag != 0};
    }
    return headers;
}

template <size_t N>
static auto read_streams(const u8* data, size_t len, size_t& pos, const std::array<StreamHeader, N>& headers,
                         const std::array<bool, N>* want = nullptr) {
    std::array<std::vector<u8>, N> decoded;
    for (size_t i = 0; i < N; ++i) {
        const auto& h = headers[i];
        if (h.stored > len - pos) throw std::runtime_error("truncated stream");
        if (!want || (*want)[i]) {
            if (h.compressed)
                decoded[i] = zstd_decompress_buf(data + pos, h.stored, h.raw);
            else if (h.stored)
                decoded[i].assign(data + pos, data + pos + h.stored);
        }
        pos += h.stored;
    }
    return decoded;
}

static thread_local bool zero_decode_only = false;

static void require_decode(const char* operation) {
    if (zero_decode_only) throw std::runtime_error(std::string("--zero-decode forbids ") + operation);
}

// Both full reconstruction and virtual rows use the same literal codecs.
// Apply exceptions separately because a prefix can stop before the last one.
static std::vector<u8> decode_literals(const u8* data, size_t bytes, u8 codec, size_t total, size_t want) {
    if (!want) return {};
    if (codec == 0 || codec == 3) {
        const size_t packed = (total + 3) / 4;
        std::vector<u8> buffer;
        if (codec == 0) {
            buffer = zstd_decompress_buf(data, bytes, packed);
            data = buffer.data();
        } else if (bytes < packed) {
            throw std::runtime_error("truncated raw 2-bit literals");
        }
        return unpack_acgt_2bit(data, packed, want);
    }
    std::vector<u8> out;
    if (codec == 4 || codec == 5) {
        decode_chunked_literals_range(data, bytes, total, codec == 4, 0, want, out);
        return out;
    }
    if (!bytes || total > bytes * 1024ULL + 4096ULL) throw std::runtime_error("corrupt literal stream size");
    BinRangeDecoder rc(data, bytes);
    out.resize(want);
    auto expand = [&](auto&& model) {
        for (auto& ch : out) ch = TBL.i2b[model.decode_base(rc)];
    };
    if (codec == 1)
        expand(DnaOrder6Model{});
    else
        expand(DnaNeuralMixer(total));
    return out;
}

std::vector<std::string> decode_synteny_dag(const u8* data, size_t len, size_t& pos,
                                            std::vector<std::vector<u8>>* lc_out = nullptr, size_t root_length = 0) {
    if (!root_length) require_decode("full structural reconstruction");
    u64 num_recs = get_vint(data, len, pos);
    u64 total_lit = get_vint(data, len, pos);
    u64 total_snps = get_vint(data, len, pos);
    u64 max_arena = get_vint(data, len, pos);
    u64 codec_flags = get_vint(data, len, pos);
    if (codec_flags > 3ull) throw std::runtime_error("invalid codec flags");
    u8 alt_codec_id = static_cast<u8>(codec_flags & 1ull);
    u8 gap_codec_id = static_cast<u8>((codec_flags >> 1) & 1ull);
    if (pos + 2 > len) throw std::runtime_error("truncated GNC header");
    u8 lit_codec_id = data[pos++];
    if (lit_codec_id > 5u) throw std::runtime_error("invalid literal codec id");
    u8 has_lc_byte = data[pos++];
    if (has_lc_byte > 1u) throw std::runtime_error("invalid lc flag");
    bool has_lc = (has_lc_byte != 0);
    if (root_length && (num_recs != 1 || has_lc || total_lit > root_length || total_snps > root_length))
        throw GncCorruptError("Invalid native reference dimensions");
    u64 comp_lit_sz = get_vint(data, len, pos);
    u64 comp_alts_sz = get_vint(data, len, pos);

    const auto headers = read_stream_headers<8>(data, len, pos);
    if (comp_lit_sz > len - pos || comp_alts_sz > len - pos - comp_lit_sz) {
        throw std::runtime_error("truncated lit/alt payload");
    }
    const u8* lit_ptr = data + pos;
    pos += static_cast<size_t>(comp_lit_sz);
    const u8* alt_ptr = data + pos;
    pos += static_cast<size_t>(comp_alts_sz);

    auto z_dec = read_streams(data, len, pos, headers);

    if (num_recs > z_dec[0].size() || total_lit > (1ULL << 34) || total_snps > (1ULL << 32)) {
        throw std::runtime_error("corrupt GNC header counts");
    }

    std::vector<u8> lit_raw;
    std::vector<u8> snp_alts;
    std::vector<u32> snp_gaps_u32;

    auto decode_lits = [&]() {
        if (total_lit == 0) return;
        lit_raw = decode_literals(lit_ptr, comp_lit_sz, lit_codec_id, total_lit, total_lit);
        apply_lit_exceptions(lit_raw, z_dec[5].data(), z_dec[5].size());
    };

    auto decode_alts = [&]() {
        snp_alts = (alt_codec_id == 1)
                       ? zstd_decompress_buf(alt_ptr, static_cast<size_t>(comp_alts_sz), static_cast<size_t>(total_snps))
                       : decode_snp_alts_rc(alt_ptr, static_cast<size_t>(comp_alts_sz), static_cast<size_t>(total_snps));
    };

    auto decode_gaps = [&]() {
        if (gap_codec_id == 1) {
            snp_gaps_u32 = decode_snp_gaps_rc(z_dec[4].data(), z_dec[4].size(), static_cast<size_t>(total_snps));
        } else {
            if (total_snps > z_dec[4].size()) throw std::runtime_error("truncated vint snp gaps");
            snp_gaps_u32.resize(static_cast<size_t>(total_snps));
            size_t gp = 0;
            for (size_t i = 0; i < total_snps; ++i) {
                snp_gaps_u32[i] = static_cast<u32>(get_vint(z_dec[4].data(), z_dec[4].size(), gp));
            }
        }
    };

    if (total_lit >= 262144ull && total_snps >= 16384ull) {
        std::exception_ptr e_lit, e_alt, e_gap;
        std::thread t_alt([&]() {
            try {
                decode_alts();
            } catch (...) {
                e_alt = std::current_exception();
            }
        });
        std::thread t_gap([&]() {
            try {
                decode_gaps();
            } catch (...) {
                e_gap = std::current_exception();
            }
        });
        try {
            decode_lits();
        } catch (...) {
            e_lit = std::current_exception();
        }
        t_alt.join();
        t_gap.join();
        if (e_lit) std::rethrow_exception(e_lit);
        if (e_alt) std::rethrow_exception(e_alt);
        if (e_gap) std::rethrow_exception(e_gap);
    } else {
        decode_lits();
        decode_alts();
        decode_gaps();
    }

    // Decode lowercase XOR RLE if present
    std::vector<u8> lc_xor;
    if (has_lc && !z_dec[7].empty()) {
        size_t rp = 0;
        u8 val = 0;
        while (rp < z_dec[7].size()) {
            u64 run = get_vint(z_dec[7].data(), z_dec[7].size(), rp);
            if (run > (1ULL << 33) || lc_xor.size() + run > (1ULL << 33)) {
                throw std::runtime_error("corrupt lc_xor run length");
            }
            lc_xor.insert(lc_xor.end(), static_cast<size_t>(run), val);
            val ^= 1u;
        }
    }

    const auto& ops = z_dec[0];
    const auto& lens = z_dec[1];
    const auto& offs = z_dec[2];
    const auto& snp_cnts = z_dec[3];
    const auto& tandem_p = z_dec[6];

    std::vector<std::string> seqs;
    seqs.reserve(static_cast<size_t>(num_recs));
    if (lc_out) {
        lc_out->clear();
        lc_out->reserve(static_cast<size_t>(num_recs));
    }

    std::vector<u8> ref_arena;
    std::vector<u8> lc_arena;
    ref_arena.reserve(std::min<size_t>(static_cast<size_t>(total_lit) + (1u << 18), static_cast<size_t>(1u << 28)));
    if (has_lc) lc_arena.reserve(ref_arena.capacity());

    size_t op_p = 0, len_p = 0, off_p = 0, sc_p = 0, sg_p = 0, sa_p = 0, lit_p = 0, tp_p = 0, lcx_p = 0;
    i64 exp_fwd = 0, exp_rc = 0;

    auto apply_substitutions = [&](std::string& cur, size_t base, size_t mlen) {
        u64 scnt = get_vint(snp_cnts.data(), snp_cnts.size(), sc_p);
        if (scnt > mlen) throw std::runtime_error("snp count exceeds copy len");
        size_t sp_pos = 0;
        for (u64 k = 0; k < scnt; ++k) {
            if (sg_p >= snp_gaps_u32.size() || sa_p >= snp_alts.size()) {
                throw std::runtime_error("snp stream underrun");
            }
            u32 gap = snp_gaps_u32[sg_p++];
            if (gap >= mlen - sp_pos) throw std::runtime_error("snp pos out of bounds");
            sp_pos += gap;
            u8 ac = snp_alts[sa_p++];
            if (ac >= 3u) throw std::runtime_error("invalid snp alt code");
            u8 rbi = TBL.b2i[static_cast<u8>(cur[base + sp_pos])];
            if (rbi >= 4u) throw std::runtime_error("snp on non-ACGT base");
            cur[base + sp_pos] = static_cast<char>(TBL.alt_dec[rbi][ac]);
            ++sp_pos;
        }
    };

    for (u64 r = 0; r < num_recs; ++r) {
        std::string cur;
        std::vector<u8> cur_lc;
        while (op_p < ops.size()) {
            u8 op = ops[op_p++];
            if (op == OP_END_REC) break;
            u64 mlen64 = get_vint(lens.data(), lens.size(), len_p);
            if (mlen64 > (1ULL << 33)) throw std::runtime_error("corrupt op length");
            size_t mlen = static_cast<size_t>(mlen64);
            if (root_length && mlen > root_length - cur.size()) throw GncCorruptError("Oversized native reference");
            if (op == OP_LIT) {
                if (mlen > lit_raw.size() - lit_p) throw std::runtime_error("lit underrun");
                if (has_lc && mlen > lc_xor.size() - lcx_p) throw std::runtime_error("lc_xor underrun");
                if (mlen > 0) {
                    cur.append(reinterpret_cast<const char*>(lit_raw.data() + lit_p), mlen);
                    if (has_lc) {
                        cur_lc.insert(cur_lc.end(), lc_xor.data() + lcx_p, lc_xor.data() + lcx_p + mlen);
                    }
                    if (r == 0 && ref_arena.size() <= max_arena && mlen <= max_arena - ref_arena.size()) {
                        ref_arena.insert(ref_arena.end(), lit_raw.data() + lit_p, lit_raw.data() + lit_p + mlen);
                        if (has_lc) lc_arena.insert(lc_arena.end(), lc_xor.data() + lcx_p, lc_xor.data() + lcx_p + mlen);
                    }
                }
                lit_p += mlen;
                if (has_lc) lcx_p += mlen;
            } else if (op == OP_TANDEM) {
                size_t period = static_cast<size_t>(get_vint(tandem_p.data(), tandem_p.size(), tp_p));
                if (period == 0 || period > cur.size()) throw std::runtime_error("invalid tandem period");
                if (has_lc && mlen > lc_xor.size() - lcx_p) throw std::runtime_error("lc_xor underrun");
                size_t base = cur.size();
                cur.resize(base + mlen);
                for (size_t k = 0; k < mlen; ++k) cur[base + k] = cur[base + k - period];
                if (has_lc) {
                    cur_lc.resize(base + mlen);
                    for (size_t k = 0; k < mlen; ++k) {
                        cur_lc[base + k] = static_cast<u8>(cur_lc[base + k - period] ^ lc_xor[lcx_p + k]);
                    }
                    lcx_p += mlen;
                }
                if (r == 0 && mlen > 0 && ref_arena.size() <= max_arena && mlen <= max_arena - ref_arena.size()) {
                    const u8* rec_p = reinterpret_cast<const u8*>(cur.data() + base);
                    ref_arena.insert(ref_arena.end(), rec_p, rec_p + mlen);
                    if (has_lc) lc_arena.insert(lc_arena.end(), cur_lc.data() + base, cur_lc.data() + base + mlen);
                }
            } else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                i64 delta = zigzag_dec(get_vint(offs.data(), offs.size(), off_p));
                i64 abs_off = exp_fwd + delta;
                if (abs_off < 0 || static_cast<size_t>(abs_off) > ref_arena.size() ||
                    mlen > ref_arena.size() - static_cast<size_t>(abs_off)) {
                    throw std::runtime_error("fwd copy out of bounds");
                }
                if (has_lc && (mlen > lc_xor.size() - lcx_p || static_cast<size_t>(abs_off) + mlen > lc_arena.size())) {
                    throw std::runtime_error("lc_xor/lc_arena underrun");
                }
                size_t roff = static_cast<size_t>(abs_off);
                size_t base = cur.size();
                if (mlen > 0) cur.append(reinterpret_cast<const char*>(ref_arena.data() + roff), mlen);
                if (op == OP_COPY_FWD_SNP) apply_substitutions(cur, base, mlen);
                if (has_lc) {
                    cur_lc.resize(base + mlen);
                    for (size_t k = 0; k < mlen; ++k) {
                        cur_lc[base + k] = static_cast<u8>(lc_arena[roff + k] ^ lc_xor[lcx_p + k]);
                    }
                    lcx_p += mlen;
                }
                if (r == 0 && mlen > 0 && ref_arena.size() <= max_arena && mlen <= max_arena - ref_arena.size()) {
                    const u8* rec_p = reinterpret_cast<const u8*>(cur.data() + base);
                    ref_arena.insert(ref_arena.end(), rec_p, rec_p + mlen);
                    if (has_lc) lc_arena.insert(lc_arena.end(), cur_lc.data() + base, cur_lc.data() + base + mlen);
                }
                exp_fwd = abs_off + static_cast<i64>(mlen);
            } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                i64 delta = zigzag_dec(get_vint(offs.data(), offs.size(), off_p));
                i64 rc_end = exp_rc + delta;
                if (rc_end < 0 || static_cast<size_t>(rc_end) > ref_arena.size() || mlen > static_cast<size_t>(rc_end)) {
                    throw std::runtime_error("rc copy out of bounds");
                }
                i64 abs_off = rc_end - static_cast<i64>(mlen);
                if (has_lc && (mlen > lc_xor.size() - lcx_p || static_cast<size_t>(rc_end) > lc_arena.size())) {
                    throw std::runtime_error("lc_xor/lc_arena underrun");
                }
                size_t rend = static_cast<size_t>(rc_end);
                size_t base = cur.size();
                cur.resize(base + mlen);
                fast_rc_copy(cur.data() + base, ref_arena.data() + rend, mlen);
                if (op == OP_COPY_RC_SNP) apply_substitutions(cur, base, mlen);
                if (has_lc) {
                    cur_lc.resize(base + mlen);
                    for (size_t k = 0; k < mlen; ++k) {
                        cur_lc[base + k] = static_cast<u8>(lc_arena[rend - 1 - k] ^ lc_xor[lcx_p + k]);
                    }
                    lcx_p += mlen;
                }
                if (r == 0 && mlen > 0 && ref_arena.size() <= max_arena && mlen <= max_arena - ref_arena.size()) {
                    const u8* rec_p = reinterpret_cast<const u8*>(cur.data() + base);
                    ref_arena.insert(ref_arena.end(), rec_p, rec_p + mlen);
                    if (has_lc) lc_arena.insert(lc_arena.end(), cur_lc.data() + base, cur_lc.data() + base + mlen);
                }
                exp_rc = abs_off;
            } else {
                throw std::runtime_error("unknown GNC op");
            }
        }
        if (r > 0 && !cur.empty() && ref_arena.size() <= max_arena && cur.size() <= max_arena - ref_arena.size()) {
            const u8* rec_p = reinterpret_cast<const u8*>(cur.data());
            ref_arena.insert(ref_arena.end(), rec_p, rec_p + cur.size());
            if (has_lc) lc_arena.insert(lc_arena.end(), cur_lc.begin(), cur_lc.end());
        }
        seqs.push_back(std::move(cur));
        if (lc_out) lc_out->push_back(std::move(cur_lc));
    }
    return seqs;
}
