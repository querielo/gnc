static constexpr u8 NATIVE_PANEL = 0x82;
static constexpr u64 REQUIRE_NATIVE_PANEL = 1;

using PanelGroups = std::unordered_map<std::string, std::vector<std::pair<u32, u8>>>;

// Build the same masks from original rows or a projected variable column.
struct PanelColumns {
    PanelGroups groups;
    std::array<std::string, 5> masks;
    size_t width;

    explicit PanelColumns(size_t m) : width(m - 1) {
        for (auto& mask : masks) mask.resize((width + 7) / 8);
    }

    void add(u32 pos, u8 ref, auto base) {
        std::array<bool, 5> used{};
        for (size_t j = 0; j < width; ++j) {
            const u8 ch = base(j + 1);
            if (ch == ref) continue;
            const auto code = TBL.b2i[ch];
            if (!used[code]) {
                std::fill(masks[code].begin(), masks[code].end(), 0);
                used[code] = true;
            }
            masks[code][j >> 3] |= static_cast<char>(1u << (j & 7));
        }
        for (u8 a = 0; a < 5; ++a)
            if (used[a]) groups[masks[a]].push_back({pos, a < 4 ? TBL.i2b[a] : static_cast<u8>('N')});
    }
};

static std::vector<u8> write_panel(const std::string& root, size_t m, PanelGroups& groups, const GncOptions& opt,
                                   bool native = false) {
    const auto n = root.size();
    const auto* ref = reinterpret_cast<const u8*>(root.data());
    std::vector<std::pair<std::string, std::vector<std::pair<u32, u8>>>> sorted_groups;
    sorted_groups.reserve(groups.size());
    for (auto& kv : groups) sorted_groups.emplace_back(std::move(kv.first), std::move(kv.second));
    std::sort(sorted_groups.begin(), sorted_groups.end(), [](const auto& a, const auto& b) { return a.first < b.first; });

    std::vector<u8> root_bytes, root_exc;
    if (native) {
        // Reuse structural matches within the root. The fast preset avoids
        // requiring a mixer decode for direct panel queries.
        root_bytes = encode_synteny_dag(FastaData{{root}, n}, GncOptions{});
    } else {
        std::vector<u8> acgt(ref, ref + n);
        split_literals_acgt(acgt, root_exc);
        root_bytes = pack_acgt_2bit(acgt);
    }

    std::vector<u8> g_masks, g_counts, g_gaps, g_alts_raw, g_exc;
    size_t prev_gexc = 0, gexc_cnt = 0, total_items = 0;
    std::vector<u8> gexc_body;

    for (const auto& [msk, items] : sorted_groups) {
        g_masks.insert(g_masks.end(), msk.begin(), msk.end());
        put_vint(g_counts, items.size());
        u32 prev_p = 0;
        for (const auto& [p, sb] : items) {
            put_vint(g_gaps, p - prev_p);
            prev_p = p + 1;
            u8 rbi = TBL.b2i[ref[p]];
            u8 sbi = TBL.b2i[sb];
            if (rbi < 4 && sbi < 4 && rbi != sbi) {
                g_alts_raw.push_back(TBL.alt_enc[rbi][sbi]);
            } else {
                g_alts_raw.push_back(0);
                put_vint(gexc_body, total_items - prev_gexc);
                gexc_body.push_back(sb);
                prev_gexc = total_items + 1;
                ++gexc_cnt;
            }
            ++total_items;
        }
    }
    put_vint(g_exc, gexc_cnt);
    g_exc.insert(g_exc.end(), gexc_body.begin(), gexc_body.end());
    std::vector<u8> g_alts = encode_snp_alts_rc(g_alts_raw);

    const std::array<const std::vector<u8>*, 7> raw_streams = {&root_bytes, &root_exc, &g_masks, &g_counts,
                                                               &g_gaps,     &g_alts,   &g_exc};
    int lvl = opt.max_mode ? 19 : std::min(opt.zstd_level + 3, 12);
    std::array<std::vector<u8>, 7> comp_streams;
    for (size_t i = 0; i < 7; ++i) {
        comp_streams[i] = zstd_compress_buf(raw_streams[i]->data(), raw_streams[i]->size(), lvl, 1, false);
    }

    std::vector<u8> out;
    out.insert(out.end(), {'G', 'N', 'C', 0, native ? NATIVE_PANEL : u8{2}});
    put_vint(out, m);
    put_vint(out, n);
    put_vint(out, sorted_groups.size());
    put_vint(out, total_items);
    std::array<bool, 7> use_zstd{};
    for (size_t i = 0; i < 7; ++i) {
        use_zstd[i] = !raw_streams[i]->empty() && (comp_streams[i].size() < raw_streams[i]->size());
        put_vint(out, raw_streams[i]->size());
        put_vint(out, use_zstd[i] ? comp_streams[i].size() : raw_streams[i]->size());
        out.push_back(use_zstd[i] ? 1 : 0);
    }
    for (size_t i = 0; i < 7; ++i) {
        const auto& src = use_zstd[i] ? comp_streams[i] : *raw_streams[i];
        out.insert(out.end(), src.begin(), src.end());
    }
    return out;
}

std::vector<u8> encode_aligned_panel(const FastaData& fd, const GncOptions& opt, bool native = false) {
    const size_t m = fd.seqs.size();
    const size_t n = fd.seqs[0].size();
    PanelColumns panel(m);
    const auto* ref = reinterpret_cast<const u8*>(fd.seqs[0].data());
    // A sequential pass over each row keeps invariant columns out of
    // the strided mask-building loop. XOR is zero exactly on a match.
    std::vector<u8> changed(n);
    for (size_t j = 1; j < m; ++j) {
        const auto& row = fd.seqs[j];
        for (size_t i = 0; i < n; ++i) changed[i] |= ref[i] ^ row[i];
    }
    for (size_t p = 0; p < n; ++p)
        if (changed[p]) panel.add(p, ref[p], [&](size_t j) { return fd.seqs[j][p]; });
    return write_panel(fd.seqs[0], m, panel.groups, opt, native);
}

static bool has_frameshift_signature(const FastaData& fd) {
    const size_t n = fd.seqs[0].size();
    if (n < 256) return false;
    const size_t W = 128;
    const size_t num_win = std::min<size_t>(128, (n - W) / W + 1);
    const size_t step = (num_win > 1) ? ((n - W - 32) / (num_win - 1)) : 1;
    const char* r0 = fd.seqs[0].data();
    for (size_t j = 1; j < fd.seqs.size(); ++j) {
        const char* sj = fd.seqs[j].data();
        for (size_t w = 0; w < num_win; ++w) {
            size_t pos = 16 + w * step;
            if (pos + W + 16 > n) break;
            size_t mm0 = 0;
            for (size_t k = 0; k < W; ++k) {
                if (sj[pos + k] != r0[pos + k]) ++mm0;
            }
            if (mm0 * 10 < W * 4) continue; // <40% mismatch at shift 0
            // Test small indel shifts d in {-8..-1, +1..+8}
            for (int d = -8; d <= 8; ++d) {
                if (d == 0) continue;
                size_t mmd = 0;
                for (size_t k = 0; k < W; ++k) {
                    if (sj[pos + k] != r0[static_cast<size_t>(static_cast<ptrdiff_t>(pos + k) + d)]) ++mmd;
                }
                if (mmd * 100 <= W * 15) return true; // >=85% identity restored by small shift
            }
        }
    }
    return false;
}

bool should_try_aligned_panel(const FastaData& fd, bool user_asserted = false) {
    if (fd.seqs.size() < 2 || fd.seqs.size() > 1024) return false;
    const size_t n = fd.seqs[0].size();
    if (n == 0 || n > std::numeric_limits<u32>::max()) return false;
    for (const auto& s : fd.seqs) {
        if (s.size() != n) return false;
    }
    for (const auto& s : fd.seqs) {
        u8 valid = 1;
        for (char c : s) valid &= (c == 'A') | (c == 'C') | (c == 'G') | (c == 'T') | (c == 'N');
        if (!valid) return false;
    }
    if (user_asserted) return true;
    if (has_frameshift_signature(fd)) return false;
    const size_t sample_cnt = std::min<size_t>(n, 4096);
    const size_t step = std::max<size_t>(1, n / sample_cnt);
    size_t var_cols = 0, checked = 0;
    for (size_t i = 0; i < n; i += step) {
        char r = fd.seqs[0][i];
        bool diff = false;
        for (size_t j = 1; j < fd.seqs.size(); ++j) {
            if (fd.seqs[j][i] != r) {
                diff = true;
                break;
            }
        }
        if (diff) ++var_cols;
        ++checked;
    }
    return var_cols * 5 <= checked;
}

struct AlignedPanelCompressed {
    size_t m = 0;
    size_t n = 0;
    std::string root;
    struct Group {
        std::vector<u32> carriers;             // 1-based sample indices in 1..m-1
        std::vector<std::pair<u32, u8>> items; // sorted (pos, alt_ascii)
    };
    std::vector<Group> groups;
};

// Group by site once for ordered exports and direct panel restriction.
struct PanelSites {
    std::unordered_map<u32, std::vector<std::pair<u8, u32>>> entries;
    std::vector<u32> positions;

    explicit PanelSites(const AlignedPanelCompressed& ap) {
        for (u32 g = 0; g < ap.groups.size(); ++g)
            for (auto [p, ch] : ap.groups[g].items) entries[p].emplace_back(ch, g);
        positions.reserve(entries.size());
        for (const auto& site : entries) positions.push_back(site.first);
        std::sort(positions.begin(), positions.end());
    }

    void column(const AlignedPanelCompressed& ap, u32 p, std::vector<u8>& bases) const {
        bases.assign(ap.m, ap.root[p]);
        for (auto [ch, g] : entries.at(p))
            for (u32 s : ap.groups[g].carriers) bases[s] = ch;
    }
};

// Decode applies groups immediately. Direct queries keep the groups and never
// allocate a rectangular output. Both paths validate the same streams.
static AlignedPanelCompressed read_panel(const u8* data, size_t len, size_t& pos, std::vector<std::string>* rows) {
    AlignedPanelCompressed ap;
    u64 m64 = get_vint(data, len, pos);
    u64 n64 = get_vint(data, len, pos);
    u64 num_groups = get_vint(data, len, pos);
    u64 total_items = get_vint(data, len, pos);
    if (data[4] == NATIVE_PANEL && (!n64 || m64 > 1024 || m64 > (1ULL << 34) / n64))
        throw GncCorruptError("Invalid native panel dimensions");
    if (m64 < 2 || m64 > (1ULL << 22) || n64 > std::numeric_limits<u32>::max() || num_groups > (1ULL << 28) ||
        total_items > (1ULL << 32)) {
        throw std::runtime_error("corrupt mode2 header dimensions");
    }
    ap.m = static_cast<size_t>(m64);
    ap.n = static_cast<size_t>(n64);

    if (rows && ap.n && ap.m > (1ULL << 34) / ap.n) throw std::runtime_error("mode2 decoded size exceeds safety limit");

    const auto headers = read_stream_headers<7>(data, len, pos);
    const auto dec = read_streams(data, len, pos, headers);
    if (num_groups > total_items || num_groups > dec[3].size() || total_items > dec[4].size())
        throw std::runtime_error("invalid mode2 group dimensions");
    if (data[4] == NATIVE_PANEL) {
        if (pos != len) throw GncCorruptError("Trailing native panel bytes");
        const auto& root = dec[0];
        if (!dec[1].empty() || root.size() < 6 || std::memcmp(root.data(), "GNC\0\1", 5))
            throw GncCorruptError("Invalid native panel reference");
        size_t cursor = 5;
        auto seqs = decode_synteny_dag(root.data(), root.size(), cursor, nullptr, ap.n);
        if (cursor != root.size() || seqs.front().size() != ap.n)
            throw GncCorruptError("Native panel reference length mismatch");
        ap.root = std::move(seqs.front());
    } else {
        auto root = unpack_acgt_2bit(dec[0].data(), dec[0].size(), ap.n);
        apply_lit_exceptions(root, dec[1].data(), dec[1].size());
        ap.root.assign(root.begin(), root.end());
    }

    const auto alts = decode_snp_alts_rc(dec[5].data(), dec[5].size(), static_cast<size_t>(total_items));
    // Both streams are ordered by item index. Keep only the next exception.
    const auto& exc = dec[6];
    size_t ep = 0;
    u64 remaining = get_vint(exc.data(), exc.size(), ep);
    if (remaining > total_items) throw std::runtime_error("corrupt mode2 gexc count");
    auto next_exception = [&](u64 start) {
        if (!remaining) return total_items;
        --remaining;
        const u64 gap = get_vint(exc.data(), exc.size(), ep);
        if (ep >= exc.size()) throw std::runtime_error("truncated mode2 gexc");
        if (gap >= total_items - start) throw std::runtime_error("mode2 gexc index out of bounds");
        return start + gap;
    };
    u64 exception = next_exception(0);

    const size_t width = ap.m - 1;
    const size_t mask_bytes = (width + 7) / 8;
    if (num_groups * mask_bytes != dec[2].size()) throw std::runtime_error("invalid mode2 carrier mask length");
    if (rows)
        rows->assign(ap.m, ap.root);
    else
        ap.groups.reserve(static_cast<size_t>(num_groups));

    size_t mp = 0, cp = 0, gp = 0, item_i = 0;
    AlignedPanelCompressed::Group scratch;
    for (u64 g = 0; g < num_groups; ++g) {
        auto& grp = rows ? scratch : ap.groups.emplace_back();
        grp.carriers.clear();
        for (size_t byte = 0; byte < mask_bytes; byte += 8) {
            u64 bits = 0;
            const size_t count = std::min<size_t>(8, mask_bytes - byte);
            for (size_t q = 0; q < count; ++q) bits |= static_cast<u64>(dec[2][mp + byte + q]) << (8 * q);
            const size_t valid = width - 8 * byte;
            if (valid < 64 && (bits >> valid)) throw std::runtime_error("invalid mode2 carrier tail bits");
            while (bits) {
                const auto bit = std::countr_zero(bits);
                grp.carriers.push_back(static_cast<u32>(8 * byte + bit + 1));
                bits &= bits - 1;
            }
        }
        if (grp.carriers.empty()) throw std::runtime_error("empty mode2 carrier group");
        mp += mask_bytes;
        u64 cnt = get_vint(dec[3].data(), dec[3].size(), cp);
        if (!cnt || cnt > total_items - item_i || cnt > ap.n) throw std::runtime_error("mode2 invalid group item count");
        if (!rows) grp.items.reserve(static_cast<size_t>(cnt));
        size_t p = 0;
        for (u64 k = 0; k < cnt; ++k) {
            u64 gap = get_vint(dec[4].data(), dec[4].size(), gp);
            if (gap >= ap.n - p) throw std::runtime_error("mode2 item position out of bounds");
            p += static_cast<size_t>(gap);
            u8 ch;
            if (item_i == exception) {
                ch = exc[ep++];
                exception = next_exception(item_i + 1);
            } else {
                u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
                u8 ac = alts[item_i];
                if (rbi >= 4u || ac >= 3u) throw std::runtime_error("corrupt mode2 allele");
                ch = TBL.alt_dec[rbi][ac];
            }
            if (rows) {
                for (u32 r : grp.carriers) (*rows)[r][p] = static_cast<char>(ch);
            } else {
                grp.items.emplace_back(static_cast<u32>(p), ch);
            }
            ++p;
            ++item_i;
        }
    }
    if (item_i != total_items || cp != dec[3].size() || gp != dec[4].size() || ep != exc.size())
        throw std::runtime_error("mode2 group stream length mismatch");
    return ap;
}

AlignedPanelCompressed load_aligned_panel_compressed(const u8* data, size_t len) {
    size_t pos = 5;
    return read_panel(data, len, pos, nullptr);
}

std::vector<std::string> decode_aligned_panel(const u8* data, size_t len, size_t& pos) {
    require_decode("full panel reconstruction");
    std::vector<std::string> rows;
    read_panel(data, len, pos, &rows);
    return rows;
}
