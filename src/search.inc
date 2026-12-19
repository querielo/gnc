static thread_local bool search_iupac = false;
static bool query_matches(char subject, char pattern) {
    if (!search_iupac) return subject == pattern;
    return (iupac_mask(static_cast<u8>(subject)) & iupac_mask(static_cast<u8>(pattern))) != 0;
}
static const char* search_policy_name() { return search_iupac ? "iupac" : "literal"; }
static std::string query_reverse_complement(const std::string& pat) {
    std::string out(pat.size(), 'N');
    for (size_t j = 0; j < pat.size(); ++j) {
        const char ch = pat[pat.size() - 1 - j];
        if (!search_iupac) {
            out[j] = static_cast<char>(TBL.comp_ascii[static_cast<u8>(ch)]);
            continue;
        }
        switch (ch) {
        case 'A': out[j] = 'T'; break;
        case 'C': out[j] = 'G'; break;
        case 'G': out[j] = 'C'; break;
        case 'T':
        case 'U': out[j] = 'A'; break;
        case 'R': out[j] = 'Y'; break;
        case 'Y': out[j] = 'R'; break;
        case 'K': out[j] = 'M'; break;
        case 'M': out[j] = 'K'; break;
        case 'B': out[j] = 'V'; break;
        case 'V': out[j] = 'B'; break;
        case 'D': out[j] = 'H'; break;
        case 'H': out[j] = 'D'; break;
        default: out[j] = ch; break;
        }
    }
    return out;
}
static bool equivalent_query(const std::string& a, const std::string& b) {
    if (!search_iupac) return a == b;
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (iupac_mask(static_cast<u8>(a[i])) != iupac_mask(static_cast<u8>(b[i]))) return false;
    return true;
}
static void visit_matches(StructuralRows::Row seq, const std::string& pat, int d, auto hit) {
    if (pat.empty() || pat.size() > seq.size()) return;
    for (size_t i = 0; i <= seq.size() - pat.size(); ++i) {
        int mm = 0;
        for (size_t j = 0; j < pat.size(); ++j)
            if (!query_matches(seq[i + j], pat[j]) && ++mm > d) break;
        if (mm <= d) hit(i, mm);
    }
}

static size_t count_matches(const StructuralRows& rows, const std::string& pat, int d) {
    size_t count = 0;
    for (size_t r = 0; r < rows.size(); ++r) visit_matches(rows[r], pat, d, [&](size_t, int) { ++count; });
    return count;
}

struct FastPanelDirect {
    size_t m = 0, n = 0, m_words = 0;
    std::string root;
    std::vector<u64> all_mask;
    std::array<std::vector<u64>, 5> root_planes;
    struct VarCol {
        u32 pos;
        std::array<std::vector<u64>, 5> mask; // each length m_words
    };
    std::vector<VarCol> cols;
    std::vector<u64> var_bitmap;

    void build_from_compressed(const AlignedPanelCompressed& ap) {
        m = ap.m;
        n = ap.n;
        m_words = (m + 63) / 64;
        root = ap.root;
        all_mask.assign(m_words, ~0ull);
        if (m % 64 != 0) all_mask.back() = (1ull << (m % 64)) - 1ull;

        size_t nwords = (n + 63) / 64;
        for (int a = 0; a < 5; ++a) root_planes[a].assign(nwords, 0);
        var_bitmap.assign(nwords, 0);
        for (size_t i = 0; i < n; ++i) {
            u8 rbi = TBL.b2i[static_cast<u8>(root[i])];
            root_planes[rbi][i >> 6] |= (1ull << (i & 63));
        }

        std::unordered_map<u32, std::vector<std::pair<u8, u32>>> pos_map;
        pos_map.reserve(ap.groups.size() * 4 + 64);
        for (u32 gi = 0; gi < static_cast<u32>(ap.groups.size()); ++gi) {
            for (const auto& [p, ch] : ap.groups[gi].items) {
                pos_map[p].push_back({ch, gi});
            }
        }
        std::vector<u32> positions;
        positions.reserve(pos_map.size());
        for (const auto& kv : pos_map) positions.push_back(kv.first);
        std::sort(positions.begin(), positions.end());

        cols.clear();
        cols.reserve(positions.size());
        for (u32 p : positions) {
            var_bitmap[p >> 6] |= (1ull << (p & 63));
            VarCol vc;
            vc.pos = p;
            for (int a = 0; a < 5; ++a) vc.mask[a].assign(m_words, 0);
            std::vector<u64> alt_union(m_words, 0);
            for (const auto& [ch, gi] : pos_map[p]) {
                u8 abi = TBL.b2i[ch];
                for (u32 s : ap.groups[gi].carriers) {
                    vc.mask[abi][s >> 6] |= (1ull << (s & 63));
                    alt_union[s >> 6] |= (1ull << (s & 63));
                }
            }
            u8 rbi = TBL.b2i[static_cast<u8>(root[p])];
            for (size_t w = 0; w < m_words; ++w) {
                vc.mask[rbi][w] |= (all_mask[w] & ~alt_union[w]);
            }
            cols.push_back(std::move(vc));
        }
    }

    struct SearchCounts {
        size_t positions = 0, occurrences = 0;
    };
    // Count all hits, retaining sample lists only for the requested positions.
    std::vector<std::pair<u32, std::vector<u32>>> search(const std::string& pat, int max_d, size_t max_keep = SIZE_MAX,
                                                         SearchCounts* counts = nullptr) const {
        if (counts) *counts = {};
        const size_t L = pat.size();
        std::vector<std::pair<u32, std::vector<u32>>> hits;
        if (L == 0 || L > n) return hits;
        const size_t lim = n - L + 1;
        const size_t nwords = (lim + 63) / 64;

        auto get_plane_word = [&](const std::vector<u64>& pl, size_t w, size_t shift) -> u64 {
            size_t wi = w + (shift >> 6);
            unsigned bit = static_cast<unsigned>(shift & 63);
            if (wi >= pl.size()) return 0;
            u64 v = pl[wi] >> bit;
            if (bit != 0 && wi + 1 < pl.size()) v |= pl[wi + 1] << (64 - bit);
            return v;
        };

        // A literal outside ACGTN matches no Mode-2 symbol; it is NOT N.
        static constexpr char alphabet[] = "ACGTN";
        std::vector<u8> allowed(L, 0);
        for (size_t j = 0; j < L; ++j)
            for (unsigned a = 0; a < 5; ++a)
                if (query_matches(alphabet[a], pat[j])) allowed[j] |= static_cast<u8>(1u << a);
        auto root_word = [&](size_t j, size_t w) {
            u64 result = 0;
            unsigned bits = allowed[j];
            while (bits) {
                unsigned a = std::countr_zero(bits);
                result |= get_plane_word(root_planes[a], w, j);
                bits &= bits - 1;
            }
            return result;
        };
        auto sample_word = [&](size_t j, size_t v, size_t w) {
            u64 result = 0;
            unsigned bits = allowed[j];
            while (bits) {
                unsigned a = std::countr_zero(bits);
                result |= cols[v].mask[a][w];
                bits &= bits - 1;
            }
            return result;
        };

        size_t vc_hint = 0;
        std::vector<u64> d0(m_words), d1(m_words), d2(m_words);
        for (size_t w = 0; w < nwords; ++w) {
            u64 cand = ~0ull;
            if ((w + 1) * 64 > lim) cand = (1ull << (lim - w * 64)) - 1ull;
            if (max_d == 0) {
                for (size_t j = 0; j < L && cand; ++j) {
                    cand &= (root_word(j, w) | get_plane_word(var_bitmap, w, j));
                }
            } else {
                u64 c0 = ~0ull, c1 = 0, c2 = 0;
                for (size_t j = 0; j < L; ++j) {
                    u64 mm = ~(root_word(j, w) | get_plane_word(var_bitmap, w, j));
                    if (max_d == 1) {
                        c1 = (c1 & ~mm) | (c0 & mm);
                        c0 &= ~mm;
                    } else {
                        c2 = (c2 & ~mm) | (c1 & mm);
                        c1 = (c1 & ~mm) | (c0 & mm);
                        c0 &= ~mm;
                    }
                    if (((c0 | c1 | (max_d >= 2 ? c2 : 0)) & cand) == 0) {
                        cand = 0;
                        break;
                    }
                }
                if (max_d == 1)
                    cand &= (c0 | c1);
                else if (max_d == 2)
                    cand &= (c0 | c1 | c2);
            }
            while (cand) {
                unsigned bit = static_cast<unsigned>(std::countr_zero(cand));
                cand &= (cand - 1);
                u32 pos0 = static_cast<u32>(w * 64 + bit);
                while (vc_hint < cols.size() && cols[vc_hint].pos < pos0) ++vc_hint;
                size_t vc_i = vc_hint;

                for (size_t mw = 0; mw < m_words; ++mw) {
                    d0[mw] = all_mask[mw];
                    d1[mw] = 0;
                    d2[mw] = 0;
                }
                bool any_alive = true;
                for (size_t j = 0; j < L && any_alive; ++j) {
                    u32 p = pos0 + static_cast<u32>(j);
                    while (vc_i < cols.size() && cols[vc_i].pos < p) ++vc_i;
                    bool is_var = (vc_i < cols.size() && cols[vc_i].pos == p);
                    bool root_ok = query_matches(root[p], pat[j]);
                    any_alive = false;
                    for (size_t mw = 0; mw < m_words; ++mw) {
                        u64 mm = is_var ? (all_mask[mw] & ~sample_word(j, vc_i, mw)) : (root_ok ? 0ull : all_mask[mw]);
                        if (max_d == 0) {
                            d0[mw] &= ~mm;
                            if (d0[mw]) any_alive = true;
                        } else if (max_d == 1) {
                            d1[mw] = (d1[mw] & ~mm) | (d0[mw] & mm);
                            d0[mw] &= ~mm;
                            if (d0[mw] | d1[mw]) any_alive = true;
                        } else {
                            d2[mw] = (d2[mw] & ~mm) | (d1[mw] & mm);
                            d1[mw] = (d1[mw] & ~mm) | (d0[mw] & mm);
                            d0[mw] &= ~mm;
                            if (d0[mw] | d1[mw] | d2[mw]) any_alive = true;
                        }
                    }
                }
                if (any_alive) {
                    std::vector<u32> samples;
                    size_t occurrences = 0;
                    const bool retain = hits.size() < max_keep;
                    for (size_t mw = 0; mw < m_words; ++mw) {
                        u64 res = (max_d == 0) ? d0[mw] : (max_d == 1 ? (d0[mw] | d1[mw]) : (d0[mw] | d1[mw] | d2[mw]));
                        occurrences += std::popcount(res);
                        if (!retain) continue;
                        while (res) {
                            unsigned sb = static_cast<unsigned>(std::countr_zero(res));
                            res &= (res - 1);
                            samples.push_back(static_cast<u32>(mw * 64 + sb));
                        }
                    }
                    if (occurrences) {
                        if (counts) {
                            ++counts->positions;
                            counts->occurrences += occurrences;
                        }
                        if (retain) hits.push_back({pos0, std::move(samples)});
                    }
                }
            }
        }
        return hits;
    }
};

void cmd_search(const std::string& arc_path, const std::string& pattern, int max_d, size_t max_print) {
    if (max_d < 0 || max_d > 2) throw std::runtime_error("search supports -d 0, 1, or 2");
    std::string pat = pattern;
    for (char& c : pat)
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 32);

    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        FastPanelDirect fp;
        fp.build_from_compressed(ap);
        auto t_idx = Clock::now();
        FastPanelDirect::SearchCounts counts;
        auto hits = fp.search(pat, max_d, max_print, &counts);
        auto t_end = Clock::now();

        size_t total_occ = counts.occurrences;
        double load_ms = elapsed_ms(t0, t_idx);
        double query_ms = elapsed_ms(t_idx, t_end);

        std::cout << "{\"search_mode\":\"aligned_carrier_direct\",\"zero_sequence_decode\":true"
                  << ",\"search_policy\":\"" << search_policy_name() << "\"" << ",\"d\":" << max_d
                  << ",\"pattern_len\":" << pat.size() << ",\"load_index_ms\":" << load_ms << ",\"query_ms\":" << query_ms
                  << ",\"hit_positions\":" << counts.positions << ",\"total_occurrences\":" << total_occ << ",\"hits\":[";
        size_t shown = 0;
        for (size_t i = 0; i < hits.size() && shown < max_print; ++i) {
            if (shown) std::cout << ",";
            std::cout << "{\"pos\":" << hits[i].first << ",\"samples\":[";
            for (size_t k = 0; k < hits[i].second.size(); ++k) {
                if (k) std::cout << ",";
                std::cout << hits[i].second[k];
            }
            std::cout << "]}";
            ++shown;
        }
        std::cout << "]}\n";
        return;
    }

    StructuralRows seqs(av);
    auto t_idx = Clock::now();
    struct Hit {
        u32 rec;
        u32 pos;
        u8 mm;
    };
    std::vector<Hit> hits;
    size_t total_occ = 0;
    auto add_hit = [&](Hit h) {
        ++total_occ;
        if (hits.size() < max_print) hits.push_back(h);
    };
    for (size_t r = 0; r < seqs.size(); ++r)
        visit_matches(seqs[r], pat, max_d,
                      [&](size_t p, int mm) { add_hit({static_cast<u32>(r), static_cast<u32>(p), static_cast<u8>(mm)}); });
    auto t_end = Clock::now();
    double load_ms = elapsed_ms(t0, t_idx);
    double query_ms = elapsed_ms(t_idx, t_end);
    std::cout << "{\"search_mode\":\"synteny_dag_scan\",\"zero_sequence_decode\":" << (seqs.packed() ? "true" : "false")
              << ",\"search_policy\":\"" << search_policy_name() << "\"" << ",\"d\":" << max_d
              << ",\"pattern_len\":" << pat.size() << ",\"load_ms\":" << load_ms << ",\"query_ms\":" << query_ms
              << ",\"total_occurrences\":" << total_occ << ",\"hits\":[";
    for (size_t i = 0; i < std::min(hits.size(), max_print); ++i) {
        if (i) std::cout << ",";
        std::cout << "{\"rec\":" << hits[i].rec << ",\"pos\":" << hits[i].pos << ",\"mm\":" << static_cast<int>(hits[i].mm)
                  << "}";
    }
    std::cout << "]}\n";
}

static std::string panel_slice(const AlignedPanelCompressed& ap, size_t rec_idx, size_t s0, size_t s1) {
    std::string out_seq = ap.root.substr(s0, s1 - s0);
    if (rec_idx > 0) {
        u32 target = static_cast<u32>(rec_idx);
        for (const auto& grp : ap.groups) {
            if (!std::binary_search(grp.carriers.begin(), grp.carriers.end(), target)) continue;
            auto it = std::lower_bound(grp.items.begin(), grp.items.end(), static_cast<u32>(s0),
                                       [](const std::pair<u32, u8>& a, u32 val) { return a.first < val; });
            for (; it != grp.items.end() && it->first < s1; ++it) {
                out_seq[it->first - s0] = static_cast<char>(it->second);
            }
        }
    }
    return out_seq;
}

void cmd_slice(const std::string& arc_path, const std::string& rec_tok, size_t start_pos, size_t end_pos, bool has_range) {
    const IntervalInput input(arc_path, has_range ? 1 : 0);
    const auto av = input.view();

    std::string out_seq;
    std::string rec_label;
    if (av.container.interval_ptr || av.core_mode == 2) {
        const DirectIntervals reader(av);
        auto names = resolve_sample_names(av, reader.size());
        size_t rec_idx = resolve_single_sample_token(rec_tok, names, av, reader.size());
        rec_label = names[rec_idx];
        const size_t n = reader.length(rec_idx);
        const size_t lo = has_range ? std::min(start_pos, n) : 0;
        const size_t hi = has_range ? std::clamp(end_pos, lo, n) : n;
        out_seq = reader.slice(rec_idx, lo, hi);
    } else {
        auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
        auto names = resolve_sample_names(av, static_cast<size_t>(st.num_recs));
        size_t rec_idx = resolve_single_sample_token(rec_tok, names, av, static_cast<size_t>(st.num_recs));
        rec_label = names[rec_idx];

        StructuralRows rows(st, rec_idx + 1);
        auto cur = rows[rec_idx];
        size_t s0 = has_range ? std::min(start_pos, cur.size()) : 0;
        size_t s1 = has_range ? std::min(end_pos, cur.size()) : cur.size();
        if (s1 < s0) s1 = s0;
        out_seq = cur.substr(s0, s1 - s0);
    }

    std::cout << ">" << rec_label;
    if (has_range) std::cout << ":" << start_pos << "-" << end_pos;
    std::cout << "\n" << out_seq << "\n";
}

std::string revcomp_str(const std::string& s) {
    std::string rc(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        rc[i] = static_cast<char>(TBL.comp_ascii[static_cast<u8>(s[s.size() - 1 - i])]);
    }
    return rc;
}

std::string upper_dna(std::string s) {
    for (char& c : s) {
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 32);
    }
    return s;
}

enum class Listing { Records, Sizes, Index };

static void list_records(const ArchiveView& av, Listing kind, std::ostream& out) {
    std::vector<std::string> names;
    u64 offset = 0;
    auto prepare = [&](size_t count) {
        if (kind == Listing::Records)
            out << "rec_idx\tlength\tfile\theader\n";
        else
            names = resolve_sample_names(av, count);
    };
    auto emit = [&](size_t i, u64 n) {
        if (kind == Listing::Records) {
            std::string file = "-", header = (av.core_mode == 2 ? "S" : "seq") + std::to_string(i);
            if (i < av.contig_file_idx.size()) {
                file = av.file_names[av.contig_file_idx[i]];
                header = av.contig_headers[i];
            }
            out << i << '\t' << n << '\t' << tsv_escape(file) << '\t' << tsv_escape(header) << '\n';
            return;
        }
        out << names[i] << '\t' << n;
        if (kind == Listing::Index) {
            offset += names[i].size() + 2;
            auto width = std::min<u64>(60, n);
            out << '\t' << offset << '\t' << width << '\t' << width + 1;
            offset += n + (n + 59) / 60;
        }
        out << '\n';
    };
    if (av.core_mode == 2) {
        size_t pos = 5;
        auto m = get_vint(av.core_ptr, av.core_len, pos), n = get_vint(av.core_ptr, av.core_len, pos);
        if (m < 2 || m > (1ull << 22) || n > UINT32_MAX) throw GncCorruptError("invalid panel dimensions");
        prepare(m);
        for (size_t i = 0; i < m; ++i) emit(i, n);
        return;
    }
    std::vector<SeekRecEntry> index;
    if (kind == Listing::Index && parse_seek_table_tlv(av.container, index)) {
        prepare(index.size());
        for (size_t i = 0; i < index.size(); ++i) emit(i, index[i].rec_len);
        return;
    }
    const auto st = load_mode1_lite(av.core_ptr, av.core_len, false, false, false, false);
    prepare(st.num_recs);
    size_t op = 0, len = 0;
    for (size_t i = 0; i < st.num_recs; ++i) {
        u64 n = 0;
        while (op < st.ops.size() && st.ops[op] != OP_END_REC) {
            ++op;
            auto run = get_vint(st.lens.data(), st.lens.size(), len);
            if (!run || run > (1ull << 34) - n) throw GncCorruptError("invalid run length");
            n += run;
        }
        if (op == st.ops.size()) throw GncCorruptError("missing record terminator");
        ++op;
        emit(i, n);
    }
    if (op != st.ops.size()) throw GncCorruptError("trailing operations");
}

void cmd_list(const std::string& path, bool sizes) {
    const auto [buf, av] = open_archive(path, sizes);
    list_records(av, sizes ? Listing::Sizes : Listing::Records, std::cout);
}

struct BedRegion {
    std::string chrom;
    size_t start = 0;
    size_t end = 0;
    std::string name;
    char strand = '+';
};

std::vector<BedRegion> read_bed_file(const std::string& bed_path) {
    std::ifstream in(bed_path);
    if (!in) throw std::runtime_error("Cannot open BED file: " + bed_path);
    std::vector<BedRegion> regs;
    std::string line;
    while (std::getline(in, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
        if (line.empty() || line[0] == '#' || line.starts_with("track ") || line.starts_with("browser ")) continue;
        std::istringstream fields(line);
        BedRegion br;
        std::string start, end, score, strand;
        if (!(fields >> br.chrom >> start >> end)) throw std::runtime_error("expected at least three BED columns");
        br.start = parse_uint(start);
        br.end = parse_uint(end);
        if (br.end < br.start) throw std::runtime_error("reversed BED interval");
        if (!(fields >> br.name)) br.name = br.chrom + ":" + start + "-" + end;
        if (fields >> score >> strand && strand == "-") br.strand = '-';
        regs.push_back(std::move(br));
    }
    return regs;
}
