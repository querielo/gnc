std::string build_nj_newick(const std::vector<std::string>& names, const std::vector<u64>& dmat, size_t M) {
    if (M == 0) return "();";
    if (M == 1) return names[0] + ";";
    if (M == 2) {
        double half = 0.5 * static_cast<double>(dmat[1]);
        char buf[128];
        std::snprintf(buf, sizeof(buf), "(%s:%.4f,%s:%.4f);", names[0].c_str(), half, names[1].c_str(), half);
        return std::string(buf);
    }

    std::vector<std::string> labels = names;
    std::vector<std::vector<double>> D(M, std::vector<double>(M, 0.0));
    for (size_t i = 0; i < M; ++i)
        for (size_t j = 0; j < M; ++j) D[i][j] = static_cast<double>(dmat[i * M + j]);
    std::vector<bool> alive(M, true);
    size_t n_alive = M;

    while (n_alive > 2) {
        std::vector<double> rsum(M, 0.0);
        for (size_t i = 0; i < M; ++i) {
            if (!alive[i]) continue;
            for (size_t j = 0; j < M; ++j)
                if (alive[j]) rsum[i] += D[i][j];
        }
        size_t bi = 0, bj = 0;
        double best_q = 1e300;
        double nm2 = static_cast<double>(n_alive - 2);
        for (size_t i = 0; i < M; ++i) {
            if (!alive[i]) continue;
            for (size_t j = i + 1; j < M; ++j) {
                if (!alive[j]) continue;
                double q = nm2 * D[i][j] - rsum[i] - rsum[j];
                if (q < best_q) {
                    best_q = q;
                    bi = i;
                    bj = j;
                }
            }
        }
        double dij = D[bi][bj];
        double li = 0.5 * dij + (rsum[bi] - rsum[bj]) / (2.0 * nm2);
        double lj = dij - li;
        if (li < 0.0) li = 0.0;
        if (lj < 0.0) lj = 0.0;

        char b1[64], b2[64];
        std::snprintf(b1, sizeof(b1), "%.4f", li);
        std::snprintf(b2, sizeof(b2), "%.4f", lj);
        std::string merged = "(" + labels[bi] + ":" + b1 + "," + labels[bj] + ":" + b2 + ")";

        for (size_t k = 0; k < M; ++k) {
            if (!alive[k] || k == bi || k == bj) continue;
            double dk = 0.5 * (D[bi][k] + D[bj][k] - dij);
            if (dk < 0.0) dk = 0.0;
            D[bi][k] = D[k][bi] = dk;
        }
        labels[bi] = std::move(merged);
        alive[bj] = false;
        --n_alive;
    }

    size_t i1 = 0, i2 = 0;
    bool found1 = false;
    for (size_t i = 0; i < M; ++i) {
        if (!alive[i]) continue;
        if (!found1) {
            i1 = i;
            found1 = true;
        } else {
            i2 = i;
            break;
        }
    }
    double rem = 0.5 * D[i1][i2];
    if (rem < 0.0) rem = 0.0;
    char br[64];
    std::snprintf(br, sizeof(br), "%.4f", rem);
    return "(" + labels[i1] + ":" + br + "," + labels[i2] + ":" + br + ");";
}

void cmd_tree(const std::string& arc_path, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    size_t M = 0;
    std::vector<u64> dist;
    std::string dist_mode;
    u64 called = 0;
    PairwiseAnchorMetrics pw;
    if (containment_coverage)
        throw std::runtime_error(
            "tree requires two-sided common-core coverage; --containment-coverage is not a phylogenetic gate");
    compute_zero_decode_distance_matrix(av, M, dist, dist_mode, &called, nullptr, &pw, true);

    bool all_defined = (M >= 2) && (called > 0 || legacy_event_projection);
    for (size_t i = 0; i < M && all_defined; ++i)
        for (size_t j = i + 1; j < M && all_defined; ++j)
            if (!pw.defined[i * M + j]) all_defined = false;

    auto names = resolve_sample_names(av, M);
    std::string nwk;
    if (M == 0) {
        nwk = "();";
    } else if (M == 1) {
        nwk = names[0] + ";";
    } else if (!all_defined) {
        nwk = "(";
        for (size_t i = 0; i < names.size(); ++i) {
            if (i) nwk += ",";
            nwk += names[i];
        }
        nwk += ");";
    } else {
        nwk = build_nj_newick(names, dist, M);
    }
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open tree output: " + out_path);
        fout << nwk << "\n";
        gnc_printf("{\"tree_method\":\"%s\",\"dist_mode\":\"%s\",\"scope\":\"%s\",\"callable_bp\":%llu,\"num_taxa\":%zu,"
                   "\"elapsed_ms\":%.4f}\n",
                   all_defined ? "neighbor_joining" : "unresolved_no_callable_core", dist_mode.c_str(), analytics_scope(av),
                   static_cast<unsigned long long>(called), M, ms);
    } else {
        std::cout << nwk << "\n";
    }
}

void cmd_pcr(const std::string& arc_path, const std::string& fwd_in, const std::string& rev_in, int max_d,
             size_t max_amp_len) {
    if (max_d < 0 || max_d > 2) throw std::runtime_error("pcr supports -d 0, 1, or 2");
    std::string pf = upper_dna(fwd_in);
    std::string pr = upper_dna(rev_in);
    std::string pr_rc = query_reverse_complement(pr);
    std::string pf_rc = query_reverse_complement(pf);

    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    struct AmpHit {
        u32 sample;
        u32 start;
        u32 end;
        u32 len;
        char strand;
    };
    std::vector<AmpHit> amps;
    size_t M = 0;
    bool zero_decode = false;

    if (av.core_mode == 2) {
        zero_decode = true;
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;
        FastPanelDirect fp;
        fp.build_from_compressed(ap);

        auto collect_orient = [&](const std::string& left_p, const std::string& right_p, char strand) {
            auto lh = fp.search(left_p, max_d);
            auto rh = fp.search(right_p, max_d);
            std::vector<std::vector<u32>> lpos(M), rpos(M);
            for (const auto& [p, sv] : lh)
                for (u32 s : sv) lpos[s].push_back(p);
            for (const auto& [p, sv] : rh)
                for (u32 s : sv) rpos[s].push_back(p);
            for (size_t s = 0; s < M; ++s) {
                for (u32 lp : lpos[s]) {
                    for (u32 rp : rpos[s]) {
                        if (rp >= lp) {
                            u32 aend = rp + static_cast<u32>(right_p.size());
                            u32 alen = aend - lp;
                            if (alen >= left_p.size() && alen <= max_amp_len) {
                                amps.push_back({static_cast<u32>(s), lp, aend, alen, strand});
                            }
                        }
                    }
                }
            }
        };
        collect_orient(pf, pr_rc, '+');
        collect_orient(pr, pf_rc, '-');
    } else {
        StructuralRows seqs(av);
        zero_decode = seqs.packed();
        M = seqs.size();
        auto find_pat = [&](StructuralRows::Row seq, const std::string& pat) {
            std::vector<u32> out;
            visit_matches(seq, pat, max_d, [&](size_t p, int) { out.push_back(static_cast<u32>(p)); });
            return out;
        };
        for (size_t s = 0; s < M; ++s) {
            auto check_o = [&](const std::string& lp_s, const std::string& rp_s, char strand) {
                auto lpos = find_pat(seqs[s], lp_s);
                auto rpos = find_pat(seqs[s], rp_s);
                for (u32 lp : lpos) {
                    for (u32 rp : rpos) {
                        if (rp >= lp) {
                            u32 aend = rp + static_cast<u32>(rp_s.size());
                            u32 alen = aend - lp;
                            if (alen >= lp_s.size() && alen <= max_amp_len) {
                                amps.push_back({static_cast<u32>(s), lp, aend, alen, strand});
                            }
                        }
                    }
                }
            };
            check_o(pf, pr_rc, '+');
            check_o(pr, pf_rc, '-');
        }
    }

    std::vector<u8> cov(M, 0);
    for (const auto& a : amps) cov[a.sample] = 1;
    size_t samples_amp = 0;
    for (u8 c : cov) samples_amp += c;
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);

    std::cout << "{\"zero_sequence_decode\":" << (zero_decode ? "true" : "false") << ",\"search_policy\":\""
              << search_policy_name() << "\"" << ",\"num_samples\":" << M << ",\"samples_amplified\":" << samples_amp
              << ",\"total_amplicons\":" << amps.size() << ",\"d\":" << max_d << ",\"elapsed_ms\":" << ms
              << ",\"amplicons\":[";
    for (size_t i = 0; i < std::min<size_t>(amps.size(), 100); ++i) {
        if (i) std::cout << ",";
        std::cout << "{\"sample\":" << amps[i].sample << ",\"start\":" << amps[i].start << ",\"end\":" << amps[i].end
                  << ",\"len\":" << amps[i].len << ",\"strand\":\"" << amps[i].strand << "\"}";
    }
    std::cout << "]}\n";
}

void cmd_subset(const std::string& arc_path, const std::string& indices_csv, const std::string& out_path, bool max_mode) {
    auto t0 = Clock::now();
    std::vector<std::string> keep_toks;
    {
        size_t p = 0;
        while (p <= indices_csv.size()) {
            size_t q = indices_csv.find(',', p);
            std::string tok = (q == std::string::npos) ? indices_csv.substr(p) : indices_csv.substr(p, q - p);
            if (!tok.empty()) keep_toks.push_back(tok);
            if (q == std::string::npos) break;
            p = q + 1;
        }
    }
    if (keep_toks.empty()) throw std::runtime_error("subset requires at least one record index or name");

    const auto [buf, av] = open_archive(arc_path);
    GncOptions opt;
    opt.max_mode = max_mode;
    opt.zstd_level = max_mode ? 19 : 9;

    auto select_rows = [&](size_t m) {
        const auto names = resolve_sample_names(av, m);
        std::vector<size_t> keep;
        for (const auto& tok : keep_toks) keep.push_back(resolve_single_sample_token(tok, names, av, m));
        return keep;
    };
    FastaData sub_fd;
    std::vector<u8> out_arc;
    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        const auto keep = select_rows(ap.m);
        sub_fd.total_bases = keep.size() * ap.n;
        if ((zero_decode_only || av.container.is_aligned_trusted) && keep.size() >= 2 && keep.size() <= 1024 && ap.n) {
            // Rebase at the first requested sample, preserving order and duplicates.
            // Only the root and a single variable column are materialized.
            const PanelSites sites(ap);
            std::string root = ap.root;
            PanelColumns panel(keep.size());
            std::vector<u8> bases;
            for (u32 p : sites.positions) {
                sites.column(ap, p, bases);
                root[p] = bases[keep.front()];
                panel.add(p, root[p], [&](size_t j) { return bases[keep[j]]; });
            }
            const u64 flags = av.container.is_aligned_trusted ? GNC_COMPAT_FLAG_ALIGNED : 0;
            out_arc = wrap_gnc_container(write_panel(root, keep.size(), panel.groups, opt), {}, flags);
        } else {
            require_decode("subset reconstruction outside the 2..1024 row panel range");
            for (auto i : keep) sub_fd.seqs.push_back(panel_slice(ap, i, 0, ap.n));
        }
    } else {
        auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
        const auto keep = select_rows(st.num_recs);
        StructuralRows rows(st, *std::max_element(keep.begin(), keep.end()) + 1);
        if (rows.packed()) {
            // Emit canonical packed literals directly, even when selected rows
            // depend on omitted records. No source or output row is expanded.
            StreamBundle sb;
            std::vector<u8> gaps, exc;
            size_t previous = 0, count = 0;
            auto& pos = sub_fd.total_bases;
            for (auto i : keep) {
                auto row = rows[i];
                if (row.size() > (1ull << 34) - pos) throw GncFormatError("subset too large");
                if (row.size()) {
                    sb.ops.push_back(OP_LIT);
                    put_vint(sb.lens, row.size());
                }
                for (size_t j = 0; j < row.size(); ++j, ++pos) {
                    const auto c = row.code(j);
                    if (pos % 4 == 0) sb.lit_raw.push_back(0);
                    if (c < 4)
                        sb.lit_raw.back() |= c << (2 * (pos % 4));
                    else {
                        put_vint(gaps, pos - previous);
                        gaps.push_back(static_cast<u8>(c));
                        previous = pos + 1;
                        ++count;
                    }
                }
                sb.ops.push_back(OP_END_REC);
            }
            put_vint(exc, count);
            exc.insert(exc.end(), gaps.begin(), gaps.end());
            opt.packed = true;
            out_arc = wrap_gnc_container(write_structural(sb, keep.size(), pos, opt, false, std::move(exc)), {}, 0);
        } else {
            for (auto i : keep) {
                sub_fd.total_bases += rows[i].size();
                sub_fd.seqs.push_back(rows[i].substr(0, rows[i].size()));
            }
        }
    }
    if (out_arc.empty()) out_arc = encode_gnc(sub_fd, opt);
    write_file_atomic(out_path, out_arc.data(), out_arc.size());
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"subset_records\":%zu,\"subset_bases\":%zu,\"archive_bytes\":%zu,\"elapsed_ms\":%.4f}\n", keep_toks.size(),
               sub_fd.total_bases, out_arc.size(), ms);
}

// Upgraded search supporting --rc (both strands) and -Q <queries.fa>
void cmd_search_ext(const std::string& arc_path, const std::vector<std::string>& patterns, int max_d, bool both_strands,
                    size_t max_print) {
    if (patterns.size() == 1 && !both_strands) {
        cmd_search(arc_path, patterns[0], max_d, max_print);
        return;
    }
    if (max_d < 0 || max_d > 2) throw std::runtime_error("search supports -d 0, 1, or 2");
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    bool panel = av.core_mode == 2;
    FastPanelDirect index;
    std::optional<StructuralRows> rows;
    if (panel) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        index.build_from_compressed(ap);
    } else
        rows.emplace(av);
    auto t_idx = Clock::now();
    auto count_occ = [&](const std::string& pat) {
        if (!panel) return count_matches(*rows, pat, max_d);
        FastPanelDirect::SearchCounts counts;
        index.search(pat, max_d, 0, &counts);
        return static_cast<size_t>(counts.occurrences);
    };
    std::cout << "{\"search_mode\":\"" << (panel ? "aligned_carrier_direct" : "synteny_dag_scan")
              << "\",\"zero_sequence_decode\":" << (panel || rows->packed() ? "true" : "false") << ",\"search_policy\":\""
              << search_policy_name() << "\"" << ",\"d\":" << max_d
              << ",\"both_strands\":" << (both_strands ? "true" : "false") << ",\"queries\":" << patterns.size()
              << ",\"results\":[";
    for (size_t qi = 0; qi < patterns.size(); ++qi) {
        if (qi) std::cout << ",";
        std::string pat = upper_dna(patterns[qi]);
        size_t occ_f = count_occ(pat);
        size_t occ_r = 0;
        if (both_strands) {
            std::string prc = query_reverse_complement(pat);
            if (!equivalent_query(prc, pat)) occ_r = count_occ(prc);
        }
        std::cout << "{\"query_idx\":" << qi << ",\"fwd_occ\":" << occ_f << ",\"rc_occ\":" << occ_r
                  << ",\"total_occ\":" << (occ_f + occ_r) << "}";
    }
    auto t_end = Clock::now();
    double load_ms = elapsed_ms(t0, t_idx);
    double query_ms = elapsed_ms(t_idx, t_end);
    std::cout << (panel ? "],\"load_index_ms\":" : "],\"load_ms\":") << load_ms << ",\"query_ms\":" << query_ms << "}\n";
}
