void cmd_consensus(const std::string& arc_path, double min_af, const std::string& hdr_name, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    std::string cons;
    size_t M = 0;
    size_t flipped = 0;

    auto call_site = [&](u32 p, auto& cnt, u8 rbi, u32 ref_cnt) {
        cnt[rbi] += ref_cnt;
        int best_a = rbi;
        u32 best_c = cnt[rbi];
        for (int a = 0; a < 5; ++a) {
            if (cnt[a] > best_c) {
                best_c = cnt[a];
                best_a = a;
            }
        }
        if (best_a != rbi && static_cast<double>(best_c) / static_cast<double>(M) >= min_af) {
            cons[p] = (best_a < 4) ? static_cast<char>(TBL.i2b[best_a]) : 'N';
            ++flipped;
        }
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "consensus");
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;
        cons = ap.root;
        std::unordered_map<u32, std::array<u32, 5>> site_cnt;
        site_cnt.reserve(ap.groups.size() * 4 + 64);
        for (const auto& grp : ap.groups) {
            u32 gsz = static_cast<u32>(grp.carriers.size());
            for (const auto& [p, ch] : grp.items) {
                site_cnt[p][TBL.b2i[ch]] += gsz;
            }
        }
        for (auto& [p, cnt] : site_cnt) {
            u32 alt_sum = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
            u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
            u32 ref_cnt = static_cast<u32>(M) - alt_sum;
            call_site(p, cnt, rbi, ref_cnt);
        }
    } else {
        std::unordered_map<u32, std::vector<std::pair<u32, u8>>> ref_calls;
        auto root = extract_mode1_ref0_snps(av, M, ref_calls);
        cons = root.root_view().substr(0, root.root_view().size());
        for (const auto& [p, calls] : ref_calls) {
            std::array<u32, 5> cnt{};
            std::unordered_map<u32, u8> seen;
            for (const auto& [ridx, ch] : calls) {
                if (seen.emplace(ridx, ch).second) cnt[TBL.b2i[ch]]++;
            }
            u32 alt_sum = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
            u8 rbi = TBL.b2i[static_cast<u8>(cons[p])];
            u32 ref_cnt = (M > alt_sum) ? static_cast<u32>(M - alt_sum) : 0u;
            call_site(p, cnt, rbi, ref_cnt);
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        std::ofstream fout(out_path, std::ios::binary);
        if (!fout) throw std::runtime_error("Cannot open consensus output: " + out_path);
        fout << ">" << hdr_name << " samples=" << M << " flipped_sites=" << flipped << "\n" << cons << "\n";
        gnc_printf("{\"consensus_len\":%zu,\"num_samples\":%zu,\"flipped_sites\":%zu,\"min_af\":%.3f,\"elapsed_ms\":%.4f}\n",
                   cons.size(), M, flipped, min_af, ms);
    } else {
        std::cout << ">" << hdr_name << " samples=" << M << " flipped_sites=" << flipped << "\n" << cons << "\n";
    }
}

struct DagZeroDecodeInfo {
    size_t M = 0;
    size_t ref0_len = 0;
    u64 callable_bp = 0;
    std::vector<AnchorInterval> core;
    std::unordered_map<u32, std::vector<std::pair<u32, u8>>> ref_snps; // rpos -> (rec, code 0..2)
    struct InvEvent {
        u32 rec;
        u64 rec_start;
        u64 ref_start;
        u64 len;
    };
    struct IslandEvent {
        u32 rec;
        u64 rec_start;
        u64 len;
    };
    std::vector<InvEvent> inversions;
    std::vector<IslandEvent> islands;
};

DagZeroDecodeInfo extract_mode1_zero_bma(const ArchiveView& av, bool collect_struct) {
    DagZeroDecodeInfo info;
    if (!legacy_event_projection && !collect_struct) {
        auto pr = compute_anchor_projection(av);
        info.M = pr.M;
        info.ref0_len = pr.L;
        info.callable_bp = pr.callable;
        info.core = std::move(pr.core);
        info.ref_snps = std::move(pr.calls);
        return info;
    }
    auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, false);
    info.M = static_cast<size_t>(st.num_recs);
    size_t op_p = 0, len_p = 0, off_p = 0, sc_p = 0, sg_p = 0, sa_p = 0;
    i64 exp_fwd = 0, exp_rc = 0;

    for (size_t r = 0; r < info.M; ++r) {
        u64 rpos_in_rec = 0;
        while (op_p < st.ops.size()) {
            u8 op = st.ops[op_p++];
            if (op == OP_END_REC) break;
            u64 mlen = get_vint(st.lens.data(), st.lens.size(), len_p);
            if (op == OP_LIT) {
                if (collect_struct && r > 0) {
                    info.islands.push_back({static_cast<u32>(r), rpos_in_rec, mlen});
                }
            } else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                i64 abs_off = exp_fwd + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                if (op == OP_COPY_FWD_SNP) {
                    u64 scnt = get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                    if (scnt > mlen) throw std::runtime_error("snp count exceeds copy len");
                    u64 sp_pos = 0;
                    for (u64 k = 0; k < scnt; ++k) {
                        if (sg_p >= st.snp_gaps_u32.size() || sa_p >= st.snp_alts.size())
                            throw std::runtime_error("snp stream underrun");
                        u32 gap = st.snp_gaps_u32[sg_p++];
                        if (gap >= mlen - sp_pos) throw std::runtime_error("snp pos out of bounds");
                        sp_pos += gap;
                        u8 alt_code = st.snp_alts[sa_p++];
                        if (alt_code >= 3u) throw std::runtime_error("invalid snp alt");
                        if (r > 0 && abs_off >= 0) {
                            u64 rpos = static_cast<u64>(abs_off) + sp_pos;
                            if (rpos < info.ref0_len) {
                                info.ref_snps[static_cast<u32>(rpos)].push_back({static_cast<u32>(r), alt_code});
                            }
                        }
                        ++sp_pos;
                    }
                }
                exp_fwd = abs_off + static_cast<i64>(mlen);
            } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                i64 rc_end = exp_rc + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                i64 abs_off = rc_end - static_cast<i64>(mlen);
                if (collect_struct && r > 0 && abs_off >= 0) {
                    info.inversions.push_back({static_cast<u32>(r), rpos_in_rec, static_cast<u64>(abs_off), mlen});
                }
                if (op == OP_COPY_RC_SNP) {
                    u64 scnt = get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                    if (scnt > mlen) throw std::runtime_error("snp count exceeds copy len");
                    u64 sp_pos = 0;
                    for (u64 k = 0; k < scnt; ++k) {
                        if (sg_p >= st.snp_gaps_u32.size() || sa_p >= st.snp_alts.size())
                            throw std::runtime_error("snp stream underrun");
                        u32 gap = st.snp_gaps_u32[sg_p++];
                        if (gap >= mlen - sp_pos) throw std::runtime_error("snp pos out of bounds");
                        sp_pos += gap;
                        u8 alt_code = st.snp_alts[sa_p++];
                        if (alt_code >= 3u) throw std::runtime_error("invalid snp alt");
                        if (r > 0 && rc_end > 0 && static_cast<u64>(rc_end) <= info.ref0_len &&
                            sp_pos < static_cast<u64>(rc_end)) {
                            u64 rpos = static_cast<u64>(rc_end) - 1 - sp_pos;
                            info.ref_snps[static_cast<u32>(rpos)].push_back({static_cast<u32>(r), alt_code});
                        }
                        ++sp_pos;
                    }
                }
                exp_rc = abs_off;
            }
            rpos_in_rec += mlen;
        }
        if (r == 0) info.ref0_len = static_cast<size_t>(rpos_in_rec);
    }
    info.callable_bp = info.ref0_len;
    if (info.ref0_len) info.core = {{0, info.ref0_len}};
    if (!legacy_event_projection) {
        auto pr = compute_anchor_projection(av);
        info.callable_bp = pr.callable;
        info.core = std::move(pr.core);
        info.ref_snps = std::move(pr.calls);
    }
    return info;
}

void cmd_window(const std::string& arc_path, size_t win_size, size_t win_step, const std::string& out_path,
                bool with_gc = false) {
    if (win_size == 0 || win_step == 0) throw std::runtime_error("window size and step must be > 0");
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);
    if (!direct_symbols(av) && with_gc) require_decode("structural literal decoding");

    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    struct SiteSummary {
        u32 pos;
        double pair_diffs;
        u32 ts;
        u32 tv;
    };
    std::string ref0;
    std::optional<StructuralRows> root_rows;
    size_t M = 0;
    size_t L = 0;
    std::vector<SiteSummary> sites;
    bool exact_popgen = false;
    std::vector<AnchorInterval> core;
    const bool anchored = av.core_mode != 2 && !legacy_event_projection;
    const bool report_callable = !legacy_event_projection;
    bool zero_bma = true;

    if (av.core_mode == 2) {
        require_aligned_contract(av, "window");
        exact_popgen = true;
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        std::vector<u8> col_bad;
        u64 callable_bp = compute_mode2_pop_callable_mask(ap, col_bad);
        (void)callable_bp;
        M = ap.m;
        L = ap.n;
        ref0 = ap.root;
        core.clear();
        for (size_t i = 0; i < L;) {
            if (col_bad[i]) {
                ++i;
                continue;
            }
            size_t j = i + 1;
            while (j < L && !col_bad[j]) ++j;
            core.push_back({static_cast<u64>(i), static_cast<u64>(j)});
            i = j;
        }
        struct TmpS {
            std::array<u32, 5> cnt{};
            u32 non_root = 0;
            u32 ts = 0;
            u32 tv = 0;
        };
        std::unordered_map<u32, TmpS> sm;
        sm.reserve(ap.groups.size() * 4 + 64);
        for (const auto& grp : ap.groups) {
            u32 gsz = static_cast<u32>(grp.carriers.size());
            for (const auto& [p, ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
                u8 abi = TBL.b2i[ch];
                auto& s = sm[p];
                s.cnt[abi] += gsz;
                s.non_root += gsz;
                if (rbi < 4 && abi < 4 && rbi != abi) {
                    if (TBL.alt_enc[rbi][abi] == 0)
                        s.ts++;
                    else
                        s.tv++;
                }
            }
        }
        sites.reserve(sm.size());
        for (auto& [p, s] : sm) {
            u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
            s.cnt[rbi] += static_cast<u32>(M - s.non_root);
            int distinct = 0;
            double sq = 0.0;
            for (int a = 0; a < 5; ++a) {
                if (s.cnt[a] > 0) {
                    ++distinct;
                    double ca = static_cast<double>(s.cnt[a]);
                    sq += ca * ca;
                }
            }
            if (distinct >= 2) {
                sites.push_back({p, 0.5 * (static_cast<double>(M) * static_cast<double>(M) - sq), s.ts, s.tv});
            }
        }
    } else if (!with_gc || anchored) {
        zero_bma = true;
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        L = zinfo.ref0_len;
        core = zinfo.core;
        if (with_gc) {
            root_rows.emplace(load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true), 1);
            zero_bma = root_rows->packed();
        }
        sites.reserve(zinfo.ref_snps.size());
        for (const auto& [p, calls] : zinfo.ref_snps) {
            std::array<u32, 4> cnt{}; // 0=ref, 1=Ts, 2=Tv1, 3=Tv2
            std::unordered_map<u32, u8> seen;
            u32 ts = 0, tv = 0;
            for (const auto& [ridx, code] : calls) {
                if (!seen.emplace(ridx, code).second) continue;
                cnt[1 + (code % 3)]++;
                if (code == 0)
                    ++ts;
                else
                    ++tv;
            }
            u32 alt_sum = cnt[1] + cnt[2] + cnt[3];
            if (alt_sum == 0) continue;
            cnt[0] = (M > alt_sum) ? static_cast<u32>(M - alt_sum) : 0u;
            double sq = 0.0;
            for (int a = 0; a < 4; ++a) {
                double ca = static_cast<double>(cnt[a]);
                sq += ca * ca;
            }
            sites.push_back({p, 0.5 * (static_cast<double>(M) * static_cast<double>(M) - sq), ts, tv});
        }
    } else {
        RootCalls ref_calls;
        root_rows = extract_mode1_ref0_snps(av, M, ref_calls);
        zero_bma = root_rows->packed();
        auto ref0 = root_rows->root_view();
        L = ref0.size();
        core = {{0, L}};
        sites.reserve(ref_calls.size());
        for (const auto& [p, calls] : ref_calls) {
            u8 rbi = TBL.b2i[static_cast<u8>(ref0[p])];
            std::array<u32, 5> cnt{};
            std::unordered_map<u32, u8> seen;
            u32 ts = 0, tv = 0;
            for (const auto& [ridx, ch] : calls) {
                if (!seen.emplace(ridx, ch).second) continue;
                u8 abi = TBL.b2i[ch];
                cnt[abi]++;
                if (rbi < 4 && abi < 4 && rbi != abi) {
                    if (TBL.alt_enc[rbi][abi] == 0)
                        ts++;
                    else
                        tv++;
                }
            }
            u32 alt_sum = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
            if (alt_sum == 0) continue;
            u32 ref_cnt = (M > alt_sum) ? static_cast<u32>(M - alt_sum) : 0u;
            cnt[rbi] += ref_cnt;
            double sq = 0.0;
            for (int a = 0; a < 5; ++a) {
                double ca = static_cast<double>(cnt[a]);
                sq += ca * ca;
            }
            sites.push_back({p, 0.5 * (static_cast<double>(M) * static_cast<double>(M) - sq), ts, tv});
        }
    }

    std::sort(sites.begin(), sites.end(), [](const SiteSummary& a, const SiteSummary& b) { return a.pos < b.pos; });

    bool have_gc = root_rows ? root_rows->root_view().size() != 0 : !ref0.empty();
    std::vector<u32> gc_pref;
    auto count_gc = [&](const auto& seq) {
        gc_pref.resize(L + 1);
        for (size_t i = 0; i < L; ++i) {
            const auto c = seq[i];
            gc_pref[i + 1] = gc_pref[i] + (c == 'G' || c == 'C');
        }
    };
    if (root_rows && have_gc)
        count_gc(root_rows->root_view());
    else if (have_gc)
        count_gc(ref0);

    Diversity diversity(M);
    double denom_pairs = (M >= 2) ? (0.5 * static_cast<double>(M) * static_cast<double>(M - 1)) : 1.0;

    (*os) << "start\tend\tlen\tgc_pct\tvariants\tsnps_per_kb\tts_tv\tpi\ttheta_w\ttajimas_D"
          << (report_callable ? "\tcallable_bp" : "") << "\n";
    size_t n_wins = 0;
    size_t lo_idx = 0;
    for (size_t w0 = 0; w0 < L; w0 += win_step) {
        size_t w1 = std::min(L, w0 + win_size);
        size_t wlen = w1 - w0;
        const u64 called = count_anchor_intervals(core, w0, w1);
        const double denom_len = static_cast<double>(std::max<u64>(1, called));
        while (lo_idx < sites.size() && sites[lo_idx].pos < w0) ++lo_idx;
        size_t hi_idx = lo_idx;
        double sum_pd = 0.0;
        u64 ts_w = 0, tv_w = 0;
        while (hi_idx < sites.size() && sites[hi_idx].pos < w1) {
            sum_pd += sites[hi_idx].pair_diffs;
            ts_w += sites[hi_idx].ts;
            tv_w += sites[hi_idx].tv;
            ++hi_idx;
        }
        size_t S = hi_idx - lo_idx;
        double snps_kb = 1000.0 * static_cast<double>(S) / denom_len;
        double tstv = (tv_w > 0) ? (static_cast<double>(ts_w) / static_cast<double>(tv_w)) : 0.0;
        double mean_k = sum_pd / denom_pairs;
        double pi = mean_k / denom_len;
        double tw_tot = diversity.theta(S);
        double theta_w = tw_tot / denom_len;
        auto [taj_d, taj_defined] = diversity.tajima(S, mean_k);
        char row_buf[256];
        if (have_gc) {
            double gc_pct = 100.0 * static_cast<double>(gc_pref[w1] - gc_pref[w0]) / static_cast<double>(wlen);
            std::snprintf(row_buf, sizeof(row_buf), "%zu\t%zu\t%zu\t%.2f\t%zu\t%.3f\t%.3f\t%.6f\t%.6f\t%.4f\n", w0, w1, wlen,
                          gc_pct, S, snps_kb, tstv, pi, theta_w, taj_d);
        } else {
            std::snprintf(row_buf, sizeof(row_buf), "%zu\t%zu\t%zu\tNA\t%zu\t%.3f\t%.3f\t%.6f\t%.6f\t%.4f\n", w0, w1, wlen, S,
                          snps_kb, tstv, pi, theta_w, taj_d);
        }
        if (report_callable) {
            (*os) << w0 << '\t' << w1 << '\t' << wlen << '\t';
            if (have_gc)
                (*os) << 100.0 * static_cast<double>(gc_pref[w1] - gc_pref[w0]) / wlen;
            else
                (*os) << "NA";
            (*os) << '\t' << S << '\t';
            if (!called)
                (*os) << "NA\tNA\tNA\tNA\tNA";
            else {
                (*os) << snps_kb << '\t' << tstv << '\t' << pi << '\t' << theta_w << '\t';
                if (taj_defined)
                    (*os) << taj_d;
                else
                    (*os) << "NA";
            }
            (*os) << '\t' << called << '\n';
        } else
            (*os) << row_buf;
        ++n_wins;
        if (w1 == L) break;
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        gnc_printf("{\"window_mode\":\"%s\",\"scope\":\"%s\",\"callable_bp\":%llu,\"zero_bma_decode\":%s,\"num_windows\":%zu,"
                   "\"total_sites\":%zu,\"elapsed_ms\":%.4f}\n",
                   exact_popgen ? "aligned_exact_popgen" : (zero_bma ? "synteny_dag_zero_bma" : "synteny_dag_with_gc"),
                   analytics_scope(av), static_cast<unsigned long long>(count_anchor_intervals(core)),
                   zero_bma ? "true" : "false", n_wins, sites.size(), ms);
    }
}

void cmd_sfs(const std::string& arc_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    size_t M = 0, L = 0;
    u64 called = 0;
    u64 seg_sites = 0, singletons = 0, doubletons = 0, rare_5pct = 0, common_5pct = 0;
    u64 ts_cnt = 0, tv_cnt = 0;
    double sum_pd = 0.0;
    std::vector<u64> folded_bins;

    auto add_site = [&](u32 max_c, double sq) {
        ++seg_sites;
        sum_pd += 0.5 * (static_cast<double>(M) * static_cast<double>(M) - sq);
        u32 minor_c = static_cast<u32>(M) - max_c;
        u32 fold = std::min<u32>(minor_c, static_cast<u32>(M / 2));
        if (fold < folded_bins.size()) folded_bins[fold]++;
        if (minor_c == 1)
            ++singletons;
        else if (minor_c == 2)
            ++doubletons;
        if (static_cast<double>(minor_c) / static_cast<double>(M) < 0.05)
            ++rare_5pct;
        else
            ++common_5pct;
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "sfs");
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;
        L = ap.n;
        std::vector<u8> col_bad;
        called = compute_mode2_pop_callable_mask(ap, col_bad);
        folded_bins.assign(M / 2 + 1, 0);
        struct TmpS {
            std::array<u32, 5> cnt{};
            u32 non_root = 0;
        };
        std::unordered_map<u32, TmpS> sm;
        for (const auto& grp : ap.groups) {
            u32 gsz = static_cast<u32>(grp.carriers.size());
            for (const auto& [p, ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
                u8 abi = TBL.b2i[ch];
                sm[p].cnt[abi] += gsz;
                sm[p].non_root += gsz;
                if (rbi < 4 && abi < 4 && rbi != abi) {
                    if (TBL.alt_enc[rbi][abi] == 0)
                        ++ts_cnt;
                    else
                        ++tv_cnt;
                }
            }
        }
        for (auto& [p, s] : sm) {
            u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
            s.cnt[rbi] += static_cast<u32>(M - s.non_root);
            int distinct = 0;
            u32 max_c = 0;
            double sq = 0.0;
            for (int a = 0; a < 5; ++a) {
                if (s.cnt[a] > 0) {
                    ++distinct;
                    if (s.cnt[a] > max_c) max_c = s.cnt[a];
                    double ca = static_cast<double>(s.cnt[a]);
                    sq += ca * ca;
                }
            }
            if (distinct >= 2) add_site(max_c, sq);
        }
    } else {
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        L = zinfo.ref0_len;
        called = zinfo.callable_bp;
        folded_bins.assign(M / 2 + 1, 0);
        for (const auto& [p, calls] : zinfo.ref_snps) {
            std::array<u32, 4> cnt{};
            std::unordered_map<u32, u8> seen;
            for (const auto& [ridx, code] : calls) {
                if (!seen.emplace(ridx, code).second) continue;
                cnt[1 + (code % 3)]++;
                if (code == 0)
                    ++ts_cnt;
                else
                    ++tv_cnt;
            }
            u32 alt_sum = cnt[1] + cnt[2] + cnt[3];
            if (alt_sum == 0) continue;
            cnt[0] = (M > alt_sum) ? static_cast<u32>(M - alt_sum) : 0u;
            u32 max_c = std::max({cnt[0], cnt[1], cnt[2], cnt[3]});
            double sq = 0.0;
            for (int a = 0; a < 4; ++a) {
                double ca = static_cast<double>(cnt[a]);
                sq += ca * ca;
            }
            add_site(max_c, sq);
        }
    }

    Diversity diversity(M);
    double denom_pairs = (M >= 2) ? (0.5 * static_cast<double>(M) * static_cast<double>(M - 1)) : 1.0;
    double mean_k = sum_pd / denom_pairs;
    double pi = (called > 0) ? (mean_k / static_cast<double>(called)) : 0.0;
    double tw_tot = diversity.theta(seg_sites);
    double theta_w = (called > 0) ? (tw_tot / static_cast<double>(called)) : 0.0;
    auto [taj_d, taj_defined] = diversity.tajima(seg_sites, mean_k);
    double tstv = (tv_cnt > 0) ? (static_cast<double>(ts_cnt) / static_cast<double>(tv_cnt)) : 0.0;
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);

    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\",\"mode\":\"%s\","
               "\"scope\":\"%s\",\"num_samples\":%zu,\"backbone_len\":%zu,\"callable_bp\":%llu,\"segregating_sites\":%llu,"
               "\"ts_tv_ratio\":%.4f,\"nucleotide_diversity_pi\":%s,\"watterson_theta_w\":%s,\"tajimas_D\":%s,"
               "\"singletons\":%llu,\"doubletons\":%llu,\"rare_lt_5pct\":%llu,\"common_ge_5pct\":%llu,"
               "\"elapsed_ms\":%.4f}\n",
               (av.core_mode == 2 ? "aligned_carrier_panel" : "synteny_dag_zero_bma"), analytics_scope(av), M, L,
               static_cast<unsigned long long>(called), static_cast<unsigned long long>(seg_sites), tstv,
               optional_number(pi, called > 0 || legacy_event_projection).c_str(),
               optional_number(theta_w, called > 0 || legacy_event_projection).c_str(),
               optional_number(taj_d, legacy_event_projection || (called > 0 && taj_defined), 6).c_str(),
               static_cast<unsigned long long>(singletons), static_cast<unsigned long long>(doubletons),
               static_cast<unsigned long long>(rare_5pct), static_cast<unsigned long long>(common_5pct), ms);
}

void cmd_regions(const std::string& arc_path, const std::string& rtype, size_t min_len, size_t win_sz, size_t top_k,
                 const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    size_t n_regions = 0;
    u64 called = 0;
    if (rtype == "inversions" || rtype == "islands") {
        if (av.core_mode == 2) {
            // Aligned panels have no inversions/islands
        } else {
            auto zinfo = extract_mode1_zero_bma(av, true);
            if (rtype == "inversions") {
                for (const auto& ev : zinfo.inversions) {
                    if (ev.len < min_len) continue;
                    (*os) << "S" << ev.rec << "\t" << ev.rec_start << "\t" << (ev.rec_start + ev.len) << "\tINV_ref"
                          << ev.ref_start << "\t" << ev.len << "\t-\n";
                    ++n_regions;
                }
            } else {
                for (const auto& ev : zinfo.islands) {
                    if (ev.len < min_len) continue;
                    (*os) << "S" << ev.rec << "\t" << ev.rec_start << "\t" << (ev.rec_start + ev.len) << "\tISLAND_" << ev.len
                          << "bp\t" << ev.len << "\t+\n";
                    ++n_regions;
                }
            }
        }
    } else if (rtype == "conserved" || rtype == "hotspots") {
        size_t L = 0;
        std::vector<AnchorInterval> core;
        std::vector<u32> var_pos;
        if (av.core_mode == 2) {
            auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
            require_aligned_contract(av, "regions");
            L = ap.n;
            std::vector<u8> bad;
            compute_mode2_pop_callable_mask(ap, bad);
            core = callable_intervals(bad);
            std::unordered_map<u32, u8> seen;
            for (const auto& grp : ap.groups)
                for (const auto& [p, _ch] : grp.items)
                    if (!bad[p]) seen[p] = 1;
            var_pos.reserve(seen.size());
            for (const auto& kv : seen) var_pos.push_back(kv.first);
        } else {
            auto zinfo = extract_mode1_zero_bma(av, false);
            L = zinfo.ref0_len;
            core = zinfo.core;
            var_pos.reserve(zinfo.ref_snps.size());
            for (const auto& kv : zinfo.ref_snps) var_pos.push_back(kv.first);
        }
        std::sort(var_pos.begin(), var_pos.end());

        called = count_anchor_intervals(core);
        if (rtype == "conserved") {
            size_t idx = 0;
            const char* label = (av.core_mode != 2 && !legacy_event_projection) ? "ANCHOR_IDENTICAL_" : "CONSERVED_";
            auto emit = [&](u64 lo, u64 hi) {
                if (hi > lo && hi - lo >= min_len) {
                    (*os) << "REF0\t" << lo << '\t' << hi << '\t' << label << (hi - lo) << "bp\t" << (hi - lo) << "\t+\n";
                    ++n_regions;
                }
            };
            for (auto [lo, hi] : core) {
                while (idx < var_pos.size() && var_pos[idx] < lo) ++idx;
                u64 prev = lo;
                while (idx < var_pos.size() && var_pos[idx] < hi) {
                    emit(prev, var_pos[idx]);
                    prev = static_cast<u64>(var_pos[idx++]) + 1;
                }
                emit(prev, hi);
            }
        } else {
            struct HotWin {
                size_t w0;
                size_t w1;
                size_t cnt;
                double rate;
            };
            std::vector<HotWin> wins;
            size_t lo = 0;
            for (size_t w0 = 0; w0 < L; w0 += win_sz) {
                size_t w1 = std::min(L, w0 + win_sz);
                while (lo < var_pos.size() && var_pos[lo] < w0) ++lo;
                size_t hi = lo;
                while (hi < var_pos.size() && var_pos[hi] < w1) ++hi;
                size_t c = hi - lo;
                const u64 cbp = count_anchor_intervals(core, w0, w1);
                if (c > 0 && cbp) wins.push_back({w0, w1, c, 1000.0 * static_cast<double>(c) / cbp});
            }
            std::sort(wins.begin(), wins.end(), [](const HotWin& a, const HotWin& b) {
                return (a.rate != b.rate) ? (a.rate > b.rate) : (a.w0 < b.w0);
            });
            size_t lim = std::min(wins.size(), top_k);
            for (size_t i = 0; i < lim; ++i) {
                char line[160];
                std::snprintf(line, sizeof(line), "REF0\t%zu\t%zu\tHOTSPOT_%zu_%.2fsnp_kb\t%zu\t+\n", wins[i].w0, wins[i].w1,
                              i + 1, wins[i].rate, wins[i].cnt);
                (*os) << line;
                ++n_regions;
            }
        }
    } else {
        throw std::runtime_error("Unknown --type (expected inversions, islands, conserved, or hotspots)");
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\",\"region_type\":\"%s\",\"scope\":\"%s\","
                   "\"callable_bp\":%llu,\"num_regions\":%zu,\"elapsed_ms\":%.4f}\n",
                   rtype.c_str(), analytics_scope(av), static_cast<unsigned long long>(called), n_regions, ms);
    }
}
