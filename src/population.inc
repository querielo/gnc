// Compute population statistics only over the columns admitted by the selected missing-data policy.
std::vector<u32> parse_sample_set_csv(const std::string& csv, const std::vector<std::string>& names, const ArchiveView& av,
                                      size_t M, const char* label) {
    std::vector<u32> out;
    std::vector<u8> seen(M, 0);
    size_t p = 0;
    while (p <= csv.size()) {
        size_t q = csv.find(',', p);
        std::string tok = (q == std::string::npos) ? csv.substr(p) : csv.substr(p, q - p);
        if (!tok.empty()) {
            size_t idx = resolve_single_sample_token(tok, names, av, M);
            if (!seen[idx]) {
                seen[idx] = 1;
                out.push_back(static_cast<u32>(idx));
            }
        }
        if (q == std::string::npos) break;
        p = q + 1;
    }
    if (out.empty()) throw std::runtime_error(std::string(label) + " requires at least one valid sample");
    return out;
}

static void require_aligned_contract(const ArchiveView& av, const char* cmd_name) {
    if (av.core_mode == 2 && !av.container.is_aligned_trusted && !allow_unverified_alignment && !legacy_event_projection) {
        throw std::runtime_error(
            std::string("Mode 2 archive is an equal-length positional panel without an --aligned MSA contract; ") +
            "refusing alignment-dependent '" + cmd_name +
            "'. Re-encode validated MSAs with 'gnc c --aligned', or pass --allow-unverified-alignment for positional symbol "
            "statistics.");
    }
}

static inline const char* alignment_status_name(const ArchiveView& av) {
    if (av.core_mode != 2) return "structural_dag";
    return av.container.is_aligned_trusted ? "user_asserted_msa" : "positional_unverified";
}

void compute_zero_decode_distance_matrix(const ArchiveView& av, size_t& M, std::vector<u64>& dist, std::string& dist_mode,
                                         u64* called, size_t* backbone, PairwiseAnchorMetrics* pw_out, bool common_only) {
    if (av.core_mode == 2) {
        require_aligned_contract(av, "dist/ani/tree/cluster");
        dist_mode = (missing_policy == MissingPolicy::EXACT) ? "aligned_exact_hamming" : "aligned_missing_aware_hamming";
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;
        if (backbone) *backbone = ap.n;
        dist.assign(M * M, 0);
        PairwiseAnchorMetrics pw;
        pw.dist.assign(M * M, 0);
        pw.callable_bp.assign(M * M, ap.n);
        pw.callable_frac.assign(M * M, 1.0);
        pw.defined.assign(M * M, 1);

        std::vector<u8> pop_bad;
        const u64 pop_called = compute_mode2_pop_callable_mask(ap, pop_bad);
        if (called) *called = pop_called;
        pw.record_lengths.assign(M, ap.n);
        u64 base_callable = common_only ? pop_called : 0;
        if (!common_only)
            for (u8 ch : ap.root) base_callable += callable_byte(ch);
        struct Delta {
            i64 c = 0, d = 0;
        };
        auto kernel = [](u8 a, u8 b) -> Delta {
            const bool ok = callable_byte(a) && callable_byte(b);
            const bool diff = missing_policy == MissingPolicy::IUPAC ? (iupac_mask(a) & iupac_mask(b)) == 0 : a != b;
            return {ok, ok && diff};
        };
        auto sub = [](Delta a, Delta b) -> Delta { return {a.c - b.c, a.d - b.d}; };
        auto add = [](Delta a, Delta b) -> Delta { return {a.c + b.c, a.d + b.d}; };
        std::vector<Delta> acc(M * M, {static_cast<i64>(base_callable), 0});
        std::unordered_map<u32, std::vector<std::pair<u32, u8>>> pos_groups;
        std::vector<u8> carrier(M);
        for (u32 gi = 0; gi < ap.groups.size(); ++gi) {
            const auto& g = ap.groups[gi];
            Delta one, both;
            for (const auto& [pos, ch] : g.items) {
                if (common_only && pop_bad[pos]) continue;
                u8 r = static_cast<u8>(ap.root[pos]);
                Delta zero = kernel(r, r);
                one = add(one, sub(kernel(ch, r), zero));
                both = add(both, sub(kernel(ch, ch), zero));
                pos_groups[pos].emplace_back(gi, ch);
            }
            std::fill(carrier.begin(), carrier.end(), 0);
            for (u32 i : g.carriers) carrier[i] = 1;
            for (u32 i : g.carriers) {
                for (size_t j = 0; j < M; ++j) {
                    if (carrier[j]) {
                        if (j >= i) {
                            acc[i * M + j] = add(acc[i * M + j], both);
                            if (i != j) acc[j * M + i] = add(acc[j * M + i], both);
                        }
                    } else {
                        acc[i * M + j] = add(acc[i * M + j], one);
                        acc[j * M + i] = add(acc[j * M + i], one);
                    }
                }
            }
        }
        for (const auto& [pos, gs] : pos_groups) {
            u8 r = static_cast<u8>(ap.root[pos]);
            Delta zero = kernel(r, r);
            for (size_t a = 0; a < gs.size(); ++a)
                for (size_t b = a + 1; b < gs.size(); ++b) {
                    auto [g, x] = gs[a];
                    auto [h, y] = gs[b];
                    Delta correction = add(sub(sub(kernel(x, y), kernel(x, r)), kernel(r, y)), zero);
                    for (u32 i : ap.groups[g].carriers)
                        for (u32 j : ap.groups[h].carriers) {
                            acc[i * M + j] = add(acc[i * M + j], correction);
                            acc[j * M + i] = add(acc[j * M + i], correction);
                        }
                }
        }
        for (size_t i = 0; i < M; ++i)
            for (size_t j = 0; j < M; ++j) {
                size_t q = i * M + j;
                if (acc[q].c < 0 || acc[q].d < 0 || acc[q].d > acc[q].c)
                    throw std::runtime_error("invalid carrier pair state");
                pw.callable_bp[q] = static_cast<u64>(acc[q].c);
                dist[q] = static_cast<u64>(acc[q].d);
                pw.callable_frac[q] = ap.n ? static_cast<double>(acc[q].c) / ap.n : 0.;
                pw.defined[q] = (acc[q].c > 0 && (i == j || pw.callable_frac[q] >= min_callable_frac));
            }
        pw.dist = dist;
        if (common_only) dist_mode = "aligned_common_core_hamming";
        if (pw_out) *pw_out = std::move(pw);
    } else if (!legacy_event_projection) {
        auto pr = compute_anchor_projection(av);
        M = pr.M;
        if (called) *called = pr.callable;
        if (backbone) *backbone = pr.L;
        if (common_only)
            for (auto& iv : pr.sample_unique) iv = pr.core;
        if (common_only) std::fill(pr.unique_bp.begin(), pr.unique_bp.end(), pr.callable);
        auto pw = compute_pairwise_anchor_distances(pr);
        dist = pw.dist;
        dist_mode = common_only ? "common_root_core_hamming" : "pairwise_root_core_hamming";
        if (pw_out) *pw_out = std::move(pw);
    } else {
        dist_mode = "synteny_dag_ref_snp_symdiff";
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        if (called) *called = zinfo.ref0_len;
        if (backbone) *backbone = zinfo.ref0_len;
        dist.assign(M * M, 0);
        std::vector<std::vector<u64>> rec_snps(M);
        for (const auto& [rpos, calls] : zinfo.ref_snps) {
            for (const auto& [ridx, code] : calls) {
                if (ridx < M) rec_snps[ridx].push_back((static_cast<u64>(rpos) << 2) | static_cast<u64>(code));
            }
        }
        for (size_t r = 1; r < M; ++r) {
            std::sort(rec_snps[r].begin(), rec_snps[r].end());
            rec_snps[r].erase(std::unique(rec_snps[r].begin(), rec_snps[r].end()), rec_snps[r].end());
        }
        for (size_t i = 0; i < M; ++i) {
            for (size_t j = i + 1; j < M; ++j) {
                const auto& a = rec_snps[i];
                const auto& b = rec_snps[j];
                size_t ia = 0, ib = 0;
                u64 diff = 0;
                while (ia < a.size() && ib < b.size()) {
                    if (a[ia] == b[ib]) {
                        ++ia;
                        ++ib;
                    } else if (a[ia] < b[ib]) {
                        ++diff;
                        ++ia;
                    } else {
                        ++diff;
                        ++ib;
                    }
                }
                diff += (a.size() - ia) + (b.size() - ib);
                dist[i * M + j] = dist[j * M + i] = diff;
            }
        }
        if (pw_out) {
            pw_out->dist = dist;
            pw_out->callable_bp.assign(M * M, zinfo.ref0_len);
            pw_out->callable_frac.assign(M * M, 1.0);
            pw_out->defined.assign(M * M, 1);
            pw_out->record_lengths.assign(M, zinfo.ref0_len);
        }
    }
}

struct NxStats {
    u64 count = 0, total = 0, min_l = 0, med_l = 0, max_l = 0;
    u64 n50 = 0, l50 = 0, n90 = 0, l90 = 0;
    double mean_l = 0.0, auN = 0.0;
};

NxStats compute_nx_stats(std::vector<u64> lens) {
    NxStats s;
    s.count = lens.size();
    if (lens.empty()) return s;
    std::sort(lens.begin(), lens.end(), std::greater<u64>());
    s.max_l = lens.front();
    s.min_l = lens.back();
    s.med_l = lens[lens.size() / 2];
    double sum_sq = 0.0;
    for (u64 l : lens) {
        s.total += l;
        sum_sq += static_cast<double>(l) * static_cast<double>(l);
    }
    s.mean_l = static_cast<double>(s.total) / static_cast<double>(s.count);
    s.auN = (s.total > 0) ? (sum_sq / static_cast<double>(s.total)) : 0.0;
    if (s.total == 0) return s;
    u64 half = (s.total + 1) / 2;
    u64 nine = (s.total * 9 + 9) / 10;
    u64 acc = 0;
    for (size_t i = 0; i < lens.size(); ++i) {
        acc += lens[i];
        if (s.l50 == 0 && acc >= half) {
            s.n50 = lens[i];
            s.l50 = i + 1;
        }
        if (s.l90 == 0 && acc >= nine) {
            s.n90 = lens[i];
            s.l90 = i + 1;
        }
    }
    return s;
}

void cmd_qc(const std::string& arc_path, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    std::vector<u64> rlens;
    u64 fwd_bp = 0, rc_bp = 0, tandem_bp = 0, lit_bp = 0;
    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        rlens.assign(ap.m, ap.n);
        lit_bp = ap.n;
        fwd_bp = (ap.m > 1) ? (ap.m - 1) * ap.n : 0;
    } else {
        auto st = load_mode1_lite(av.core_ptr, av.core_len, false, false, false, false);
        rlens.reserve(static_cast<size_t>(st.num_recs));
        size_t op_p = 0, len_p = 0;
        for (u64 r = 0; r < st.num_recs; ++r) {
            u64 rl = 0;
            while (op_p < st.ops.size()) {
                u8 op = st.ops[op_p++];
                if (op == OP_END_REC) break;
                u64 mlen = get_vint(st.lens.data(), st.lens.size(), len_p);
                rl += mlen;
                if (op == OP_LIT)
                    lit_bp += mlen;
                else if (op == OP_TANDEM)
                    tandem_bp += mlen;
                else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP)
                    fwd_bp += mlen;
                else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP)
                    rc_bp += mlen;
            }
            rlens.push_back(rl);
        }
    }

    NxStats nx = compute_nx_stats(rlens);
    double copy_frac = (nx.total > 0) ? static_cast<double>(fwd_bp + rc_bp) / static_cast<double>(nx.total) : 0.0;
    double inv_frac = (nx.total > 0) ? static_cast<double>(rc_bp) / static_cast<double>(nx.total) : 0.0;
    double tandem_frac = (nx.total > 0) ? static_cast<double>(tandem_bp) / static_cast<double>(nx.total) : 0.0;

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open qc output: " + out_path);
        if (!av.file_names.empty() && av.contig_file_idx.size() == rlens.size()) {
            std::vector<std::vector<u64>> per_file(av.file_names.size());
            for (size_t i = 0; i < rlens.size(); ++i) {
                if (av.contig_file_idx[i] < per_file.size()) per_file[av.contig_file_idx[i]].push_back(rlens[i]);
            }
            fout << "file\tcontigs\ttotal_bp\tN50\tL50\tN90\tL90\tauN\tmin_len\tmax_len\n";
            for (size_t fi = 0; fi < av.file_names.size(); ++fi) {
                NxStats fn = compute_nx_stats(per_file[fi]);
                fout << tsv_escape(av.file_names[fi]) << "\t" << fn.count << "\t" << fn.total << "\t" << fn.n50 << "\t"
                     << fn.l50 << "\t" << fn.n90 << "\t" << fn.l90 << "\t" << fn.auN << "\t" << fn.min_l << "\t" << fn.max_l
                     << "\n";
            }
        } else {
            fout << "rec_idx\tlength\n";
            for (size_t i = 0; i < rlens.size(); ++i) fout << i << "\t" << rlens[i] << "\n";
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\","
               "\"num_files\":%zu,\"num_records\":%llu,\"total_bases\":%llu,"
               "\"N50\":%llu,\"L50\":%llu,\"N90\":%llu,\"L90\":%llu,\"auN\":%.2f,"
               "\"min_len\":%llu,\"median_len\":%llu,\"mean_len\":%.2f,\"max_len\":%llu,"
               "\"copy_fraction\":%.6f,\"inversion_fraction\":%.6f,\"tandem_fraction\":%.6f,"
               "\"elapsed_ms\":%.4f}\n",
               av.file_names.size(), static_cast<unsigned long long>(nx.count), static_cast<unsigned long long>(nx.total),
               static_cast<unsigned long long>(nx.n50), static_cast<unsigned long long>(nx.l50),
               static_cast<unsigned long long>(nx.n90), static_cast<unsigned long long>(nx.l90), nx.auN,
               static_cast<unsigned long long>(nx.min_l), static_cast<unsigned long long>(nx.med_l), nx.mean_l,
               static_cast<unsigned long long>(nx.max_l), copy_frac, inv_frac, tandem_frac, ms);
}

void cmd_pangenome(const std::string& arc_path, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    struct RecPG {
        u64 len = 0, core_bp = 0, novel_bp = 0, inv_bp = 0, tandem_bp = 0, snps = 0, cum_pan = 0;
    };
    std::vector<RecPG> recs;
    u64 total_bases = 0, total_core = 0, total_acc = 0, cum_pan = 0;

    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        recs.resize(ap.m);
        for (size_t r = 0; r < ap.m; ++r) {
            recs[r].len = ap.n;
            recs[r].novel_bp = (r == 0) ? ap.n : 0;
            recs[r].core_bp = (r == 0) ? 0 : ap.n;
            cum_pan = ap.n;
            recs[r].cum_pan = cum_pan;
            total_bases += ap.n;
            total_core += recs[r].core_bp;
        }
    } else {
        auto st = load_mode1_lite(av.core_ptr, av.core_len, false, false, false, false);
        recs.resize(static_cast<size_t>(st.num_recs));
        size_t op_p = 0, len_p = 0, sc_p = 0;
        for (size_t r = 0; r < recs.size(); ++r) {
            auto& rp = recs[r];
            while (op_p < st.ops.size()) {
                u8 op = st.ops[op_p++];
                if (op == OP_END_REC) break;
                u64 mlen = get_vint(st.lens.data(), st.lens.size(), len_p);
                rp.len += mlen;
                if (op == OP_LIT)
                    rp.novel_bp += mlen;
                else if (op == OP_TANDEM)
                    rp.tandem_bp += mlen;
                else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                    rp.core_bp += mlen;
                    if (op == OP_COPY_FWD_SNP) rp.snps += get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                    rp.core_bp += mlen;
                    rp.inv_bp += mlen;
                    if (op == OP_COPY_RC_SNP) rp.snps += get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                }
            }
            cum_pan += (r == 0) ? rp.len : rp.novel_bp;
            rp.cum_pan = cum_pan;
            total_bases += rp.len;
            if (r > 0) total_core += rp.core_bp;
            if (r > 0) total_acc += rp.novel_bp;
        }
    }

    double gamma = 0.0, kappa = (recs.empty() ? 0.0 : static_cast<double>(recs[0].cum_pan));
    if (recs.size() >= 2 && recs.front().cum_pan > 0) {
        double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
        size_t cnt = 0;
        for (size_t i = 0; i < recs.size(); ++i) {
            if (recs[i].cum_pan == 0) continue;
            double x = std::log(static_cast<double>(i + 1));
            double y = std::log(static_cast<double>(recs[i].cum_pan));
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
            ++cnt;
        }
        double denom = static_cast<double>(cnt) * sxx - sx * sx;
        if (cnt >= 2 && denom > 1e-15) {
            gamma = (static_cast<double>(cnt) * sxy - sx * sy) / denom;
            double intercept = (sy - gamma * sx) / static_cast<double>(cnt);
            kappa = std::exp(intercept);
        }
    }
    const char* openness = (gamma > 0.05) ? "open" : (gamma > 0.01 ? "near_closed" : "closed");
    double non_ref_bp = (recs.size() > 1 && total_bases > recs[0].len) ? static_cast<double>(total_bases - recs[0].len) : 0.0;
    double core_frac = (non_ref_bp > 0.0) ? (static_cast<double>(total_core) / non_ref_bp) : 1.0;

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open pangenome output: " + out_path);
        fout << "rec_idx\trec_len\tcore_copied_bp\tnovel_lit_bp\tinversion_bp\ttandem_bp\tsnps\tcum_pangenome_bp\n";
        for (size_t i = 0; i < recs.size(); ++i) {
            const auto& r = recs[i];
            fout << i << "\t" << r.len << "\t" << r.core_bp << "\t" << r.novel_bp << "\t" << r.inv_bp << "\t" << r.tandem_bp
                 << "\t" << r.snps << "\t" << r.cum_pan << "\n";
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\","
               "\"num_records\":%zu,\"total_bases\":%llu,\"pangenome_size_bp\":%llu,"
               "\"scope\":\"%s\",\"accessory_bases\":%llu,\"core_copy_fraction\":%.6f,"
               "\"heaps_gamma\":%.6f,\"heaps_kappa\":%.2f,\"openness\":\"%s\","
               "\"elapsed_ms\":%.4f}\n",
               recs.size(), static_cast<unsigned long long>(total_bases), static_cast<unsigned long long>(cum_pan),
               av.core_mode == 2 ? "aligned_backbone_length" : "order_dependent_literal_acquisition",
               static_cast<unsigned long long>(total_acc), core_frac, gamma, kappa, openness, ms);
}

void cmd_cluster(const std::string& arc_path, u64 threshold, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    size_t M = 0;
    std::vector<u64> dist;
    std::string dist_mode;
    u64 called = 0;
    PairwiseAnchorMetrics pw;
    compute_zero_decode_distance_matrix(av, M, dist, dist_mode, &called, nullptr, &pw);
    u64 valid_pairs = 0;
    for (size_t i = 0; i < M; ++i)
        for (size_t j = i + 1; j < M; ++j)
            if (pw.defined[i * M + j]) ++valid_pairs;
    bool valid = (valid_pairs > 0) || legacy_event_projection;

    std::vector<size_t> parent(M);
    for (size_t i = 0; i < M; ++i) parent[i] = i;
    auto find_p = [&](size_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = i + 1; j < M; ++j) {
            if (pw.defined[i * M + j] && dist[i * M + j] <= threshold) {
                size_t ri = find_p(i), rj = find_p(j);
                if (ri != rj) parent[std::max(ri, rj)] = std::min(ri, rj);
            }
        }
    }

    std::unordered_map<size_t, std::vector<size_t>> comp_map;
    for (size_t i = 0; i < M; ++i) comp_map[find_p(i)].push_back(i);
    struct ClustInfo {
        size_t medoid = std::numeric_limits<size_t>::max();
        u64 max_d = 0;
        bool complete = true;
        std::vector<size_t> members;
    };
    std::vector<ClustInfo> clusters;
    clusters.reserve(comp_map.size());
    for (auto& kv : comp_map) {
        ClustInfo ci;
        ci.members = std::move(kv.second);
        std::sort(ci.members.begin(), ci.members.end());
        u64 best_sum = ~0ull;
        for (size_t a : ci.members) {
            u64 sum = 0;
            bool complete = true;
            for (size_t b : ci.members) {
                if (!pw.defined[a * M + b]) {
                    complete = false;
                    ci.complete = false;
                    continue;
                }
                u64 d = dist[a * M + b];
                sum += d;
                ci.max_d = std::max(ci.max_d, d);
            }
            if (complete && sum < best_sum) {
                best_sum = sum;
                ci.medoid = a;
            }
        }
        clusters.push_back(std::move(ci));
    }
    std::sort(clusters.begin(), clusters.end(), [](const ClustInfo& a, const ClustInfo& b) {
        if (a.members.size() != b.members.size()) return a.members.size() > b.members.size();
        return a.members.front() < b.members.front();
    });

    size_t singletons = 0;
    for (const auto& c : clusters)
        if (c.members.size() == 1) ++singletons;

    auto s_names = resolve_sample_names(av, M);
    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open cluster output: " + out_path);
        fout << "sample\tcluster_id\tcluster_size\tis_medoid\tdist_to_medoid\n";
        for (size_t cid = 0; cid < clusters.size(); ++cid) {
            const auto& c = clusters[cid];
            for (size_t s : c.members) {
                fout << s_names[s] << "\tC" << cid << "\t" << c.members.size() << "\t" << (s == c.medoid ? 1 : 0) << "\t"
                     << (c.medoid < M && pw.defined[s * M + c.medoid] ? std::to_string(dist[s * M + c.medoid]) : "NA")
                     << "\n";
            }
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    std::cout << "{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\""
              << ",\"dist_mode\":\"" << dist_mode << "\",\"scope\":\"" << analytics_scope(av)
              << "\",\"callable_bp\":" << called << ",\"has_callable_core\":" << (valid ? "true" : "false")
              << ",\"threshold\":" << threshold << ",\"num_samples\":" << M << ",\"num_clusters\":" << clusters.size()
              << ",\"num_singletons\":" << singletons
              << ",\"largest_cluster\":" << (clusters.empty() ? 0 : clusters.front().members.size())
              << ",\"elapsed_ms\":" << ms << ",\"clusters\":[";
    for (size_t cid = 0; cid < std::min<size_t>(clusters.size(), 50); ++cid) {
        if (cid) std::cout << ",";
        const auto& c = clusters[cid];
        std::cout << "{\"id\":" << cid << ",\"size\":" << c.members.size()
                  << ",\"medoid\":" << (c.medoid < M ? std::to_string(c.medoid) : "null")
                  << ",\"max_intra_dist\":" << (c.complete ? std::to_string(c.max_d) : "null") << ",\"members\":[";
        for (size_t k = 0; k < c.members.size(); ++k) {
            if (k) std::cout << ",";
            std::cout << c.members[k];
        }
        std::cout << "]}";
    }
    std::cout << "]}\n";
}

// Common ACGT support on selected rows only. A nonselected root may be N:
// the signed carrier corrections can restore full callability of that column.
static u64 selected_callable_mask(const AlignedPanelCompressed& ap, const std::vector<u8>& selected, std::vector<u8>& bad) {
    bad.assign(ap.n, 0);
    if (missing_policy == MissingPolicy::EXACT) return ap.n;
    const int n = static_cast<int>(std::count_if(selected.begin(), selected.end(), [](u8 x) { return x != 0; }));
    std::unordered_map<u32, int> delta;
    for (const auto& g : ap.groups) {
        int c = 0;
        for (u32 r : g.carriers) c += selected[r] != 0;
        if (!c) continue;
        for (const auto& [p, ch] : g.items) {
            int diff = static_cast<int>(callable_byte(ch)) - static_cast<int>(callable_byte(static_cast<u8>(ap.root[p])));
            if (diff) delta[p] += c * diff;
        }
    }
    u64 called = 0;
    for (size_t p = 0; p < ap.n; ++p) {
        int nc = callable_byte(static_cast<u8>(ap.root[p])) ? n : 0;
        auto it = delta.find(static_cast<u32>(p));
        if (it != delta.end()) nc += it->second;
        bad[p] = nc != n;
        called += !bad[p];
    }
    return called;
}

void cmd_fst(const std::string& arc_path, const std::string& pop1_csv, const std::string& pop2_csv,
             const std::string& meta_path, const std::string& meta_col, const std::string& val_a, const std::string& val_b,
             size_t win_sz, const std::string& out_path, bool selected_core = false) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    if (selected_core && av.core_mode != 2) throw std::runtime_error("--selected-core requires Mode 2");
    size_t M = 0, L = 0;
    std::vector<AnchorInterval> core;
    const bool anchored = !legacy_event_projection;
    struct SitePop {
        u32 pos;
        std::array<u32, 5> c1{};
        std::array<u32, 5> c2{};
    };
    std::vector<SitePop> sites;
    size_t n1 = 0, n2 = 0;

    auto init_pops = [&](size_t num_m, std::vector<u8>& pop_id) {
        auto names = resolve_sample_names(av, num_m);
        std::vector<u32> p1, p2;
        if (!meta_path.empty()) {
            if (meta_col.empty() || val_a.empty() || val_b.empty()) {
                throw std::runtime_error("fst --meta requires --col, --a, and --b");
            }
            auto vals = load_metadata_column(meta_path, meta_col, names, av, num_m);
            for (size_t i = 0; i < num_m; ++i) {
                if (vals[i] == val_a)
                    p1.push_back(static_cast<u32>(i));
                else if (vals[i] == val_b)
                    p2.push_back(static_cast<u32>(i));
            }
            if (p1.empty() || p2.empty()) throw std::runtime_error("fst --meta matched empty population");
        } else {
            p1 = parse_sample_set_csv(pop1_csv, names, av, num_m, "--pop1");
            p2 = parse_sample_set_csv(pop2_csv, names, av, num_m, "--pop2");
        }
        pop_id.assign(num_m, 0);
        for (u32 s : p1) pop_id[s] = 1;
        for (u32 s : p2) {
            if (pop_id[s] == 1) throw std::runtime_error("--pop1 and --pop2 must be disjoint");
            pop_id[s] = 2;
        }
        n1 = p1.size();
        n2 = p2.size();
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "fst");
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;
        L = ap.n;
        std::vector<u8> col_bad;
        std::vector<u8> pop_id;
        init_pops(M, pop_id);
        u64 pop_ok =
            selected_core ? selected_callable_mask(ap, pop_id, col_bad) : compute_mode2_pop_callable_mask(ap, col_bad);
        core.clear();
        if (missing_policy == MissingPolicy::EXACT) {
            core = {{0, L}};
        } else {
            size_t ci = 0;
            while (ci < L) {
                if (col_bad[ci]) {
                    ++ci;
                    continue;
                }
                size_t cj = ci;
                while (cj < L && !col_bad[cj]) ++cj;
                core.emplace_back(ci, cj);
                ci = cj;
            }
        }
        (void)pop_ok;
        std::unordered_map<u32, std::pair<std::array<u32, 5>, std::array<u32, 5>>> sm;
        sm.reserve(ap.groups.size() * 4 + 64);
        for (const auto& grp : ap.groups) {
            u32 g1 = 0, g2 = 0;
            for (u32 c : grp.carriers) {
                if (pop_id[c] == 1)
                    ++g1;
                else if (pop_id[c] == 2)
                    ++g2;
            }
            if (g1 == 0 && g2 == 0) continue;
            for (const auto& [p, ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                u8 abi = TBL.b2i[ch];
                auto& entry = sm[p];
                entry.first[abi] += g1;
                entry.second[abi] += g2;
            }
        }
        sites.reserve(sm.size());
        for (auto& [p, pr] : sm) {
            u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
            u32 s1 = pr.first[0] + pr.first[1] + pr.first[2] + pr.first[3] + pr.first[4];
            u32 s2 = pr.second[0] + pr.second[1] + pr.second[2] + pr.second[3] + pr.second[4];
            if (n1 > s1) pr.first[rbi] += static_cast<u32>(n1 - s1);
            if (n2 > s2) pr.second[rbi] += static_cast<u32>(n2 - s2);
            sites.push_back({p, pr.first, pr.second});
        }
    } else {
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        L = zinfo.ref0_len;
        core = zinfo.core;
        std::vector<u8> pop_id;
        init_pops(M, pop_id);
        sites.reserve(zinfo.ref_snps.size());
        for (const auto& [p, calls] : zinfo.ref_snps) {
            SitePop sp;
            sp.pos = p;
            std::unordered_map<u32, u8> seen;
            for (const auto& [ridx, code] : calls) {
                if (ridx >= M || pop_id[ridx] == 0) continue;
                if (!seen.emplace(ridx, code).second) continue;
                u8 a = static_cast<u8>(1 + (code % 3));
                if (pop_id[ridx] == 1)
                    sp.c1[a]++;
                else
                    sp.c2[a]++;
            }
            u32 s1 = sp.c1[1] + sp.c1[2] + sp.c1[3];
            u32 s2 = sp.c2[1] + sp.c2[2] + sp.c2[3];
            if (s1 == 0 && s2 == 0) continue;
            sp.c1[0] = (n1 > s1) ? static_cast<u32>(n1 - s1) : 0u;
            sp.c2[0] = (n2 > s2) ? static_cast<u32>(n2 - s2) : 0u;
            sites.push_back(sp);
        }
    }
    std::sort(sites.begin(), sites.end(), [](const SitePop& a, const SitePop& b) { return a.pos < b.pos; });

    double sum_num = 0.0, sum_dxy = 0.0, sum_h1 = 0.0, sum_h2 = 0.0;
    u64 fixed_diffs = 0, shared_poly = 0, priv1 = 0, priv2 = 0;
    struct SiteMetric {
        u32 pos;
        double num, dxy, h1, h2;
        bool is_fixed;
    };
    std::vector<SiteMetric> metrics;
    metrics.reserve(sites.size());

    for (const auto& s : sites) {
        double p1_sq = 0.0, p2_sq = 0.0, p12 = 0.0;
        int d1 = 0, d2 = 0;
        for (int a = 0; a < 5; ++a) {
            if (s.c1[a] > 0) ++d1;
            if (s.c2[a] > 0) ++d2;
            double f1 = static_cast<double>(s.c1[a]) / static_cast<double>(n1);
            double f2 = static_cast<double>(s.c2[a]) / static_cast<double>(n2);
            p1_sq += f1 * f1;
            p2_sq += f2 * f2;
            p12 += f1 * f2;
        }
        // A site may vary elsewhere in the archive but not in selected rows.
        int union_distinct = 0;
        for (int a = 0; a < 5; ++a) union_distinct += (s.c1[a] > 0 || s.c2[a] > 0);
        if (union_distinct < 2) continue;
        double h1 = (n1 >= 2) ? (static_cast<double>(n1) / static_cast<double>(n1 - 1) * (1.0 - p1_sq)) : 0.0;
        double h2 = (n2 >= 2) ? (static_cast<double>(n2) / static_cast<double>(n2 - 1) * (1.0 - p2_sq)) : 0.0;
        double dxy = 1.0 - p12;
        double num = dxy - 0.5 * (h1 + h2);
        bool is_fix = (d1 == 1 && d2 == 1 && p12 < 1e-12);
        if (is_fix)
            ++fixed_diffs;
        else if (d1 >= 2 && d2 >= 2)
            ++shared_poly;
        else if (d1 >= 2 && d2 == 1)
            ++priv1;
        else if (d2 >= 2 && d1 == 1)
            ++priv2;
        sum_num += num;
        sum_dxy += dxy;
        sum_h1 += h1;
        sum_h2 += h2;
        metrics.push_back({s.pos, num, dxy, h1, h2, is_fix});
    }

    const u64 called = count_anchor_intervals(core);
    double hud_fst = (sum_dxy > 1e-15) ? (sum_num / sum_dxy) : 0.0;
    double d_xy = (called > 0) ? (sum_dxy / static_cast<double>(called)) : 0.0;
    double pi1 = (called > 0) ? (sum_h1 / static_cast<double>(called)) : 0.0;
    double pi2 = (called > 0) ? (sum_h2 / static_cast<double>(called)) : 0.0;

    if (!out_path.empty()) {
        if (win_sz == 0) throw std::runtime_error("fst --win must be > 0");
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open fst output: " + out_path);
        fout << "start\tend\tlen\tsites\tfixed_diffs\thudson_fst\td_xy\tpi_pop1\tpi_pop2" << (anchored ? "\tcallable_bp" : "")
             << "\n";
        size_t lo = 0;
        for (size_t w0 = 0; w0 < L; w0 += win_sz) {
            size_t w1 = std::min(L, w0 + win_sz);
            size_t wlen = w1 - w0;
            u64 cbp = count_anchor_intervals(core, w0, w1);
            while (lo < metrics.size() && metrics[lo].pos < w0) ++lo;
            size_t hi = lo;
            double wn = 0.0, wd = 0.0, wh1 = 0.0, wh2 = 0.0;
            u64 wf = 0;
            while (hi < metrics.size() && metrics[hi].pos < w1) {
                wn += metrics[hi].num;
                wd += metrics[hi].dxy;
                wh1 += metrics[hi].h1;
                wh2 += metrics[hi].h2;
                if (metrics[hi].is_fixed) ++wf;
                ++hi;
            }
            double wfst = (wd > 1e-15) ? (wn / wd) : 0.0;
            char rb[256];
            std::snprintf(rb, sizeof(rb), "%zu\t%zu\t%zu\t%zu\t%llu\t%.6f\t%.6f\t%.6f\t%.6f\n", w0, w1, wlen, hi - lo,
                          static_cast<unsigned long long>(wf), wfst, wd / static_cast<double>(wlen),
                          wh1 / static_cast<double>(wlen), wh2 / static_cast<double>(wlen));
            if (anchored) {
                fout << w0 << '\t' << w1 << '\t' << wlen << '\t' << (hi - lo) << '\t' << wf << '\t';
                if (!cbp)
                    fout << "NA\tNA\tNA\tNA";
                else {
                    if (wd > 1e-15 && n1 >= 2 && n2 >= 2)
                        fout << wfst;
                    else
                        fout << "NA";
                    fout << '\t' << wd / cbp << '\t';
                    if (n1 >= 2)
                        fout << wh1 / cbp;
                    else
                        fout << "NA";
                    fout << '\t';
                    if (n2 >= 2)
                        fout << wh2 / cbp;
                    else
                        fout << "NA";
                }
                fout << '\t' << cbp << '\n';
            } else
                fout << rb;
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\","
               "\"scope\":\"%s\",\"callable_scope\":\"%s\",\"pop1_size\":%zu,\"pop2_size\":%zu,\"backbone_len\":%zu,"
               "\"callable_bp\":%llu,\"polymorphic_sites\":%zu,"
               "\"hudson_fst\":%s,\"d_xy\":%s,\"pi_pop1\":%s,\"pi_pop2\":%s,"
               "\"fixed_differences\":%llu,\"shared_polymorphisms\":%llu,"
               "\"private_pop1\":%llu,\"private_pop2\":%llu,\"elapsed_ms\":%.4f}\n",
               analytics_scope(av), selected_core ? "selected_records" : "archive_common", n1, n2, L,
               static_cast<unsigned long long>(called), metrics.size(),
               optional_number(hud_fst, called > 0 && (!anchored || (sum_dxy > 1e-15 && n1 >= 2 && n2 >= 2)), 6).c_str(),
               optional_number(d_xy, called > 0 || legacy_event_projection).c_str(),
               optional_number(pi1, (called > 0 && n1 >= 2) || legacy_event_projection).c_str(),
               optional_number(pi2, (called > 0 && n2 >= 2) || legacy_event_projection).c_str(),
               static_cast<unsigned long long>(fixed_diffs), static_cast<unsigned long long>(shared_poly),
               static_cast<unsigned long long>(priv1), static_cast<unsigned long long>(priv2), ms);
}

void cmd_ld(const std::string& arc_path, size_t max_dist, double min_maf, size_t max_win_snps, const std::string& out_path,
            int threads = 1, bool collapse_alternates = false) {
    if (max_dist == 0) throw std::runtime_error("ld --max-dist must be > 0");
    if (!std::isfinite(min_maf) || min_maf <= 0.0 || min_maf > 0.5)
        throw std::runtime_error("ld --min-maf must be in (0, 0.5]");
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    size_t M = 0;
    u64 called = 0;
    size_t multiallelic_excluded = 0;
    struct LdSite {
        u32 pos;
        u32 alt_cnt;
        std::vector<u64> words;
    };
    std::vector<LdSite> sites;

    auto add_site = [&](u32 pos, const std::vector<u32>& carriers, size_t num_m) {
        size_t c = carriers.size();
        if (c == 0 || c >= num_m) return;
        size_t minor = std::min(c, num_m - c);
        if (static_cast<double>(minor) / static_cast<double>(num_m) < min_maf) return;
        size_t nw = (num_m + 63) / 64;
        LdSite ls;
        ls.pos = pos;
        ls.alt_cnt = static_cast<u32>(c);
        ls.words.assign(nw, 0);
        for (u32 s : carriers) ls.words[s >> 6] |= (1ull << (s & 63));
        sites.push_back(std::move(ls));
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "ld");
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;
        std::vector<u8> col_bad;
        called = compute_mode2_pop_callable_mask(ap, col_bad);
        std::unordered_map<u32, std::vector<u32>> pcar;
        std::unordered_map<u32, unsigned> alleles;
        pcar.reserve(ap.groups.size() * 4 + 64);
        for (const auto& grp : ap.groups) {
            for (const auto& [p, _ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                alleles[p] |= 1u << TBL.b2i[_ch];
                auto& v = pcar[p];
                v.insert(v.end(), grp.carriers.begin(), grp.carriers.end());
            }
        }
        sites.reserve(pcar.size());
        for (auto& [p, v] : pcar) {
            if (!collapse_alternates && !legacy_event_projection && std::popcount(alleles[p]) != 1) {
                ++multiallelic_excluded;
                continue;
            }
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
            add_site(p, v, M);
        }
    } else {
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        called = zinfo.callable_bp;
        sites.reserve(zinfo.ref_snps.size());
        std::vector<u32> cars;
        for (const auto& [p, calls] : zinfo.ref_snps) {
            cars.clear();
            unsigned alleles = 0;
            for (const auto& [ridx, code] : calls)
                if (ridx < M) {
                    cars.push_back(ridx);
                    alleles |= 1u << (code % 3);
                }
            if (!collapse_alternates && !legacy_event_projection && std::popcount(alleles) != 1) {
                ++multiallelic_excluded;
                continue;
            }
            std::sort(cars.begin(), cars.end());
            cars.erase(std::unique(cars.begin(), cars.end()), cars.end());
            add_site(p, cars, M);
        }
    }
    std::sort(sites.begin(), sites.end(), [](const LdSite& a, const LdSite& b) { return a.pos < b.pos; });

    const std::array<u32, 5> bin_edges = {100, 500, 2000, 10000, 50000};
    const char* bin_names[6] = {"1-100", "101-500", "501-2000", "2001-10000", "10001-50000", ">50000"};
    std::array<u64, 6> b_cnt{};
    std::array<double, 6> b_r2{}, b_dp{};
    u64 tot_pairs = 0;
    double tot_r2 = 0.0, tot_dp = 0.0;
    const double invM = (M > 0) ? (1.0 / static_cast<double>(M)) : 0.0;
    const size_t nw = (M + 63) / 64;

    const size_t n_sites = sites.size();
    const size_t n_thr = (threads > 1 && n_sites >= 1024) ? std::min<size_t>(static_cast<size_t>(threads), 32u) : 1u;
    struct LdAcc {
        std::array<u64, 6> b_cnt{};
        std::array<double, 6> b_r2{}, b_dp{};
        u64 tot_pairs = 0;
        double tot_r2 = 0.0, tot_dp = 0.0;
    };
    std::vector<LdAcc> accs(n_thr);

    auto run_range = [&](size_t tid) {
        auto& ac = accs[tid];
        size_t i0 = (n_sites * tid) / n_thr;
        size_t i1 = (n_sites * (tid + 1)) / n_thr;
        for (size_t i = i0; i < i1; ++i) {
            const auto& si = sites[i];
            double pA = static_cast<double>(si.alt_cnt) * invM;
            double qA = 1.0 - pA;
            size_t j_lim = std::min(n_sites, i + 1 + max_win_snps);
            for (size_t j = i + 1; j < j_lim; ++j) {
                u32 dist_bp = sites[j].pos - si.pos;
                if (dist_bp > max_dist) break;
                const auto& sj = sites[j];
                u32 nab = 0;
                for (size_t w = 0; w < nw; ++w) nab += static_cast<u32>(std::popcount(si.words[w] & sj.words[w]));
                double pB = static_cast<double>(sj.alt_cnt) * invM;
                double qB = 1.0 - pB;
                double pAB = static_cast<double>(nab) * invM;
                double D = pAB - pA * pB;
                double denom = pA * qA * pB * qB;
                double r2 = (denom > 1e-15) ? ((D * D) / denom) : 0.0;
                if (r2 > 1.0) r2 = 1.0;
                double dmax = (D >= 0.0) ? std::min(pA * qB, qA * pB) : std::min(pA * pB, qA * qB);
                double dp = (dmax > 1e-15) ? std::min(1.0, std::abs(D) / dmax) : 0.0;

                size_t bi = 5;
                for (size_t b = 0; b < 5; ++b) {
                    if (dist_bp <= bin_edges[b]) {
                        bi = b;
                        break;
                    }
                }
                ac.b_cnt[bi]++;
                ac.b_r2[bi] += r2;
                ac.b_dp[bi] += dp;
                ++ac.tot_pairs;
                ac.tot_r2 += r2;
                ac.tot_dp += dp;
            }
        }
    };

    if (n_thr > 1) {
        std::vector<std::thread> ths;
        ths.reserve(n_thr);
        for (size_t t = 0; t < n_thr; ++t) ths.emplace_back(run_range, t);
        for (auto& th : ths) th.join();
    } else {
        run_range(0);
    }
    for (const auto& ac : accs) {
        for (size_t b = 0; b < 6; ++b) {
            b_cnt[b] += ac.b_cnt[b];
            b_r2[b] += ac.b_r2[b];
            b_dp[b] += ac.b_dp[b];
        }
        tot_pairs += ac.tot_pairs;
        tot_r2 += ac.tot_r2;
        tot_dp += ac.tot_dp;
    }

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open ld output: " + out_path);
        fout << "dist_bin_bp\tpairs\tmean_r2\tmean_abs_Dprime\n";
        for (size_t b = 0; b < 6; ++b) {
            if (b_cnt[b] == 0) continue;
            char rb[128];
            std::snprintf(rb, sizeof(rb), "%s\t%llu\t%.6f\t%.6f\n", bin_names[b], static_cast<unsigned long long>(b_cnt[b]),
                          b_r2[b] / static_cast<double>(b_cnt[b]), b_dp[b] / static_cast<double>(b_cnt[b]));
            fout << rb;
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    std::cout << "{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\""
              << ",\"scope\":\"" << analytics_scope(av) << "\",\"callable_bp\":" << called << ",\"num_samples\":" << M
              << ",\"sites_filtered\":" << sites.size() << ",\"allele_policy\":\""
              << (collapse_alternates || legacy_event_projection ? "root_vs_all_alternates" : "biallelic_only") << "\""
              << ",\"multiallelic_excluded\":" << multiallelic_excluded << ",\"pairs_evaluated\":" << tot_pairs
              << ",\"overall_mean_r2\":"
              << optional_number(tot_pairs ? tot_r2 / static_cast<double>(tot_pairs) : 0.0,
                                 (called > 0 && tot_pairs > 0) || legacy_event_projection, 6)
              << ",\"overall_mean_dprime\":"
              << optional_number(tot_pairs ? tot_dp / static_cast<double>(tot_pairs) : 0.0,
                                 (called > 0 && tot_pairs > 0) || legacy_event_projection, 6)
              << ",\"elapsed_ms\":" << ms << ",\"bins\":[";
    bool first_b = true;
    for (size_t b = 0; b < 6; ++b) {
        if (b_cnt[b] == 0) continue;
        if (!first_b) std::cout << ",";
        first_b = false;
        std::cout << "{\"bin\":\"" << bin_names[b] << "\",\"pairs\":" << b_cnt[b]
                  << ",\"mean_r2\":" << (b_r2[b] / static_cast<double>(b_cnt[b]))
                  << ",\"mean_dprime\":" << (b_dp[b] / static_cast<double>(b_cnt[b])) << "}";
    }
    std::cout << "]}\n";
}

void cmd_markers(const std::string& arc_path, const std::string& group_csv, const std::string& meta_path,
                 const std::string& meta_col, const std::string& meta_val, double min_sens, double min_spec,
                 const std::string& out_path) {
    if (!std::isfinite(min_sens) || !std::isfinite(min_spec) || min_sens < 0.0 || min_sens > 1.0 || min_spec < 0.0 ||
        min_spec > 1.0) {
        throw std::runtime_error("markers --min-sens and --min-spec must be in [0, 1]");
    }
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    u64 called = 0;
    size_t M = 0;
    struct MarkerHit {
        u32 pos;
        std::string allele;
        double sens;
        double spec;
        u32 tp;
        u32 fp;
    };
    std::vector<MarkerHit> hits;
    size_t n_grp = 0, n_bg = 0;

    auto init_group = [&](size_t num_m, std::vector<u8>& in_grp) {
        auto names = resolve_sample_names(av, num_m);
        std::vector<u32> grp;
        if (!meta_path.empty()) {
            if (meta_col.empty() || meta_val.empty()) {
                throw std::runtime_error("markers --meta requires --col and --val");
            }
            auto vals = load_metadata_column(meta_path, meta_col, names, av, num_m);
            for (size_t i = 0; i < num_m; ++i)
                if (vals[i] == meta_val) grp.push_back(static_cast<u32>(i));
            if (grp.empty()) throw std::runtime_error("markers --meta matched 0 samples");
        } else {
            grp = parse_sample_set_csv(group_csv, names, av, num_m, "--group");
        }
        if (grp.size() >= num_m) throw std::runtime_error("--group must leave at least 1 background sample");
        in_grp.assign(num_m, 0);
        for (u32 s : grp) in_grp[s] = 1;
        n_grp = grp.size();
        n_bg = num_m - n_grp;
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "markers");
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        std::vector<u8> col_bad;
        u64 callable_bp = compute_mode2_pop_callable_mask(ap, col_bad);
        M = ap.m;
        called = callable_bp;
        std::vector<u8> in_grp;
        init_group(M, in_grp);
        std::unordered_map<u32, std::pair<std::array<u32, 5>, std::array<u32, 5>>> sm;
        sm.reserve(ap.groups.size() * 4 + 64);
        for (const auto& grp : ap.groups) {
            u32 gg = 0, gb = 0;
            for (u32 c : grp.carriers) {
                if (in_grp[c])
                    ++gg;
                else
                    ++gb;
            }
            for (const auto& [p, ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                u8 abi = TBL.b2i[ch];
                sm[p].first[abi] += gg;
                sm[p].second[abi] += gb;
            }
        }
        const char* aname[5] = {"A", "C", "G", "T", "N"};
        int max_a = (missing_policy == MissingPolicy::EXACT) ? 5 : 4;
        for (auto& [p, pr] : sm) {
            u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
            u32 sg = pr.first[0] + pr.first[1] + pr.first[2] + pr.first[3] + pr.first[4];
            u32 sb = pr.second[0] + pr.second[1] + pr.second[2] + pr.second[3] + pr.second[4];
            if (n_grp > sg) pr.first[rbi] += static_cast<u32>(n_grp - sg);
            if (n_bg > sb) pr.second[rbi] += static_cast<u32>(n_bg - sb);
            for (int a = 0; a < max_a; ++a) {
                double sens = static_cast<double>(pr.first[a]) / static_cast<double>(n_grp);
                double spec = static_cast<double>(n_bg - pr.second[a]) / static_cast<double>(n_bg);
                if (sens >= min_sens && spec >= min_spec) {
                    hits.push_back({p, aname[a], sens, spec, pr.first[a], pr.second[a]});
                }
            }
        }
    } else {
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        called = zinfo.callable_bp;
        std::vector<u8> in_grp;
        init_group(M, in_grp);
        const char* cname[4] = {"REF", "Ts", "Tv1", "Tv2"};
        for (const auto& [p, calls] : zinfo.ref_snps) {
            std::array<u32, 4> cg{}, cb{};
            std::unordered_map<u32, u8> seen;
            for (const auto& [ridx, code] : calls) {
                if (ridx >= M || !seen.emplace(ridx, code).second) continue;
                u8 a = static_cast<u8>(1 + (code % 3));
                if (in_grp[ridx])
                    cg[a]++;
                else
                    cb[a]++;
            }
            u32 sg = cg[1] + cg[2] + cg[3];
            u32 sb = cb[1] + cb[2] + cb[3];
            cg[0] = (n_grp > sg) ? static_cast<u32>(n_grp - sg) : 0u;
            cb[0] = (n_bg > sb) ? static_cast<u32>(n_bg - sb) : 0u;
            for (int a = 0; a < 4; ++a) {
                double sens = static_cast<double>(cg[a]) / static_cast<double>(n_grp);
                double spec = static_cast<double>(n_bg - cb[a]) / static_cast<double>(n_bg);
                if (sens >= min_sens && spec >= min_spec) {
                    hits.push_back({p, cname[a], sens, spec, cg[a], cb[a]});
                }
            }
        }
    }

    std::sort(hits.begin(), hits.end(), [](const MarkerHit& a, const MarkerHit& b) {
        double sa = a.sens + a.spec, sb = b.sens + b.spec;
        if (std::abs(sa - sb) > 1e-12) return sa > sb;
        return a.pos < b.pos;
    });
    size_t perfect = 0;
    for (const auto& h : hits)
        if (h.tp == n_grp && h.fp == 0) ++perfect;

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open markers output: " + out_path);
        fout << "pos\tallele\tsensitivity\tspecificity\ttarget_carriers\tbg_carriers\n";
        for (const auto& h : hits) {
            char rb[160];
            std::snprintf(rb, sizeof(rb), "%u\t%s\t%.4f\t%.4f\t%u\t%u\n", h.pos, h.allele.c_str(), h.sens, h.spec, h.tp,
                          h.fp);
            fout << rb;
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\","
               "\"scope\":\"%s\",\"callable_bp\":%llu,\"target_size\":%zu,\"background_size\":%zu,\"diagnostic_markers\":%zu,"
               "\"perfect_markers\":%zu,\"min_sens\":%.3f,\"min_spec\":%.3f,\"elapsed_ms\":%.4f}\n",
               analytics_scope(av), static_cast<unsigned long long>(called), n_grp, n_bg, hits.size(), perfect, min_sens,
               min_spec, ms);
}
