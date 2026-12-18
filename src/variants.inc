struct Diversity {
    double a1 = 0, e1 = 0, e2 = 0;
    explicit Diversity(size_t M) {
        double a2 = 0;
        for (size_t i = 1; i < M; ++i) {
            double inv = 1.0 / static_cast<double>(i);
            a1 += inv;
            a2 += inv * inv;
        }
        if (M < 4) return;
        double dm = static_cast<double>(M);
        double b1 = (dm + 1.0) / (3.0 * (dm - 1.0));
        double b2 = (2.0 * (dm * dm + dm + 3.0)) / (9.0 * dm * (dm - 1.0));
        double c1 = b1 - 1.0 / a1;
        double c2 = b2 - (dm + 2.0) / (a1 * dm) + a2 / (a1 * a1);
        e1 = c1 / a1;
        e2 = c2 / (a1 * a1 + a2);
    }
    double theta(size_t sites) const { return a1 > 0 ? sites / a1 : 0; }
    std::pair<double, bool> tajima(double sites, double mean) const {
        double variance = e1 * sites + e2 * sites * (sites - 1);
        if (variance <= 1e-15) return {0, false};
        return {(mean - sites / a1) / std::sqrt(variance), true};
    }
};

void cmd_stats(const std::string& arc_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        std::vector<u8> col_bad;
        u64 callable_bp = compute_mode2_pop_callable_mask(ap, col_bad);
        struct SiteInfo {
            std::array<u32, 5> cnt{};
            u32 non_root_total = 0;
        };
        std::unordered_map<u32, SiteInfo> sites;
        sites.reserve(ap.groups.size() * 4 + 64);

        u64 ts_events = 0, tv_events = 0;
        for (const auto& grp : ap.groups) {
            u32 gsz = static_cast<u32>(grp.carriers.size());
            for (const auto& [p, alt_ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
                u8 abi = TBL.b2i[alt_ch];
                auto& si = sites[p];
                si.cnt[abi] += gsz;
                si.non_root_total += gsz;
                if (rbi < 4 && abi < 4 && rbi != abi) {
                    if (TBL.alt_enc[rbi][abi] == 0)
                        ++ts_events;
                    else
                        ++tv_events;
                }
            }
        }

        const size_t M = ap.m;
        const size_t L = ap.n;
        u64 seg_sites = 0;
        double sum_pair_diffs = 0.0;
        u64 singletons = 0, doubletons = 0, common_5pct = 0;

        for (auto& [p, si] : sites) {
            u8 rbi = TBL.b2i[static_cast<u8>(ap.root[p])];
            si.cnt[rbi] += static_cast<u32>(M - si.non_root_total);
            int distinct = 0;
            u32 max_c = 0;
            for (int a = 0; a < 5; ++a) {
                if (si.cnt[a] > 0) {
                    ++distinct;
                    if (si.cnt[a] > max_c) max_c = si.cnt[a];
                }
            }
            if (distinct >= 2) {
                ++seg_sites;
                u32 minor_c = static_cast<u32>(M) - max_c;
                if (minor_c == 1)
                    ++singletons;
                else if (minor_c == 2)
                    ++doubletons;
                if (static_cast<double>(minor_c) / static_cast<double>(M) >= 0.05) ++common_5pct;

                double sq = 0.0;
                for (int a = 0; a < 5; ++a) {
                    double ca = static_cast<double>(si.cnt[a]);
                    sq += ca * ca;
                }
                sum_pair_diffs += 0.5 * (static_cast<double>(M) * static_cast<double>(M) - sq);
            }
        }

        double denom_pairs = (M >= 2) ? (0.5 * static_cast<double>(M) * static_cast<double>(M - 1)) : 1.0;
        double mean_k = sum_pair_diffs / denom_pairs;
        bool has_callable =
            (callable_bp > 0) && (av.container.is_aligned_trusted || allow_unverified_alignment || legacy_event_projection);
        double pi = has_callable ? (mean_k / static_cast<double>(callable_bp)) : 0.0;

        Diversity diversity(M);
        double theta_w_total = diversity.theta(seg_sites);
        double theta_w = has_callable ? (theta_w_total / static_cast<double>(callable_bp)) : 0.0;

        auto [tajima_d, tajima_defined] = diversity.tajima(seg_sites, mean_k);
        tajima_defined = tajima_defined && has_callable;

        auto t1 = Clock::now();
        double ms = elapsed_ms(t0, t1);
        double tstv = (tv_events > 0) ? (static_cast<double>(ts_events) / static_cast<double>(tv_events)) : 0.0;

        char pi_s[32], tw_s[32], td_s[32];
        if (has_callable) {
            std::snprintf(pi_s, sizeof(pi_s), "%.8f", pi);
            std::snprintf(tw_s, sizeof(tw_s), "%.8f", theta_w);
        } else {
            std::snprintf(pi_s, sizeof(pi_s), "null");
            std::snprintf(tw_s, sizeof(tw_s), "null");
        }
        if (tajima_defined)
            std::snprintf(td_s, sizeof(td_s), "%.6f", tajima_d);
        else
            std::snprintf(td_s, sizeof(td_s), "null");

        gnc_printf("{\"archive_mode\":\"%s\",\"alignment_status\":\"%s\","
                   "\"missing_policy\":\"%s\",\"zero_sequence_decode\":true,"
                   "\"archive_bytes\":%zu,\"num_records\":%zu,\"alignment_len\":%zu,"
                   "\"callable_bp\":%llu,\"total_bases\":%zu,"
                   "\"carrier_groups\":%zu,\"segregating_sites\":%llu,"
                   "\"transitions\":%llu,\"transversions\":%llu,\"ts_tv_ratio\":%.4f,"
                   "\"mean_pairwise_diff_k\":%s,\"nucleotide_diversity_pi\":%s,"
                   "\"watterson_theta_w\":%s,\"tajimas_D\":%s,"
                   "\"sfs\":{\"singletons\":%llu,\"doubletons\":%llu,\"common_maf_5pct\":%llu},"
                   "\"elapsed_ms\":%.4f}\n",
                   panel_mode_name(av), alignment_status_name(av), missing_policy_name(), buf.size(), M, L,
                   static_cast<unsigned long long>(callable_bp), M * L, ap.groups.size(),
                   static_cast<unsigned long long>(seg_sites), static_cast<unsigned long long>(ts_events),
                   static_cast<unsigned long long>(tv_events), tstv, optional_number(mean_k, has_callable, 6).c_str(), pi_s,
                   tw_s, td_s, static_cast<unsigned long long>(singletons), static_cast<unsigned long long>(doubletons),
                   static_cast<unsigned long long>(common_5pct), ms);
        return;
    }

    auto st = load_mode1_lite(av.core_ptr, av.core_len, false, false, true, false);
    u64 lit_bases = 0, fwd_bases = 0, rc_bases = 0, tandem_bases = 0;
    u64 min_len = ~0ull, max_len = 0, total_bases = 0;
    u64 num_ops = 0, inv_ops = 0, tandem_ops = 0;

    size_t op_p = 0, len_p = 0;
    for (u64 r = 0; r < st.num_recs; ++r) {
        u64 rlen = 0;
        while (op_p < st.ops.size()) {
            u8 op = st.ops[op_p++];
            if (op == OP_END_REC) break;
            ++num_ops;
            u64 mlen = get_vint(st.lens.data(), st.lens.size(), len_p);
            rlen += mlen;
            if (op == OP_LIT)
                lit_bases += mlen;
            else if (op == OP_TANDEM) {
                tandem_bases += mlen;
                ++tandem_ops;
            } else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP)
                fwd_bases += mlen;
            else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                rc_bases += mlen;
                ++inv_ops;
            }
        }
        total_bases += rlen;
        if (rlen < min_len) min_len = rlen;
        if (rlen > max_len) max_len = rlen;
    }
    if (st.num_recs == 0) min_len = 0;

    u64 ts_cnt = 0, tv_cnt = 0;
    for (u8 a : st.snp_alts) {
        if (a == 0)
            ++ts_cnt;
        else
            ++tv_cnt;
    }
    double tstv = (tv_cnt > 0) ? (static_cast<double>(ts_cnt) / static_cast<double>(tv_cnt)) : 0.0;
    double copy_frac =
        (total_bases > 0) ? (static_cast<double>(fwd_bases + rc_bases) / static_cast<double>(total_bases)) : 0.0;
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);

    gnc_printf("{\"archive_mode\":\"%s\",\"zero_bma_decode\":true,"
               "\"archive_bytes\":%zu,\"num_files\":%zu,\"num_records\":%llu,\"total_bases\":%llu,"
               "\"min_rec_len\":%llu,\"max_rec_len\":%llu,\"num_ops\":%llu,"
               "\"literal_bases\":%llu,\"copy_fwd_bases\":%llu,\"inversion_rc_bases\":%llu,"
               "\"inversion_ops\":%llu,\"tandem_bases\":%llu,\"tandem_ops\":%llu,\"copy_fraction\":%.6f,"
               "\"total_snps\":%llu,\"transitions\":%llu,\"transversions\":%llu,\"ts_tv_ratio\":%.4f,"
               "\"elapsed_ms\":%.4f}\n",
               (av.top_mode == 3 ? "full_fasta_synteny_dag" : "synteny_dag"), buf.size(), av.file_names.size(),
               static_cast<unsigned long long>(st.num_recs), static_cast<unsigned long long>(total_bases),
               static_cast<unsigned long long>(min_len), static_cast<unsigned long long>(max_len),
               static_cast<unsigned long long>(num_ops), static_cast<unsigned long long>(lit_bases),
               static_cast<unsigned long long>(fwd_bases), static_cast<unsigned long long>(rc_bases),
               static_cast<unsigned long long>(inv_ops), static_cast<unsigned long long>(tandem_bases),
               static_cast<unsigned long long>(tandem_ops), copy_frac, static_cast<unsigned long long>(st.total_snps),
               static_cast<unsigned long long>(ts_cnt), static_cast<unsigned long long>(tv_cnt), tstv, ms);
}

void compute_zero_decode_distance_matrix(const ArchiveView& av, size_t& M, std::vector<u64>& dist, std::string& dist_mode,
                                         u64* called, size_t* backbone, PairwiseAnchorMetrics* pw_out,
                                         bool common_only = false);

static void write_pair_coverage(const ArchiveView& av, const PairwiseAnchorMetrics& pw, size_t M) {
    if (pair_coverage_path.empty()) return;
    auto names = resolve_sample_names(av, M);
    std::ofstream out(pair_coverage_path);
    if (!out) throw std::runtime_error("cannot open pair coverage output");
    out << "sample_i\tsample_j\tcallable_bp\tfrac_i\tfrac_j\tdefined\n";
    for (size_t i = 0; i < M; ++i)
        for (size_t j = i + 1; j < M; ++j) {
            u64 c = pw.callable_bp[i * M + j];
            out << names[i] << '\t' << names[j] << '\t' << c << '\t';
            if (pw.record_lengths[i])
                out << static_cast<double>(c) / pw.record_lengths[i];
            else
                out << "NA";
            out << '\t';
            if (pw.record_lengths[j])
                out << static_cast<double>(c) / pw.record_lengths[j];
            else
                out << "NA";
            out << '\t' << static_cast<int>(pw.defined[i * M + j]) << '\n';
        }
}

void cmd_dist(const std::string& arc_path, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    size_t M = 0;
    std::vector<u64> dist;
    std::string dist_mode;
    u64 callable = 0;
    size_t backbone = 0;
    PairwiseAnchorMetrics pw;
    compute_zero_decode_distance_matrix(av, M, dist, dist_mode, &callable, &backbone, &pw);
    write_pair_coverage(av, pw, M);

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);

    if (!out_path.empty()) {
        auto s_names = resolve_sample_names(av, M);
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open dist output: " + out_path);
        fout << "sample";
        for (size_t j = 0; j < M; ++j) fout << "\t" << s_names[j];
        fout << "\n";
        for (size_t i = 0; i < M; ++i) {
            fout << s_names[i];
            for (size_t j = 0; j < M; ++j) {
                if (i == j && pw.defined[i * M + j])
                    fout << "\t0";
                else if (!pw.defined[i * M + j])
                    fout << "\tNA";
                else
                    fout << "\t" << dist[i * M + j];
            }
            fout << "\n";
        }
    }

    u64 max_d = 0;
    double mean_d = 0.0, sum_cf = 0.0;
    u64 pairs = 0, valid_pairs = 0, low_cov_pairs = 0;
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = i + 1; j < M; ++j) {
            ++pairs;
            sum_cf += pw.callable_frac[i * M + j];
            if (pw.defined[i * M + j]) {
                u64 d = dist[i * M + j];
                if (d > max_d) max_d = d;
                mean_d += static_cast<double>(d);
                ++valid_pairs;
            } else if (pw.callable_bp[i * M + j] > 0) {
                ++low_cov_pairs;
            }
        }
    }
    if (valid_pairs > 0) mean_d /= static_cast<double>(valid_pairs);
    double mean_cf = (pairs > 0) ? (sum_cf / static_cast<double>(pairs)) : 0.0;

    std::cout << "{\"dist_mode\":\"" << dist_mode << "\",\"scope\":\"" << analytics_scope(av) << "\",\"alignment_status\":\""
              << alignment_status_name(av) << "\",\"missing_policy\":\"" << missing_policy_name()
              << "\",\"num_samples\":" << M << ",\"pairs\":" << pairs << ",\"backbone_len\":" << backbone
              << ",\"callable_bp\":" << callable << ",\"valid_pairs\":" << valid_pairs
              << ",\"low_coverage_pairs\":" << low_cov_pairs << ",\"min_callable_frac\":" << min_callable_frac
              << ",\"mean_callable_frac\":" << optional_number(mean_cf, pairs > 0, 6)
              << ",\"mean_distance\":" << optional_number(mean_d, valid_pairs > 0, 4)
              << ",\"max_distance\":" << (valid_pairs > 0 ? std::to_string(max_d) : "null") << ",\"elapsed_ms\":" << ms
              << "}\n";
}

std::vector<u8> compress_bgzf_buffer(const u8* data, size_t len) {
    constexpr size_t MAX_BLK = 65280u;
    std::vector<u8> out;
    out.reserve(len / 3 + 256);

    auto append_block = [&](const u8* blk, size_t blen) {
        u8 cbuf[65536];
        z_stream zs{};
        if (deflateInit2(&zs, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK) {
            throw std::runtime_error("BGZF deflateInit2 failed");
        }
        zs.next_in = const_cast<Bytef*>(blk);
        zs.avail_in = static_cast<uInt>(blen);
        zs.next_out = cbuf;
        zs.avail_out = sizeof(cbuf);
        int rc = deflate(&zs, Z_FINISH);
        size_t clen = static_cast<size_t>(zs.total_out);
        deflateEnd(&zs);
        if (rc != Z_STREAM_END) throw std::runtime_error("BGZF deflate failed");

        const size_t total_sz = 18u + clen + 8u;
        const u16 bsize = static_cast<u16>(total_sz - 1u);
        u8 hdr[18] = {0x1fu,
                      0x8bu,
                      0x08u,
                      0x04u, // ID1, ID2, CM=deflate, FLG=FEXTRA
                      0x00u,
                      0x00u,
                      0x00u,
                      0x00u, // MTIME
                      0x00u,
                      0xffu, // XFL, OS=unknown
                      0x06u,
                      0x00u, // XLEN=6
                      0x42u,
                      0x43u,
                      0x02u,
                      0x00u, // SI1='B', SI2='C', SLEN=2
                      static_cast<u8>(bsize & 0xffu),
                      static_cast<u8>((bsize >> 8) & 0xffu)};
        out.insert(out.end(), hdr, hdr + 18);
        out.insert(out.end(), cbuf, cbuf + clen);
        u32 crc = static_cast<u32>(::crc32(0L, Z_NULL, 0));
        if (blen > 0) crc = static_cast<u32>(::crc32(crc, blk, static_cast<uInt>(blen)));
        u32 isize = static_cast<u32>(blen);
        for (int k = 0; k < 4; ++k) out.push_back(static_cast<u8>((crc >> (8 * k)) & 0xffu));
        for (int k = 0; k < 4; ++k) out.push_back(static_cast<u8>((isize >> (8 * k)) & 0xffu));
    };

    size_t off = 0;
    while (off < len) {
        size_t n = std::min<size_t>(MAX_BLK, len - off);
        append_block(data + off, n);
        off += n;
    }
    static const u8 BGZF_EOF[28] = {0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
                                    0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00};
    out.insert(out.end(), BGZF_EOF, BGZF_EOF + 28);
    return out;
}

static bool has_gz_suffix(const std::string& p) {
    return (p.size() >= 3 && p.compare(p.size() - 3, 3, ".gz") == 0) ||
           (p.size() >= 4 && p.compare(p.size() - 4, 4, ".bgz") == 0);
}

struct SvEvent {
    u32 pos;     // 0-based anchor pos on ref0
    u32 end_pos; // 1-based VCF END
    i64 svlen;   // negative for DEL, positive for INS/INV
    u8 svtype;   // 0=DEL, 1=INS, 2=INV
    std::vector<u32> carriers;
};

using RootCalls = std::unordered_map<u32, std::vector<std::pair<u32, u8>>>;

// Resolve only requested root symbols. Traverse the first record's
// instructions as well to advance the delta predictors for later records.
static StructuralRows extract_mode1_ref0_snps(const ArchiveView& av, size_t& M, RootCalls& ref_calls,
                                              std::vector<SvEvent>* events = nullptr) {
    ref_calls.clear();
    auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
    M = static_cast<size_t>(st.num_recs);
    StructuralRows root(st, 1);
    const auto ref0 = root.root_view();
    size_t op_p = 0, len_p = 0, off_p = 0, sc_p = 0, sg_p = 0, sa_p = 0, tp_p = 0;
    i64 exp_fwd = 0, exp_rc = 0;

    auto read_snps = [&](size_t length, auto visit) {
        const u64 count = get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
        if (count > length) throw std::runtime_error("snp count exceeds copy len");
        size_t pos = 0;
        for (u64 k = 0; k < count; ++k) {
            if (sg_p >= st.snp_gaps_u32.size() || sa_p >= st.snp_alts.size()) throw std::runtime_error("snp stream underrun");
            const u32 gap = st.snp_gaps_u32[sg_p++];
            if (gap >= length - pos) throw std::runtime_error("snp pos out of bounds");
            pos += gap;
            const u8 alt = st.snp_alts[sa_p++];
            if (alt >= 3u) throw std::runtime_error("invalid snp alt");
            visit(pos, alt);
            ++pos;
        }
    };
    std::unordered_map<u64, size_t> sv_index;
    auto add_sv = [&](u32 pos0, u32 end1, i64 svlen, u8 svtype, u32 rec) {
        if (!ref0.size()) return;
        if (pos0 >= ref0.size()) pos0 = static_cast<u32>(ref0.size() - 1);
        u64 key =
            (static_cast<u64>(pos0) << 34) ^ (static_cast<u64>(svtype) << 32) ^ static_cast<u64>(static_cast<u32>(end1));
        auto it = sv_index.find(key);
        if (it == sv_index.end()) {
            sv_index[key] = events->size();
            events->push_back({pos0, end1, svlen, svtype, {rec}});
        } else {
            auto& cv = (*events)[it->second].carriers;
            if (cv.empty() || cv.back() != rec) cv.push_back(rec);
        }
    };

    for (size_t r = 0; r < M; ++r) {
        const bool include_sv = r && events;
        bool have_prev_ref_fwd = false;
        size_t prev_ref_end = 0;
        size_t pending_ins = 0;
        while (op_p < st.ops.size()) {
            u8 op = st.ops[op_p++];
            if (op == OP_END_REC) break;
            size_t mlen = static_cast<size_t>(get_vint(st.lens.data(), st.lens.size(), len_p));
            if (op == OP_LIT) {
                if (include_sv && have_prev_ref_fwd) pending_ins += mlen;
            } else if (op == OP_TANDEM) {
                (void)get_vint(st.tandem_p.data(), st.tandem_p.size(), tp_p);
                if (include_sv && have_prev_ref_fwd) pending_ins += mlen;
            } else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                i64 abs_off = exp_fwd + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                if (include_sv && abs_off >= 0 && static_cast<size_t>(abs_off) <= ref0.size()) {
                    size_t cur_off = static_cast<size_t>(abs_off);
                    if (have_prev_ref_fwd) {
                        i64 ref_gap = static_cast<i64>(cur_off) - static_cast<i64>(prev_ref_end);
                        if (ref_gap >= -64 && ref_gap <= 1000000) {
                            i64 net_delta = static_cast<i64>(pending_ins) - ref_gap;
                            u32 anc = (prev_ref_end > 0) ? static_cast<u32>(prev_ref_end - 1) : 0u;
                            if (net_delta > 0 && pending_ins <= 1000000u) {
                                add_sv(anc, anc + 1, net_delta, 1, static_cast<u32>(r));
                            } else if (net_delta < 0) {
                                u32 end1 = (cur_off > anc) ? static_cast<u32>(cur_off) : (anc + 1);
                                add_sv(anc, end1, net_delta, 0, static_cast<u32>(r));
                            }
                        }
                    }
                    if (cur_off + mlen <= ref0.size()) {
                        have_prev_ref_fwd = true;
                        prev_ref_end = cur_off + mlen;
                    } else {
                        have_prev_ref_fwd = false;
                    }
                    pending_ins = 0;
                } else if (include_sv) {
                    have_prev_ref_fwd = false;
                    pending_ins = 0;
                }
                if (op == OP_COPY_FWD_SNP) {
                    read_snps(mlen, [&](size_t sp_pos, u8 alt_code) {
                        if (!r) return;
                        if (abs_off >= 0 && static_cast<size_t>(abs_off) <= ref0.size() &&
                            sp_pos < ref0.size() - static_cast<size_t>(abs_off)) {
                            size_t rpos = static_cast<size_t>(abs_off) + sp_pos;
                            u8 rbi = TBL.b2i[static_cast<u8>(ref0[rpos])];
                            if (rbi < 4) {
                                ref_calls[static_cast<u32>(rpos)].push_back(
                                    {static_cast<u32>(r), TBL.alt_dec[rbi][alt_code]});
                            }
                        }
                    });
                }
                exp_fwd = abs_off + static_cast<i64>(mlen);
            } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                i64 rc_end = exp_rc + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                i64 abs_off = rc_end - static_cast<i64>(mlen);
                if (include_sv && mlen >= 50 && abs_off >= 0 && rc_end > 0 && static_cast<size_t>(rc_end) <= ref0.size()) {
                    add_sv(static_cast<u32>(abs_off), static_cast<u32>(rc_end), static_cast<i64>(mlen), 2,
                           static_cast<u32>(r));
                }
                if (include_sv) {
                    have_prev_ref_fwd = false;
                    pending_ins = 0;
                }
                if (op == OP_COPY_RC_SNP) {
                    read_snps(mlen, [&](size_t sp_pos, u8 alt_code) {
                        if (!r) return;
                        if (rc_end > 0 && static_cast<size_t>(rc_end) <= ref0.size() &&
                            sp_pos < static_cast<size_t>(rc_end)) {
                            size_t rpos = static_cast<size_t>(rc_end) - 1 - sp_pos;
                            u8 rc_ref = TBL.comp_ascii[static_cast<u8>(ref0[rpos])];
                            u8 rbi = TBL.b2i[rc_ref];
                            if (rbi < 4) {
                                u8 rc_alt = TBL.alt_dec[rbi][alt_code];
                                u8 fwd_alt = TBL.comp_ascii[rc_alt];
                                ref_calls[static_cast<u32>(rpos)].push_back({static_cast<u32>(r), fwd_alt});
                            }
                        }
                    });
                }
                exp_rc = abs_off;
            }
        }
    }
    return root;
}

void cmd_vcf(const std::string& arc_path, const std::string& chrom, const std::string& out_path, bool include_sv = false,
             const std::string& samples_csv = "", bool force_bgzf = false) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);
    if (!direct_symbols(av)) require_decode("structural literal decoding");

    const bool use_bgzf = force_bgzf || has_gz_suffix(out_path);
    std::ostringstream vcf_buf;
    std::ofstream fout_file;
    std::ostream* os = &std::cout;
    if (use_bgzf) {
        os = &vcf_buf;
    } else if (!out_path.empty()) {
        fout_file.open(out_path, std::ios::binary);
        if (!fout_file) throw std::runtime_error("Cannot open VCF output: " + out_path);
        os = &fout_file;
    }

    size_t M = 0;
    size_t n_variants = 0;
    size_t n_svs = 0;
    std::string vcf_mode;

    auto resolve_selected = [&](const std::vector<std::string>& all_names, size_t total_m) -> std::vector<size_t> {
        std::vector<size_t> sel;
        if (samples_csv.empty()) {
            sel.resize(total_m);
            for (size_t i = 0; i < total_m; ++i) sel[i] = i;
            return sel;
        }
        std::stringstream ss(samples_csv);
        std::string tok;
        std::vector<u8> seen(total_m, 0);
        while (std::getline(ss, tok, ',')) {
            if (tok.empty()) continue;
            size_t idx = resolve_single_sample_token(tok, all_names, av, total_m);
            if (!seen[idx]) {
                seen[idx] = 1;
                sel.push_back(idx);
            }
        }
        if (sel.empty()) throw std::runtime_error("--samples selected 0 samples");
        return sel;
    };

    auto write_snp = [&](u32 p, char ref, const std::vector<u8>& alt_bases, const std::vector<u8>& gt,
                         const std::vector<size_t>& sel) {
        const size_t n_sel = sel.size();
        std::vector<u32> alt_counts(alt_bases.size(), 0);
        bool any_alt = false;
        for (size_t s : sel) {
            if (gt[s] > 0) {
                alt_counts[gt[s] - 1]++;
                any_alt = true;
            }
        }
        if (!any_alt) return;
        ++n_variants;
        (*os) << chrom << "\t" << (p + 1) << "\t.\t" << ref << "\t";
        for (size_t k = 0; k < alt_bases.size(); ++k) {
            if (k) (*os) << ",";
            (*os) << static_cast<char>(alt_bases[k]);
        }
        (*os) << "\t.\tPASS\tAC=";
        for (size_t k = 0; k < alt_counts.size(); ++k) {
            if (k) (*os) << ",";
            (*os) << alt_counts[k];
        }
        (*os) << ";AN=" << n_sel << ";AF=";
        for (size_t k = 0; k < alt_counts.size(); ++k) {
            if (k) (*os) << ",";
            char fbuf[32];
            std::snprintf(fbuf, sizeof(fbuf), "%.6f", static_cast<double>(alt_counts[k]) / static_cast<double>(n_sel));
            (*os) << fbuf;
        }
        (*os) << "\tGT";
        for (size_t s : sel) (*os) << "\t" << static_cast<unsigned>(gt[s]);
        (*os) << "\n";
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "vcf");
        vcf_mode = "aligned_carrier_panel_exact";
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        M = ap.m;

        const PanelSites sites(ap);

        auto s_names = resolve_sample_names(av, M);
        auto sel = resolve_selected(s_names, M);
        const size_t n_sel = sel.size();
        (*os) << "##fileformat=VCFv4.2\n"
              << "##source=GNC_compressed_domain_vcf\n"
              << "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">\n"
              << "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles\">\n"
              << "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
              << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Haploid genotype\">\n"
              << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        for (size_t s : sel) (*os) << "\t" << s_names[s];
        (*os) << "\n";

        std::vector<u8> gt(M, 0);
        for (u32 p : sites.positions) {
            const auto& entries = sites.entries.at(p);
            std::vector<u8> alt_bases;
            std::fill(gt.begin(), gt.end(), 0);
            for (const auto& [ch, gi] : entries) {
                auto it = std::find(alt_bases.begin(), alt_bases.end(), ch);
                u8 aidx = 0;
                if (it == alt_bases.end()) {
                    alt_bases.push_back(ch);
                    aidx = static_cast<u8>(alt_bases.size());
                } else {
                    aidx = static_cast<u8>(it - alt_bases.begin() + 1);
                }
                for (u32 s : ap.groups[gi].carriers) gt[s] = aidx;
            }
            write_snp(p, ap.root[p], alt_bases, gt, sel);
        }
        M = n_sel;
    } else {
        vcf_mode = include_sv ? "synteny_dag_ref0_snp_and_sv" : "synteny_dag_ref0_anchored";
        RootCalls ref_calls;
        std::vector<SvEvent> sv_events;
        auto root = extract_mode1_ref0_snps(av, M, ref_calls, include_sv ? &sv_events : nullptr);
        auto ref0 = root.root_view();

        // Merge SNP positions and SV events into unified 1-based coordinate order
        struct EmitItem {
            u32 pos;
            u8 kind;
            size_t idx;
        }; // kind 0=SNP, 1=SV
        std::vector<EmitItem> items;
        items.reserve(ref_calls.size() + sv_events.size());
        for (const auto& kv : ref_calls) items.push_back({kv.first, 0, 0});
        for (size_t i = 0; i < sv_events.size(); ++i) items.push_back({sv_events[i].pos, 1, i});
        std::sort(items.begin(), items.end(), [](const EmitItem& a, const EmitItem& b) {
            if (a.pos != b.pos) return a.pos < b.pos;
            if (a.kind != b.kind) return a.kind < b.kind;
            return a.idx < b.idx;
        });

        auto s_names = resolve_sample_names(av, M);
        auto sel = resolve_selected(s_names, M);
        const size_t n_sel = sel.size();
        (*os) << "##fileformat=VCFv4.2\n"
              << "##source=GNC_synteny_dag_ref0_vcf\n"
              << "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in ref0-anchored copies\">\n"
              << "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total records\">\n"
              << "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n";
        if (include_sv) {
            (*os) << "##ALT=<ID=DEL,Description=\"Deletion\">\n"
                  << "##ALT=<ID=INS,Description=\"Insertion\">\n"
                  << "##ALT=<ID=INV,Description=\"Inversion\">\n"
                  << "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n"
                  << "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Difference in length between REF and ALT "
                     "alleles\">\n"
                  << "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this "
                     "record\">\n";
        }
        (*os) << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Haploid genotype\">\n"
              << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        for (size_t s : sel) (*os) << "\t" << s_names[s];
        (*os) << "\n";

        std::vector<u8> gt(M, 0);
        for (const auto& itm : items) {
            if (itm.kind == 0) {
                u32 p = itm.pos;
                const auto& calls = ref_calls[p];
                std::vector<u8> alt_bases;
                std::fill(gt.begin(), gt.end(), 0);
                for (const auto& [ridx, ch] : calls) {
                    if (ch == static_cast<u8>(ref0[p])) continue;
                    auto it = std::find(alt_bases.begin(), alt_bases.end(), ch);
                    u8 aidx = 0;
                    if (it == alt_bases.end()) {
                        alt_bases.push_back(ch);
                        aidx = static_cast<u8>(alt_bases.size());
                    } else {
                        aidx = static_cast<u8>(it - alt_bases.begin() + 1);
                    }
                    if (gt[ridx] == 0) gt[ridx] = aidx;
                }
                write_snp(p, ref0[p], alt_bases, gt, sel);
            } else {
                const auto& sv = sv_events[itm.idx];
                std::fill(gt.begin(), gt.end(), 0);
                for (u32 c : sv.carriers)
                    if (c < M) gt[c] = 1;
                u32 ac = 0;
                for (size_t s : sel)
                    if (gt[s] == 1) ++ac;
                if (ac == 0) continue;
                ++n_variants;
                ++n_svs;
                const char* stype = (sv.svtype == 0) ? "DEL" : (sv.svtype == 1 ? "INS" : "INV");
                char fbuf[32];
                std::snprintf(fbuf, sizeof(fbuf), "%.6f", static_cast<double>(ac) / static_cast<double>(n_sel));
                (*os) << chrom << "\t" << (sv.pos + 1) << "\t.\t" << ref0[sv.pos] << "\t<" << stype << ">\t.\tPASS\t"
                      << "SVTYPE=" << stype << ";END=" << sv.end_pos << ";SVLEN=" << sv.svlen << ";AC=" << ac
                      << ";AN=" << n_sel << ";AF=" << fbuf << "\tGT";
                for (size_t s : sel) (*os) << "\t" << static_cast<unsigned>(gt[s]);
                (*os) << "\n";
            }
        }
        M = n_sel;
    }

    if (use_bgzf) {
        std::string txt = vcf_buf.str();
        auto bgz = compress_bgzf_buffer(reinterpret_cast<const u8*>(txt.data()), txt.size());
        write_file_atomic(out_path.empty() ? "-" : out_path, bgz.data(), bgz.size());
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        gnc_printf("{\"vcf_mode\":\"%s\",\"num_samples\":%zu,\"num_variants\":%zu,\"num_svs\":%zu,\"bgzf\":%s,\"elapsed_ms\":"
                   "%.4f}\n",
                   vcf_mode.c_str(), M, n_variants, n_svs, use_bgzf ? "true" : "false", ms);
    }
}
