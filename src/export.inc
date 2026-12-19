struct Sha256 {
    u32 h[8] = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au, 0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
    u8 block[64]{};
    size_t blen = 0;
    u64 total_bits = 0;

    static inline u32 rotr(u32 x, unsigned n) { return (x >> n) | (x << (32 - n)); }

    void compress(const u8 b[64]) {
        static constexpr u32 K[64] = {
            0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
            0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
            0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
            0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
            0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
            0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
            0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
            0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u};
        u32 w[64];
        for (int i = 0; i < 16; ++i) {
            w[i] = (static_cast<u32>(b[4 * i]) << 24) | (static_cast<u32>(b[4 * i + 1]) << 16) |
                   (static_cast<u32>(b[4 * i + 2]) << 8) | static_cast<u32>(b[4 * i + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            u32 s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            u32 s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        u32 a = h[0], b0 = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
        for (int i = 0; i < 64; ++i) {
            u32 S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            u32 ch = (e & f) ^ ((~e) & g);
            u32 t1 = hh + S1 + ch + K[i] + w[i];
            u32 S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            u32 maj = (a & b0) ^ (a & c) ^ (b0 & c);
            u32 t2 = S0 + maj;
            hh = g;
            g = f;
            f = e;
            e = d + t1;
            d = c;
            c = b0;
            b0 = a;
            a = t1 + t2;
        }
        h[0] += a;
        h[1] += b0;
        h[2] += c;
        h[3] += d;
        h[4] += e;
        h[5] += f;
        h[6] += g;
        h[7] += hh;
    }

    void update(const u8* data, size_t len) {
        total_bits += static_cast<u64>(len) * 8ull;
        size_t i = 0;
        if (blen > 0) {
            size_t take = std::min(64 - blen, len);
            std::memcpy(block + blen, data, take);
            blen += take;
            i += take;
            if (blen == 64) {
                compress(block);
                blen = 0;
            }
        }
        while (i + 64 <= len) {
            compress(data + i);
            i += 64;
        }
        if (i < len) {
            std::memcpy(block, data + i, len - i);
            blen = len - i;
        }
    }

    std::string hex_digest() {
        u64 tb = total_bits;
        u8 pad = 0x80;
        update(&pad, 1);
        u8 zero = 0;
        while (blen != 56) update(&zero, 1);
        u8 len_b[8];
        for (int i = 0; i < 8; ++i) len_b[i] = static_cast<u8>((tb >> (56 - 8 * i)) & 0xFFu);
        update(len_b, 8);
        static const char hx[] = "0123456789abcdef";
        std::string out(64, '0');
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                out[static_cast<size_t>(i * 8 + j)] = hx[(h[i] >> (28 - 4 * j)) & 0xFu];
            }
        }
        return out;
    }
};

void cmd_verify(const std::string& arc_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path, true);
    std::vector<std::vector<u8>> lc;
    auto seqs = decode_gnc(av.core_ptr, av.core_len, av.top_mode == 3 ? &lc : nullptr);
    Sha256 sha;
    u64 total_bases = 0;
    for (const auto& s : seqs) {
        total_bases += s.size();
        if (!s.empty()) sha.update(reinterpret_cast<const u8*>(s.data()), s.size());
        u8 sep = '\n';
        sha.update(&sep, 1);
    }
    std::string digest = sha.hex_digest();
    std::string native_digest = "null";
    if (av.top_mode == 3) {
        validate_native_records(av.native_files, seqs, lc);
        Sha256 native;
        auto frame = [&](u64 n) {
            u8 bytes[8];
            for (unsigned j = 0; j < 8; ++j) bytes[j] = static_cast<u8>(n >> (8 * j));
            native.update(bytes, 8);
        };
        frame(av.native_files.size());
        size_t rec = 0;
        for (const auto& f : av.native_files) {
            frame(f.name.size());
            native.update(reinterpret_cast<const u8*>(f.name.data()), f.name.size());
            u64 size = 0;
            for (const auto& r : f.records) {
                size += r.header.size();
                for (const auto& run : r.runs) size += static_cast<u64>(run.cnt) * (run.len + static_cast<u64>(run.nl));
            }
            frame(size);
            replay_native_file(f, seqs, rec,
                               [&](const char* data, size_t n) { native.update(reinterpret_cast<const u8*>(data), n); });
        }
        native_digest = "\"" + native.hex_digest() + "\"";
    }
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    const char* mname = av.core_mode == 2 ? panel_mode_name(av) : av.top_mode == 3 ? "full_fasta_synteny_dag" : "synteny_dag";
    gnc_printf(
        "{\"valid\":true,\"format_version\":\"%u.%u\",\"container_type\":\"%s\","
        "\"crc32_verified\":%s,\"num_extensions\":%zu,"
        "\"archive_mode\":\"%s\",\"alignment_status\":\"%s\",\"archive_bytes\":%zu,"
        "\"num_files\":%zu,\"num_records\":%zu,\"total_bases\":%llu,"
        "\"content_sha256\":\"%s\",\"native_metadata_verified\":%s,\"native_content_sha256\":%s,\"elapsed_ms\":%.4f}\n",
        static_cast<unsigned>(av.container.format_major), static_cast<unsigned>(av.container.format_minor),
        av.container.is_versioned ? "v1_container" : "legacy_raw", av.container.crc32_verified ? "true" : "false",
        av.container.num_extensions, mname, alignment_status_name(av), buf.size(), av.file_names.size(), seqs.size(),
        static_cast<unsigned long long>(total_bases), digest.c_str(), av.top_mode == 3 ? "true" : "false",
        native_digest.c_str(), ms);
}

void cmd_append(const std::string& arc_path, const std::string& new_fa_path, const std::string& out_path,
                const GncOptions& opt) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path, true);
    auto prev_seqs = decode_gnc(av.core_ptr, av.core_len);
    FastaData add_fd = read_fasta(new_fa_path);

    FastaData merged;
    merged.seqs.reserve(prev_seqs.size() + add_fd.seqs.size());
    for (auto& s : prev_seqs) {
        merged.total_bases += s.size();
        merged.seqs.push_back(std::move(s));
    }
    size_t prev_cnt = merged.seqs.size();
    for (auto& s : add_fd.seqs) {
        merged.total_bases += s.size();
        merged.seqs.push_back(std::move(s));
    }

    if (av.container.is_aligned_trusted && !opt.aligned_contract)
        std::cerr << "Note: append without --aligned does not assert alignment of new records; trust is not inherited.\n";
    auto out_arc = encode_gnc(merged, opt);
    write_file_atomic(out_path, out_arc.data(), out_arc.size());
    if (out_path == "-") return;

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"prev_records\":%zu,\"added_records\":%zu,\"total_records\":%zu,"
               "\"total_bases\":%zu,\"archive_bytes\":%zu,\"elapsed_ms\":%.4f}\n",
               prev_cnt, add_fd.seqs.size(), merged.seqs.size(), merged.total_bases, out_arc.size(), ms);
}

void cmd_paf(const std::string& arc_path, size_t min_len, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    require_aligned_contract(av, "paf");
    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    size_t n_blocks = 0;
    u64 aligned_bp = 0;
    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        auto names = resolve_sample_names(av, ap.m);
        std::vector<u64> diffs(ap.m, 0);
        for (const auto& grp : ap.groups) {
            u64 w = grp.items.size();
            for (u32 c : grp.carriers) diffs[c] += w;
        }
        for (size_t r = 1; r < ap.m; ++r) {
            if (ap.n < min_len) continue;
            u64 nm = diffs[r];
            u64 matches = (ap.n >= nm) ? (ap.n - nm) : 0;
            (*os) << names[r] << "\t" << ap.n << "\t0\t" << ap.n << "\t+\t" << names[0] << "\t" << ap.n << "\t0\t" << ap.n
                  << "\t" << matches << "\t" << ap.n << "\t255\tNM:i:" << nm << "\tga:Z:" << alignment_status_name(av)
                  << "\n";
            ++n_blocks;
            aligned_bp += ap.n;
        }
    } else {
        auto st = load_mode1_lite(av.core_ptr, av.core_len, true, false, false, false);
        size_t M = static_cast<size_t>(st.num_recs);
        auto names = resolve_sample_names(av, M);
        // First pass: exact record lengths (zero BMA decode)
        std::vector<u64> rlens(M, 0);
        {
            size_t op_p = 0, len_p = 0;
            for (size_t r = 0; r < M; ++r) {
                while (op_p < st.ops.size()) {
                    u8 op = st.ops[op_p++];
                    if (op == OP_END_REC) break;
                    rlens[r] += get_vint(st.lens.data(), st.lens.size(), len_p);
                }
            }
        }
        // Recreate decoder arena membership, including partially admitted root chunks.
        std::vector<u64> arena_starts, arena_ends, arena_local;
        std::vector<size_t> arena_rec;
        u64 arena_cur = 0;
        auto admit = [&](size_t r, u64 local, u64 n) {
            if (!n || arena_cur > st.max_arena || n > st.max_arena - arena_cur) return;
            if (!arena_rec.empty() && arena_rec.back() == r &&
                arena_local.back() + arena_ends.back() - arena_starts.back() == local) {
                arena_ends.back() += n;
            } else {
                arena_starts.push_back(arena_cur);
                arena_ends.push_back(arena_cur + n);
                arena_rec.push_back(r);
                arena_local.push_back(local);
            }
            arena_cur += n;
        };
        size_t root_op = 0, root_len = 0;
        u64 local = 0;
        while (root_op < st.ops.size() && st.ops[root_op++] != OP_END_REC) {
            u64 n = get_vint(st.lens.data(), st.lens.size(), root_len);
            admit(0, local, n);
            local += n;
        }
        for (size_t r = 1; r < M; ++r) admit(r, 0, rlens[r]);
        auto locate_target = [&](u64 off, u64 len, size_t& trec, u64& tstart, u64& tend) -> bool {
            auto it = std::upper_bound(arena_starts.begin(), arena_starts.end(), off);
            if (it == arena_starts.begin()) return false;
            size_t idx = static_cast<size_t>((it - arena_starts.begin()) - 1);
            if (off > arena_ends[idx] || len > arena_ends[idx] - off) return false;
            trec = arena_rec[idx];
            tstart = arena_local[idx] + off - arena_starts[idx];
            tend = tstart + len;
            return true;
        };

        size_t op_p = 0, len_p = 0, off_p = 0, sc_p = 0;
        i64 exp_fwd = 0, exp_rc = 0;
        for (size_t r = 0; r < M; ++r) {
            u64 qpos = 0;
            while (op_p < st.ops.size()) {
                u8 op = st.ops[op_p++];
                if (op == OP_END_REC) break;
                u64 mlen = get_vint(st.lens.data(), st.lens.size(), len_p);
                if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                    i64 abs_off = exp_fwd + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                    u64 nm = (op == OP_COPY_FWD_SNP) ? get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p) : 0;
                    if (r > 0 && mlen >= min_len && abs_off >= 0) {
                        size_t trec = 0;
                        u64 ts = 0, te = 0;
                        if (locate_target(static_cast<u64>(abs_off), mlen, trec, ts, te)) {
                            u64 matches = (mlen >= nm) ? (mlen - nm) : 0;
                            (*os) << names[r] << "\t" << rlens[r] << "\t" << qpos << "\t" << (qpos + mlen) << "\t+\t"
                                  << names[trec] << "\t" << rlens[trec] << "\t" << ts << "\t" << te << "\t" << matches << "\t"
                                  << mlen << "\t255\tNM:i:" << nm << "\n";
                            ++n_blocks;
                            aligned_bp += mlen;
                        }
                    }
                    exp_fwd = abs_off + static_cast<i64>(mlen);
                } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                    i64 rc_end = exp_rc + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                    i64 abs_off = rc_end - static_cast<i64>(mlen);
                    u64 nm = (op == OP_COPY_RC_SNP) ? get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p) : 0;
                    if (r > 0 && mlen >= min_len && abs_off >= 0) {
                        size_t trec = 0;
                        u64 ts = 0, te = 0;
                        if (locate_target(static_cast<u64>(abs_off), mlen, trec, ts, te)) {
                            u64 matches = (mlen >= nm) ? (mlen - nm) : 0;
                            (*os) << names[r] << "\t" << rlens[r] << "\t" << qpos << "\t" << (qpos + mlen) << "\t-\t"
                                  << names[trec] << "\t" << rlens[trec] << "\t" << ts << "\t" << te << "\t" << matches << "\t"
                                  << mlen << "\t255\tNM:i:" << nm << "\n";
                            ++n_blocks;
                            aligned_bp += mlen;
                        }
                    }
                    exp_rc = abs_off;
                }
                qpos += mlen;
            }
        }
    }
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\","
                   "\"paf_blocks\":%zu,\"aligned_bases\":%llu,\"min_len\":%zu,\"elapsed_ms\":%.4f}\n",
                   n_blocks, static_cast<unsigned long long>(aligned_bp), min_len, ms);
    }
}

void cmd_ani(const std::string& arc_path, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    size_t M = 0;
    std::vector<u64> dist;
    std::string dist_mode;
    size_t ref_len = 0;
    u64 called = 0;
    PairwiseAnchorMetrics pw;
    compute_zero_decode_distance_matrix(av, M, dist, dist_mode, &called, &ref_len, &pw);
    write_pair_coverage(av, pw, M);
    auto names = resolve_sample_names(av, M);
    auto calc_ani = [&](u64 d, u64 cbp) -> double {
        if (cbp == 0) return 0.0;
        double v = 100.0 * (1.0 - static_cast<double>(d) / static_cast<double>(cbp));
        return (v < 0.0) ? 0.0 : v;
    };

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open ANI output: " + out_path);
        fout << "sample";
        for (size_t j = 0; j < M; ++j) fout << "\t" << names[j];
        fout << "\n";
        for (size_t i = 0; i < M; ++i) {
            fout << names[i];
            for (size_t j = 0; j < M; ++j) {
                char fb[32];
                if (i == j && pw.callable_bp[i * M + j] > 0)
                    std::snprintf(fb, sizeof(fb), "\t100.0000");
                else if (i != j && pw.defined[i * M + j])
                    std::snprintf(fb, sizeof(fb), "\t%.4f", calc_ani(dist[i * M + j], pw.callable_bp[i * M + j]));
                else
                    std::snprintf(fb, sizeof(fb), "\tNA");
                fout << fb;
            }
            fout << "\n";
        }
    }

    double min_ani = 100.0, max_ani = 0.0, sum_ani = 0.0, sum_cf = 0.0;
    u64 pairs = 0, valid_pairs = 0, low_cov_pairs = 0, ge95 = 0;
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = i + 1; j < M; ++j) {
            ++pairs;
            sum_cf += pw.callable_frac[i * M + j];
            if (pw.defined[i * M + j]) {
                double a = calc_ani(dist[i * M + j], pw.callable_bp[i * M + j]);
                if (a < min_ani) min_ani = a;
                if (a > max_ani) max_ani = a;
                if (a >= 95.0) ++ge95;
                sum_ani += a;
                ++valid_pairs;
            } else if (pw.callable_bp[i * M + j] > 0) {
                ++low_cov_pairs;
            }
        }
    }
    double mean_ani = (valid_pairs > 0) ? (sum_ani / static_cast<double>(valid_pairs)) : 0.0;
    double mean_cf = (pairs > 0) ? (sum_cf / static_cast<double>(pairs)) : 0.0;
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\","
               "\"scope\":\"%s\",\"alignment_status\":\"%s\",\"missing_policy\":\"%s\","
               "\"num_samples\":%zu,\"backbone_len\":%zu,\"callable_bp\":%llu,\"pairs\":%llu,"
               "\"valid_pairs\":%llu,\"low_coverage_pairs\":%llu,\"min_callable_frac\":%.4f,\"mean_callable_frac\":%s,"
               "\"min_ani_pct\":%s,\"mean_ani_pct\":%s,\"max_ani_pct\":%s,"
               "\"pairs_ge_95pct\":%llu,\"elapsed_ms\":%.4f}\n",
               analytics_scope(av), alignment_status_name(av), missing_policy_name(), M, ref_len,
               static_cast<unsigned long long>(called), static_cast<unsigned long long>(pairs),
               static_cast<unsigned long long>(valid_pairs), static_cast<unsigned long long>(low_cov_pairs),
               min_callable_frac, optional_number(mean_cf, pairs > 0, 6).c_str(),
               optional_number(min_ani, valid_pairs > 0, 4).c_str(), optional_number(mean_ani, valid_pairs > 0, 4).c_str(),
               optional_number(max_ani, valid_pairs > 0, 4).c_str(), static_cast<unsigned long long>(ge95), ms);
}

double fisher_exact_two_sided(u32 a, u32 b, u32 c, u32 d) {
    // 2x2 table: [[a, b], [c, d]] with fixed margins r1=a+b, r2=c+d, c1=a+c, n=a+b+c+d
    u32 r1 = a + b, r2 = c + d, c1 = a + c, n = r1 + r2;
    if (n == 0) return 1.0;
    auto log_choose = [](u32 nn, u32 kk) -> long double {
        if (kk > nn) return -1e300L;
        kk = std::min(kk, nn - kk);
        return std::lgamma(nn + 1.0L) - std::lgamma(kk + 1.0L) - std::lgamma(nn - kk + 1.0L);
    };
    long double denom = log_choose(n, c1);
    auto log_p = [&](u32 x) -> long double { return log_choose(r1, x) + log_choose(r2, c1 - x) - denom; };
    long double lp_obs = log_p(a);
    u32 lo = (c1 > r2) ? (c1 - r2) : 0u;
    u32 hi = std::min(r1, c1);
    long double psum = 0.0;
    for (u32 x = lo; x <= hi; ++x) {
        long double lpx = log_p(x);
        if (lpx <= lp_obs + 1e-12L) psum += std::exp(lpx);
    }
    return static_cast<double>(std::min(1.0L, psum));
}

void cmd_gwas(const std::string& arc_path, const std::string& cases_csv, const std::string& ctrls_csv,
              const std::string& meta_path, const std::string& meta_col, const std::string& case_val,
              const std::string& ctrl_val, double alpha, const std::string& out_path, bool nonref_only = false,
              bool selected_core = false) {
    if (!std::isfinite(alpha) || alpha <= 0 || alpha > 1) throw std::runtime_error("gwas --alpha must lie in (0,1]");
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);

    if (selected_core && av.core_mode != 2) throw std::runtime_error("--selected-core requires Mode 2");
    u64 called = 0;
    size_t M = 0, n_case = 0, n_ctrl = 0;
    struct GwasRow {
        u32 pos;
        std::string allele;
        u32 a, b, c, d;
        double odds_ratio;
        double pval;
        double qval;
    };
    std::vector<GwasRow> rows;

    auto init_pheno = [&](size_t num_m, std::vector<u8>& pheno) {
        auto names = resolve_sample_names(av, num_m);
        std::vector<u32> cs, ct;
        if (!meta_path.empty()) {
            if (meta_col.empty() || case_val.empty()) {
                throw std::runtime_error("gwas --meta requires --col and --case-val");
            }
            auto vals = load_metadata_column(meta_path, meta_col, names, av, num_m);
            for (size_t i = 0; i < num_m; ++i) {
                if (vals[i] == case_val)
                    cs.push_back(static_cast<u32>(i));
                else if (ctrl_val.empty() ? (!vals[i].empty()) : (vals[i] == ctrl_val))
                    ct.push_back(static_cast<u32>(i));
            }
            if (cs.empty() || ct.empty()) throw std::runtime_error("gwas --meta matched empty case or control group");
        } else {
            cs = parse_sample_set_csv(cases_csv, names, av, num_m, "--cases");
            ct = parse_sample_set_csv(ctrls_csv, names, av, num_m, "--controls");
        }
        pheno.assign(num_m, 0);
        for (u32 s : cs) pheno[s] = 1;
        for (u32 s : ct) {
            if (pheno[s] == 1) throw std::runtime_error("--cases and --controls must be disjoint");
            pheno[s] = 2;
        }
        n_case = cs.size();
        n_ctrl = ct.size();
    };

    auto eval_site = [&](u32 pos, const char* aname, u32 case_alt, u32 ctrl_alt) {
        if (case_alt == 0 && ctrl_alt == 0) return;
        if (case_alt == n_case && ctrl_alt == n_ctrl) return;
        u32 a = case_alt, b = static_cast<u32>(n_case - case_alt);
        u32 c = ctrl_alt, d = static_cast<u32>(n_ctrl - ctrl_alt);
        double pv = fisher_exact_two_sided(a, b, c, d);
        double orv = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)); // Haldane-Anscombe corrected OR
        rows.push_back({pos, aname, a, b, c, d, orv, pv, 1.0});
    };

    if (av.core_mode == 2) {
        require_aligned_contract(av, "gwas");
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        std::vector<u8> col_bad;
        M = ap.m;
        std::vector<u8> pheno;
        init_pheno(M, pheno);
        called = selected_core ? selected_callable_mask(ap, pheno, col_bad) : compute_mode2_pop_callable_mask(ap, col_bad);
        std::unordered_map<u32, std::pair<std::array<u32, 5>, std::array<u32, 5>>> sm;
        sm.reserve(ap.groups.size() * 4 + 64);
        for (const auto& grp : ap.groups) {
            u32 g1 = 0, g2 = 0;
            for (u32 s : grp.carriers) {
                if (pheno[s] == 1)
                    ++g1;
                else if (pheno[s] == 2)
                    ++g2;
            }
            if (g1 == 0 && g2 == 0) continue;
            for (const auto& [p, ch] : grp.items) {
                if (p < col_bad.size() && col_bad[p]) continue;
                u8 abi = TBL.b2i[ch];
                sm[p].first[abi] += g1;
                sm[p].second[abi] += g2;
            }
        }
        const char* aname[5] = {"A", "C", "G", "T", "N"};
        int max_k = (missing_policy == MissingPolicy::EXACT) ? 5 : 4;
        for (const auto& [p, pr] : sm) {
            const u8 root = TBL.b2i[static_cast<u8>(ap.root[p])];
            u32 a = 0, b = 0;
            for (int k = 0; k < 5; ++k) {
                a += pr.first[k];
                b += pr.second[k];
            }
            for (int k = 0; k < max_k; ++k) {
                if (k == root) {
                    if (!nonref_only) eval_site(p, aname[k], static_cast<u32>(n_case - a), static_cast<u32>(n_ctrl - b));
                } else
                    eval_site(p, aname[k], pr.first[k], pr.second[k]);
            }
        }
    } else {
        auto zinfo = extract_mode1_zero_bma(av, false);
        M = zinfo.M;
        called = zinfo.callable_bp;
        std::vector<u8> pheno;
        init_pheno(M, pheno);
        const char* cname[3] = {"Ts", "Tv1", "Tv2"};
        for (const auto& [p, calls] : zinfo.ref_snps) {
            std::array<u32, 3> c1{}, c2{};
            std::unordered_map<u32, u8> seen;
            for (const auto& [ridx, code] : calls) {
                if (ridx >= M || pheno[ridx] == 0 || !seen.emplace(ridx, code).second) continue;
                u8 k = code % 3;
                if (pheno[ridx] == 1)
                    c1[k]++;
                else
                    c2[k]++;
            }
            for (int k = 0; k < 3; ++k) eval_site(p, cname[k], c1[k], c2[k]);
            if (!nonref_only)
                eval_site(p, "REF", static_cast<u32>(n_case - c1[0] - c1[1] - c1[2]),
                          static_cast<u32>(n_ctrl - c2[0] - c2[1] - c2[2]));
        }
    }

    // Sort by ascending p-value and compute exact Benjamini-Hochberg FDR q-values
    std::sort(rows.begin(), rows.end(), [](const GwasRow& x, const GwasRow& y) {
        return (x.pval != y.pval) ? (x.pval < y.pval) : (x.pos != y.pos ? x.pos < y.pos : x.allele < y.allele);
    });
    const size_t ntests = rows.size();
    double running_min = 1.0;
    for (size_t i = ntests; i > 0; --i) {
        double q = rows[i - 1].pval * static_cast<double>(ntests) / static_cast<double>(i);
        if (q < running_min) running_min = q;
        rows[i - 1].qval = std::min(1.0, running_min);
    }

    size_t sig_fdr = 0, sig_bonf = 0;
    double bonf_thr = (ntests > 0) ? (alpha / static_cast<double>(ntests)) : alpha;
    for (const auto& r : rows) {
        if (r.qval <= alpha) ++sig_fdr;
        if (r.pval <= bonf_thr) ++sig_bonf;
    }

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        if (!fout) throw std::runtime_error("Cannot open gwas output: " + out_path);
        fout << "pos\tallele\tcase_alt\tcase_other\tctrl_alt\tctrl_other\todds_ratio\tp_value\tfdr_q\n";
        for (const auto& r : rows) {
            char rb[200];
            std::snprintf(rb, sizeof(rb), "%u\t%s\t%u\t%u\t%u\t%u\t%.4f\t%.6e\t%.6e\n", r.pos, r.allele.c_str(), r.a, r.b,
                          r.c, r.d, r.odds_ratio, r.pval, r.qval);
            fout << rb;
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    double min_p = rows.empty() ? 1.0 : rows.front().pval;
    gnc_printf("{\"zero_bma_decode\":true,\"decode_tier\":\"tier0_zero_decode\",\"scope\":\"%s\",\"callable_scope\":\"%s\","
               "\"callable_bp\":%llu,"
               "\"cases\":%zu,\"controls\":%zu,\"sites_tested\":%zu,\"hypotheses_tested\":%zu,\"hypothesis_family\":\"%s\","
               "\"significant_fdr\":%zu,\"significant_bonferroni\":%zu,\"alpha\":%.4f,"
               "\"min_p_value\":%s,\"elapsed_ms\":%.4f}\n",
               analytics_scope(av), selected_core ? "selected_records" : "archive_common",
               static_cast<unsigned long long>(called), n_case, n_ctrl, ntests, ntests,
               nonref_only ? "nonreference_vs_rest" : "all_observed_alleles_vs_rest", sig_fdr, sig_bonf, alpha,
               (ntests || legacy_event_projection ? ([&]() {
                   char b[32];
                   std::snprintf(b, sizeof(b), "%.6e", min_p);
                   return std::string(b);
               })()
                                                  : std::string("null"))
                   .c_str(),
               ms);
}

void cmd_gfa(const std::string& arc_path, bool with_seq, const std::string& out_path) {
    auto t0 = Clock::now();
    const auto [buf, av] = open_archive(arc_path);
    if (!direct_symbols(av) && with_seq) require_decode("structural literal decoding");

    require_aligned_contract(av, "gfa");
    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    (*os) << "H\tVN:Z:1.0\tGS:Z:" << (av.core_mode == 2 ? "aligned_allele_graph" : "structural_copy_graph")
          << (av.core_mode == 2 ? std::string("\tga:Z:") + alignment_status_name(av) : "") << "\n";
    size_t n_nodes = 0, n_links = 0, n_paths = 0;

    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        auto names = resolve_sample_names(av, ap.m);
        const PanelSites sites(ap);

        std::vector<std::vector<std::string>> paths(ap.m);
        u64 next_id = 1;
        size_t cur = 0;
        std::vector<u32> prev_node(ap.m, 0);
        std::unordered_map<u64, bool> link_seen;
        auto emit_link = [&](u32 u, u32 v) {
            if (u == 0 || v == 0) return;
            u64 key = (static_cast<u64>(u) << 32) | static_cast<u64>(v);
            if (link_seen.emplace(key, true).second) {
                (*os) << "L\t" << u << "\t+\t" << v << "\t+\t0M\n";
                ++n_links;
            }
        };
        auto emit_span = [&](size_t s0, size_t s1) {
            if (s1 <= s0) return;
            u32 nid = static_cast<u32>(next_id++);
            (*os) << "S\t" << nid << "\t";
            if (with_seq)
                (*os) << ap.root.substr(s0, s1 - s0);
            else
                (*os) << "*";
            (*os) << "\tLN:i:" << (s1 - s0) << "\n";
            ++n_nodes;
            std::string step = std::to_string(nid) + "+";
            for (size_t s = 0; s < ap.m; ++s) {
                emit_link(prev_node[s], nid);
                prev_node[s] = nid;
                paths[s].push_back(step);
            }
        };

        std::vector<u8> sample_base;
        for (u32 vp : sites.positions) {
            emit_span(cur, vp);
            sites.column(ap, vp, sample_base);
            std::unordered_map<u8, u32> allele_node;
            for (size_t s = 0; s < ap.m; ++s) {
                u8 b = sample_base[s];
                auto it = allele_node.find(b);
                u32 nid = 0;
                if (it == allele_node.end()) {
                    nid = static_cast<u32>(next_id++);
                    allele_node[b] = nid;
                    (*os) << "S\t" << nid << "\t";
                    if (with_seq)
                        (*os) << static_cast<char>(b);
                    else
                        (*os) << "*";
                    (*os) << "\tLN:i:1\n";
                    ++n_nodes;
                } else {
                    nid = it->second;
                }
                emit_link(prev_node[s], nid);
                prev_node[s] = nid;
                paths[s].push_back(std::to_string(nid) + "+");
            }
            cur = vp + 1;
        }
        emit_span(cur, ap.n);

        for (size_t s = 0; s < ap.m; ++s) {
            (*os) << "P\t" << names[s] << "\t";
            for (size_t k = 0; k < paths[s].size(); ++k) {
                if (k) (*os) << ",";
                (*os) << paths[s][k];
            }
            (*os) << "\t*\n";
            ++n_paths;
        }
    } else {
        auto st = load_mode1_lite(av.core_ptr, av.core_len, true, false, false, false);
        size_t M = static_cast<size_t>(st.num_recs);
        auto names = resolve_sample_names(av, M);

        std::optional<StructuralRows> rows;
        if (with_seq) rows.emplace(av);

        // Pass 1: record lengths, Ref-0 length, and all copy breakpoints inside Ref-0
        std::vector<u64> rlens(M, 0);
        struct OpRec {
            u8 kind;
            u64 pos_in_rec;
            u64 len;
            i64 ref_off;
        }; // kind: 0=LIT/TANDEM/EXT, 1=FWD_REF0, 2=RC_REF0
        std::vector<std::vector<OpRec>> rec_ops(M);
        std::vector<u64> breaks;
        struct RootSpan {
            u64 start, end, local;
        };
        std::vector<RootSpan> root_spans;
        u64 root_arena = 0;
        auto map_root = [&](i64 off, u64 len, u64& local) {
            if (off < 0) return false;
            auto p = std::upper_bound(root_spans.begin(), root_spans.end(), static_cast<u64>(off),
                                      [](u64 q, const RootSpan& r) { return q < r.start; });
            if (p == root_spans.begin()) return false;
            --p;
            u64 q = static_cast<u64>(off);
            if (q > p->end || len > p->end - q) return false;
            local = p->local + q - p->start;
            return true;
        };
        {
            size_t op_p = 0, len_p = 0, off_p = 0, sc_p = 0;
            i64 exp_fwd = 0, exp_rc = 0;
            for (size_t r = 0; r < M; ++r) {
                u64 qpos = 0;
                while (op_p < st.ops.size()) {
                    u8 op = st.ops[op_p++];
                    if (op == OP_END_REC) break;
                    u64 mlen = get_vint(st.lens.data(), st.lens.size(), len_p);
                    if (r == 0 && root_arena <= st.max_arena && mlen <= st.max_arena - root_arena) {
                        if (!root_spans.empty() &&
                            root_spans.back().local + root_spans.back().end - root_spans.back().start == qpos)
                            root_spans.back().end += mlen;
                        else
                            root_spans.push_back({root_arena, root_arena + mlen, qpos});
                        root_arena += mlen;
                    }
                    u64 root_local = 0;
                    if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                        i64 abs_off = exp_fwd + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                        if (op == OP_COPY_FWD_SNP) (void)get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                        if (r > 0 && mlen > 0 && map_root(abs_off, mlen, root_local)) {
                            rec_ops[r].push_back({1, qpos, mlen, static_cast<i64>(root_local)});
                            breaks.push_back(root_local);
                            breaks.push_back(root_local + mlen);
                        } else if (r > 0 && mlen > 0) {
                            rec_ops[r].push_back({0, qpos, mlen, -1});
                        }
                        exp_fwd = abs_off + static_cast<i64>(mlen);
                    } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                        i64 rc_end = exp_rc + zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                        i64 abs_off = rc_end - static_cast<i64>(mlen);
                        if (op == OP_COPY_RC_SNP) (void)get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                        if (r > 0 && mlen > 0 && map_root(abs_off, mlen, root_local)) {
                            rec_ops[r].push_back({2, qpos, mlen, static_cast<i64>(root_local)});
                            breaks.push_back(root_local);
                            breaks.push_back(root_local + mlen);
                        } else if (r > 0 && mlen > 0) {
                            rec_ops[r].push_back({0, qpos, mlen, -1});
                        }
                        exp_rc = abs_off;
                    } else if (r > 0 && mlen > 0) {
                        rec_ops[r].push_back({0, qpos, mlen, -1});
                    }
                    qpos += mlen;
                }
                rlens[r] = qpos;
            }
        }

        u64 ref0_len = (M > 0) ? rlens[0] : 0;
        if (ref0_len > 0) {
            breaks.push_back(0);
            breaks.push_back(ref0_len);
        }
        std::sort(breaks.begin(), breaks.end());
        breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());

        const size_t n_ref_segs = (breaks.size() >= 2) ? (breaks.size() - 1) : 0;
        for (size_t i = 0; i < n_ref_segs; ++i) {
            u64 s0 = breaks[i], s1 = breaks[i + 1];
            (*os) << "S\t" << (i + 1) << "\t";
            if (rows && rows->size()) {
                (*os) << (*rows)[0].substr(static_cast<size_t>(s0), static_cast<size_t>(s1 - s0));
            } else {
                (*os) << "*";
            }
            (*os) << "\tLN:i:" << (s1 - s0) << "\n";
            ++n_nodes;
        }

        // Build paths & accessory segments for records 0..M-1
        u64 next_id = n_ref_segs + 1;
        struct Step {
            u64 id;
            bool rev;
        };
        std::vector<std::vector<Step>> paths(M);
        if (M > 0) {
            for (size_t i = 0; i < n_ref_segs; ++i) paths[0].push_back({i + 1, false});
        }
        for (size_t r = 1; r < M; ++r) {
            for (const auto& op : rec_ops[r]) {
                if (op.kind == 1) {
                    u64 a = static_cast<u64>(op.ref_off), b = a + op.len;
                    auto it0 = std::lower_bound(breaks.begin(), breaks.end(), a);
                    size_t si = static_cast<size_t>(it0 - breaks.begin());
                    while (si < n_ref_segs && breaks[si] < b) {
                        paths[r].push_back({si + 1, false});
                        ++si;
                    }
                } else if (op.kind == 2) {
                    u64 a = static_cast<u64>(op.ref_off), b = a + op.len;
                    auto it0 = std::lower_bound(breaks.begin(), breaks.end(), a);
                    auto it1 = std::lower_bound(breaks.begin(), breaks.end(), b);
                    size_t i0 = static_cast<size_t>(it0 - breaks.begin());
                    size_t i1 = static_cast<size_t>(it1 - breaks.begin());
                    for (size_t si = i1; si > i0; --si) {
                        paths[r].push_back({si, true});
                    }
                } else {
                    u64 nid = next_id++;
                    (*os) << "S\t" << nid << "\t";
                    if (rows && r < rows->size() && op.pos_in_rec + op.len <= (*rows)[r].size()) {
                        (*os) << (*rows)[r].substr(static_cast<size_t>(op.pos_in_rec), static_cast<size_t>(op.len));
                    } else {
                        (*os) << "*";
                    }
                    (*os) << "\tLN:i:" << op.len << "\n";
                    ++n_nodes;
                    paths[r].push_back({nid, false});
                }
            }
        }

        std::vector<std::pair<u64, u64>> edges;
        for (size_t r = 0; r < M; ++r) {
            const auto& vp = paths[r];
            for (size_t k = 1; k < vp.size(); ++k) {
                u64 u = (vp[k - 1].id << 1) | (vp[k - 1].rev ? 1ull : 0ull);
                u64 v = (vp[k].id << 1) | (vp[k].rev ? 1ull : 0ull);
                edges.push_back({u, v});
            }
        }
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        for (const auto& [u, v] : edges) {
            (*os) << "L\t" << (u >> 1) << "\t" << ((u & 1ull) ? "-" : "+") << "\t" << (v >> 1) << "\t"
                  << ((v & 1ull) ? "-" : "+") << "\t0M\n";
            ++n_links;
        }
        for (size_t r = 0; r < M; ++r) {
            if (paths[r].empty()) continue;
            (*os) << "P\t" << names[r] << "\t";
            for (size_t k = 0; k < paths[r].size(); ++k) {
                if (k) (*os) << ",";
                (*os) << paths[r][k].id << (paths[r][k].rev ? "-" : "+");
            }
            (*os) << "\t*\n";
            ++n_paths;
        }
    }

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        gnc_printf("{\"zero_bma_decode\":%s,\"decode_tier\":\"%s\","
                   "\"graph_scope\":\"%s\",\"gfa_segments\":%zu,\"gfa_links\":%zu,\"gfa_paths\":%zu,\"with_seq\":%s,"
                   "\"elapsed_ms\":%.4f}\n",
                   (!with_seq || direct_symbols(av)) ? "true" : "false",
                   (!with_seq || direct_symbols(av)) ? "tier0_zero_decode" : "tier2_in_memory_scan",
                   av.core_mode == 2 ? "aligned_allele_graph" : "structural_copy_graph", n_nodes, n_links, n_paths,
                   with_seq ? "true" : "false", ms);
    }
}
