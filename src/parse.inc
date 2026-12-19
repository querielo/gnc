// A failed compression match still gives a candidate root diagonal.
struct RootSeed {
    size_t pos, ref;
    bool reverse;
};

// Extend outwards from a seed, independently on either side. Require a
// full window even at a row edge. Discard one window beside a failed test
// because a strict majority can still straddle a breakpoint.
template <size_t K>
static void recover_root(const std::vector<RootSeed>& seeds, const u8* seq, size_t len,
                         const u8* root, size_t size, std::vector<SnpsTmp>& edits, auto copy) {
    constexpr size_t block = 128;
    if (len < block) return;
    size_t covered = 0;
    for (const auto& [pos, ref, rc] : seeds) {
        if (pos < covered || pos + K > len) continue;
        auto offset = [&](size_t i) { return rc ? ref + K - 1 + pos - i : ref + i - pos; };
        auto base = [&](size_t i) {
            const u8 ch = root[offset(i)];
            return TBL.b2i[rc ? TBL.comp_ascii[ch] : ch];
        };
        auto valid = [&](size_t start) {
            if (offset(start) >= size || offset(start + block - 1) >= size) return false;
            size_t counts[4]{}, matches = 0;
            for (size_t i = start; i < start + block; ++i) {
                const auto a = TBL.b2i[seq[i]], b = base(i);
                if (a >= 4 || b >= 4) return false;
                ++counts[a];
                matches += a == b;
            }
            return matches * 2 > block && matches > *std::max_element(counts, counts + 4);
        };
        size_t lo = pos, hi = pos;
        while (lo >= covered + block && valid(lo - block)) lo -= block;
        while (hi + block <= len && valid(hi)) hi += block;
        if (lo == covered || (lo < block && valid(0))) lo = covered;
        else lo += block;
        if (len - hi < block && valid(len - block)) hi = len;
        else if (hi >= block) hi -= block;
        else continue;
        if (lo > pos || pos + K > hi || hi - lo < block || hi - lo > UINT32_MAX) continue;

        // Verify a second disjoint word even when hash sampling skipped it.
        size_t exact = 0, words = 0;
        edits.clear();
        for (size_t i = lo; i < hi; ++i) {
            const auto a = TBL.b2i[seq[i]], b = base(i);
            if (a != b) {
                edits.push_back({static_cast<u32>(i - lo), TBL.alt_enc[b][a]});
                exact = 0;
            } else if (++exact == K) {
                ++words;
                exact = 0;
            }
        }
        covered = hi;
        if (words >= 2) copy(lo, hi, offset(rc ? hi - 1 : lo), rc);
    }
}

// Seed matches in both orientations. Flush pending literals before emitting each accepted copy.
template <int K_VAL>
static StreamBundle parse_records(const FastaData& fd, const GncOptions& opt, const std::vector<std::vector<u8>>* lc_in,
                                  int mm_pen) {
    using IdxT = HashChainIndex<K_VAL>;
    using KeyT = typename IdxT::KeyT;
    constexpr int K = K_VAL;
    constexpr u64 K_MASK = IdxT::K_MASK;
    const size_t base_size = fd.seqs.empty() ? 0 : fd.seqs[0].size();
    const bool has_lc = (lc_in != nullptr);

    size_t stride = 8;
    if (base_size >= 20000000)
        stride = opt.max_mode ? 8 : 14;
    else if (base_size >= 5000000)
        stride = opt.max_mode ? 6 : 10;
    else if (base_size >= 500000)
        stride = opt.max_mode ? 4 : 6;
    else
        stride = opt.max_mode ? 3 : 4;

    int h_bits = 21;
    if (fd.total_bases < 2000000)
        h_bits = 19;
    else if (fd.total_bases < 20000000)
        h_bits = 21;
    else if (fd.total_bases < 80000000)
        h_bits = 22;
    else
        h_bits = opt.max_mode ? 24 : 23;

    // Indexed archives can reuse later records without replaying them at lookup.
    const u64 max_arena_bytes = opt.interval_index ? 512ull << 20 : opt.max_mode ? 185000000ull : 110000000ull;

    const int x_drop = opt.max_mode ? 24 : 18;
    const int max_chain = opt.max_mode ? (base_size < 10000000 ? 24 : 16) : 6;
    constexpr size_t MIN_MATCH = 20;
    constexpr size_t MIN_INDEX_LIT = 24;
    const bool do_rec0_self = opt.interval_index || (fd.seqs.size() == 1) || (opt.max_mode && base_size >= 500000);
    const size_t self_flush_chunk = do_rec0_self ? (opt.max_mode ? 4096u : 8192u) : 0u;

    size_t est_idx = std::min<size_t>(fd.total_bases, max_arena_bytes) / stride + 4096;
    IdxT index(est_idx, h_bits);

    std::vector<u8> ref_arena;
    std::vector<u8> lc_arena;
    ref_arena.reserve(std::min<size_t>(fd.total_bases, max_arena_bytes));
    if (has_lc) lc_arena.reserve(ref_arena.capacity());

    StreamBundle sb;
    struct IndexSpan {
        size_t start;
        size_t len;
    };

    auto match_single_record = [&](const u8* sp, size_t n, const u8* lcp, const std::vector<u8>& ro_arena,
                                   const std::vector<u8>& ro_lc_arena, const IdxT& ro_index, bool is_rec0, u64 eff_max_arena,
                                   StreamBundle& out_sb, std::vector<u8>* dyn_arena, std::vector<u8>* dyn_lc_arena,
                                   IdxT* dyn_index, i64& exp_fwd, i64& exp_rc, std::vector<IndexSpan>* novel_spans) {
        std::vector<SnpsTmp> snps_fwd_cand, snps_back_cand, snps_best;
        snps_fwd_cand.reserve(1024);
        snps_back_cand.reserve(256);
        snps_best.reserve(1024);

        auto record_span = [&](size_t s0, size_t s1) {
            if (!novel_spans || s1 <= s0) return;
            if (!novel_spans->empty() && s0 <= novel_spans->back().start + novel_spans->back().len) {
                size_t new_end = std::max(novel_spans->back().start + novel_spans->back().len, s1);
                novel_spans->back().len = new_end - novel_spans->back().start;
            } else {
                novel_spans->push_back({s0, s1 - s0});
            }
        };

        auto emit_copy = [&](size_t mstart, size_t best_len, size_t best_ref_off, bool best_is_rc,
                             const std::vector<SnpsTmp>& snps) {
            if (snps.empty()) {
                out_sb.ops.push_back(best_is_rc ? OP_COPY_RC : OP_COPY_FWD);
            } else {
                out_sb.ops.push_back(best_is_rc ? OP_COPY_RC_SNP : OP_COPY_FWD_SNP);
                put_vint(out_sb.snp_cnts, snps.size());
                u32 prev_p = 0;
                for (const auto& snp : snps) {
                    out_sb.snp_gaps_u32.push_back(snp.rel_pos - prev_p);
                    prev_p = snp.rel_pos + 1;
                    out_sb.snp_alts_raw.push_back(snp.alt_idx);
                }
            }
            put_vint(out_sb.lens, best_len);
            if (!best_is_rc) {
                i64 delta = static_cast<i64>(best_ref_off) - exp_fwd;
                put_vint(out_sb.offs, zigzag_enc(delta));
                exp_fwd = static_cast<i64>(best_ref_off + best_len);
            } else {
                i64 rc_end = static_cast<i64>(best_ref_off + best_len);
                i64 delta = rc_end - exp_rc;
                put_vint(out_sb.offs, zigzag_enc(delta));
                exp_rc = static_cast<i64>(best_ref_off);
            }

            const std::vector<u8>& lca = is_rec0 ? *dyn_lc_arena : ro_lc_arena;
            if (has_lc) {
                size_t old_x = out_sb.lc_xor_raw.size();
                out_sb.lc_xor_raw.resize(old_x + best_len);
                u8* dst = out_sb.lc_xor_raw.data() + old_x;
                if (!best_is_rc) {
                    for (size_t k = 0; k < best_len; ++k) {
                        dst[k] = static_cast<u8>(lcp[mstart + k] ^ lca[best_ref_off + k]);
                    }
                } else {
                    size_t rend = best_ref_off + best_len;
                    for (size_t k = 0; k < best_len; ++k) {
                        dst[k] = static_cast<u8>(lcp[mstart + k] ^ lca[rend - 1 - k]);
                    }
                }
            }

            if (is_rec0) {
                if (dyn_arena->size() + best_len <= eff_max_arena) {
                    dyn_arena->insert(dyn_arena->end(), sp + mstart, sp + mstart + best_len);
                    if (has_lc) dyn_lc_arena->insert(dyn_lc_arena->end(), lcp + mstart, lcp + mstart + best_len);
                }
            } else if (novel_spans && !snps.empty()) {
                for (const auto& snp : snps) {
                    size_t sp_abs = mstart + snp.rel_pos;
                    size_t s0 = (sp_abs >= static_cast<size_t>(K)) ? (sp_abs - K) : 0;
                    size_t s1 = std::min(n, sp_abs + K + 1);
                    record_span(s0, s1);
                }
            }
        };

        auto literal = [&](size_t start_p, size_t len) {
            if (len == 0) return;
            const u8* ptr = sp + start_p;
            out_sb.ops.push_back(OP_LIT);
            put_vint(out_sb.lens, len);
            out_sb.lit_raw.insert(out_sb.lit_raw.end(), ptr, ptr + len);
            if (has_lc) {
                out_sb.lc_xor_raw.insert(out_sb.lc_xor_raw.end(), lcp + start_p, lcp + start_p + len);
            }
            if (is_rec0) {
                if (dyn_arena->size() + len <= eff_max_arena) {
                    size_t old_sz = dyn_arena->size();
                    dyn_arena->insert(dyn_arena->end(), ptr, ptr + len);
                    if (has_lc) dyn_lc_arena->insert(dyn_lc_arena->end(), lcp + start_p, lcp + start_p + len);
                    if (len >= MIN_INDEX_LIT) {
                        dyn_index->index_region(dyn_arena->data(), old_sz, len, stride);
                    }
                }
            } else if (len >= MIN_INDEX_LIT) {
                record_span(start_p, start_p + len);
            }
        };

        std::vector<RootSeed> seeds;
        auto emit_lit = [&](size_t start, size_t len) {
            size_t cursor = 0;
            recover_root<K>(seeds, sp + start, len, ro_arena.data(), base_size, snps_fwd_cand,
                            [&](size_t lo, size_t hi, size_t off, bool rc) {
                literal(start + cursor, lo - cursor);
                emit_copy(start + lo, hi - lo, off, rc, snps_fwd_cand);
                cursor = hi;
            });
            literal(start + cursor, len - cursor);
        };

        // Budget two eight-byte descriptors for splitting a packed literal.
        // Four bases per byte makes the break-even score 64.
        const i32 min_score = opt.interval_index ? 64 : is_rec0 ? 34 : 16;
        const size_t min_len = is_rec0 ? 36 : MIN_MATCH;
        size_t lit_start = 0;
        size_t pos = 0;
        u64 fwd_k = 0;
        u64 rc_k = 0;
        int valid = 0;
        size_t miss_streak = 0;
        int just_matched = 0;
        auto restart = [&](int direction) {
            seeds.clear();
            lit_start = pos;
            fwd_k = rc_k = 0;
            valid = miss_streak = 0;
            just_matched = direction;
        };

        while (pos < n) {
            const std::vector<u8>& arena = is_rec0 ? *dyn_arena : ro_arena;
            const IdxT& idx = is_rec0 ? *dyn_index : ro_index;

            if (is_rec0 && self_flush_chunk > 0 && pos >= lit_start + self_flush_chunk + K) {
                size_t flush_len = pos - K - lit_start;
                emit_lit(lit_start, flush_len);
                lit_start += flush_len;
            }

            if (just_matched == 1 && pos + 16 <= n && exp_fwd >= 0 && static_cast<size_t>(exp_fwd) < arena.size()) {
                just_matched = 0;
                size_t best_len = 0, best_ref_off = 0, best_seq_skip = 0;
                i32 best_score = 0;
                snps_best.clear();
                const int max_d = opt.max_mode ? 48 : 24;
                for (int d = 1; d <= max_d; ++d) {
                    size_t roff = static_cast<size_t>(exp_fwd) + static_cast<size_t>(d);
                    if (roff + 10 <= arena.size() && std::memcmp(sp + pos, arena.data() + roff, 10) == 0) {
                        i32 sc = 0;
                        size_t ml = extend_xdrop_fwd(sp + pos, n - pos, arena.data() + roff, arena.size() - roff, mm_pen,
                                                     x_drop, snps_fwd_cand, sc);
                        if (sc > best_score) {
                            best_score = sc;
                            best_len = ml;
                            best_ref_off = roff;
                            best_seq_skip = 0;
                            snps_best = snps_fwd_cand;
                        }
                        break;
                    }
                    if (pos + static_cast<size_t>(d) + 10 <= n && static_cast<size_t>(exp_fwd) + 10 <= arena.size() &&
                        std::memcmp(sp + pos + d, arena.data() + exp_fwd, 10) == 0) {
                        i32 sc = 0;
                        size_t ml =
                            extend_xdrop_fwd(sp + pos + d, n - pos - d, arena.data() + exp_fwd,
                                             arena.size() - static_cast<size_t>(exp_fwd), mm_pen, x_drop, snps_fwd_cand, sc);
                        if (sc > best_score) {
                            best_score = sc;
                            best_len = ml;
                            best_ref_off = static_cast<size_t>(exp_fwd);
                            best_seq_skip = static_cast<size_t>(d);
                            snps_best = snps_fwd_cand;
                        }
                        break;
                    }
                }
                if (best_len >= min_len && best_score >= min_score) {
                    size_t mstart = pos + best_seq_skip;
                    if (mstart > lit_start) emit_lit(lit_start, mstart - lit_start);
                    emit_copy(mstart, best_len, best_ref_off, false, snps_best);
                    pos = mstart + best_len;
                    restart(1);
                    continue;
                }
            } else if (just_matched == 2 && pos + 16 <= n && exp_rc > 0 && static_cast<size_t>(exp_rc) <= arena.size()) {
                just_matched = 0;
                size_t best_len = 0, best_rend = 0, best_seq_skip = 0;
                i32 best_score = 0;
                snps_best.clear();
                const int max_d = opt.max_mode ? 48 : 24;
                auto rc_eq10 = [&](size_t s_p, size_t r_end) -> bool {
                    if (r_end < 10 || s_p + 10 > n) return false;
                    for (int j = 0; j < 10; ++j) {
                        if (sp[s_p + j] != TBL.comp_ascii[arena[r_end - 1 - j]]) return false;
                    }
                    return true;
                };
                for (int d = 1; d <= max_d; ++d) {
                    if (static_cast<size_t>(exp_rc) >= static_cast<size_t>(d) + 10 &&
                        rc_eq10(pos, static_cast<size_t>(exp_rc) - static_cast<size_t>(d))) {
                        size_t rend = static_cast<size_t>(exp_rc) - static_cast<size_t>(d);
                        i32 sc = 0;
                        size_t ml = extend_xdrop_rc(sp + pos, n - pos, arena.data(), rend, mm_pen, x_drop, snps_fwd_cand, sc);
                        if (sc > best_score) {
                            best_score = sc;
                            best_len = ml;
                            best_rend = rend;
                            best_seq_skip = 0;
                            snps_best = snps_fwd_cand;
                        }
                        break;
                    }
                    if (pos + static_cast<size_t>(d) + 10 <= n &&
                        rc_eq10(pos + static_cast<size_t>(d), static_cast<size_t>(exp_rc))) {
                        i32 sc = 0;
                        size_t ml = extend_xdrop_rc(sp + pos + d, n - pos - d, arena.data(), static_cast<size_t>(exp_rc),
                                                    mm_pen, x_drop, snps_fwd_cand, sc);
                        if (sc > best_score) {
                            best_score = sc;
                            best_len = ml;
                            best_rend = static_cast<size_t>(exp_rc);
                            best_seq_skip = static_cast<size_t>(d);
                            snps_best = snps_fwd_cand;
                        }
                        break;
                    }
                }
                if (best_len >= min_len && best_score >= min_score) {
                    size_t mstart = pos + best_seq_skip;
                    if (mstart > lit_start) emit_lit(lit_start, mstart - lit_start);
                    emit_copy(mstart, best_len, best_rend - best_len, true, snps_best);
                    pos = mstart + best_len;
                    restart(2);
                    continue;
                }
            }

            if (pos >= 1 && pos + 16 <= n) {
                u8 cur_ch = sp[pos];
                if (cur_ch == sp[pos - 1] && cur_ch == sp[pos + 1] && cur_ch == sp[pos + 2]) {
                    size_t rlen = 3;
                    while (pos + rlen < n && sp[pos + rlen] == cur_ch) ++rlen;
                    if (rlen >= 16) {
                        if (pos > lit_start) emit_lit(lit_start, pos - lit_start);
                        out_sb.ops.push_back(OP_TANDEM);
                        put_vint(out_sb.lens, rlen);
                        put_vint(out_sb.tandem_p, 1);
                        if (has_lc) {
                            size_t ox = out_sb.lc_xor_raw.size();
                            out_sb.lc_xor_raw.resize(ox + rlen);
                            for (size_t k = 0; k < rlen; ++k) {
                                out_sb.lc_xor_raw[ox + k] = static_cast<u8>(lcp[pos + k] ^ lcp[pos + k - 1]);
                            }
                        }
                        if (is_rec0 && dyn_arena->size() + rlen <= eff_max_arena) {
                            dyn_arena->insert(dyn_arena->end(), sp + pos, sp + pos + rlen);
                            if (has_lc) dyn_lc_arena->insert(dyn_lc_arena->end(), lcp + pos, lcp + pos + rlen);
                        }
                        pos += rlen;
                        restart(0);
                        continue;
                    }
                }
            }

            u8 c = TBL.b2i[sp[pos]];
            if (c < 4) {
                fwd_k = ((fwd_k << 2) | c) & K_MASK;
                rc_k = (rc_k >> 2) | (static_cast<u64>(3u - c) << (2 * (K - 1)));
                ++valid;
            } else {
                fwd_k = 0;
                rc_k = 0;
                valid = 0;
                ++pos;
                ++miss_streak;
                continue;
            }

            if (valid < K || pos + 1 < lit_start + K) {
                ++pos;
                continue;
            }

            if (!opt.max_mode && miss_streak > 256) {
                const size_t skip_step = (miss_streak > 1024) ? ((stride % 5 != 0) ? 5u : 7u) : ((stride % 3 != 0) ? 3u : 5u);
                if ((pos % skip_step) != 0) {
                    ++pos;
                    ++miss_streak;
                    continue;
                }
            }

            size_t kstart = pos + 1 - K;
            size_t best_len = 0, best_back = 0, best_ref_off = 0;
            i32 best_score = 0;
            bool best_is_rc = false;
            snps_best.clear();

            size_t root_hits = 0, root_pos = 0;
            bool root_rc = false;
            auto try_seed = [&](size_t pos_in_arena, bool reverse) {
                size_t end = pos_in_arena + K;
                if (end > arena.size()) return;
                if (reverse) {
                    for (int j = 0; j < K; ++j)
                        if (sp[kstart + j] != TBL.comp_ascii[arena[end - 1 - j]]) return;
                } else if (std::memcmp(sp + kstart, arena.data() + pos_in_arena, K) != 0)
                    return;
                if (!is_rec0 && end <= base_size && base_size <= ro_arena.size()) {
                    ++root_hits;
                    root_pos = pos_in_arena;
                    root_rc = reverse;
                }
                size_t back = extend_back(sp, kstart, lit_start, arena.data(), reverse ? end : pos_in_arena, arena.size(),
                                          mm_pen, x_drop, snps_back_cand, reverse);
                i32 score;
                size_t fwd_len =
                    reverse
                        ? extend_xdrop_rc(sp + kstart, n - kstart, arena.data(), end, mm_pen, x_drop, snps_fwd_cand, score)
                        : extend_xdrop_fwd(sp + kstart, n - kstart, arena.data() + pos_in_arena, arena.size() - pos_in_arena,
                                           mm_pen, x_drop, snps_fwd_cand, score);
                size_t tot_len = back + fwd_len;
                size_t tot_snps = snps_back_cand.size() + snps_fwd_cand.size();
                i32 tot_score = static_cast<i32>(tot_len) - static_cast<i32>(tot_snps) * (mm_pen + 1);
                if (tot_score > best_score) {
                    best_score = tot_score;
                    best_len = tot_len;
                    best_back = back;
                    best_ref_off = reverse ? end - fwd_len : pos_in_arena - back;
                    best_is_rc = reverse;
                    snps_best.clear();
                    snps_best.reserve(tot_snps);
                    for (auto it = snps_back_cand.rbegin(); it != snps_back_cand.rend(); ++it) {
                        snps_best.push_back({static_cast<u32>(back - it->rel_pos), it->alt_idx});
                    }
                    for (const auto& s : snps_fwd_cand) {
                        snps_best.push_back({static_cast<u32>(back + s.rel_pos), s.alt_idx});
                    }
                }
            };

            const auto great = [&] { return best_len >= 512 && snps_best.empty(); };
            auto probe = [&](KeyT key, bool reverse) {
                int checked = 0;
                for (u32 i = idx.first(key); i != IdxT::EMPTY; i = idx.entries[i].prev) {
                    const auto& entry = idx.entries[i];
                    if (entry.key != key) continue;
                    try_seed(entry.pos, reverse);
                    if (++checked == max_chain || great()) break;
                }
            };
            probe(static_cast<KeyT>(fwd_k), false);
            if (!great()) probe(static_cast<KeyT>(rc_k), true);

            if (best_len >= min_len && best_score >= min_score) {
                size_t mstart = kstart - best_back;

                if (!is_rec0 && snps_best.size() >= 3) {
                    const size_t total_snps_c = snps_best.size();
                    const bool small_rec = (n < 100000);
                    const size_t step_k = small_rec ? 3 : (opt.max_mode ? 1 : 3);
                    const size_t min_win_snps = small_rec ? 3 : 2;
                    for (size_t sk = (small_rec ? 2 : 1); sk + 1 < total_snps_c; sk += step_k) {
                        size_t srel = snps_best[sk].rel_pos;
                        size_t sabs = mstart + srel;
                        if (srel < 20 || sabs + K > n) continue;
                        u64 hk = 0;
                        bool okk = true;
                        for (int j = 0; j < K; ++j) {
                            u8 cj = TBL.b2i[sp[sabs + j]];
                            if (cj >= 4) {
                                okk = false;
                                break;
                            }
                            hk = (hk << 2) | cj;
                        }
                        if (!okk) continue;
                        KeyT hkey = static_cast<KeyT>(hk);
                        u32 eidx = idx.first(hkey);
                        size_t rem_len = best_len - srel;
                        size_t rem_snps = total_snps_c - sk;
                        if (rem_snps * 160 < rem_len) break;
                        size_t probe_win = std::min<size_t>(rem_len, 2048);
                        size_t cur_win_snps = 0;
                        for (size_t j = sk; j < total_snps_c && snps_best[j].rel_pos < srel + probe_win; ++j) {
                            ++cur_win_snps;
                        }
                        if (cur_win_snps < min_win_snps) continue;
                        bool found_better = false;
                        int chk = 0;
                        while (eidx != IdxT::EMPTY && chk < 8) {
                            const auto& e = idx.entries[eidx];
                            if (e.key == hkey && static_cast<size_t>(e.pos) + probe_win <= arena.size()) {
                                if (std::memcmp(sp + sabs, arena.data() + e.pos, K) == 0) {
                                    i32 alt_sc = 0;
                                    size_t alt_l = extend_xdrop_fwd(sp + sabs, probe_win, arena.data() + e.pos, probe_win,
                                                                    mm_pen, x_drop, snps_fwd_cand, alt_sc);
                                    size_t alt_snps = snps_fwd_cand.size();
                                    if (alt_l * 10 >= probe_win * 8 && alt_snps + min_win_snps <= cur_win_snps &&
                                        alt_snps * 2 <= cur_win_snps) {
                                        found_better = true;
                                        break;
                                    }
                                    ++chk;
                                }
                            }
                            eidx = e.prev;
                        }
                        if (found_better) {
                            if (best_is_rc) best_ref_off += (best_len - srel);
                            best_len = srel;
                            snps_best.resize(sk);
                            break;
                        }
                    }
                }

                // A coincidental suffix at a break can propagate through every
                // descendant. Leave half a seed literal on exposed internal edges.
                if (best_ref_off >= base_size && snps_best.empty() && best_len >= size_t(min_score) + K) {
                    const size_t left = mstart > lit_start ? K / 2 : 0;
                    const size_t right = mstart + best_len < n ? K / 2 : 0;
                    best_ref_off += best_is_rc ? right : left;
                    mstart += left;
                    best_len -= left + right;
                }
                if (mstart > lit_start) emit_lit(lit_start, mstart - lit_start);
                emit_copy(mstart, best_len, best_ref_off, best_is_rc, snps_best);
                pos = mstart + best_len;
                restart(best_is_rc ? 2 : 1);
            } else {
                if (root_hits == 1 && (seeds.empty() || kstart - lit_start >= seeds.back().pos + K))
                    seeds.push_back({kstart - lit_start, root_pos, root_rc});
                ++pos;
                ++miss_streak;
            }
        }
        if (lit_start < n) emit_lit(lit_start, n - lit_start);
        out_sb.ops.push_back(OP_END_REC);
    };

    const bool use_parallel_match = (opt.threads > 1 && !opt.max_mode && fd.seqs.size() >= 3 && base_size >= 10000000);
    u64 header_max_arena = max_arena_bytes;

    i64 exp_fwd = 0, exp_rc = 0;
    if (!fd.seqs.empty()) {
        const std::string& s0 = fd.seqs[0];
        const u8* sp0 = reinterpret_cast<const u8*>(s0.data());
        const u8* lcp0 = has_lc ? (*lc_in)[0].data() : nullptr;
        if (do_rec0_self) {
            match_single_record(sp0, s0.size(), lcp0, ref_arena, lc_arena, index, true, max_arena_bytes, sb, &ref_arena,
                                &lc_arena, &index, exp_fwd, exp_rc, nullptr);
        } else {
            if (!s0.empty()) {
                sb.ops.push_back(OP_LIT);
                put_vint(sb.lens, s0.size());
                sb.lit_raw.insert(sb.lit_raw.end(), sp0, sp0 + s0.size());
                if (has_lc) sb.lc_xor_raw.insert(sb.lc_xor_raw.end(), lcp0, lcp0 + s0.size());
                if (ref_arena.size() + s0.size() <= max_arena_bytes) {
                    ref_arena.insert(ref_arena.end(), sp0, sp0 + s0.size());
                    if (has_lc) lc_arena.insert(lc_arena.end(), lcp0, lcp0 + s0.size());
                    index.index_region(ref_arena.data(), 0, s0.size(), stride);
                }
            }
            sb.ops.push_back(OP_END_REC);
        }
    }

    if (use_parallel_match) {
        header_max_arena = ref_arena.size();
        const size_t nrem = fd.seqs.size() - 1;
        std::vector<StreamBundle> local_sbs(nrem);
        size_t nworkers = std::min<size_t>(static_cast<size_t>(opt.threads), nrem);
        std::vector<std::thread> workers;
        for (size_t tid = 0; tid < nworkers; ++tid) {
            workers.emplace_back([&, tid]() {
                for (size_t idx_r = tid; idx_r < nrem; idx_r += nworkers) {
                    const std::string& s = fd.seqs[idx_r + 1];
                    const u8* lcp = has_lc ? (*lc_in)[idx_r + 1].data() : nullptr;
                    i64 ef = 0, er = 0;
                    match_single_record(reinterpret_cast<const u8*>(s.data()), s.size(), lcp, ref_arena, lc_arena, index,
                                        false, header_max_arena, local_sbs[idx_r], nullptr, nullptr, nullptr, ef, er,
                                        nullptr);
                }
            });
        }
        for (auto& th : workers) th.join();

        i64 cur_fwd = exp_fwd, cur_rc = exp_rc;
        for (size_t idx_r = 0; idx_r < nrem; ++idx_r) {
            const auto& lsb = local_sbs[idx_r];
            sb.ops.insert(sb.ops.end(), lsb.ops.begin(), lsb.ops.end());
            sb.lens.insert(sb.lens.end(), lsb.lens.begin(), lsb.lens.end());
            sb.snp_cnts.insert(sb.snp_cnts.end(), lsb.snp_cnts.begin(), lsb.snp_cnts.end());
            sb.snp_gaps_u32.insert(sb.snp_gaps_u32.end(), lsb.snp_gaps_u32.begin(), lsb.snp_gaps_u32.end());
            sb.snp_alts_raw.insert(sb.snp_alts_raw.end(), lsb.snp_alts_raw.begin(), lsb.snp_alts_raw.end());
            sb.lit_raw.insert(sb.lit_raw.end(), lsb.lit_raw.begin(), lsb.lit_raw.end());
            sb.tandem_p.insert(sb.tandem_p.end(), lsb.tandem_p.begin(), lsb.tandem_p.end());
            if (has_lc) sb.lc_xor_raw.insert(sb.lc_xor_raw.end(), lsb.lc_xor_raw.begin(), lsb.lc_xor_raw.end());

            size_t lp = 0, op_p = 0, off_p = 0;
            i64 loc_fwd = 0, loc_rc = 0;
            while (op_p < lsb.ops.size()) {
                u8 op = lsb.ops[op_p++];
                if (op == OP_END_REC) break;
                size_t mlen = static_cast<size_t>(get_vint(lsb.lens.data(), lsb.lens.size(), lp));
                if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP) {
                    i64 d = zigzag_dec(get_vint(lsb.offs.data(), lsb.offs.size(), off_p));
                    i64 abs_off = loc_fwd + d;
                    loc_fwd = abs_off + static_cast<i64>(mlen);
                    put_vint(sb.offs, zigzag_enc(abs_off - cur_fwd));
                    cur_fwd = loc_fwd;
                } else if (op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                    i64 d = zigzag_dec(get_vint(lsb.offs.data(), lsb.offs.size(), off_p));
                    i64 abs_rc_end = loc_rc + d;
                    loc_rc = abs_rc_end - static_cast<i64>(mlen);
                    put_vint(sb.offs, zigzag_enc(abs_rc_end - cur_rc));
                    cur_rc = loc_rc;
                }
            }
        }
    } else {
        std::vector<IndexSpan> spans;
        for (size_t ri = 1; ri < fd.seqs.size(); ++ri) {
            const std::string& s = fd.seqs[ri];
            const u8* sp = reinterpret_cast<const u8*>(s.data());
            const u8* lcp = has_lc ? (*lc_in)[ri].data() : nullptr;
            spans.clear();
            bool will_append = (ref_arena.size() + s.size() <= header_max_arena);
            match_single_record(sp, s.size(), lcp, ref_arena, lc_arena, index, false, header_max_arena, sb, nullptr, nullptr,
                                nullptr, exp_fwd, exp_rc, will_append ? &spans : nullptr);
            if (will_append && !s.empty()) {
                size_t old_sz = ref_arena.size();
                ref_arena.insert(ref_arena.end(), sp, sp + s.size());
                if (has_lc) lc_arena.insert(lc_arena.end(), lcp, lcp + s.size());
                for (const auto& spn : spans) {
                    index.index_region(ref_arena.data(), old_sz + spn.start, spn.len, stride);
                }
            }
        }
    }

    sb.arena_limit = header_max_arena;
    return sb;
}
