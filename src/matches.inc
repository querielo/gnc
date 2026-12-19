template <int K_VAL> struct HashChainIndex {
    static constexpr int K = K_VAL;
    static constexpr u64 K_MASK = (K == 32) ? ~0ull : ((1ull << (2 * K)) - 1ull);
    static constexpr u32 EMPTY = 0xFFFFFFFFu;
    using KeyT = std::conditional_t<(K <= 16), u32, u64>;

    struct Entry {
        KeyT key;
        u32 pos;
        u32 prev;
    };

    std::vector<u32> head;
    std::vector<u8> tags;
    std::vector<Entry> entries;
    u32 mask = 0;

    HashChainIndex(size_t est_entries, int h_bits) {
        if (h_bits < 14) h_bits = 14;
        if (h_bits > 24) h_bits = 24;
        mask = (1u << h_bits) - 1u;
        head.assign(size_t{1} << h_bits, EMPTY);
        if (h_bits >= 22) tags.resize(head.size());
        entries.reserve(std::max<size_t>(1024, est_entries));
    }

    inline u32 bucket_of(KeyT key) const {
        if constexpr (K <= 16) {
            return static_cast<u32>((key * 0x9E3779B1u) >> 8) & mask;
        } else {
            u64 h = key ^ (key >> 23);
            h *= 0x2127599BF4325C37ull;
            return static_cast<u32>(h ^ (h >> 27)) & mask;
        }
    }

    // A missing bit rules out the key. Hits still check the full key.
    static u8 tag(KeyT key) { return static_cast<u8>(1u << (key & 7u)); }

    u32 first(KeyT key) const {
        const u32 h = bucket_of(key);
        return tags.empty() || (tags[h] & tag(key)) ? head[h] : EMPTY;
    }

    inline void insert(KeyT key, u32 pos) {
        u32 h = bucket_of(key);
        u32 idx = static_cast<u32>(entries.size());
        entries.push_back({key, pos, head[h]});
        head[h] = idx;
        if (!tags.empty()) tags[h] |= tag(key);
    }

    void index_region(const u8* ref, size_t start, size_t len, size_t stride) {
        if (len < K) return;
        size_t end = start + len;
        u64 fwd = 0;
        int valid = 0;
        for (size_t i = start; i < end; ++i) {
            u8 c = TBL.b2i[ref[i]];
            if (c < 4) {
                fwd = ((fwd << 2) | c) & K_MASK;
                if (++valid >= K) {
                    size_t kpos = i + 1 - K;
                    if ((kpos - start) % stride == 0) {
                        insert(static_cast<KeyT>(fwd), static_cast<u32>(kpos));
                    }
                }
            } else {
                fwd = 0;
                valid = 0;
            }
        }
    }
};

inline size_t extend_exact_fwd(const u8* a, const u8* b, size_t max_len) {
    size_t n = 0;
#ifdef GNC_HAS_AVX2
    while (n + 32 <= max_len) {
        __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + n));
        __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + n));
        u32 mask = static_cast<u32>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
        if (mask != 0xFFFFFFFFu) {
            return n + static_cast<size_t>(std::countr_zero(~mask));
        }
        n += 32;
    }
#elif defined(GNC_HAS_SSE2)
    while (n + 16 <= max_len) {
        __m128i va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a + n));
        __m128i vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + n));
        u32 mask = static_cast<u32>(_mm_movemask_epi8(_mm_cmpeq_epi8(va, vb)));
        if (mask != 0xFFFFu) {
            return n + static_cast<size_t>(std::countr_zero((~mask) & 0xFFFFu));
        }
        n += 16;
    }
#elif defined(GNC_HAS_NEON)
    while (n + 16 <= max_len) {
        uint8x16_t eq = vceqq_u8(vld1q_u8(a + n), vld1q_u8(b + n));
        if (vminvq_u8(eq) == 0) break;
        n += 16;
    }
#endif
    while (n + 8 <= max_len) {
        u64 x, y;
        std::memcpy(&x, a + n, 8);
        std::memcpy(&y, b + n, 8);
        u64 diff = x ^ y;
        if (diff) {
            return n + (static_cast<size_t>(std::countr_zero(diff)) >> 3);
        }
        n += 8;
    }
    while (n < max_len && a[n] == b[n]) ++n;
    return n;
}

inline size_t extend_exact_back_fwd(const u8* seq_end, const u8* ref_end, size_t max_b) {
    size_t b = 0;
#ifdef GNC_HAS_AVX2
    while (b + 32 <= max_b) {
        __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(seq_end - b - 32));
        __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ref_end - b - 32));
        u32 mask = static_cast<u32>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
        if (mask != 0xFFFFFFFFu) {
            return b + static_cast<size_t>(std::countl_zero(~mask));
        }
        b += 32;
    }
#elif defined(GNC_HAS_SSE2)
    while (b + 16 <= max_b) {
        __m128i va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(seq_end - b - 16));
        __m128i vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(ref_end - b - 16));
        u32 mask = static_cast<u32>(_mm_movemask_epi8(_mm_cmpeq_epi8(va, vb)));
        if (mask != 0xFFFFu) {
            return b + static_cast<size_t>(std::countl_zero(((~mask) & 0xFFFFu) << 16));
        }
        b += 16;
    }
#endif
    while (b < max_b && seq_end[-1 - static_cast<ptrdiff_t>(b)] == ref_end[-1 - static_cast<ptrdiff_t>(b)]) ++b;
    return b;
}

inline size_t extend_exact_rc(const u8* seq, const u8* ref_end, size_t max_len) {
    size_t k = 0;
#ifdef GNC_HAS_AVX2
    const __m256i rev16 = _mm256_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8,
                                           7, 6, 5, 4, 3, 2, 1, 0);
    const __m256i vA = _mm256_set1_epi8('A');
    const __m256i vC = _mm256_set1_epi8('C');
    const __m256i vG = _mm256_set1_epi8('G');
    const __m256i vT = _mm256_set1_epi8('T');
    while (k + 32 <= max_len) {
        __m256i r = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ref_end - k - 32));
        __m256i rrev = _mm256_permute2x128_si256(r, r, 0x01);
        rrev = _mm256_shuffle_epi8(rrev, rev16);
        __m256i mA = _mm256_cmpeq_epi8(rrev, vA);
        __m256i mC = _mm256_cmpeq_epi8(rrev, vC);
        __m256i mG = _mm256_cmpeq_epi8(rrev, vG);
        __m256i mT = _mm256_cmpeq_epi8(rrev, vT);
        __m256i ok = _mm256_or_si256(_mm256_or_si256(mA, mC), _mm256_or_si256(mG, mT));
        if (static_cast<u32>(_mm256_movemask_epi8(ok)) != 0xFFFFFFFFu) break;
        __m256i comp = _mm256_or_si256(_mm256_or_si256(_mm256_and_si256(mA, vT), _mm256_and_si256(mT, vA)),
                                       _mm256_or_si256(_mm256_and_si256(mC, vG), _mm256_and_si256(mG, vC)));
        __m256i s = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(seq + k));
        u32 mask = static_cast<u32>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(s, comp)));
        if (mask != 0xFFFFFFFFu) {
            return k + static_cast<size_t>(std::countr_zero(~mask));
        }
        k += 32;
    }
#endif
    while (k < max_len && seq[k] == TBL.comp_ascii[ref_end[-1 - static_cast<ptrdiff_t>(k)]]) ++k;
    return k;
}

inline void fast_rc_copy(char* dst, const u8* ref_end, size_t mlen) {
    size_t k = 0;
#ifdef GNC_HAS_AVX2
    const __m256i rev16 = _mm256_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8,
                                           7, 6, 5, 4, 3, 2, 1, 0);
    const __m256i vA = _mm256_set1_epi8('A');
    const __m256i vC = _mm256_set1_epi8('C');
    const __m256i vG = _mm256_set1_epi8('G');
    const __m256i vT = _mm256_set1_epi8('T');
    while (k + 32 <= mlen) {
        __m256i r = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ref_end - k - 32));
        __m256i rrev = _mm256_permute2x128_si256(r, r, 0x01);
        rrev = _mm256_shuffle_epi8(rrev, rev16);
        __m256i mA = _mm256_cmpeq_epi8(rrev, vA);
        __m256i mC = _mm256_cmpeq_epi8(rrev, vC);
        __m256i mG = _mm256_cmpeq_epi8(rrev, vG);
        __m256i mT = _mm256_cmpeq_epi8(rrev, vT);
        __m256i ok = _mm256_or_si256(_mm256_or_si256(mA, mC), _mm256_or_si256(mG, mT));
        if (static_cast<u32>(_mm256_movemask_epi8(ok)) == 0xFFFFFFFFu) {
            __m256i comp = _mm256_or_si256(_mm256_or_si256(_mm256_and_si256(mA, vT), _mm256_and_si256(mT, vA)),
                                           _mm256_or_si256(_mm256_and_si256(mC, vG), _mm256_and_si256(mG, vC)));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + k), comp);
            k += 32;
            continue;
        }
        for (size_t lim = k + 32; k < lim; ++k) {
            dst[k] = static_cast<char>(TBL.comp_ascii[ref_end[-1 - static_cast<ptrdiff_t>(k)]]);
        }
    }
#endif
    for (; k < mlen; ++k) {
        dst[k] = static_cast<char>(TBL.comp_ascii[ref_end[-1 - static_cast<ptrdiff_t>(k)]]);
    }
}

enum OpType : u8 {
    OP_LIT = 0,          // literal run -> appended to ref_arena (up to max_arena)
    OP_COPY_FWD = 1,     // exact forward copy from ref_arena[off .. off+len)
    OP_COPY_RC = 2,      // exact RC copy from ref_arena[off .. off+len)
    OP_COPY_FWD_SNP = 3, // forward copy + k bridged ACGT substitutions
    OP_COPY_RC_SNP = 4,  // RC copy + k bridged ACGT substitutions
    OP_TANDEM = 5,       // tandem repeat from current record [cur - period ..]
    OP_END_REC = 6,      // end of FASTA record
};

struct SnpsTmp {
    u32 rel_pos;
    u8 alt_idx; // 0=Ts, 1=Tv1, 2=Tv2
};

struct GncOptions {
    int zstd_level = 6;
    int threads = 1;
    bool max_mode = false;
    bool allow_aligned_panel = true;
    bool write_seek_index = false;
    bool aligned_contract = false;
    bool packed = false;
    bool interval_index = false;
};

static std::vector<u8> encode_chunked_literals(const std::vector<u8>& acgt_idx, bool max_mode, int threads) {
    const size_t N = acgt_idx.size();
    const size_t min_chunk = 262144u;
    size_t want_chunks = static_cast<size_t>(std::max(2, threads));
    size_t n_chunks = std::min<size_t>(want_chunks, std::max<size_t>(2u, N / min_chunk));
    std::vector<size_t> c_starts(n_chunks), c_lens(n_chunks);
    for (size_t i = 0; i < n_chunks; ++i) {
        size_t a = (N * i) / n_chunks;
        size_t b = (N * (i + 1)) / n_chunks;
        c_starts[i] = a;
        c_lens[i] = b - a;
    }
    std::vector<std::vector<u8>> enc(n_chunks);
    std::vector<std::thread> workers;
    workers.reserve(n_chunks);
    for (size_t i = 0; i < n_chunks; ++i) {
        workers.emplace_back([&, i]() {
            BinRangeEncoder rc;
            rc.out.reserve(c_lens[i] / 4 + 64);
            const u8* ptr = acgt_idx.data() + c_starts[i];
            const size_t clen = c_lens[i];
            if (max_mode) {
                DnaNeuralMixer model(clen);
                for (size_t k = 0; k < clen; ++k) model.encode_base(rc, ptr[k]);
            } else {
                DnaOrder6Model model;
                for (size_t k = 0; k < clen; ++k) model.encode_base(rc, ptr[k]);
            }
            if (rc.safe) {
                rc.finish();
                enc[i] = std::move(rc.out);
            }
        });
    }
    for (auto& t : workers) t.join();
    for (const auto& e : enc)
        if (e.empty()) return {};

    std::vector<u8> out;
    size_t total_c = 64;
    for (const auto& e : enc) total_c += e.size() + 16;
    out.reserve(total_c);
    put_vint(out, n_chunks);
    for (size_t i = 0; i < n_chunks; ++i) {
        put_vint(out, c_lens[i]);
        put_vint(out, enc[i].size());
    }
    for (size_t i = 0; i < n_chunks; ++i) {
        out.insert(out.end(), enc[i].begin(), enc[i].end());
    }
    return out;
}

static void decode_chunked_literals_range(const u8* lit_ptr, size_t comp_lit_sz, u64 total_lit, bool is_bma,
                                          size_t range_start, size_t range_end, std::vector<u8>& out_slice) {
    if (range_end > total_lit) range_end = static_cast<size_t>(total_lit);
    if (range_start >= range_end) {
        out_slice.clear();
        return;
    }
    size_t pos = 0;
    u64 n_chunks64 = get_vint(lit_ptr, comp_lit_sz, pos);
    if (n_chunks64 == 0 || n_chunks64 > 4096ull || n_chunks64 > comp_lit_sz) {
        throw std::runtime_error("corrupt chunked literal header");
    }
    size_t n_chunks = static_cast<size_t>(n_chunks64);
    std::vector<size_t> c_raw_start(n_chunks), c_raw_len(n_chunks), c_cmp_off(n_chunks), c_cmp_len(n_chunks);
    u64 sum_raw = 0, sum_cmp = 0;
    for (size_t i = 0; i < n_chunks; ++i) {
        u64 rl = get_vint(lit_ptr, comp_lit_sz, pos);
        u64 cl = get_vint(lit_ptr, comp_lit_sz, pos);
        if (rl > total_lit - sum_raw || cl > comp_lit_sz - pos - sum_cmp) {
            throw std::runtime_error("corrupt chunked literal table");
        }
        if (rl > 0 && (cl == 0 || rl > cl * 1024ULL + 4096ULL)) {
            throw std::runtime_error("corrupt chunked literal ratio");
        }
        c_raw_start[i] = static_cast<size_t>(sum_raw);
        c_raw_len[i] = static_cast<size_t>(rl);
        c_cmp_len[i] = static_cast<size_t>(cl);
        sum_raw += rl;
        sum_cmp += cl;
    }
    if (sum_raw != total_lit || pos + sum_cmp != comp_lit_sz) {
        throw std::runtime_error("corrupt chunked literal total size");
    }
    size_t cur_off = pos;
    for (size_t i = 0; i < n_chunks; ++i) {
        c_cmp_off[i] = cur_off;
        cur_off += c_cmp_len[i];
    }

    out_slice.resize(range_end - range_start);
    std::vector<size_t> active;
    for (size_t i = 0; i < n_chunks; ++i) {
        size_t a = c_raw_start[i], b = a + c_raw_len[i];
        if (b > range_start && a < range_end) active.push_back(i);
    }

    auto decode_one = [&](size_t ci) {
        size_t a = c_raw_start[ci];
        size_t clen = c_raw_len[ci];
        size_t stop_at = std::min<size_t>(clen, range_end - a);
        size_t keep_from = (range_start > a) ? (range_start - a) : 0u;
        BinRangeDecoder rc(lit_ptr + c_cmp_off[ci], c_cmp_len[ci]);
        if (is_bma) {
            DnaNeuralMixer model(clen);
            for (size_t k = 0; k < stop_at; ++k) {
                u8 b = TBL.i2b[model.decode_base(rc)];
                if (k >= keep_from) out_slice[(a + k) - range_start] = b;
            }
        } else {
            DnaOrder6Model model;
            for (size_t k = 0; k < stop_at; ++k) {
                u8 b = TBL.i2b[model.decode_base(rc)];
                if (k >= keep_from) out_slice[(a + k) - range_start] = b;
            }
        }
    };

    if (active.size() > 1) {
        std::vector<std::thread> workers;
        workers.reserve(active.size());
        for (size_t ci : active) workers.emplace_back([&, ci]() { decode_one(ci); });
        for (auto& t : workers) t.join();
    } else if (active.size() == 1) {
        decode_one(active[0]);
    }
}

struct StreamBundle {
    u64 arena_limit = 0;
    std::vector<u8> ops;
    std::vector<u8> lens;
    std::vector<u8> offs;
    std::vector<u8> snp_cnts;
    std::vector<u32> snp_gaps_u32;
    std::vector<u8> snp_alts_raw;
    std::vector<u8> lit_raw;
    std::vector<u8> tandem_p;
    std::vector<u8> lc_xor_raw; // optional: 0/1 per base for Full-FASTA soft-masking
};

// Backward edits are distances from the seed. Forward edits are zero-based offsets.
// Accept a new endpoint only on a strict score improvement to preserve tie breaking.
inline size_t xdrop(size_t limit, int penalty, int drop, std::vector<SnpsTmp>& edits, i32& best_score, bool backward,
                    auto exact, auto bases) {
    edits.clear();
    size_t pos = exact(0), best = pos, kept = 0;
    i32 score = best_score = static_cast<i32>(pos);
    while (pos < limit) {
        auto [sample, reference] = bases(pos);
        auto a = TBL.b2i[sample], b = TBL.b2i[reference];
        if (a >= 4 || b >= 4) break;
        score -= penalty;
        if (score < best_score - drop) break;
        edits.push_back({static_cast<u32>(pos + backward), TBL.alt_enc[b][a]});
        ++pos;
        auto run = exact(pos);
        pos += run;
        score += static_cast<i32>(run);
        if (score > best_score) {
            best_score = score;
            best = pos;
            kept = edits.size();
        }
    }
    edits.resize(kept);
    return best;
}

inline size_t extend_xdrop_fwd(const u8* seq, size_t n, const u8* ref, size_t m, int penalty, int drop,
                               std::vector<SnpsTmp>& edits, i32& score) {
    auto limit = std::min(n, m);
    return xdrop(
        limit, penalty, drop, edits, score, false, [&](size_t i) { return extend_exact_fwd(seq + i, ref + i, limit - i); },
        [&](size_t i) { return std::pair{seq[i], ref[i]}; });
}

inline size_t extend_xdrop_rc(const u8* seq, size_t n, const u8* ref, size_t end, int penalty, int drop,
                              std::vector<SnpsTmp>& edits, i32& score) {
    auto limit = std::min(n, end);
    return xdrop(
        limit, penalty, drop, edits, score, false,
        [&](size_t i) { return extend_exact_rc(seq + i, ref + end - i, limit - i); },
        [&](size_t i) { return std::pair{seq[i], TBL.comp_ascii[ref[end - 1 - i]]}; });
}

inline size_t extend_back(const u8* seq, size_t start, size_t lit, const u8* ref, size_t pos, size_t m, int penalty, int drop,
                          std::vector<SnpsTmp>& edits, bool reverse) {
    auto limit = std::min(start - lit, reverse ? m - pos : pos);
    auto bases = [&](size_t i) {
        u8 base = reverse ? TBL.comp_ascii[ref[pos + i]] : ref[pos - 1 - i];
        return std::pair{seq[start - 1 - i], base};
    };
    auto exact = [&](size_t i) {
        if (!reverse) return extend_exact_back_fwd(seq + start - i, ref + pos - i, limit - i);
        size_t j = i;
        while (j < limit) {
            auto [a, b] = bases(j);
            if (a != b) break;
            ++j;
        }
        return j - i;
    };
    i32 score;
    return xdrop(limit, penalty, drop, edits, score, true, exact, bases);
}
