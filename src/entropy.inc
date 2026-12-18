struct Tables {
    u8 b2i[256];        // ASCII -> 0..3 for ACGT, 4 otherwise
    u8 comp_ascii[256]; // ASCII -> complement ASCII
    u8 alt_enc[4][4];   // [ref_2bit][alt_2bit] -> 0 (transition), 1/2 (transversions)
    u8 alt_dec[4][3];   // [ref_2bit][0..2] -> alt ASCII
    u8 i2b[4] = {'A', 'C', 'G', 'T'};
    i16 stretch[4096]; // prob [1..4095] -> logit [-2048..+2048] (scaled by 256)
    u16 squash[4096];  // logit_idx [0..4095] (logit = idx - 2048) -> prob [1..4095]

    Tables() {
        std::fill(std::begin(b2i), std::end(b2i), 4);
        b2i['A'] = 0;
        b2i['C'] = 1;
        b2i['G'] = 2;
        b2i['T'] = 3;

        for (int i = 0; i < 256; ++i) comp_ascii[i] = static_cast<u8>(i);
        comp_ascii['A'] = 'T';
        comp_ascii['T'] = 'A';
        comp_ascii['C'] = 'G';
        comp_ascii['G'] = 'C';
        comp_ascii['N'] = 'N';

        const u8 order[4][3] = {{2, 1, 3}, {3, 0, 2}, {0, 3, 1}, {1, 2, 0}};
        for (int r = 0; r < 4; ++r) {
            for (int a = 0; a < 4; ++a) alt_enc[r][a] = 0;
            for (int k = 0; k < 3; ++k) {
                u8 a = order[r][k];
                alt_enc[r][a] = static_cast<u8>(k);
                alt_dec[r][k] = i2b[a];
            }
        }

        // Deterministic logit/sigmoid LUTs for 5-order neural DNA mixer
        stretch[0] = -2048;
        for (int p = 1; p < 4096; ++p) {
            double pr = static_cast<double>(p) / 4096.0;
            double lg = std::log(pr / (1.0 - pr)) * 256.0;
            int iv = static_cast<int>(std::llround(lg));
            if (iv < -2048) iv = -2048;
            if (iv > 2047) iv = 2047;
            stretch[p] = static_cast<i16>(iv);
        }
        for (int idx = 0; idx < 4096; ++idx) {
            double x = static_cast<double>(idx - 2048) / 256.0;
            double pr = 1.0 / (1.0 + std::exp(-x));
            int iv = static_cast<int>(std::llround(pr * 4096.0));
            if (iv < 1) iv = 1;
            if (iv > 4095) iv = 4095;
            squash[idx] = static_cast<u16>(iv);
        }
    }
};

static const Tables TBL;

struct BinRangeEncoder {
    u64 low = 0;
    u32 range = 0xFFFFFFFFu;
    u32 cache_size = 1;
    u8 cache = 0;
    std::vector<u8> out;
    // The legacy format renormalizes at most once per bit. A rare sequence of
    // low-probability branches can drive the range below its safe working floor.
    // Abort the candidate literal stream rather than emit an undecodable code.
    static constexpr u32 safe_floor = 1u << 20;
    bool safe = true;

    inline void shift_low() {
        u32 low_hi = static_cast<u32>(low >> 32);
        if (low_hi != 0 || static_cast<u32>(low) < 0xFF000000u) {
            u8 temp = cache;
            do {
                out.push_back(static_cast<u8>(temp + low_hi));
                temp = 0xFF;
            } while (--cache_size != 0);
            cache = static_cast<u8>(static_cast<u32>(low) >> 24);
        }
        ++cache_size;
        low = static_cast<u64>(static_cast<u32>(low) << 8);
    }

    inline void encode_bit(u16 prob, int bit) {
        if (!safe || range < safe_floor) {
            safe = false;
            return;
        }
        u32 bound = (range >> 12) * static_cast<u32>(prob);
        if (bit == 0) {
            range = bound;
        } else {
            low += bound;
            range -= bound;
        }
        if (range < 0x01000000u) {
            range <<= 8;
            shift_low();
        }
    }

    void finish() {
        for (int i = 0; i < 5; ++i) shift_low();
    }
};

struct BinRangeDecoder {
    const u8* ptr;
    const u8* end;
    u32 range = 0xFFFFFFFFu;
    u32 code = 0;

    BinRangeDecoder(const u8* data, size_t len) : ptr(data), end(data + len) {
        for (int i = 0; i < 5; ++i) {
            code = (code << 8) | (ptr < end ? *ptr++ : 0u);
        }
    }

    inline int decode_bit(u16 prob) {
        u32 bound = (range >> 12) * static_cast<u32>(prob);
        int bit;
        if (code < bound) {
            range = bound;
            bit = 0;
        } else {
            code -= bound;
            range -= bound;
            bit = 1;
        }
        if (range < 0x01000000u) {
            range <<= 8;
            code = (code << 8) | (ptr < end ? *ptr++ : 0u);
        }
        return bit;
    }
};

inline void update_prob12(u16& p, int bit, int shift) {
    if (bit == 0) {
        p = static_cast<u16>(p + ((4096u - p) >> shift));
        if (p > 4080) p = 4080;
    } else {
        p = static_cast<u16>(p - (p >> shift));
        if (p < 16) p = 16;
    }
}

struct DnaOrder6Model {
    std::array<u16, 4096 * 3> p;
    u32 ctx = 0;

    DnaOrder6Model() { p.fill(2048); }

    inline void encode_base(BinRangeEncoder& rc, u8 b) {
        u16* cp = &p[(ctx & 4095u) * 3];
        int b1 = (b >> 1) & 1;
        int b0 = b & 1;
        rc.encode_bit(cp[0], b1);
        update_prob12(cp[0], b1, 5);
        u16& psub = cp[1 + b1];
        rc.encode_bit(psub, b0);
        update_prob12(psub, b0, 5);
        ctx = ((ctx << 2) | b) & 4095u;
    }

    inline u8 decode_base(BinRangeDecoder& rc) {
        u16* cp = &p[(ctx & 4095u) * 3];
        int b1 = rc.decode_bit(cp[0]);
        update_prob12(cp[0], b1, 5);
        u16& psub = cp[1 + b1];
        int b0 = rc.decode_bit(psub);
        update_prob12(psub, b0, 5);
        u8 b = static_cast<u8>((b1 << 1) | b0);
        ctx = ((ctx << 2) | b) & 4095u;
        return b;
    }
};

struct DnaNeuralMixer {
    struct Cnt4 {
        u8 c[4];
    };
    struct Slot12 {
        u32 key;
        u32 last_pos;
        u8 c[4];
    }; // O12 and match state share one cache line

    std::vector<Cnt4> o2;    // 16        (64 B, L1)
    std::vector<Cnt4> o5;    // 1,024     (4 KiB, L1)
    std::vector<Cnt4> o5p;   // 3,072     (12 KiB, L1 — 3-bp codon frame phase!)
    std::vector<Cnt4> o7;    // 16,384    (64 KiB, L1/L2)
    std::vector<Cnt4> o9;    // 262,144   (1 MiB, L2/L3)
    std::vector<Slot12> o12; // 1M or 2M slots (12-24 MiB, L3) — zero extra match_tab cache miss
    std::vector<u8> hist;    // emitted 0..3 bases for MatchModel
    bool use_o12 = false;
    u32 mask12_slots = (1u << 20) - 1u;
    u32 shift12 = 12;
    static constexpr u32 EMPTY_POS = 0xFFFFFFFFu;

    std::vector<u32> inv_tab;

    u32 w[7]; // BMA weights kept around sum ~ 16384 via shift-only renorm every 4 bases
    u32 ctx2 = 0, ctx5 = 0, ctx7 = 0, ctx9 = 0, ctx12 = 0;
    u32 phase = 0;
    u32 pos_i = 0;
    u32 m_pos = EMPTY_POS;
    u32 m_len = 0;

    explicit DnaNeuralMixer(size_t n_bases)
        : o2(16, Cnt4{{0, 0, 0, 0}}), o5(1024, Cnt4{{0, 0, 0, 0}}), o5p(3072, Cnt4{{0, 0, 0, 0}}),
          o7(16384, Cnt4{{0, 0, 0, 0}}), o9(262144, Cnt4{{0, 0, 0, 0}}), inv_tab(4200, 0) {
        for (u32 d = 1; d < 4200; ++d) inv_tab[d] = (1u << 24) / d;
        use_o12 = (n_bases >= 250000);
        if (use_o12) {
            if (n_bases >= 4000000) {
                mask12_slots = (1u << 21) - 1u;
                shift12 = 11;
            }
            o12.assign(mask12_slots + 1u, Slot12{0xFFFFFFFFu, EMPTY_POS, {0, 0, 0, 0}});
            hist.resize(n_bases);
        }
        w[0] = 1024;
        w[1] = 4096;
        w[2] = 3072;
        w[3] = 4096;
        w[4] = 2048;
        w[5] = use_o12 ? 2048 : 0;
        w[6] = use_o12 ? 2048 : 0;
    }

    inline Slot12* lookup12() {
        u32 h = (ctx12 * 0x9E3779B1u) >> shift12;
        Slot12* sl = &o12[h & mask12_slots];
        if (sl->key != ctx12) {
            sl->key = ctx12;
            sl->last_pos = EMPTY_POS;
            sl->c[0] = sl->c[1] = sl->c[2] = sl->c[3] = 0;
        }
        return sl;
    }

    inline void bump_cnt(u8 c[4], u8 b, u32 max_tot) {
        c[b]++;
        u32 tot = static_cast<u32>(c[0]) + c[1] + c[2] + c[3];
        if (tot >= max_tot) {
            c[0] = static_cast<u8>((c[0] + 1) >> 1);
            c[1] = static_cast<u8>((c[1] + 1) >> 1);
            c[2] = static_cast<u8>((c[2] + 1) >> 1);
            c[3] = static_cast<u8>((c[3] + 1) >> 1);
        }
    }

    inline void predict4(const u8* cs[6], Slot12* sl12, u32 pk[7][4], u32 pmix[4]) {
        static constexpr u32 ALPHAS[6] = {16, 12, 12, 6, 3, 2};
        const int nm = use_o12 ? 6 : 5;
        u64 acc[4] = {0, 0, 0, 0};
        for (int k = 0; k < nm; ++k) {
            const u8* c = cs[k];
            u32 tot = static_cast<u32>(c[0]) + c[1] + c[2] + c[3];
            if (tot == 0 && k >= 3) {
                pk[k][0] = pk[k][1] = pk[k][2] = pk[k][3] = 1024;
                continue;
            }
            u32 wk = w[k];
            u32 al = ALPHAS[k];
            u32 den = (tot << 4) + (al << 2);
            u32 inv = inv_tab[den];
            for (int b = 0; b < 4; ++b) {
                u32 num = (static_cast<u32>(c[b]) << 4) + al;
                u32 pb = static_cast<u32>((static_cast<u64>(num) * inv) >> 12);
                pk[k][b] = pb;
                acc[b] += static_cast<u64>(wk) * pb;
            }
        }
        if (use_o12) {
            if (m_len == 0 && sl12->last_pos != EMPTY_POS && sl12->last_pos < pos_i) {
                m_pos = sl12->last_pos;
                m_len = 1;
            }
            if (m_len > 0 && m_pos < pos_i) {
                u8 mb = hist[m_pos];
                u32 pm = 2400u + std::min<u32>(m_len, 8u) * 200u;
                u32 po = (4096u - pm) / 3u;
                u32 wk = w[6];
                for (int b = 0; b < 4; ++b) {
                    u32 pb = (b == mb) ? pm : po;
                    pk[6][b] = pb;
                    acc[b] += static_cast<u64>(wk) * pb;
                }
            } else {
                pk[6][0] = pk[6][1] = pk[6][2] = pk[6][3] = 1024;
            }
        }

        u64 tot_acc = acc[0] + acc[1] + acc[2] + acc[3];
        unsigned sh = 16;
        while ((tot_acc >> sh) >= 4000ull) ++sh;
        for (int b = 0; b < 4; ++b) {
            pmix[b] = static_cast<u32>(acc[b] >> sh) + 1u;
        }
    }

    inline void update_bma(u8 b, const u32 pk[7][4], Cnt4& c2, Cnt4& c5, Cnt4& c5p, Cnt4& c7, Cnt4& c9, Slot12* c12) {
        const int nm = use_o12 ? 7 : 5;
        for (int k = 0; k < nm; ++k) {
            u32 nw = static_cast<u32>((static_cast<u64>(w[k]) * (2048u + pk[k][b])) >> 12);
            if (nw < 32) nw = 32;
            if (nw > 65536) nw = 65536;
            w[k] = nw;
        }
        if ((pos_i & 3u) == 3u) {
            u32 wsum = 0;
            for (int k = 0; k < nm; ++k) wsum += w[k];
            while (wsum > 24576u) {
                wsum = 0;
                for (int k = 0; k < nm; ++k) {
                    w[k] = std::max<u32>(32u, w[k] >> 1);
                    wsum += w[k];
                }
            }
            while (wsum < 8192u) {
                wsum = 0;
                for (int k = 0; k < nm; ++k) {
                    w[k] <<= 1;
                    wsum += w[k];
                }
            }
        }
        bump_cnt(c2.c, b, 250);
        bump_cnt(c5.c, b, 240);
        bump_cnt(c5p.c, b, 240);
        bump_cnt(c7.c, b, 200);
        bump_cnt(c9.c, b, 160);
        if (use_o12) {
            bump_cnt(c12->c, b, 96);
            if (m_len > 0 && m_pos < pos_i) {
                if (hist[m_pos] == b) {
                    ++m_pos;
                    if (m_len < 64) ++m_len;
                } else {
                    m_len = 0;
                    m_pos = EMPTY_POS;
                }
            }
            if (pos_i >= 12) c12->last_pos = pos_i;
            hist[pos_i] = b;
        }

        ctx2 = ((ctx2 << 2) | b) & 15u;
        ctx5 = ((ctx5 << 2) | b) & 1023u;
        ctx7 = ((ctx7 << 2) | b) & 16383u;
        ctx9 = ((ctx9 << 2) | b) & 262143u;
        ctx12 = ((ctx12 << 2) | b) & ((1u << 24) - 1u);
        phase = (phase == 2) ? 0 : (phase + 1);
        ++pos_i;
    }

    inline u16 clamp12(u32 v) const {
        if (v < 8) return 8;
        if (v > 4088) return 4088;
        return static_cast<u16>(v);
    }

    inline u16 ratio12(u32 num, u32 den) const {
        return clamp12(static_cast<u32>((static_cast<u64>(num) * inv_tab[den]) >> 12));
    }

    // Prediction and model updates must stay identical in both directions.
    u8 code_base(auto bit) {
        Cnt4& c2 = o2[ctx2];
        Cnt4& c5 = o5[ctx5];
        Cnt4& c5p = o5p[phase * 1024u + ctx5];
        Cnt4& c7 = o7[ctx7];
        Cnt4& c9 = o9[ctx9];
        Slot12* c12 = use_o12 ? lookup12() : nullptr;
        const u8* cs[6] = {c2.c, c5.c, c5p.c, c7.c, c9.c, c12 ? c12->c : nullptr};

        u32 pk[7][4], pmix[4];
        predict4(cs, c12, pk, pmix);
        u32 p01 = pmix[0] + pmix[1];
        u32 p23 = pmix[2] + pmix[3];
        u16 p_root = ratio12(p01, p01 + p23);
        int high = bit(p_root, 1);
        auto sub = high == 0 ? ratio12(pmix[0], p01) : ratio12(pmix[2], p23);
        u8 b = static_cast<u8>((high << 1) | bit(sub, 0));
        update_bma(b, pk, c2, c5, c5p, c7, c9, c12);
        return b;
    }
    void encode_base(BinRangeEncoder& rc, u8 base) {
        code_base([&](u16 p, int shift) {
            int b = (base >> shift) & 1;
            rc.encode_bit(p, b);
            return b;
        });
    }
    u8 decode_base(BinRangeDecoder& rc) {
        return code_base([&](u16 p, int) { return rc.decode_bit(p); });
    }
};

std::vector<u8> encode_snp_gaps_rc(const std::vector<u32>& gaps) {
    BinRangeEncoder rc;
    rc.out.reserve(gaps.size() + 16);
    u16 p_rem_nz[3] = {1400, 2700, 2700}; // P(rem == 0 | prev_rem): high after wobble SNP
    u16 p_rem12[3] = {2048, 2048, 2048};  // P(rem == 1 | rem != 0, prev_rem)
    u16 p_cls[4][32];
    for (int c = 0; c < 4; ++c)
        for (int i = 0; i < 32; ++i) p_cls[c][i] = 2048;
    u16 p_man[32][4];
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 4; ++j) p_man[i][j] = 2048;

    int prev_rem = 0;
    int prev_cb = 0;
    for (u32 g : gaps) {
        u32 d = g + 1u;
        int rem = static_cast<int>(d % 3u);
        u32 q = d / 3u;

        int nz = (rem != 0) ? 1 : 0;
        rc.encode_bit(p_rem_nz[prev_rem], nz);
        update_prob12(p_rem_nz[prev_rem], nz, 5);
        if (nz) {
            int r2 = (rem == 2) ? 1 : 0;
            rc.encode_bit(p_rem12[prev_rem], r2);
            update_prob12(p_rem12[prev_rem], r2, 5);
        }
        prev_rem = rem;

        int cls = (q == 0u) ? 0 : (32 - static_cast<int>(std::countl_zero(static_cast<u32>(q))));
        if (cls > 31) cls = 31;
        // Encode 5-bit cls MSB-first using tree index 1..31
        int node = 1;
        for (int b = 4; b >= 0; --b) {
            int bit = (cls >> b) & 1;
            rc.encode_bit(p_cls[prev_cb][node], bit);
            update_prob12(p_cls[prev_cb][node], bit, 5);
            node = (node << 1) | bit;
        }
        if (cls >= 2) {
            int mbits = cls - 1;
            // Top bit of mantissa
            int mhi = static_cast<int>((q >> (mbits - 1)) & 1u);
            rc.encode_bit(p_man[cls][0], mhi);
            update_prob12(p_man[cls][0], mhi, 5);
            if (mbits >= 2) {
                int m2 = static_cast<int>((q >> (mbits - 2)) & 1u);
                rc.encode_bit(p_man[cls][1 + mhi], m2);
                update_prob12(p_man[cls][1 + mhi], m2, 5);
                for (int b = mbits - 3; b >= 0; --b) {
                    rc.encode_bit(2048, static_cast<int>((q >> b) & 1u));
                }
            }
        }
        prev_cb = (cls <= 1) ? 0 : (cls <= 4 ? 1 : (cls <= 7 ? 2 : 3));
    }
    rc.finish();
    return rc.out;
}

std::vector<u32> decode_snp_gaps_rc(const u8* data, size_t len, size_t count) {
    if (count == 0) return {};
    if (count > (1ULL << 32) || (len == 0) || count > len * 512ULL + 4096ULL) {
        throw std::runtime_error("corrupt snp gap RC stream size");
    }
    std::vector<u32> out(count);
    BinRangeDecoder rc(data, len);
    u16 p_rem_nz[3] = {1400, 2700, 2700};
    u16 p_rem12[3] = {2048, 2048, 2048};
    u16 p_cls[4][32];
    for (int c = 0; c < 4; ++c)
        for (int i = 0; i < 32; ++i) p_cls[c][i] = 2048;
    u16 p_man[32][4];
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 4; ++j) p_man[i][j] = 2048;

    int prev_rem = 0;
    int prev_cb = 0;
    for (size_t i = 0; i < count; ++i) {
        int nz = rc.decode_bit(p_rem_nz[prev_rem]);
        update_prob12(p_rem_nz[prev_rem], nz, 5);
        int rem = 0;
        if (nz) {
            int r2 = rc.decode_bit(p_rem12[prev_rem]);
            update_prob12(p_rem12[prev_rem], r2, 5);
            rem = r2 ? 2 : 1;
        }
        prev_rem = rem;

        int node = 1;
        int cls = 0;
        for (int b = 4; b >= 0; --b) {
            int bit = rc.decode_bit(p_cls[prev_cb][node]);
            update_prob12(p_cls[prev_cb][node], bit, 5);
            node = (node << 1) | bit;
            cls = (cls << 1) | bit;
        }
        u32 q = 0;
        if (cls == 1) {
            q = 1u;
        } else if (cls >= 2) {
            int mbits = cls - 1;
            q = 1u << mbits;
            int mhi = rc.decode_bit(p_man[cls][0]);
            update_prob12(p_man[cls][0], mhi, 5);
            q |= static_cast<u32>(mhi) << (mbits - 1);
            if (mbits >= 2) {
                int m2 = rc.decode_bit(p_man[cls][1 + mhi]);
                update_prob12(p_man[cls][1 + mhi], m2, 5);
                q |= static_cast<u32>(m2) << (mbits - 2);
                for (int b = mbits - 3; b >= 0; --b) {
                    int bit = rc.decode_bit(2048);
                    q |= static_cast<u32>(bit) << b;
                }
            }
        }
        out[i] = q * 3u + static_cast<u32>(rem) - 1u;
        prev_cb = (cls <= 1) ? 0 : (cls <= 4 ? 1 : (cls <= 7 ? 2 : 3));
    }
    return out;
}

std::vector<u8> encode_snp_alts_rc(const std::vector<u8>& alts) {
    BinRangeEncoder rc;
    rc.out.reserve(alts.size() / 4 + 16);
    u16 p_ts[4] = {2800, 2800, 2800, 2800};
    u16 p_tv[4] = {2048, 2048, 2048, 2048};
    int prev = 0;
    for (u8 a : alts) {
        int is_tv = (a != 0) ? 1 : 0;
        rc.encode_bit(p_ts[prev], is_tv);
        update_prob12(p_ts[prev], is_tv, 5);
        if (is_tv) {
            int tv2 = (a == 2) ? 1 : 0;
            rc.encode_bit(p_tv[prev], tv2);
            update_prob12(p_tv[prev], tv2, 5);
        }
        prev = a;
    }
    rc.finish();
    return rc.out;
}

std::vector<u8> decode_snp_alts_rc(const u8* data, size_t len, size_t count) {
    if (count == 0) return {};
    if (count > (1ULL << 32) || (len == 0) || count > len * 2048ULL + 4096ULL) {
        throw std::runtime_error("corrupt snp alt RC stream size");
    }
    std::vector<u8> out;
    out.resize(count);
    BinRangeDecoder rc(data, len);
    u16 p_ts[4] = {2800, 2800, 2800, 2800};
    u16 p_tv[4] = {2048, 2048, 2048, 2048};
    int prev = 0;
    for (size_t i = 0; i < count; ++i) {
        int is_tv = rc.decode_bit(p_ts[prev]);
        update_prob12(p_ts[prev], is_tv, 5);
        u8 a = 0;
        if (is_tv) {
            int tv2 = rc.decode_bit(p_tv[prev]);
            update_prob12(p_tv[prev], tv2, 5);
            a = tv2 ? 2 : 1;
        }
        out[i] = a;
        prev = a;
    }
    return out;
}

std::vector<u8> zstd_compress_buf(const u8* src, size_t src_len, int level, int threads, bool long_mode) {
    if (src_len == 0) return {};
    ZSTD_CCtx* cctx = ZSTD_createCCtx();
    if (!cctx) throw std::runtime_error("ZSTD_createCCtx failed");
    ZSTD_CCtx_setParameter(cctx, ZSTD_c_compressionLevel, level);
    if (threads > 1 && src_len >= (1u << 18)) {
        ZSTD_CCtx_setParameter(cctx, ZSTD_c_nbWorkers, threads);
    }
    if (long_mode && src_len >= (1u << 20)) {
        ZSTD_CCtx_setParameter(cctx, ZSTD_c_enableLongDistanceMatching, 1);
        ZSTD_CCtx_setParameter(cctx, ZSTD_c_windowLog, 27);
    }
    size_t bound = ZSTD_compressBound(src_len);
    std::vector<u8> dst(bound);
    size_t csz = ZSTD_compress2(cctx, dst.data(), bound, src, src_len);
    ZSTD_freeCCtx(cctx);
    if (ZSTD_isError(csz)) {
        throw std::runtime_error(std::string("ZSTD compress error: ") + ZSTD_getErrorName(csz));
    }
    dst.resize(csz);
    return dst;
}

std::vector<u8> zstd_decompress_buf(const u8* src, size_t src_len, size_t expected_len) {
    if (expected_len == 0) return {};
    if (expected_len > (1ULL << 34)) {
        throw std::runtime_error("ZSTD expected size exceeds safety limit");
    }
    if (src_len == 0 || src == nullptr) {
        throw std::runtime_error("ZSTD empty compressed input");
    }
    unsigned long long fcs = ZSTD_getFrameContentSize(src, src_len);
    if (fcs == ZSTD_CONTENTSIZE_ERROR) {
        throw std::runtime_error("ZSTD invalid frame header");
    }
    if (fcs != ZSTD_CONTENTSIZE_UNKNOWN && fcs != static_cast<unsigned long long>(expected_len)) {
        throw std::runtime_error("ZSTD frame content size mismatch");
    }
    std::vector<u8> dst(expected_len);
    size_t dsz = ZSTD_decompress(dst.data(), expected_len, src, src_len);
    if (ZSTD_isError(dsz) || dsz != expected_len) {
        throw std::runtime_error("ZSTD decompress error or size mismatch");
    }
    return dst;
}

void split_literals_acgt(std::vector<u8>& acgt_idx, std::vector<u8>& exc_stream) {
    const size_t n = acgt_idx.size();
    std::vector<u8> exc_body;
    size_t prev_exc = 0;
    size_t exc_cnt = 0;
    size_t i = 0;
    auto split_until = [&](size_t end) {
        for (; i < end; ++i) {
            const u8 b = acgt_idx[i];
            const u8 code = TBL.b2i[b];
            acgt_idx[i] = code < 4 ? code : 0;
            if (code < 4) continue;
            put_vint(exc_body, i - prev_exc);
            exc_body.push_back(b);
            prev_exc = i + 1;
            ++exc_cnt;
        }
    };
#ifdef GNC_HAS_AVX2
    const __m256i vA = _mm256_set1_epi8('A');
    const __m256i vC = _mm256_set1_epi8('C');
    const __m256i vG = _mm256_set1_epi8('G');
    const __m256i vT = _mm256_set1_epi8('T');
    const __m256i v1 = _mm256_set1_epi8(1);
    const __m256i v2 = _mm256_set1_epi8(2);
    const __m256i v3 = _mm256_set1_epi8(3);
    while (i + 32 <= n) {
        __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acgt_idx.data() + i));
        __m256i mA = _mm256_cmpeq_epi8(v, vA);
        __m256i mC = _mm256_cmpeq_epi8(v, vC);
        __m256i mG = _mm256_cmpeq_epi8(v, vG);
        __m256i mT = _mm256_cmpeq_epi8(v, vT);
        __m256i ok = _mm256_or_si256(_mm256_or_si256(mA, mC), _mm256_or_si256(mG, mT));
        if (static_cast<u32>(_mm256_movemask_epi8(ok)) == 0xFFFFFFFFu) {
            __m256i idx = _mm256_or_si256(_mm256_and_si256(mC, v1),
                                          _mm256_or_si256(_mm256_and_si256(mG, v2), _mm256_and_si256(mT, v3)));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acgt_idx.data() + i), idx);
            i += 32;
            continue;
        }
        split_until(i + 32);
    }
#elif defined(GNC_HAS_SSE2)
    const __m128i vA = _mm_set1_epi8('A');
    const __m128i vC = _mm_set1_epi8('C');
    const __m128i vG = _mm_set1_epi8('G');
    const __m128i vT = _mm_set1_epi8('T');
    const __m128i v1 = _mm_set1_epi8(1);
    const __m128i v2 = _mm_set1_epi8(2);
    const __m128i v3 = _mm_set1_epi8(3);
    while (i + 16 <= n) {
        __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(acgt_idx.data() + i));
        __m128i mA = _mm_cmpeq_epi8(v, vA);
        __m128i mC = _mm_cmpeq_epi8(v, vC);
        __m128i mG = _mm_cmpeq_epi8(v, vG);
        __m128i mT = _mm_cmpeq_epi8(v, vT);
        __m128i ok = _mm_or_si128(_mm_or_si128(mA, mC), _mm_or_si128(mG, mT));
        if (_mm_movemask_epi8(ok) == 0xFFFF) {
            __m128i idx = _mm_or_si128(_mm_and_si128(mC, v1), _mm_or_si128(_mm_and_si128(mG, v2), _mm_and_si128(mT, v3)));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(acgt_idx.data() + i), idx);
            i += 16;
            continue;
        }
        split_until(i + 16);
    }
#endif
    split_until(n);
    exc_stream.clear();
    put_vint(exc_stream, exc_cnt);
    exc_stream.insert(exc_stream.end(), exc_body.begin(), exc_body.end());
}

std::vector<u8> pack_acgt_2bit(const std::vector<u8>& acgt_idx) {
    const size_t n = acgt_idx.size();
    std::vector<u8> out((n + 3) / 4, 0);
    for (size_t i = 0; i < n; ++i) {
        out[i >> 2] |= static_cast<u8>(acgt_idx[i] << ((i & 3) * 2));
    }
    return out;
}

std::vector<u8> unpack_acgt_2bit(const u8* buf, size_t buf_len, size_t n) {
    if (n == 0) return {};
    if (n > (1ULL << 34) || ((n + 3) / 4) > buf_len) {
        throw std::runtime_error("truncated 2-bit ACGT stream");
    }
    std::vector<u8> out(n);
    for (size_t i = 0; i < n; ++i) {
        out[i] = TBL.i2b[(buf[i >> 2] >> ((i & 3) * 2)) & 3u];
    }
    return out;
}

void apply_lit_exceptions(std::vector<u8>& raw_ascii, const u8* exc, size_t exc_len) {
    size_t pos = 0;
    u64 exc_cnt = get_vint(exc, exc_len, pos);
    if (exc_cnt > raw_ascii.size()) throw std::runtime_error("exc count exceeds literal size");
    size_t cur = 0;
    for (u64 k = 0; k < exc_cnt; ++k) {
        u64 gap = get_vint(exc, exc_len, pos);
        if (pos >= exc_len) throw std::runtime_error("truncated exc stream");
        u8 ch = exc[pos++];
        if (gap >= raw_ascii.size() - cur) throw std::runtime_error("exc index out of bounds");
        cur += static_cast<size_t>(gap);
        raw_ascii[cur] = ch;
        ++cur;
    }
}
