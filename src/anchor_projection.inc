// Compressed-domain provenance. Included by gnc.cpp after the light-stream loader.
// Root-oriented states are XOR masks, not decoded bases. Every retained segment
// denotes a contiguous output interval, a root origin, a direction and an XOR.
enum class MissingPolicy : u8 { ACGT = 0, EXACT = 1, IUPAC = 2 };
static thread_local bool legacy_event_projection = false;
static thread_local bool allow_unverified_alignment = false;
static thread_local double min_callable_frac = 0.10;
static thread_local bool containment_coverage = false;
static thread_local std::string pair_coverage_path;
static thread_local MissingPolicy missing_policy = MissingPolicy::ACGT;

static inline u8 iupac_mask(u8 ch) {
    switch (ch) {
    case 'A':
    case 'a': return 1u;
    case 'C':
    case 'c': return 2u;
    case 'G':
    case 'g': return 4u;
    case 'T':
    case 't':
    case 'U':
    case 'u': return 8u;
    case 'R':
    case 'r': return 1u | 4u;
    case 'Y':
    case 'y': return 2u | 8u;
    case 'S':
    case 's': return 2u | 4u;
    case 'W':
    case 'w': return 1u | 8u;
    case 'K':
    case 'k': return 4u | 8u;
    case 'M':
    case 'm': return 1u | 2u;
    case 'B':
    case 'b': return 2u | 4u | 8u;
    case 'D':
    case 'd': return 1u | 4u | 8u;
    case 'H':
    case 'h': return 1u | 2u | 8u;
    case 'V':
    case 'v': return 1u | 2u | 4u;
    case 'N':
    case 'n': return 15u;
    default: return 0u;
    }
}

static inline bool is_unambiguous_acgt(u8 ch) { return ch == 'A' || ch == 'C' || ch == 'G' || ch == 'T'; }

static inline const char* missing_policy_name() {
    if (missing_policy == MissingPolicy::EXACT) return "exact";
    if (missing_policy == MissingPolicy::IUPAC) return "iupac";
    return "acgt";
}

using AnchorInterval = std::pair<u64, u64>;
struct AnchorPiece {
    // Row lengths are at most 2^34. Keep flags in the same word as length.
    u64 out, root;
    u64 len : 56;
    signed step : 2; // -1/0/+1; 0 permits compressed period-one tandems
    unsigned change : 2;
    unsigned known : 1;
    signed strand : 2; // separately retained for zero-stride repeated coordinates
};
using AnchorPieces = std::vector<AnchorPiece>;
struct AnchorProjection {
    size_t M = 0, L = 0;
    u64 callable = 0;
    std::vector<u64> rec_lens;
    std::vector<u64> unique_bp;
    std::vector<AnchorInterval> core;
    std::vector<std::vector<AnchorInterval>> sample_unique;
    std::vector<std::vector<std::pair<u32, u8>>> sample_snps; // sorted (root_pos, code 0..2) per sample on unique_i
    std::unordered_map<u32, std::vector<std::pair<u32, u8>>> calls;
};

static u64 anchor_end(const AnchorPieces& v) { return v.empty() ? 0 : v.back().out + v.back().len; }
static u64 anchor_at(const AnchorPiece& p, u64 offset) {
    return p.step < 0 ? p.root - offset : p.root + (p.step > 0 ? offset : 0);
}
static void append_anchor(AnchorPieces& v, u64 len, u64 root, int step, u8 x, bool known, int strand = 0) {
    if (!len) return;
    if (!known) {
        root = 0;
        step = 0;
        x = 0;
        strand = 0;
    } else if (strand == 0)
        strand = step < 0 ? -1 : 1;
    const u64 end = anchor_end(v);
    if (!v.empty()) {
        auto& p = v.back();
        bool contiguous = false;
        if (p.known && known && p.step == step && p.change == x && p.strand == strand) {
            if (step < 0)
                contiguous = p.root >= p.len && p.root - p.len == root;
            else
                contiguous = p.root + (step > 0 ? p.len : 0) == root;
        } else if (!p.known && !known)
            contiguous = true;
        if (contiguous) {
            p.len += len;
            return;
        }
    }
    v.push_back({end, root, len, static_cast<int8_t>(step), x, known, static_cast<int8_t>(strand)});
}
static auto locate_piece(const AnchorPieces& v, u64 pos) {
    return std::lower_bound(v.begin(), v.end(), pos, [](const AnchorPiece& p, u64 x) { return p.out + p.len <= x; });
}

static void append_slice(AnchorPieces& dest, const AnchorPieces& v, u64 low, u64 len) {
    if (low > anchor_end(v) || len > anchor_end(v) - low) throw std::runtime_error("anchor source outside arena");
    for (auto it = locate_piece(v, low); it != v.end() && it->out < low + len; ++it) {
        const u64 a = std::max(low, it->out), b = std::min(low + len, it->out + it->len);
        append_anchor(dest, b - a, it->known ? anchor_at(*it, a - it->out) : 0, it->step, it->change, it->known, it->strand);
    }
}

static void reverse_pieces(AnchorPieces& v) {
    const u64 n = anchor_end(v);
    std::reverse(v.begin(), v.end());
    for (auto& p : v) {
        p.out = n - p.out - p.len;
        if (p.known) p.root = anchor_at(p, p.len - 1);
        p.step = -p.step;
        p.strand = -p.strand;
    }
}

static AnchorPieces anchor_slice(const AnchorPieces& v, u64 low, u64 len, bool rc = false) {
    AnchorPieces dest;
    append_slice(dest, v, low, len);
    if (rc) reverse_pieces(dest);
    return dest;
}
static void append_anchors(AnchorPieces& to, const AnchorPieces& from) {
    for (const auto& p : from) append_anchor(to, p.len, p.root, p.step, p.change, p.known, p.strand);
}
static void apply_anchor_edits(AnchorPieces& out, const AnchorPieces& v, const std::vector<std::pair<u64, u8>>& edits) {
    out.clear();
    size_t i = 0;
    for (const auto& p : v) {
        u64 start = 0;
        while (i < edits.size() && edits[i].first < p.out + p.len) {
            if (edits[i].first < p.out) throw std::runtime_error("unordered anchor edits");
            const u64 q = edits[i].first - p.out;
            append_anchor(out, q - start, p.known ? anchor_at(p, start) : 0, p.step, p.change, p.known, p.strand);
            constexpr u8 mx[3] = {2, 1, 3};
            append_anchor(out, 1, p.known ? anchor_at(p, q) : 0, p.step, p.change ^ mx[edits[i].second], p.known, p.strand);
            start = q + 1;
            ++i;
        }
        append_anchor(out, p.len - start, p.known && start < p.len ? anchor_at(p, start) : 0, p.step, p.change, p.known,
                      p.strand);
    }
    if (i != edits.size()) throw std::runtime_error("anchor edit outside copy");
}
static std::vector<AnchorInterval> unique_anchor_intervals(const AnchorPieces& pieces) {
    std::vector<std::pair<u64, i64>> events;
    for (const auto& p : pieces)
        if (p.known) {
            const u64 a = std::min(p.root, anchor_at(p, p.len - 1));
            const u64 b = std::max(p.root, anchor_at(p, p.len - 1)) + 1;
            const i64 multiplicity = p.step == 0 ? static_cast<i64>(p.len) : 1;
            // Adjacent substitutions need no extra coverage boundaries.
            const size_t n = events.size();
            if (n && events.back().first == a && events.back().second == -multiplicity)
                events.back().first = b;
            else if (n && events[n - 2].first == b && events[n - 2].second == multiplicity)
                events[n - 2].first = a;
            else {
                events.emplace_back(a, multiplicity);
                events.emplace_back(b, -multiplicity);
            }
        }
    std::sort(events.begin(), events.end());
    std::vector<AnchorInterval> result;
    i64 c = 0;
    u64 last = 0;
    for (size_t i = 0; i < events.size();) {
        const u64 p = events[i].first;
        if (c == 1 && last < p) {
            if (!result.empty() && result.back().second == last)
                result.back().second = p;
            else
                result.emplace_back(last, p);
        }
        do {
            c += events[i++].second;
        } while (i < events.size() && events[i].first == p);
        last = p;
    }
    return result;
}
static std::vector<AnchorInterval> intersect_anchor_intervals(const std::vector<AnchorInterval>& a,
                                                              const std::vector<AnchorInterval>& b) {
    std::vector<AnchorInterval> result;
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        auto lo = std::max(a[i].first, b[j].first), hi = std::min(a[i].second, b[j].second);
        if (lo < hi) result.emplace_back(lo, hi);
        if (a[i].second < b[j].second)
            ++i;
        else
            ++j;
    }
    return result;
}
static std::vector<AnchorInterval> subtract_anchor_intervals(const std::vector<AnchorInterval>& a,
                                                             const std::vector<AnchorInterval>& excl) {
    if (excl.empty() || a.empty()) return a;
    std::vector<AnchorInterval> out;
    size_t j = 0;
    for (auto [lo, hi] : a) {
        while (j < excl.size() && excl[j].second <= lo) ++j;
        size_t k = j;
        u64 cur = lo;
        while (k < excl.size() && excl[k].first < hi) {
            if (excl[k].first > cur) out.emplace_back(cur, excl[k].first);
            cur = std::max(cur, excl[k].second);
            if (cur >= hi) break;
            ++k;
        }
        if (cur < hi) out.emplace_back(cur, hi);
    }
    return out;
}
static u64 count_anchor_intervals(const std::vector<AnchorInterval>& v, u64 lo = 0,
                                  u64 hi = std::numeric_limits<u64>::max()) {
    u64 result = 0;
    auto it = std::lower_bound(v.begin(), v.end(), lo, [](const AnchorInterval& p, u64 x) { return p.second <= x; });
    for (; it != v.end() && it->first < hi; ++it) result += std::min(hi, it->second) - std::max(lo, it->first);
    return result;
}

// A second symbolic tape records only callability (not bases). Use the same
// arena admission rules as the decoder; process operations in emission order.
static bool callable_byte(u8 ch) {
    return missing_policy == MissingPolicy::EXACT ||
           (missing_policy == MissingPolicy::ACGT ? is_unambiguous_acgt(ch)
                                                  : (iupac_mask(ch) != 0 && ch != 'N' && ch != 'n'));
}
static std::vector<AnchorInterval> extract_ref0_non_acgt_intervals(const Mode1LiteStreams& st) {
    if (missing_policy == MissingPolicy::EXACT || st.s_exc.empty() || !st.num_recs) return {};
    std::vector<u64> missing_lit;
    size_t ep = 0;
    u64 cnt = get_vint(st.s_exc.data(), st.s_exc.size(), ep), lit_pos = 0;
    for (u64 i = 0; i < cnt; ++i) {
        u64 gap = get_vint(st.s_exc.data(), st.s_exc.size(), ep);
        if (ep >= st.s_exc.size() || lit_pos >= st.total_lit || gap >= st.total_lit - lit_pos)
            throw std::runtime_error("invalid literal exception");
        lit_pos += gap;
        if (!callable_byte(st.s_exc[ep++])) missing_lit.push_back(lit_pos);
        ++lit_pos;
    }
    AnchorPieces tape, arena;
    size_t op_p = 0, len_p = 0, off_p = 0, tp_p = 0, ei = 0;
    u64 lc = 0;
    i64 fwd = 0, rev = 0;
    while (op_p < st.ops.size()) {
        u8 op = st.ops[op_p++];
        if (op == OP_END_REC) break;
        u64 len = get_vint(st.lens.data(), st.lens.size(), len_p);
        AnchorPieces part;
        if (op == OP_LIT) {
            if (lc > st.total_lit || len > st.total_lit - lc) throw std::runtime_error("invalid root literal");
            u64 cur = lc;
            while (ei < missing_lit.size() && missing_lit[ei] < lc + len) {
                u64 q = missing_lit[ei++];
                append_anchor(part, q - cur, 0, 0, 0, false);
                append_anchor(part, 1, 0, 0, 0, true);
                cur = q + 1;
            }
            append_anchor(part, lc + len - cur, 0, 0, 0, false);
            lc += len;
        } else if (op == OP_TANDEM) {
            u64 period = get_vint(st.tandem_p.data(), st.tandem_p.size(), tp_p);
            u64 end = anchor_end(tape);
            if (!period || period > end) throw std::runtime_error("invalid root tandem");
            auto motif = anchor_slice(tape, end - period, period);
            if (motif.size() == 1)
                append_anchor(part, len, 0, 0, 0, motif[0].known);
            else {
                u64 rem = len;
                while (rem >= period) {
                    append_anchors(part, motif);
                    rem -= period;
                }
                if (rem) append_anchors(part, anchor_slice(motif, 0, rem));
            }
        } else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP || op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
            bool rc = op == OP_COPY_RC || op == OP_COPY_RC_SNP;
            i64 pred = rc ? rev : fwd;
            i64 delta = zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
            if ((delta > 0 && pred > std::numeric_limits<i64>::max() - delta) ||
                (delta < 0 && pred < std::numeric_limits<i64>::min() - delta))
                throw std::runtime_error("root offset overflow");
            i64 pos = pred + delta;
            if (pos < 0 || (rc && static_cast<u64>(pos) < len)) throw std::runtime_error("invalid root offset");
            u64 lo = static_cast<u64>(pos) - (rc ? len : 0);
            part = anchor_slice(arena, lo, len, rc);
            // Substitution opcodes act only on canonical ACGT; callability is unchanged.
            if (rc)
                rev = static_cast<i64>(lo);
            else
                fwd = static_cast<i64>(lo + len);
        } else
            throw std::runtime_error("unknown root opcode");
        append_anchors(tape, part);
        if (anchor_end(arena) <= st.max_arena && len <= st.max_arena - anchor_end(arena)) append_anchors(arena, part);
    }
    std::vector<AnchorInterval> bad;
    for (const auto& run : tape)
        if (run.known) bad.emplace_back(run.out, run.out + run.len);
    return bad;
}

// A virtual range for a tandem points back to one motif in the same row.
struct TandemRange {
    u64 start, pos, period;
    size_t row;
};

// Absolute queries keep the rows already. Index the admitted rows by end
// offset instead of duplicating every fragment in a second flat arena.
struct LiteralTape {
    std::vector<AnchorPieces> records;
    std::vector<TandemRange> repeats;
    std::vector<std::pair<u64, size_t>> admitted;

    void copy(AnchorPieces& out, const AnchorPieces& root, u64 pos, u64 len) const {
        if (pos < anchor_end(root)) {
            const u64 take = std::min(len, anchor_end(root) - pos);
            append_slice(out, root, pos, take);
            pos += take;
            len -= take;
        }
        if (!len) return;
        auto it =
            std::upper_bound(admitted.begin(), admitted.end(), pos, [](u64 p, const auto& entry) { return p < entry.first; });
        while (len) {
            const auto& [end, r] = *it++;
            const auto& row = records[r];
            const u64 take = std::min(len, end - pos);
            append_slice(out, row, anchor_end(row) - (end - pos), take);
            pos += take;
            len -= take;
        }
    }
};

// Trace either root coordinates for relative queries or literal offsets for
// exact symbol access. Only the former treats record zero as an identity map.
static u64 walk_pieces(const Mode1LiteStreams& st, size_t count, LiteralTape* tape, auto visit,
                       const std::vector<SeekRecEntry>* plan = nullptr, size_t single = SIZE_MAX) {
    // An indexed pass builds just the copy sources. A single deferred
    // record can then feed runs to a consumer against this frozen tape.
    const bool stream = single != SIZE_MAX;
    const bool literal_origins = tape != nullptr;
    u64 lit = 0, next_repeat = st.total_lit, arena_size = 0;
    AnchorPieces arena, part, edited;
    std::vector<std::pair<u64, u8>> edits;
    size_t op_p = 0, len_p = 0, off_p = 0, sc_p = 0, sg_p = 0, sa_p = 0, tp_p = 0;
    i64 fwd = 0, rev = 0;
    for (size_t r = stream ? single : 0; r < count; ++r) {
        if (plan) {
            const auto& e = plan->at(r);
            if (!stream && !e.retained) {
                tape->records.emplace_back();
                continue;
            }
            op_p = e.op_start;
            len_p = e.len_start;
            off_p = e.off_start;
            sc_p = e.sc_start;
            sg_p = sa_p = e.snp_start;
            tp_p = e.tp_start;
            lit = e.lit_start;
            fwd = e.exp_fwd;
            rev = e.exp_rc;
            arena_size = e.arena_before;
        }
        u64 emitted = 0;
        AnchorPieces current;
        bool ended = false;
        while (op_p < st.ops.size()) {
            const u8 op = st.ops[op_p++];
            if (op == OP_END_REC) {
                ended = true;
                break;
            }
            auto h = get_vint(st.lens.data(), st.lens.size(), len_p);
            const u64 cur = stream ? emitted : anchor_end(current);
            if (h == 0 || h > (1ULL << 34) || cur > (1ULL << 34) - h)
                throw std::runtime_error("invalid anchor record length");
            part.clear();
            if (op == OP_LIT) {
                if (h > st.total_lit - lit) throw std::runtime_error("literal stream underrun");
                if (r || literal_origins) append_anchor(part, h, lit, 1, 0, literal_origins);
                lit += h;
            } else if (op == OP_TANDEM) {
                auto p = get_vint(st.tandem_p.data(), st.tandem_p.size(), tp_p);
                if (!p || p > cur) throw std::runtime_error("invalid anchor tandem period");
                if (stream) {
                    if (p != 1) throw GncCorruptError("unexpected tandem period");
                    visit(h, part); // empty span repeats the preceding symbol
                    emitted += h;
                    continue;
                }
                if (tape && p == 1) {
                    const auto& m = current.back();
                    append_anchor(part, h, anchor_at(m, m.len - 1), 0, m.change, true, m.strand);
                } else if (tape) {
                    if (h > UINT64_MAX - next_repeat) throw GncCorruptError("tandem offset overflow");
                    tape->repeats.push_back({next_repeat, cur - p, p, r});
                    append_anchor(part, h, next_repeat, 1, 0, true);
                    next_repeat += h;
                } else if (r) {
                    auto motif = anchor_slice(current, cur - p, p);
                    if (motif.size() == 1 && (!motif[0].known || motif[0].step == 0 || p == 1)) {
                        const auto& m = motif[0];
                        append_anchor(part, h, m.root, 0, m.change, m.known, m.strand);
                    } else {
                        u64 rem = h;
                        while (rem >= p) {
                            append_anchors(part, motif);
                            rem -= p;
                        }
                        if (rem) append_anchors(part, anchor_slice(motif, 0, rem));
                    }
                }
            } else if (op == OP_COPY_FWD || op == OP_COPY_FWD_SNP || op == OP_COPY_RC || op == OP_COPY_RC_SNP) {
                const bool rc = op == OP_COPY_RC || op == OP_COPY_RC_SNP;
                const i64 delta = zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                const i64 pred = rc ? rev : fwd;
                if ((delta > 0 && pred > std::numeric_limits<i64>::max() - delta) ||
                    (delta < 0 && pred < std::numeric_limits<i64>::min() - delta))
                    throw std::runtime_error("anchor offset overflow");
                const i64 z = pred + delta;
                if (z < 0 || (rc && static_cast<u64>(z) < h) || (!rc && static_cast<u64>(z) > arena_size))
                    throw std::runtime_error("invalid anchor copy offset");
                const u64 lo = static_cast<u64>(z) - (rc ? h : 0);
                if (lo > arena_size || h > arena_size - lo) throw std::runtime_error("invalid anchor copy extent");
                if (rc)
                    rev = static_cast<i64>(lo);
                else
                    fwd = static_cast<i64>(lo + h);
                if (tape)
                    tape->copy(part, stream ? tape->records.front() : arena, lo, h);
                else if (r)
                    append_slice(part, arena, lo, h);
                if (rc) reverse_pieces(part);
                if (op == OP_COPY_FWD_SNP || op == OP_COPY_RC_SNP) {
                    u64 n = get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p), p = 0;
                    if (n > h) throw std::runtime_error("invalid anchor SNP count");
                    edits.clear();
                    for (u64 j = 0; j < n; ++j) {
                        if (sg_p >= st.snp_gaps_u32.size() || sa_p >= st.snp_alts.size())
                            throw std::runtime_error("truncated anchor SNP stream");
                        u64 gap = st.snp_gaps_u32[sg_p++];
                        u8 alt = st.snp_alts[sa_p++];
                        if (gap >= h - p || alt >= 3) throw std::runtime_error("invalid anchor SNP event");
                        p += gap;
                        edits.emplace_back(p++, alt);
                    }
                    if (!part.empty() && !edits.empty()) {
                        apply_anchor_edits(edited, part, edits);
                        part.swap(edited);
                    }
                }
            } else
                throw std::runtime_error("unknown anchor opcode");

            if (stream) {
                visit(h, part);
                emitted += h;
                continue;
            }
            if (!r && !literal_origins) append_anchor(part, h, cur, 1, 0, true);
            append_anchors(current, part);
            if (!r && h <= st.max_arena - arena_size) {
                append_anchors(arena, part);
                arena_size += h;
            }
        }
        if (!ended) throw std::runtime_error("missing anchor record terminator");
        if (stream) return lit;
        const auto n = anchor_end(current);
        if (r && n && n <= st.max_arena - arena_size) {
            arena_size += n;
            if (tape)
                tape->admitted.emplace_back(arena_size, r);
            else
                append_anchors(arena, current);
        }
        if (tape) {
            tape->records.push_back(std::move(current));
            visit(r, tape->records.back());
        } else
            visit(r, current);
    }
    if (!plan && count == st.num_recs && (op_p != st.ops.size() || sa_p != st.snp_alts.size() || lit != st.total_lit))
        throw std::runtime_error("trailing anchor structural events");
    return lit;
}

static AnchorProjection compute_anchor_projection(const ArchiveView& av, std::ostream* provenance = nullptr,
                                                  bool coverage_only = false) {
    auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
    AnchorProjection proj;
    proj.M = st.num_recs;
    proj.rec_lens.reserve(proj.M);
    proj.unique_bp.reserve(proj.M);
    proj.sample_unique.resize(proj.M);
    proj.sample_snps.resize(proj.M);
    std::vector<AnchorPieces> variants(proj.M);
    walk_pieces(st, proj.M, nullptr, [&](size_t r, const AnchorPieces& current) {
        const u64 rlen = anchor_end(current);
        proj.rec_lens.push_back(rlen);
        if (r == 0) {
            if (rlen > std::numeric_limits<u32>::max()) throw std::runtime_error("anchor coordinates exceed 32-bit limit");
            proj.L = rlen;
        }
        if (provenance) {
            for (const auto& piece : current) {
                char line[128]; // Four 64-bit decimals and three small signed fields.
                char* next = line;
                auto field = [&](auto value) {
                    next = std::to_chars(next, next + 20, value).ptr;
                    *next++ = '\t';
                };
                field(r);
                field(piece.out);
                field(piece.out + piece.len);
                if (piece.known) {
                    field(piece.root);
                    field(+piece.step);
                    field(+piece.strand);
                    field(+piece.change);
                } else {
                    next = std::copy_n("NA\tNA\tNA\tNA\t", 12, next);
                }
                next[-1] = '\n';
                provenance->write(line, next - line);
            }
        }
        auto unique = unique_anchor_intervals(current);
        proj.sample_unique[r] = unique;
        if (!coverage_only && r > 0) {
            for (const auto& p : current)
                if (p.known && p.change) variants[r].push_back(p);
        }
    });

    std::vector<AnchorInterval> bad_r0;
    if (missing_policy != MissingPolicy::EXACT) {
        bad_r0 = extract_ref0_non_acgt_intervals(st);
    }
    for (size_t r = 0; r < proj.M; ++r) {
        if (!bad_r0.empty()) proj.sample_unique[r] = subtract_anchor_intervals(proj.sample_unique[r], bad_r0);
        proj.unique_bp.push_back(count_anchor_intervals(proj.sample_unique[r]));
        proj.core = (r == 0) ? proj.sample_unique[r] : intersect_anchor_intervals(proj.core, proj.sample_unique[r]);
    }
    proj.callable = count_anchor_intervals(proj.core);

    if (coverage_only) return proj;
    constexpr u8 code[4] = {0, 1, 0, 2}; // nonzero XOR 1->Tv1, 2->Ts, 3->Tv2
    for (size_t r = 1; r < proj.M; ++r) {
        for (const auto& p : variants[r]) {
            const u64 lo = std::min(p.root, anchor_at(p, p.len - 1)), hi = std::max(p.root, anchor_at(p, p.len - 1)) + 1;
            auto itu = std::lower_bound(proj.sample_unique[r].begin(), proj.sample_unique[r].end(), lo,
                                        [](const AnchorInterval& x, u64 y) { return x.second <= y; });
            for (; itu != proj.sample_unique[r].end() && itu->first < hi; ++itu)
                for (u64 q = std::max(lo, itu->first); q < std::min(hi, itu->second); ++q)
                    proj.sample_snps[r].emplace_back(static_cast<u32>(q), code[p.change]);
        }
        std::sort(proj.sample_snps[r].begin(), proj.sample_snps[r].end());
        for (const auto& [q, c] : proj.sample_snps[r]) {
            auto it = std::lower_bound(proj.core.begin(), proj.core.end(), static_cast<u64>(q),
                                       [](const AnchorInterval& x, u64 y) { return x.second <= y; });
            if (it != proj.core.end() && q >= it->first && q < it->second) proj.calls[q].emplace_back(static_cast<u32>(r), c);
        }
    }
    return proj;
}

static bool in_intervals(const std::vector<AnchorInterval>& ivs, u64 q) {
    auto it = std::lower_bound(ivs.begin(), ivs.end(), q, [](const AnchorInterval& x, u64 y) { return x.second <= y; });
    return it != ivs.end() && q >= it->first && q < it->second;
}

struct PairwiseAnchorMetrics {
    std::vector<u64> dist;
    std::vector<u64> callable_bp;
    std::vector<double> callable_frac;
    std::vector<u64> record_lengths;
    std::vector<u8> defined;
};

static PairwiseAnchorMetrics compute_pairwise_anchor_distances(const AnchorProjection& proj) {
    const size_t M = proj.M;
    if (M && M > std::numeric_limits<size_t>::max() / M) throw std::runtime_error("distance matrix too large");
    PairwiseAnchorMetrics out;
    out.dist.assign(M * M, 0);
    out.callable_bp.assign(M * M, 0);
    out.callable_frac.assign(M * M, 0.0);
    out.defined.assign(M * M, 0);
    out.record_lengths = proj.rec_lens;

    for (size_t i = 0; i < M; ++i) {
        out.callable_bp[i * M + i] = proj.unique_bp[i];
        out.callable_frac[i * M + i] =
            (proj.rec_lens[i] > 0) ? (static_cast<double>(proj.unique_bp[i]) / static_cast<double>(proj.rec_lens[i])) : 0.0;
        out.defined[i * M + i] = (proj.unique_bp[i] > 0) ? 1 : 0;
        for (size_t j = i + 1; j < M; ++j) {
            auto pij = intersect_anchor_intervals(proj.sample_unique[i], proj.sample_unique[j]);
            u64 cbp = count_anchor_intervals(pij);
            u64 denom = containment_coverage ? std::min(proj.rec_lens[i], proj.rec_lens[j])
                                             : std::max(proj.rec_lens[i], proj.rec_lens[j]);
            double cfrac = (denom > 0) ? (static_cast<double>(cbp) / static_cast<double>(denom)) : 0.0;
            out.callable_bp[i * M + j] = out.callable_bp[j * M + i] = cbp;
            out.callable_frac[i * M + j] = out.callable_frac[j * M + i] = cfrac;
            bool ok = (cbp > 0 && cfrac >= min_callable_frac);
            out.defined[i * M + j] = out.defined[j * M + i] = ok ? 1 : 0;
            if (cbp == 0) continue;

            const auto& si = proj.sample_snps[i];
            const auto& sj = proj.sample_snps[j];
            size_t a = 0, b = 0;
            u64 diffs = 0;
            while (a < si.size() && b < sj.size()) {
                if (si[a].first == sj[b].first) {
                    if (si[a].second != sj[b].second && in_intervals(pij, si[a].first)) ++diffs;
                    ++a;
                    ++b;
                } else if (si[a].first < sj[b].first) {
                    if (in_intervals(pij, si[a].first)) ++diffs;
                    ++a;
                } else {
                    if (in_intervals(pij, sj[b].first)) ++diffs;
                    ++b;
                }
            }
            while (a < si.size()) {
                if (in_intervals(pij, si[a].first)) ++diffs;
                ++a;
            }
            while (b < sj.size()) {
                if (in_intervals(pij, sj[b].first)) ++diffs;
                ++b;
            }
            out.dist[i * M + j] = out.dist[j * M + i] = diffs;
        }
    }
    return out;
}

static std::vector<u64> anchor_distances(const AnchorProjection& proj) {
    if (proj.M && proj.M > std::numeric_limits<size_t>::max() / proj.M) throw std::runtime_error("distance matrix too large");
    std::vector<u64> d(proj.M * proj.M, 0);
    std::vector<u8> alleles(proj.M);
    for (const auto& [p, calls] : proj.calls) {
        (void)p;
        std::fill(alleles.begin(), alleles.end(), 0);
        for (auto [r, c] : calls) alleles[r] = c + 1;
        for (size_t i = 0; i < proj.M; ++i)
            for (size_t j = i + 1; j < proj.M; ++j)
                if (alleles[i] != alleles[j]) {
                    ++d[i * proj.M + j];
                    ++d[j * proj.M + i];
                }
    }
    return d;
}

// All population operators use this same conservative common-column mask.
static u64 compute_mode2_pop_callable_mask(const AlignedPanelCompressed& ap, std::vector<u8>& col_bad) {
    col_bad.assign(ap.n, 0);
    if (missing_policy == MissingPolicy::EXACT) return ap.n;
    for (size_t p = 0; p < ap.n; ++p) col_bad[p] = !callable_byte(static_cast<u8>(ap.root[p]));
    for (const auto& grp : ap.groups)
        for (const auto& [p, ch] : grp.items)
            if (!callable_byte(ch)) col_bad[p] = 1;
    return ap.n - std::count(col_bad.begin(), col_bad.end(), u8{1});
}
static std::vector<AnchorInterval> callable_intervals(const std::vector<u8>& bad) {
    std::vector<AnchorInterval> out;
    for (size_t i = 0; i < bad.size();) {
        if (bad[i]) {
            ++i;
            continue;
        }
        size_t j = i + 1;
        while (j < bad.size() && !bad[j]) ++j;
        out.emplace_back(i, j);
        i = j;
    }
    return out;
}
static std::vector<u64> mode2_sample_callable(const AlignedPanelCompressed& ap) {
    u64 root_good = 0;
    for (u8 ch : ap.root) root_good += callable_byte(ch);
    std::vector<u64> counts(ap.m, root_good);
    for (const auto& grp : ap.groups) {
        i64 delta = 0;
        for (const auto& [p, ch] : grp.items)
            delta += static_cast<int>(callable_byte(ch)) - static_cast<int>(callable_byte(static_cast<u8>(ap.root[p])));
        for (u32 sample : grp.carriers) counts[sample] = static_cast<u64>(static_cast<i64>(counts[sample]) + delta);
    }
    return counts;
}
static void cmd_coverage(const std::string& path, const std::string& out_path, const std::string& provenance_path = "") {
    auto bytes = read_binary_file(path);
    auto av = inspect_archive_wrapper(bytes);
    AnchorProjection p;
    std::ofstream provenance;
    if (!provenance_path.empty()) {
        if (av.core_mode == 2) throw std::runtime_error("--provenance exports structural Mode-1/3 coordinates only");
        if (provenance_path == out_path || provenance_path == path)
            throw std::runtime_error("provenance path must be distinct");
        provenance.open(provenance_path);
        if (!provenance) throw std::runtime_error("cannot open provenance output");
        provenance << "record_idx\tout_start\tout_end\troot_first\tstep\tstrand\txor_mask\n";
    }
    if (av.core_mode == 2) {
        const auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        p.M = ap.m;
        p.L = ap.n;
        std::vector<u8> bad;
        p.callable = compute_mode2_pop_callable_mask(ap, bad);
        p.core = callable_intervals(bad);
        p.unique_bp = mode2_sample_callable(ap);
    } else
        p = compute_anchor_projection(av, provenance.is_open() ? &provenance : nullptr, true);
    if (!out_path.empty()) {
        std::ofstream out(out_path);
        if (!out) throw std::runtime_error("cannot open coverage output");
        out << "start\tend\n";
        for (auto [a, b] : p.core) out << a << '\t' << b << '\n';
    }
    std::cout << "{\"scope\":\"" << (av.core_mode == 2 ? "aligned_columns" : "unique_structural_root_ancestry")
              << "\",\"missing_policy\":\"" << missing_policy_name() << "\",\"backbone_len\":" << p.L
              << ",\"callable_bp\":" << p.callable << ",\"zero_sequence_decode\":true,\"sample_unique_bp\":[";
    for (size_t i = 0; i < p.unique_bp.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << p.unique_bp[i];
    }
    std::cout << "],\"core_intervals\":" << p.core.size() << "}\n";
}
