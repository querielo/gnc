struct Mode1LiteStreams {
    u64 num_recs = 0;
    u64 total_lit = 0;
    u64 total_snps = 0;
    u64 max_arena = 0;
    u8 alt_codec_id = 0;
    u8 gap_codec_id = 0;
    u8 lit_codec_id = 0;
    bool has_lc = false;
    const u8* lit_ptr = nullptr;
    size_t comp_lit_sz = 0;
    std::vector<u8> ops, lens, offs, snp_cnts, s_exc, tandem_p, snp_alts;
    std::vector<u32> snp_gaps_u32;
};

static auto locate_mode1_streams(const u8* data, size_t len, size_t& pos, Mode1LiteStreams& st,
                                 const u8*& alt_ptr, size_t& alt_size) {
    pos = 5;
    st.num_recs = get_vint(data, len, pos);
    st.total_lit = get_vint(data, len, pos);
    st.total_snps = get_vint(data, len, pos);
    st.max_arena = get_vint(data, len, pos);
    u64 codec_flags = get_vint(data, len, pos);
    if (codec_flags > 3ull) throw std::runtime_error("invalid codec flags");
    st.alt_codec_id = static_cast<u8>(codec_flags & 1ull);
    st.gap_codec_id = static_cast<u8>((codec_flags >> 1) & 1ull);
    if (pos + 2 > len) throw std::runtime_error("truncated GNC header");
    st.lit_codec_id = data[pos++];
    if (st.lit_codec_id > 5u) throw std::runtime_error("invalid literal codec id");
    u8 lc_flag = data[pos++];
    if (lc_flag > 1u) throw std::runtime_error("invalid lc flag");
    st.has_lc = (lc_flag != 0);
    u64 comp_lit64 = get_vint(data, len, pos);
    u64 comp_alts64 = get_vint(data, len, pos);

    const auto headers = read_stream_headers<8>(data, len, pos);
    if (comp_lit64 > len - pos || comp_alts64 > len - pos - comp_lit64) {
        throw std::runtime_error("truncated payload");
    }
    st.comp_lit_sz = static_cast<size_t>(comp_lit64);
    alt_size = static_cast<size_t>(comp_alts64);
    st.lit_ptr = data + pos;
    pos += st.comp_lit_sz;
    alt_ptr = data + pos;
    pos += alt_size;
    return headers;
}

Mode1LiteStreams load_mode1_lite(const u8* data, size_t len, bool need_offs, bool need_gaps, bool need_alts, bool need_exc) {
    size_t pos, comp_alts_sz;
    const u8* alt_ptr;
    Mode1LiteStreams st;
    const auto headers = locate_mode1_streams(data, len, pos, st, alt_ptr, comp_alts_sz);

    std::array<bool, 8> want = {true, true, need_offs, true, need_gaps, need_exc, need_exc, false};
    auto z_dec = read_streams(data, len, pos, headers, &want);

    if (st.num_recs > z_dec[0].size() || st.total_lit > (1ULL << 34) || st.total_snps > (1ULL << 32)) {
        throw std::runtime_error("corrupt GNC header counts");
    }

    st.ops = std::move(z_dec[0]);
    st.lens = std::move(z_dec[1]);
    st.offs = std::move(z_dec[2]);
    st.snp_cnts = std::move(z_dec[3]);
    st.s_exc = std::move(z_dec[5]);
    st.tandem_p = std::move(z_dec[6]);

    if (need_alts && st.total_snps > 0) {
        st.snp_alts = (st.alt_codec_id == 1) ? zstd_decompress_buf(alt_ptr, comp_alts_sz, static_cast<size_t>(st.total_snps))
                                             : decode_snp_alts_rc(alt_ptr, comp_alts_sz, static_cast<size_t>(st.total_snps));
    }
    if (need_gaps && st.total_snps > 0) {
        if (st.gap_codec_id == 1) {
            st.snp_gaps_u32 = decode_snp_gaps_rc(z_dec[4].data(), z_dec[4].size(), static_cast<size_t>(st.total_snps));
        } else {
            if (st.total_snps > z_dec[4].size()) throw std::runtime_error("truncated vint snp gaps");
            st.snp_gaps_u32.resize(static_cast<size_t>(st.total_snps));
            size_t gp = 0;
            for (size_t i = 0; i < st.total_snps; ++i) {
                st.snp_gaps_u32[i] = static_cast<u32>(get_vint(z_dec[4].data(), z_dec[4].size(), gp));
            }
        }
    }
    return st;
}

std::vector<u8> decode_lit_prefix(const Mode1LiteStreams& st, size_t prefix_lit) {
    require_decode("structural literal decoding");
    size_t want = std::min<size_t>(prefix_lit, static_cast<size_t>(st.total_lit));
    auto lit_raw = decode_literals(st.lit_ptr, st.comp_lit_sz, st.lit_codec_id, st.total_lit, want);
    if (!want) return lit_raw;
    // Apply only literal exceptions falling within [0, want)
    size_t p = 0, cur = 0;
    if (st.s_exc.size() > 0) {
        u64 cnt = get_vint(st.s_exc.data(), st.s_exc.size(), p);
        if (cnt > st.total_lit) throw std::runtime_error("corrupt lit exc count");
        for (u64 i = 0; i < cnt; ++i) {
            u64 gap = get_vint(st.s_exc.data(), st.s_exc.size(), p);
            if (p >= st.s_exc.size()) throw std::runtime_error("truncated lit exc");
            u8 ch = st.s_exc[p++];
            if (gap >= want - cur) break;
            cur += static_cast<size_t>(gap);
            lit_raw[cur] = ch;
            ++cur;
        }
    }
    return lit_raw;
}

#include "anchor_projection.inc"

// GNC stores ACGT low pair first. UCSC stores TCAG high pair first.
// Work backwards to allow the output to reuse the packed input buffer.
template <bool ucsc>
static void unpack_pairs(char* dest, const u8* src, size_t skip, size_t n) {
    static constexpr auto table = [] {
        std::array<std::array<char, 4>, 256> bases{};
        for (unsigned b = 0; b < 256; ++b)
            for (unsigned j = 0; j < 4; ++j)
                bases[b][j] = (ucsc ? "TCAG" : "ACGT")[(b >> (2 * (ucsc ? 3 - j : j))) & 3];
        return bases;
    }();
    while (n && (skip + n) % 4) {
        --n;
        dest[n] = table[src[(skip + n) / 4]][(skip + n) % 4];
    }
    while (n >= 4) {
        n -= 4;
        std::memcpy(dest + n, table[src[(skip + n) / 4]].data(), 4);
    }
    if (n) std::memcpy(dest, table[src[0]].data() + skip, n);
}

// A structural row is a view into literal storage. Copies, complements and
// edits are resolved on access. Only requested output spans become strings.
class StructuralRows : private LiteralTape {
    std::vector<u8> literals;
    const u8* bits = nullptr;
    u64 literal_count = 0;

    // One bit per literal only when there are exceptions. Rank selects
    // the original byte without expanding the packed ACGT stream.
    struct Exceptions {
        u64 mask = 0, rank = 0;
    };
    std::vector<Exceptions> blocks;
    std::vector<u8> exceptions;

    void index_exceptions(const u8* data, size_t size) {
        if (!size) return;
        size_t p = 0;
        auto next = [&] { return get_vint(data, size, p); };
        const u64 count = next();
        if (count > literal_count) throw GncCorruptError("invalid exception count");
        if (count) blocks.resize((literal_count + 63) / 64);
        u64 pos = 0;
        for (u64 j = 0; j < count; ++j) {
            const u64 gap = next();
            if (gap >= literal_count - pos || p >= size) throw GncCorruptError("invalid literal exception");
            pos += gap;
            auto& block = blocks[pos / 64];
            if (!block.mask) block.rank = j;
            block.mask |= u64{1} << (pos % 64);
            exceptions.push_back(data[p++]);
            ++pos;
        }
        if (p != size) throw GncCorruptError("trailing literal exceptions");
    }

    // Values 0..3 are packed codes. Tag other bytes to preserve all symbols.
    unsigned symbol(u64 pos) const {
        if (!bits) {
            const u8 ch = literals[pos], c = TBL.b2i[ch];
            return c < 4 ? c : 256u + ch;
        }
        if (!blocks.empty()) {
            const auto& b = blocks[pos / 64];
            const u64 bit = u64{1} << (pos % 64);
            if (b.mask & bit) return 256u + exceptions[b.rank + std::popcount(b.mask & (bit - 1))];
        }
        return (bits[pos / 4] >> (2 * (pos % 4))) & 3u;
    }

  public:
    bool packed() const { return bits != nullptr; }

    StructuralRows(const u8* pairs, u64 count, const u8* data, size_t size) : bits(pairs), literal_count(count) {
        index_exceptions(data, size);
    }

    void emit_run(u64 pos, u64 len, int step, unsigned change, bool reverse, auto emit) const {
        const unsigned flip = change ^ (reverse ? 3u : 0u);
        for (u64 j = 0; j < len; ++j, pos += step) {
            const auto c = symbol(pos);
            if (c >= 4 && change) throw GncCorruptError("substitution on non-ACGT base");
            emit(c ^ flip);
        }
    }

    using Visitor = std::function<void(size_t, const StructuralRows&)>;
    explicit StructuralRows(const Mode1LiteStreams& st, size_t count = SIZE_MAX, Visitor visit = {},
                            const std::vector<SeekRecEntry>* plan = nullptr) {
        count = std::min<size_t>(count, st.num_recs);
        if (count > st.ops.size()) throw GncCorruptError("missing record terminators");
        records.reserve(count);
        // A complete walk needs exactly total_lit symbols. Neither input
        // depends on the other, so build the directory during entropy decoding.
        auto trace = [&] {
            return walk_pieces(
                st, count, this,
                [&](size_t i, const AnchorPieces&) {
                    if (visit) visit(i, *this);
                    // Only admitted records can supply later copies.
                    if (visit && i && (admitted.empty() || admitted.back().second != i))
                        AnchorPieces{}.swap(records.back());
                    else
                        records.back().shrink_to_fit();
                },
                plan);
        };
        literal_count = st.total_lit;
        if (st.lit_codec_id == 3) {
            if (literal_count > (1ull << 34) || st.comp_lit_sz != (literal_count + 3) / 4)
                throw GncCorruptError("invalid packed literal size");
            bits = st.lit_ptr;
            index_exceptions(st.s_exc.data(), st.s_exc.size());
            trace();
        } else if (count == st.num_recs && st.total_lit >= 262144) {
            require_decode("structural literal decoding");
            auto pending = std::async(std::launch::async, trace);
            literals = decode_lit_prefix(st, st.total_lit);
            pending.get();
        } else {
            literals = decode_lit_prefix(st, trace());
        }
    }
    explicit StructuralRows(const ArchiveView& av)
        : StructuralRows(load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true)) {}

    struct Row {
        const AnchorPieces& pieces;
        const StructuralRows& owner;
        mutable size_t cursor = 0;

        size_t size() const { return anchor_end(pieces); }

        unsigned code(size_t i) const {
            if (i >= size()) throw GncCorruptError("position outside record");
            if (i == pieces[cursor].out + pieces[cursor].len) ++cursor;
            if (i - pieces[cursor].out >= pieces[cursor].len) {
                cursor = locate_piece(pieces, i) - pieces.begin();
            }
            const auto& p = pieces[cursor];
            u64 offset = anchor_at(p, i - p.out);
            bool reverse = p.strand < 0;
            u8 change = p.change;
            // Each jump goes to an earlier motif. Repeats never expand into
            // one descriptor per occurrence, even through nested copies.
            while (offset >= owner.literal_count) {
                auto it = std::upper_bound(owner.repeats.begin(), owner.repeats.end(), offset,
                                           [](u64 pos, const TandemRange& t) { return pos < t.start; });
                if (it == owner.repeats.begin()) throw GncCorruptError("invalid literal offset");
                const auto& t = *--it;
                const auto pos = t.pos + (offset - t.start) % t.period;
                const auto& motif = owner.records[t.row];
                const auto& src = *locate_piece(motif, pos);
                offset = anchor_at(src, pos - src.out);
                reverse ^= src.strand < 0;
                change ^= src.change;
            }
            const unsigned c = owner.symbol(offset);
            if (c < 4) return c ^ change ^ (reverse ? 3u : 0u);
            if (change) throw GncCorruptError("substitution on non-ACGT base");
            return reverse ? 256u + TBL.comp_ascii[static_cast<u8>(c)] : c;
        }

        // The common case visits a run of packed pairs without per-base
        // directory lookups. Tandems still use the shared motif resolver.
        void each_code(auto emit) const {
            for (const auto& p : pieces) {
                // Adjacent literals and virtual repeats can coalesce. A direct run must
                // stay inside the literal stream through its last symbol.
                if (p.root >= owner.literal_count || (p.step > 0 && p.len > owner.literal_count - p.root)) {
                    for (u64 j = 0; j < p.len; ++j) emit(code(p.out + j));
                    continue;
                }
                owner.emit_run(p.root, p.len, p.step, p.change, p.strand < 0, emit);
            }
        }

        u8 operator[](size_t i) const {
            const unsigned c = code(i);
            return c < 4 ? TBL.i2b[c] : static_cast<u8>(c);
        }

        // Contiguous literal runs can be consumed without a lookup per byte.
        void read(char* dest, size_t pos, size_t n) const {
            if (pos > size() || n > size() - pos) throw GncCorruptError("span outside record");
            if (!n) return;
            auto it = locate_piece(pieces, pos);
            for (; n; ++it) {
                const size_t count = std::min<size_t>(n, it->out + it->len - pos);
                const auto offset = anchor_at(*it, pos - it->out);
                if (owner.packed() && it->step == 1 && it->strand > 0 && !it->change &&
                    offset < owner.literal_count &&
                    count <= owner.literal_count - offset && owner.blocks.empty()) {
                    unpack_pairs<false>(dest, owner.bits + offset / 4, offset % 4, count);
                } else if (it->step == 1 && !it->change && offset < owner.literals.size() &&
                    count <= owner.literals.size() - offset) {
                    std::memcpy(dest, owner.literals.data() + offset, count);
                } else if (it->step == -1 && !it->change && offset < owner.literals.size() && count <= offset + 1) {
                    fast_rc_copy(dest, owner.literals.data() + offset + 1, count);
                } else {
                    cursor = it - pieces.begin();
                    for (size_t j = 0; j < count; ++j) dest[j] = static_cast<char>((*this)[pos + j]);
                }
                dest += count;
                pos += count;
                n -= count;
            }
        }

        std::string substr(size_t pos, size_t n) const {
            std::string out(n, '\0');
            read(out.data(), pos, n);
            return out;
        }
    };
    size_t size() const { return records.size(); }
    Row operator[](size_t i) const { return {records.at(i), *this}; }

    void stream_codes(const Mode1LiteStreams& st, const std::vector<SeekRecEntry>& plan, size_t i, auto emit) {
        if (plan[i].retained) return (*this)[i].each_code(emit);
        unsigned last = 0;
        walk_pieces(
            st, i + 1, this,
            [&](u64 n, const AnchorPieces& part) {
                if (part.empty()) {
                    for (u64 j = 0; j < n; ++j) emit(last);
                } else {
                    Row{part, *this}.each_code([&](unsigned c) {
                        last = c;
                        emit(c);
                    });
                }
            },
            &plan, i);
    }
    Row root_view() const {
        static const AnchorPieces empty;
        return {records.empty() ? empty : records.front(), *this};
    }
};

static bool direct_symbols(const ArchiveView& av) {
    if (av.core_mode == 2) return true;
    size_t pos = 5;
    for (int i = 0; i < 5; ++i) get_vint(av.core_ptr, av.core_len, pos);
    return pos < av.core_len && av.core_ptr[pos] == 3;
}

static std::string optional_number(double value, bool valid, int precision = 8) {
    if (!valid) return "null";
    char b[80];
    std::snprintf(b, sizeof(b), "%.*f", precision, value);
    return b;
}
static const char* analytics_scope(const ArchiveView& av) {
    return av.core_mode == 2 ? "aligned_columns"
                             : (legacy_event_projection ? "legacy_event_projection" : "unique_structural_root_core");
}
static void require_aligned_contract(const ArchiveView& av, const char* cmd_name);
static inline const char* alignment_status_name(const ArchiveView& av);
static u64 compute_mode2_pop_callable_mask(const AlignedPanelCompressed& ap, std::vector<u8>& col_bad);
