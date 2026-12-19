// File-backed bytes allow queries to fault in just the index and literal pages they use.
class IntervalInput {
    std::vector<u8> bytes;
#ifndef _WIN32
    void* mapping = MAP_FAILED;
    size_t mapped_size = 0;
#endif

  public:
    explicit IntervalInput(const std::string& path, [[maybe_unused]] size_t requests = 0) {
#ifndef _WIN32
        if (path != "-") {
            const int fd = ::open(path.c_str(), O_RDONLY);
            if (fd < 0) throw std::runtime_error("Cannot open file: " + path);
            struct stat info{};
            if (!fstat(fd, &info) && S_ISREG(info.st_mode) && info.st_size > 0 &&
                static_cast<u64>(info.st_size) <= SIZE_MAX) {
                mapped_size = static_cast<size_t>(info.st_size);
                mapping = mmap(nullptr, mapped_size, PROT_READ, MAP_PRIVATE, fd, 0);
            }
            close(fd);
            if (mapping != MAP_FAILED) {
#ifdef MADV_RANDOM
                // Suppress speculative reads only for sparse batches. Budget
                // one conventional 128 KiB read-ahead window per request.
                constexpr size_t window = 128 * 1024;
                if (requests && requests < mapped_size / window) madvise(mapping, mapped_size, MADV_RANDOM);
#endif
                return;
            }
        }
#endif
        bytes = read_binary_file(path);
    }

    IntervalInput(const IntervalInput&) = delete;
    IntervalInput& operator=(const IntervalInput&) = delete;

    ~IntervalInput() {
#ifndef _WIN32
        if (mapping != MAP_FAILED) munmap(mapping, mapped_size);
#endif
    }

    ArchiveView view(bool crc = false) const {
#ifndef _WIN32
        if (mapping != MAP_FAILED)
            return inspect_archive_wrapper(static_cast<const u8*>(mapping), mapped_size, crc);
#endif
        return inspect_archive_wrapper(bytes, crc);
    }
};

// The index stores coordinates and transforms. Literal and exception bytes
// come from the normal structural payload, which older readers can unpack.
constexpr size_t exception_stride = 32;
static u64 index_word(const u8* p, size_t width = 8) {
    if constexpr (std::endian::native == std::endian::little) {
        if (width == 4) {
            u32 v;
            std::memcpy(&v, p, sizeof(v));
            return v;
        }
        if (width == 1) return *p;
        if (width == 2) return u64(p[0]) | (u64(p[1]) << 8);
        u64 v;
        std::memcpy(&v, p, sizeof(v));
        return v;
    }
    u64 v = 0;
    for (size_t i = 0; i < width; ++i) v |= u64(p[i]) << (8 * i);
    return v;
}

// Each directory entry bounds one short, independently decodable span stream.
constexpr size_t spans_per_block = 64;

static std::vector<u8> build_interval_index(StreamBundle&& sb, size_t count_rows, std::vector<u8>&& exceptions) {
    // Reuse the parser output instead of decoding the just-written core.
    Mode1LiteStreams st;
    st.num_recs = count_rows;
    st.total_lit = sb.lit_raw.size();
    st.max_arena = sb.arena_limit;
    st.ops = std::move(sb.ops);
    st.lens = std::move(sb.lens);
    st.offs = std::move(sb.offs);
    st.snp_cnts = std::move(sb.snp_cnts);
    st.snp_gaps_u32 = std::move(sb.snp_gaps_u32);
    st.snp_alts = std::move(sb.snp_alts_raw);
    st.s_exc = std::move(exceptions);
    st.tandem_p = std::move(sb.tandem_p);
    sb = {};
    std::vector<u8> directory, spans;
    std::vector<u64> blocks;
    bool packed = false;
    auto put = [](std::vector<u8>& dst, u64 value, size_t width = 8) {
        for (size_t j = 0; j < width; ++j) dst.push_back(static_cast<u8>(value >> (8 * j)));
    };
    LiteralTape tape;
    walk_pieces(st, st.num_recs, &tape, [&](size_t i, const AnchorPieces& row) {
        put(directory, anchor_end(row));
        put(directory, blocks.size() / 2);
        for (size_t j = 0; j < row.size(); j += spans_per_block) {
            const size_t end = std::min(row.size(), j + spans_per_block);
            blocks.push_back(row[end - 1].out + row[end - 1].len);
            blocks.push_back(spans.size());
            u64 next = 0, other = 0;
            for (size_t k = j; k < end; ++k) {
                const auto& p = row[k];
                const u64 flags = (p.step + 1) | (p.strand < 0 ? 4 : 0) | (p.change << 3);
                // Insertions often alternate two continuous runs. Keep both ends.
                const u64 a = zigzag_enc(static_cast<i64>(p.root - next));
                const u64 b = zigzag_enc(static_cast<i64>(p.root - other));
                if (flags == 2) {
                    const unsigned tag = (!a ? 0 : !b ? 1 : a <= b ? 2 : 3);
                    put_vint(spans, (p.len << 2) | tag);
                    if (tag >= 2) put_vint(spans, std::min(a, b));
                    if (tag) other = next;
                } else if ((flags & 7) == 2 && !a && p.len == 1) {
                    spans.push_back(p.change);
                } else {
                    spans.push_back(0);
                    put_vint(spans, ((p.len - 1) << 5) | flags);
                    put_vint(spans, a);
                    other = next;
                }
                next = anchor_at(p, p.len);
            }
            // Replace a more expensive span stream on one diagonal with
            // four relative XOR masks per byte. The core remains unchanged.
            const auto& first = row[j];
            const size_t length = blocks[blocks.size() - 2] - first.out;
            const size_t cost = spans.size() - blocks.back();
            if ((length + 3) / 4 + 3 >= cost || !first.step || first.step != first.strand) continue;
            const bool aligned = std::all_of(row.begin() + j, row.begin() + end, [&](const AnchorPiece& p) {
                return p.step == first.step && p.strand == first.strand && p.root == anchor_at(first, p.out - first.out);
            });
            if (!aligned) continue;
            const auto bytes = std::max<size_t>(1, (std::bit_width(first.root) + 6) / 7);
            if (2 + bytes + (length + 3) / 4 >= cost) continue;
            packed = true;
            spans.resize(blocks.back());
            spans.push_back(0);
            spans.push_back(first.step < 0 ? 7 : 3);
            put_vint(spans, first.root);
            const auto start = spans.size();
            spans.resize(start + (length + 3) / 4);
            size_t pos = 0;
            for (size_t k = j; k < end; ++k)
                for (u64 b = 0; b < row[k].len; ++b, ++pos)
                    spans[start + pos / 4] |= row[k].change << (2 * (pos % 4));
        }
        // Only rows admitted to the copy arena can be referenced later.
        if (i && (tape.admitted.empty() || tape.admitted.back().second != i))
            AnchorPieces{}.swap(tape.records.back());
    });
    put(directory, blocks.size() / 2);

    size_t cursor = 0;
    const auto& exc = st.s_exc;
    const u64 count = exc.empty() ? 0 : get_vint(exc.data(), exc.size(), cursor);
    const u64 checkpoints = (count + exception_stride - 1) / exception_stride;
    const u64 largest = blocks.empty() ? 0 : *std::max_element(blocks.begin(), blocks.end());
    const u8 width = largest <= UINT8_MAX ? 1 : largest <= UINT16_MAX ? 2 : largest <= UINT32_MAX ? 4 : 8;
    std::vector<u8> header{u8(packed ? 4 : 3), width};
    put_vint(header, st.num_recs);
    put_vint(header, tape.repeats.size());
    put_vint(header, checkpoints);
    const auto bytes = header.size() + directory.size() + tape.repeats.size() * 32 +
                       checkpoints * 16 + blocks.size() * width + spans.size();
    std::vector<u8> index;
    index.reserve(bytes + 12);
    put_vint(index, packed ? GNC_TLV_MASK_INDEX : GNC_TLV_PREDICTED_INDEX);
    put_vint(index, bytes);
    index.insert(index.end(), header.begin(), header.end());
    index.insert(index.end(), directory.begin(), directory.end());
    for (const auto& t : tape.repeats) {
        put(index, t.start);
        put(index, t.pos);
        put(index, t.period);
        put(index, t.row);
    }
    u64 next = 0;
    for (u64 j = 0; j < count; ++j) {
        if (j % exception_stride == 0) {
            put(index, next);
            put(index, cursor);
        }
        next += get_vint(exc.data(), exc.size(), cursor) + 1;
        ++cursor;
    }
    for (auto v : blocks) put(index, v, width);
    index.insert(index.end(), spans.begin(), spans.end());
    return index;
}

class IntervalIndex {
    const u8 *rows, *repeats, *checkpoints, *pieces, *bits, *exceptions;
    size_t records, repeat_count, checkpoint_count, piece_count, width, exceptions_size;
    u64 literals;
    const u8* encoded = nullptr;
    size_t encoded_size = 0;
    bool predicted = false, packed = false;

    static size_t upper(const u8* table, size_t stride, size_t width, size_t lo, size_t hi, u64 key) {
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (index_word(table + mid * stride, width) <= key)
                lo = mid + 1;
            else
                hi = mid;
        }
        return lo;
    }

    struct Span {
        u64 start, end, source;
        int step;
        unsigned change;
        bool reverse;
    };

    struct Cursor {
        size_t offset = 0, limit = 0;
        u64 end = 0, block_end = 0, root = 0, other = 0;
        const u8* masks = nullptr;
        bool reverse = false;
    };

    Span span(size_t row, u64 pos, Cursor& cursor) const {
        const auto length_here = length(row);
        if (pos >= length_here) throw GncCorruptError("interval position outside row");
        if (cursor.end != pos || pos >= cursor.block_end) {
            const u64 first = index_word(rows + 16 * row + 8);
            const u64 last = row + 1 == records ? piece_count : index_word(rows + 16 * row + 24);
            if (first >= last || last > piece_count) throw GncCorruptError("invalid interval directory");
            const auto i = upper(pieces, 2 * width, width, first, last, pos);
            if (i == last) throw GncCorruptError("invalid interval endpoints");
            const auto* entry = pieces + i * 2 * width;
            const u64 start = i == first ? 0 : index_word(entry - 2 * width, width);
            const u64 end = index_word(entry, width);
            const u64 key = index_word(entry + width, width);
            if (start > pos || end <= pos || end > length_here) throw GncCorruptError("invalid interval span");
            if (!encoded) return at(start, end, key >> 5, key, pos);
            const u64 limit = i + 1 == piece_count ? encoded_size : index_word(entry + 3 * width, width);
            if (key >= limit || limit > encoded_size) throw GncCorruptError("invalid interval block");
            cursor = {size_t(key), size_t(limit), start, end, 0};
            if (packed && limit - key >= 2 && !encoded[key] && (encoded[key + 1] == 3 || encoded[key + 1] == 7)) {
                cursor.reverse = encoded[key + 1] == 7;
                cursor.offset += 2;
                cursor.root = get_vint(encoded, cursor.limit, cursor.offset);
                if (cursor.limit - cursor.offset != (end - start + 3) / 4)
                    throw GncCorruptError("invalid interval masks");
                cursor.masks = encoded + cursor.offset;
                cursor.other = start;
            }
        }
        if (cursor.masks) {
            auto mask = [&](u64 i) {
                const auto p = i - cursor.other;
                return (cursor.masks[p / 4] >> (2 * (p % 4))) & 3;
            };
            const auto change = mask(pos);
            cursor.end = pos + 1;
            while (cursor.end < cursor.block_end && mask(cursor.end) == change) ++cursor.end;
            const auto flags = (change << 3) | (cursor.reverse ? 4 : 2);
            auto result = at(cursor.other, cursor.end, cursor.root, flags, pos);
            result.start = pos;
            return result;
        }
        while (true) {
            const auto start = cursor.end;
            auto read = [&] { return get_vint(encoded, cursor.limit, cursor.offset); };
            const u64 code = read();
            u64 root = cursor.root, len, flags;
            if (!predicted || !code) {
                flags = predicted ? read() : code;
                len = (flags >> 5) + 1;
                root += zigzag_dec(read());
                cursor.other = cursor.root;
            } else if (code < 4) {
                len = 1;
                flags = 2 | (code << 3);
            } else {
                len = code >> 2;
                flags = 2;
                if (code & 1) root = cursor.other;
                if (code & 3) cursor.other = cursor.root;
                if (code & 2) root += zigzag_dec(read());
            }
            cursor.root = predicted ? root + len * ((flags & 3) - 1) : root;
            cursor.end += len;
            if (cursor.end > cursor.block_end || (cursor.end == cursor.block_end) != (cursor.offset == cursor.limit))
                throw GncCorruptError("invalid interval block end");
            if (pos < cursor.end) return at(start, cursor.end, root, flags, pos);
        }
    }

    static Span at(u64 start, u64 end, u64 root, u64 flags, u64 pos) {
        const int step = static_cast<int>(flags & 3) - 1;
        if (step > 1 || (step < 0 && pos - start > root) || (step > 0 && pos - start > UINT64_MAX - root))
            throw GncCorruptError("invalid interval source");
        return {start, end, step < 0 ? root - (pos - start) : root + (step > 0 ? pos - start : 0),
                step, unsigned((flags >> 3) & 3), (flags & 4) != 0};
    }

    void exceptions_in(u64 lo, u64 hi, auto apply) const {
        if (!checkpoint_count) return;
        size_t i = upper(checkpoints, 16, 8, 0, checkpoint_count, lo);
        if (!i) return;
        auto point = checkpoints + (i - 1) * 16;
        u64 next = index_word(point), offset = index_word(point + 8);
        if (offset >= exceptions_size) throw GncCorruptError("invalid interval exception checkpoint");
        size_t pos = static_cast<size_t>(offset);
        while (pos < exceptions_size) {
            auto gap = get_vint(exceptions, exceptions_size, pos);
            if (gap >= hi - next) break;
            next += gap;
            if (pos == exceptions_size) throw GncCorruptError("truncated interval exception");
            if (next >= lo) apply(next, exceptions[pos]);
            ++pos;
            ++next;
            if (next == hi) break;
        }
    }

    static char transform(u8 base, unsigned change, bool reverse) {
        if (change) {
            auto code = TBL.b2i[base];
            if (code >= 4) throw GncCorruptError("substitution on non-ACGT base");
            base = TBL.i2b[code ^ change];
        }
        return static_cast<char>(reverse ? TBL.comp_ascii[base] : base);
    }

    // Follow virtual sources as spans. A homopolymer resolves once and a
    // longer motif resolves up to the next motif or fragment boundary.
    Span resolve(Span p, size_t& n) const {
        while (p.source >= literals) {
            const size_t i = upper(repeats, 32, 8, 0, repeat_count, p.source);
            if (!i) throw GncCorruptError("missing interval tandem");
            const auto* entry = repeats + (i - 1) * 32;
            const auto start = index_word(entry);
            const auto pos = index_word(entry + 8), period = index_word(entry + 16);
            const auto row = index_word(entry + 24);
            if (!period || period > UINT64_MAX - pos || row >= records)
                throw GncCorruptError("invalid interval tandem");
            const auto phase = (p.source - start) % period;
            const auto motif_pos = pos + phase;
            Cursor motif_cursor;
            const auto motif = span(row, motif_pos, motif_cursor);
            if (motif.source >= start) throw GncCorruptError("circular interval tandem");

            if (p.step > 0) {
                if (i < repeat_count) n = std::min<u64>(n, index_word(entry + 32) - p.source);
                if (period > 1) n = std::min<u64>(n, std::min(period - phase, motif.end - motif_pos));
            } else if (p.step < 0) {
                n = std::min<u64>(n, p.source - start + 1);
                if (period > 1) n = std::min<u64>(n, std::min(phase, motif_pos - motif.start) + 1);
            }
            p.source = motif.source;
            p.step = period == 1 ? 0 : p.step * motif.step;
            p.change ^= motif.change;
            p.reverse ^= motif.reverse;
        }
        if (p.step > 0) n = std::min<u64>(n, literals - p.source);
        if (p.step < 0) n = std::min<u64>(n, p.source + 1);
        return p;
    }

  public:
    explicit IntervalIndex(const ArchiveView& av) {
        const auto* data = av.container.interval_ptr;
        const size_t size = av.container.interval_len;
        if (av.core_mode != 1 || size < 2) throw GncFormatError("missing interval index");
        width = data[1];
        const size_t minimum = data[0] >= 3 ? 1 : data[0] == 2 ? 8 : 4;
        if (data[0] < 1 || data[0] > 4 || width < minimum || width > 8 || !std::has_single_bit(width))
            throw GncFormatError("unsupported interval index");
        size_t p = 2;
        const u64 n = get_vint(data, size, p), r = get_vint(data, size, p), x = get_vint(data, size, p);
        auto section = [&](u64 count, size_t stride) {
            if (count > (size - p) / stride) throw GncCorruptError("truncated interval index");
            auto* start = data + p;
            p += count * stride;
            return start;
        };
        rows = section(n, 16);
        auto* total = section(1, 8);
        repeats = section(r, 32);
        checkpoints = section(x, 16);
        const u64 n_pieces = index_word(total);
        pieces = section(n_pieces, 2 * width);
        if (data[0] >= 2) {
            predicted = data[0] >= 3;
            packed = data[0] == 4;
            encoded_size = size - p;
            encoded = section(encoded_size, 1);
        }
        if (p != size) throw GncCorruptError("trailing interval index bytes");
        records = static_cast<size_t>(n);
        repeat_count = static_cast<size_t>(r);
        checkpoint_count = static_cast<size_t>(x);
        piece_count = static_cast<size_t>(n_pieces);
        Mode1LiteStreams st;
        const u8* alt;
        size_t alt_size, pos;
        constexpr size_t exception_stream = 5;
        const auto streams = locate_mode1_streams(av.core_ptr, av.core_len, pos, st, alt, alt_size);
        if (n != st.num_recs || st.total_lit > (1ull << 34) || st.lit_codec_id != 3 ||
            st.comp_lit_sz != (st.total_lit + 3) / 4 || streams[exception_stream].compressed)
            throw GncCorruptError("incompatible interval literal storage");
        for (size_t i = 0; i < exception_stream; ++i) {
            if (streams[i].stored > av.core_len - pos) throw GncCorruptError("truncated interval literal storage");
            pos += streams[i].stored;
        }
        if (streams[exception_stream].stored > av.core_len - pos)
            throw GncCorruptError("truncated interval exception storage");
        literals = st.total_lit;
        bits = st.lit_ptr;
        exceptions = av.core_ptr + pos;
        exceptions_size = streams[exception_stream].stored;
        size_t head = 0;
        const u64 count = exceptions_size ? get_vint(exceptions, exceptions_size, head) : 0;
        if (count > literals || (count + exception_stride - 1) / exception_stride != checkpoint_count)
            throw GncCorruptError("invalid interval exception count");
    }

    size_t size() const { return records; }

    size_t length(size_t row) const {
        if (row >= records) throw GncCorruptError("invalid interval record");
        const auto n = index_word(rows + 16 * row);
        if (n > (1ull << 34) || n > SIZE_MAX) throw GncCorruptError("invalid interval row length");
        return static_cast<size_t>(n);
    }

    StructuralRows packed_literals() const { return {bits, literals, exceptions, exceptions_size}; }

    void visit(size_t row, size_t lo, size_t hi, auto consume) const {
        Cursor cursor;
        while (lo < hi) {
            auto p = span(row, lo, cursor);
            size_t n = static_cast<size_t>(std::min<u64>(hi, p.end) - lo);
            p = resolve(p, n);
            if (!n) throw GncCorruptError("empty interval span");
            consume(p, n);
            lo += n;
        }
    }

    std::string slice(size_t row, size_t lo, size_t hi) const {
        if (lo > hi || hi > length(row)) throw GncCorruptError("interval outside record");
        std::string seq(hi - lo, '\0');
        auto* dest = seq.data();
        visit(row, lo, hi, [&](const Span& p, size_t n) {
            const auto start = p.step < 0 ? p.source + 1 - n : p.source;
            const size_t take = p.step == 0 ? 1 : n;
            unpack_pairs<false>(dest, bits + start / 4, start % 4, take);
            exceptions_in(start, start + take, [&](u64 pos, u8 b) { dest[pos - start] = static_cast<char>(b); });
            if (p.step < 0) std::reverse(dest, dest + n);
            if (p.change || p.reverse)
                for (size_t j = 0; j < take; ++j) dest[j] = transform(static_cast<u8>(dest[j]), p.change, p.reverse);
            if (!p.step) std::fill_n(dest + 1, n - 1, dest[0]);
            dest += n;
        });
        return seq;
    }
};

// Index a panel's changes by row and position. The reference remains shared.
class PanelIntervals {
    AlignedPanelCompressed panel;
    using Edit = std::pair<u32, u8>;
    std::vector<std::vector<const AlignedPanelCompressed::Group*>> groups;
    std::vector<std::vector<Edit>> edits;

  public:
    explicit PanelIntervals(const ArchiveView& av)
        : panel(load_aligned_panel_compressed(av.core_ptr, av.core_len)), groups(panel.m) {
        u64 items = 0, expanded = 0;
        for (const auto& group : panel.groups) {
            items += group.items.size();
            expanded += u64(group.items.size()) * group.carriers.size();
            for (auto row : group.carriers) groups[row].push_back(&group);
        }
        // Cache sparse edits without expanding dense shared groups.
        if (expanded > panel.n + items) return;
        edits.resize(panel.m);
        for (size_t i = 0; i < panel.m; ++i) {
            auto& row = edits[i];
            for (const auto* group : groups[i])
                row.insert(row.end(), group->items.begin(), group->items.end());
            std::stable_sort(row.begin(), row.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });
        }
    }
    size_t size() const { return panel.m; }
    size_t length(size_t) const { return panel.n; }
    std::string slice(size_t row, size_t lo, size_t hi) const {
        auto seq = panel.root.substr(lo, hi - lo);
        auto apply = [&](const std::vector<Edit>& v) {
            auto p = std::lower_bound(v.begin(), v.end(), lo,
                                      [](const auto& edit, size_t key) { return edit.first < key; });
            for (; p != v.end() && p->first < hi; ++p) seq[p->first - lo] = static_cast<char>(p->second);
        };
        if (edits.empty()) {
            for (const auto* group : groups.at(row)) apply(group->items);
        } else {
            apply(edits.at(row));
        }
        return seq;
    }
};

class DirectIntervals {
    std::optional<IntervalIndex> indexed;
    std::optional<PanelIntervals> panel;
    std::optional<StructuralRows> rows;

  public:
    explicit DirectIntervals(const ArchiveView& av) {
        if (av.container.interval_ptr) indexed.emplace(av);
        else if (av.core_mode == 2) panel.emplace(av);
        else rows.emplace(av);
    }
    size_t size() const {
        if (indexed) return indexed->size();
        return panel ? panel->size() : rows->size();
    }
    size_t length(size_t row) const {
        if (indexed) return indexed->length(row);
        return panel ? panel->length(row) : (*rows)[row].size();
    }
    std::string slice(size_t row, size_t lo, size_t hi) const {
        if (indexed) return indexed->slice(row, lo, hi);
        return panel ? panel->slice(row, lo, hi) : (*rows)[row].substr(lo, hi - lo);
    }
};
