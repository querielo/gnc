// UCSC twoBit v0, little endian, normalized uppercase records.
constexpr u32 two_bit_magic = 0x1a412743;

static void export_twobit(const ArchiveView& av, const std::string& path) {
    std::vector<u8> index(16), body;
    auto put = [](auto& bytes, size_t pos, size_t value) {
        if (value > UINT32_MAX) throw std::runtime_error("twoBit v0 size limit");
        for (unsigned j = 0; j < 4; ++j) bytes[pos + j] = static_cast<u8>(value >> (8 * j));
    };
    auto append = [&](size_t value) {
        body.resize(body.size() + 4);
        put(body, body.size() - 4, value);
    };
    std::vector<size_t> offsets;
    visit_records(av, [&](const std::string& name, auto scan) {
        if (name.empty() || name.size() > 255) throw std::runtime_error("twoBit requires 1..255 byte names");
        index.push_back(static_cast<u8>(name.size()));
        index.insert(index.end(), name.begin(), name.end());
        offsets.push_back(body.size());
        index.resize(index.size() + 4);
        std::vector<u8> dna;
        std::vector<u32> starts, sizes;
        u32 n = 0;
        scan([&](u8 base) {
            if (n == UINT32_MAX) throw std::runtime_error("twoBit sequence too long");
            unsigned code = 0;
            switch (base) {
            case 'T': break;
            case 'C': code = 1; break;
            case 'A': code = 2; break;
            case 'G': code = 3; break;
            case 'N':
                if (starts.empty() || starts.back() + sizes.back() != n) {
                    starts.push_back(n);
                    sizes.push_back(0);
                }
                ++sizes.back();
                break;
            default: throw std::runtime_error("twoBit requires ACGTN");
            }
            if (!(n % 4)) dna.push_back(0);
            dna.back() |= static_cast<u8>(code << (6 - 2 * (n % 4)));
            ++n;
        });
        append(n);
        append(starts.size());
        for (auto v : starts) append(v);
        for (auto v : sizes) append(v);
        append(0);
        append(0);
        body.insert(body.end(), dna.begin(), dna.end());
    });
    put(index, 0, two_bit_magic);
    put(index, 8, offsets.size());
    size_t pos = 16;
    for (auto offset : offsets) {
        pos += 1 + index[pos];
        put(index, pos, index.size() + offset);
        pos += 4;
    }
    index.insert(index.end(), body.begin(), body.end());
    write_file_atomic(path, index.data(), index.size());
}

class TwoBit {
    struct Record {
        u64 offset;
        size_t length = 0;
        bool ready = false;
        std::vector<u32> starts, ends;
    };
    std::ifstream in;
    u64 bytes;
    std::vector<Record> records;

    u32 word() {
        u8 b[4];
        in.read(reinterpret_cast<char*>(b), 4);
        return b[0] | (u32(b[1]) << 8) | (u32(b[2]) << 16) | (u32(b[3]) << 24);
    }
    Record& load(size_t i) {
        auto& r = records.at(i);
        if (r.ready) return r;
        in.seekg(r.offset);
        r.length = word();
        size_t count = word();
        r.offset += 16 + 8ull * count;
        if (count > r.length || r.offset + (r.length + 3) / 4 > bytes) throw GncCorruptError("invalid twoBit record");
        for (size_t j = 0; j < count; ++j) r.starts.push_back(word());
        for (auto start : r.starts) {
            auto n = word();
            if (start > r.length || n > r.length - start || (!r.ends.empty() && start < r.ends.back()))
                throw GncCorruptError("invalid twoBit N block");
            r.ends.push_back(start + n);
        }
        if (word() || word()) throw GncCorruptError("expected unmasked twoBit");
        r.ready = true;
        return r;
    }

  public:
    std::vector<std::string> names;
    explicit TwoBit(const std::string& path) : in(path, std::ios::binary), bytes(std::filesystem::file_size(path)) {
        in.exceptions(std::ios::failbit | std::ios::badbit);
        if (word() != two_bit_magic || word()) throw GncCorruptError("expected little-endian twoBit v0");
        auto count = word();
        if (word()) throw GncCorruptError("invalid twoBit header");
        while (count--) {
            names.emplace_back(static_cast<size_t>(in.get()), '\0');
            in.read(names.back().data(), names.back().size());
            records.push_back({word(), 0, false, {}, {}});
        }
    }

    size_t length(size_t i) { return load(i).length; }
    std::string slice(size_t i, size_t lo, size_t hi) {
        auto& r = load(i);
        if (lo >= hi) return {};
        std::string seq(hi - lo, 'T');
        size_t size = (hi + 3) / 4 - lo / 4;
        in.seekg(r.offset + lo / 4);
        in.read(seq.data(), size);
        unpack_pairs<true>(seq.data(), reinterpret_cast<const u8*>(seq.data()), lo % 4, seq.size());
        size_t k = std::upper_bound(r.ends.begin(), r.ends.end(), lo) - r.ends.begin();
        for (; k < r.starts.size() && r.starts[k] < hi; ++k)
            std::fill(seq.begin() + (std::max<size_t>(lo, r.starts[k]) - lo),
                      seq.begin() + (std::min<size_t>(hi, r.ends[k]) - lo), 'N');
        return seq;
    }
};
