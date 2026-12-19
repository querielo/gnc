// Benchmark-only alternatives for the same normalized, rectangular rows.
static std::vector<u64> partition_sketch(std::string_view row, size_t k, size_t s) {
    RollingCanonicalWord roll(k);
    std::vector<u64> v;
    v.reserve(row.size());
    for (u8 c : row) {
        const auto word = roll.push(c);
        if (word != INVALID_KMER) v.push_back(splitmix64(word));
    }
    // The suffix is >= the largest prefix hash. Extend if duplicates leave
    // fewer than s distinct keys among the first 2s occurrences.
    auto end = v.begin() + std::min(v.size(), 2 * s);
    if (end != v.end()) std::nth_element(v.begin(), end, v.end());
    std::sort(v.begin(), end);
    auto distinct = std::unique(v.begin(), end);
    if (size_t(distinct - v.begin()) < s && end != v.end()) {
        v.erase(distinct, end);
        std::sort(v.begin(), v.end());
        distinct = std::unique(v.begin(), v.end());
    }
    // Do not retain the full occurrence buffer in each result row.
    return {v.begin(), v.begin() + std::min<size_t>(s, distinct - v.begin())};
}

static void xor_rows(std::string& data, size_t width) {
    for (size_t offset = width; offset < data.size(); offset += width)
        for (size_t j = 0; j < width; ++j) data[offset + j] ^= data[j];
}

static void pack(const char* fasta, const char* path, bool delta) {
    const auto input = read_fasta(fasta);
    const auto width = input.seqs.at(0).size();
    std::string data;
    data.reserve(input.total_bases);
    for (const auto& row : input.seqs) {
        if (!width || row.size() != width) throw std::runtime_error("Expected rectangular input");
        data += row;
    }
    if (delta) xor_rows(data, width);
    const auto frame = zstd_compress_buf(reinterpret_cast<const u8*>(data.data()), data.size(), 9, 1, false);
    std::ofstream out(path, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << width << '\n';
    out.write(reinterpret_cast<const char*>(frame.data()), frame.size());
    out.close();
}

static std::string unpack(const char* path, bool delta, size_t& width) {
    const auto file = read_binary_file(path);
    auto sep = std::find(file.begin(), file.end(), '\n');
    if (sep == file.end()) throw std::runtime_error("Missing width");
    width = std::stoull(std::string(file.begin(), sep));
    const auto offset = sep - file.begin() + 1;
    const auto frame = file.data() + offset;
    const auto n = file.size() - offset;
    const auto len = ZSTD_getFrameContentSize(frame, n);
    if (!width || !len || len > (1ull << 30) || len % width)
        throw std::runtime_error("Invalid benchmark dimensions");
    std::string data(len, '\0');
    if (ZSTD_decompress(data.data(), len, frame, n) != len)
        throw std::runtime_error("Invalid frame");
    if (delta) xor_rows(data, width);
    return data;
}
