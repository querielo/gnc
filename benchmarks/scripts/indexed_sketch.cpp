// Optional benchmark adapter. All paths share the rolling hash and output format.
#define GNC_BUILD_LIB
#include "../../src/gnc.cpp"
#include <htslib/faidx.h>

#include "cohort_controls.hpp"

int main(int argc, char** argv) try {
    if (argc == 4 && (std::string_view(argv[1]) == "pack" || std::string_view(argv[1]) == "pack-xor")) {
        pack(argv[2], argv[3], std::string_view(argv[1]) == "pack-xor");
        return 0;
    }
    if (argc != 3) return 2;
    constexpr size_t k = 21, capacity = 1000;
    std::vector<std::vector<u64>> hashes;
    const std::string source = argv[1];
    if (source == "gnc") {
        std::vector<std::string> names;
        build_archive_sketches(argv[2], k, capacity, names, hashes);
    } else if (source == "zstd" || source == "xor" || source == "read-zstd" || source == "read-xor") {
        size_t width;
        const auto data = unpack(argv[2], source.ends_with("xor"), width);
        if (source.starts_with("read-")) return std::cout.write(data.data(), data.size()) ? 0 : 1;
        for (size_t i = 0; i < data.size(); i += width)
            hashes.push_back(compute_minhash_sketch({data.data() + i, width}, k, capacity));
    } else if (source == "decoded" || source == "partition") {
        auto sketch = source == "partition" ? partition_sketch : compute_minhash_sketch;
        const auto bytes = read_binary_file(argv[2]);
        const auto av = inspect_archive_wrapper(bytes);
        for (const auto& row : decode_gnc(av.core_ptr, av.core_len))
            hashes.push_back(sketch(row, k, capacity));
    } else if (source == "bgzf") {
        std::unique_ptr<faidx_t, decltype(&fai_destroy)> index(
            fai_load3(argv[2], nullptr, nullptr, 0), fai_destroy);
        if (!index) throw std::runtime_error("Cannot load FASTA index");
        for (int i = 0; i < faidx_nseq(index.get()); ++i) {
            const char* name = faidx_iseq(index.get(), i);
            const auto length = faidx_seq_len64(index.get(), name);
            hts_pos_t n = 0;
            std::unique_ptr<char, decltype(&std::free)> row(
                faidx_fetch_seq64(index.get(), name, 0, length - 1, &n), std::free);
            if (!row || n != length) throw std::runtime_error("Incomplete indexed read");
            hashes.push_back(compute_minhash_sketch({row.get(), size_t(n)}, k, capacity));
        }
    } else return 2;

    for (const auto& row : hashes) {
        for (size_t j = 0; j < row.size(); ++j) {
            if (j) std::cout << ' ';
            std::cout << row[j];
        }
        std::cout << '\n';
    }
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
