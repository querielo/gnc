// Codec and query internals share a private namespace. The executable and
// the C library use the same dispatcher and error codes.
#include <charconv>
#include <initializer_list>
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <queue>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <future>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_set>
#include <thread>
#include <unordered_map>
#include <vector>
#include <zlib.h>
#include <zstd.h>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif
#ifdef GNC_ENABLE_SIMD
#if defined(__AVX2__) || defined(__SSE2__) || defined(_M_X64) || defined(_M_AMD64)
#include <immintrin.h>
#define GNC_HAS_SSE2 1
#if defined(__AVX2__)
#define GNC_HAS_AVX2 1
#endif
#if defined(__SSSE3__) || defined(__AVX2__)
#define GNC_HAS_SSSE3 1
#endif
#elif defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define GNC_HAS_NEON 1
#endif
#endif

namespace fs = std::filesystem;

namespace {

using Clock = std::chrono::steady_clock;
static double elapsed_ms(Clock::time_point begin, Clock::time_point end) {
    return std::chrono::duration<double, std::milli>(end - begin).count();
}

constexpr char version[] = "1.0.0";
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i16 = int16_t;
using i32 = int32_t;
using i64 = int64_t;

struct GncCorruptError : public std::runtime_error {
    using std::runtime_error::runtime_error;
};

struct GncFormatError : public std::runtime_error {
    using std::runtime_error::runtime_error;
};

static void write_file_atomic(const std::string& path, const u8* data, size_t len) {
    if (path == "-") {
        std::cout.write(reinterpret_cast<const char*>(data), static_cast<std::streamsize>(len));
        std::cout.flush();
        if (!std::cout) throw std::runtime_error("Write to stdout failed");
        return;
    }
    static std::atomic<u64> tmp_seq{0};
    size_t tid_h = std::hash<std::thread::id>{}(std::this_thread::get_id());
    std::string tmp_path = path + ".gnc.tmp." + std::to_string(tid_h) + "." + std::to_string(tmp_seq.fetch_add(1));
    try {
        {
            std::ofstream out(tmp_path, std::ios::binary | std::ios::trunc);
            if (!out) throw std::runtime_error("Cannot open temp output file: " + tmp_path);
            if (len > 0) out.write(reinterpret_cast<const char*>(data), static_cast<std::streamsize>(len));
            out.flush();
            if (!out) throw std::runtime_error("Write failed: " + tmp_path);
        }
        std::error_code ec;
        fs::rename(tmp_path, path, ec);
        if (ec) {
            fs::remove(path, ec);
            ec.clear();
            fs::rename(tmp_path, path, ec);
            if (ec) throw std::runtime_error("Atomic rename failed: " + path + " (" + ec.message() + ")");
        }
    } catch (...) {
        std::error_code ec;
        fs::remove(tmp_path, ec);
        throw;
    }
}

static void gnc_printf(const char* fmt, ...) {
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    int n = std::vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    if (n > 0) {
        size_t len = std::min<size_t>(static_cast<size_t>(n), sizeof(buf) - 1);
        std::cout.write(buf, static_cast<std::streamsize>(len));
    }
}

inline void put_vint(std::vector<u8>& out, u64 x) {
    while (x >= 128) {
        out.push_back(static_cast<u8>((x & 127u) | 128u));
        x >>= 7;
    }
    out.push_back(static_cast<u8>(x));
}

inline u64 get_vint(const u8* data, size_t len, size_t& pos) {
    u64 x = 0;
    unsigned shift = 0;
    while (pos < len) {
        u8 b = data[pos++];
        if (shift == 63 && b > 1u) throw std::runtime_error("corrupt varint");
        x |= static_cast<u64>(b & 127u) << shift;
        if (b < 128u) return x;
        shift += 7;
        if (shift > 63) throw std::runtime_error("corrupt varint");
    }
    throw std::runtime_error("truncated varint");
}

inline u64 zigzag_enc(i64 v) { return (static_cast<u64>(v) << 1) ^ static_cast<u64>(v >> 63); }

inline i64 zigzag_dec(u64 u) { return static_cast<i64>((u >> 1) ^ (~(u & 1ull) + 1ull)); }

#include "entropy.inc"
#include "fasta.inc"
#include "matches.inc"
#include "parse.inc"
#include "structural.inc"
#include "panel.inc"
#include "container.inc"
#include "native.inc"
#include "rows.inc"
#include "random_access.inc"
#include "variants.inc"
#include "search.inc"
#include "windows.inc"
#include "selection.inc"
#include "population.inc"
#include "export.inc"
#include "intervals.inc"
#include "sketch.inc"
#include "cli.inc"

} // namespace

#ifndef GNC_BUILD_LIB
int main(int argc, char** argv) {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    return run_gnc_cli(argc, argv);
}
#else
#if defined(_WIN32)
#define GNC_API __declspec(dllexport)
#else
#define GNC_API __attribute__((visibility("default")))
#endif

struct gnc_reader {
    IntervalInput input;
    std::optional<DirectIntervals> rows;
    std::unordered_map<std::string, size_t> ids;

    explicit gnc_reader(const char* path) : input(path) {
        const auto av = input.view(true);
        if (!direct_symbols(av)) throw std::runtime_error("direct archive required");
        rows.emplace(av);
        auto names = resolve_sample_names(av, rows->size());
        for (size_t i = 0; i < names.size(); ++i)
            if (!ids.emplace(names[i], i).second) throw std::runtime_error("duplicate record");
    }
};

extern "C" {

GNC_API gnc_reader* gnc_reader_open(const char* path) {
    try {
        return path ? new gnc_reader(path) : nullptr;
    } catch (...) {
        return nullptr;
    }
}

GNC_API void gnc_reader_close(gnc_reader* reader) { delete reader; }

GNC_API char* gnc_reader_fetch(const gnc_reader* reader, const char* name, size_t lo, size_t hi) {
    if (!reader || !name || hi < lo) return nullptr;
    try {
        auto i = reader->ids.at(name);
        if (hi > reader->rows->length(i) || hi == SIZE_MAX) return nullptr;
        auto seq = reader->rows->slice(i, lo, hi);
        auto* result = static_cast<char*>(std::malloc(seq.size() + 1));
        if (result) std::memcpy(result, seq.c_str(), seq.size() + 1);
        return result;
    } catch (...) {
        return nullptr;
    }
}


GNC_API const char* gnc_version(void) { return version; }

GNC_API void gnc_free_string(char* ptr) { std::free(ptr); }

static bool capture_string(char** target, const std::ostringstream& stream) {
    if (!target) return true;
    const auto text = stream.view();
    *target = static_cast<char*>(std::malloc(text.size() + 1));
    if (!*target) return false;
    std::memcpy(*target, text.data(), text.size());
    (*target)[text.size()] = 0;
    return true;
}

GNC_API int gnc_run_cli_capture(int argc, const char* const* argv, char** out_stdout, char** out_stderr) {
    static std::mutex gnc_cap_mu;
    std::lock_guard<std::mutex> lk(gnc_cap_mu);
    std::ostringstream cap_out, cap_err;
    auto* old_out = std::cout.rdbuf(cap_out.rdbuf());
    auto* old_err = std::cerr.rdbuf(cap_err.rdbuf());
    int rc = 1;
    try {
        rc = run_gnc_cli(argc, argv);
    } catch (const std::exception& e) {
        cap_err << "Error: " << e.what() << "\n";
        rc = 1;
    } catch (...) {
        cap_err << "Error: unknown exception\n";
        rc = 1;
    }
    std::cout.rdbuf(old_out);
    std::cerr.rdbuf(old_err);
    bool ok = capture_string(out_stdout, cap_out);
    if (!capture_string(out_stderr, cap_err) || !ok) return 1;
    return rc;
}

} // extern "C"
#endif
