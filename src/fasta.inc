struct FastaData {
    std::vector<std::string> seqs;
    size_t total_bases = 0;
};

std::vector<u8> read_raw_bytes_or_stdin(const std::string& path) {
    if (path == "-") {
        std::vector<u8> buf;
        char chunk[1 << 16];
        while (std::cin) {
            std::cin.read(chunk, sizeof(chunk));
            std::streamsize got = std::cin.gcount();
            if (got > 0) buf.insert(buf.end(), reinterpret_cast<u8*>(chunk), reinterpret_cast<u8*>(chunk) + got);
        }
        return buf;
    }
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("Cannot open file: " + path);
    const size_t fsz = static_cast<size_t>(in.tellg());
    in.seekg(0, std::ios::beg);
    std::vector<u8> buf(fsz);
    if (fsz > 0 && !in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(fsz))) {
        throw std::runtime_error("Failed reading file: " + path);
    }
    return buf;
}

std::vector<u8> decompress_gzip_if_needed(std::vector<u8> raw) {
    if (raw.size() < 2 || raw[0] != 0x1fu || raw[1] != 0x8bu) return raw;
    z_stream zs{};
    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) {
        throw std::runtime_error("zlib inflateInit2 failed");
    }
    zs.next_in = raw.data();
    zs.avail_in = static_cast<uInt>(std::min<size_t>(raw.size(), 0x40000000u));
    size_t in_consumed_base = 0;
    std::vector<u8> out;
    out.reserve(std::min<size_t>(raw.size() * 4 + 4096, static_cast<size_t>(1u << 28)));
    u8 chunk[1 << 16];
    for (;;) {
        if (zs.avail_in == 0 && in_consumed_base + static_cast<size_t>(zs.next_in - raw.data()) < raw.size()) {
            size_t off = static_cast<size_t>(zs.next_in - raw.data());
            zs.avail_in = static_cast<uInt>(std::min<size_t>(raw.size() - off, 0x40000000u));
        }
        zs.next_out = chunk;
        zs.avail_out = sizeof(chunk);
        int ret = inflate(&zs, Z_NO_FLUSH);
        size_t have = sizeof(chunk) - zs.avail_out;
        if (have > 0) out.insert(out.end(), chunk, chunk + have);
        if (ret == Z_STREAM_END) {
            size_t rem_off = static_cast<size_t>(zs.next_in - raw.data());
            if (rem_off < raw.size() && raw.size() - rem_off >= 2 && raw[rem_off] == 0x1fu && raw[rem_off + 1] == 0x8bu) {
                if (inflateReset(&zs) != Z_OK) {
                    inflateEnd(&zs);
                    throw std::runtime_error("zlib inflateReset failed");
                }
                zs.next_in = raw.data() + rem_off;
                zs.avail_in = static_cast<uInt>(std::min<size_t>(raw.size() - rem_off, 0x40000000u));
                continue;
            }
            break;
        }
        if (ret != Z_OK) {
            inflateEnd(&zs);
            throw std::runtime_error("Corrupt gzip FASTA stream");
        }
    }
    inflateEnd(&zs);
    return out;
}

FastaData read_fasta(const std::string& path) {
    std::vector<u8> raw = decompress_gzip_if_needed(read_raw_bytes_or_stdin(path));
    FastaData fd;
    const char* p = reinterpret_cast<const char*>(raw.data());
    const char* end = p + raw.size();
    std::string cur;
    bool has_rec = false;
    while (p < end) {
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
        const char* line_end = nl ? nl : end;
        const char* content_end = line_end;
        if (content_end > p && *(content_end - 1) == '\r') --content_end;
        if (p < content_end && *p == '>') {
            if (has_rec) {
                fd.total_bases += cur.size();
                fd.seqs.push_back(std::move(cur));
                cur.clear();
            }
            has_rec = true;
        } else if (content_end > p) {
            if (!has_rec) throw std::runtime_error("FASTA header required");
            cur.append(p, static_cast<size_t>(content_end - p));
        }
        p = nl ? (nl + 1) : end;
    }
    if (has_rec) {
        fd.total_bases += cur.size();
        fd.seqs.push_back(std::move(cur));
    }
    return fd;
}

void write_canonical_fasta(const std::string& path, const std::vector<std::string>& seqs) {
    const bool to_stdout = (path == "-");
    FILE* f = to_stdout ? stdout : std::fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("Cannot open output file: " + path);
    static thread_local std::vector<char> io_buf(1 << 20);
    if (!to_stdout) std::setvbuf(f, io_buf.data(), _IOFBF, io_buf.size());
    char hdr[32];
    for (size_t i = 0; i < seqs.size(); ++i) {
        int hlen = std::snprintf(hdr, sizeof(hdr), ">seq%zu\n", i);
        std::fwrite(hdr, 1, static_cast<size_t>(hlen), f);
        if (!seqs[i].empty()) {
            std::fwrite(seqs[i].data(), 1, seqs[i].size(), f);
        }
        std::fputc('\n', f);
    }
    if (to_stdout)
        std::fflush(f);
    else
        std::fclose(f);
}
