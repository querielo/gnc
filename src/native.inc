struct LineRun {
    u32 len;
    u8 nl;
    u32 cnt;
}; // nl: 0=none, 1='\n', 2="\r\n"

// A native archive is a sequence of distinct portable output basenames and
// complete FASTA layouts. Parse this contract before opening any output.
struct NativeRecord {
    std::string header;
    std::vector<LineRun> runs;
    u64 bases = 0;
};
struct NativeFile {
    std::string name;
    std::vector<NativeRecord> records;
};
static bool valid_native_name(const std::string& n) {
    return !n.empty() && n != "." && n != ".." && n.find('/') == std::string::npos && n.find('\\') == std::string::npos &&
           n.find('\0') == std::string::npos;
}
static std::string native_basename(const std::string& path) {
    std::string n = fs::path(path).filename().string();
    for (const std::string suffix : {".bgz", ".gz"}) {
        if (n.size() > suffix.size() && n.ends_with(suffix)) {
            n.resize(n.size() - suffix.size());
            break;
        }
    }
    if (!valid_native_name(n)) throw std::runtime_error("Invalid native output filename: " + n);
    return n;
}
static std::vector<NativeFile> parse_native_metadata(const std::vector<u8>& b) {
    size_t pos = 0;
    auto vint = [&]() { return get_vint(b.data(), b.size(), pos); };
    auto str = [&](u64 n) {
        if (n > b.size() - pos) throw GncCorruptError("Truncated native metadata string");
        std::string v(reinterpret_cast<const char*>(b.data() + pos), static_cast<size_t>(n));
        pos += static_cast<size_t>(n);
        return v;
    };
    u64 nf = vint();
    if (nf > b.size()) throw GncCorruptError("Invalid native file count");
    std::vector<NativeFile> files;
    std::unordered_map<std::string, bool> used;
    for (u64 fi = 0; fi < nf; ++fi) {
        NativeFile f;
        f.name = str(vint());
        if (!valid_native_name(f.name) || !used.emplace(f.name, true).second)
            throw GncCorruptError("Invalid or duplicate native output filename");
        u64 nr = vint();
        if (nr > b.size() - pos) throw GncCorruptError("Invalid native record count");
        for (u64 ri = 0; ri < nr; ++ri) {
            NativeRecord r;
            r.header = str(vint());
            if (r.header.empty() || r.header.front() != '>' ||
                r.header.find('\n') != (r.header.back() == '\n' ? r.header.size() - 1 : std::string::npos))
                throw GncCorruptError("Invalid native FASTA header");
            u64 nrun = vint();
            if (nrun > b.size() - pos) throw GncCorruptError("Invalid native line-run count");
            if (nrun && r.header.back() != '\n') throw GncCorruptError("Missing header newline");
            for (u64 j = 0; j < nrun; ++j) {
                u64 len = vint();
                if (pos >= b.size()) throw GncCorruptError("Truncated native newline code");
                u8 nl = b[pos++];
                u64 cnt = vint();
                if (nl > 2 || !cnt || len > UINT32_MAX || cnt > UINT32_MAX || (!len && (cnt > (1ull << 24) || !nl)) ||
                    (!nl && (cnt != 1 || j + 1 != nrun || ri + 1 != nr)) || (len && cnt > (UINT64_MAX - r.bases) / len))
                    throw GncCorruptError("Invalid native line run");
                r.bases += len * cnt;
                r.runs.push_back({static_cast<u32>(len), nl, static_cast<u32>(cnt)});
            }
            if (ri + 1 != nr && r.header.back() != '\n') throw GncCorruptError("Unterminated nonfinal header");
            f.records.push_back(std::move(r));
        }
        files.push_back(std::move(f));
    }
    if (pos != b.size()) throw GncCorruptError("Trailing native metadata bytes");
    return files;
}
static void validate_native_records(const std::vector<NativeFile>& files, std::vector<std::string>& seqs,
                                    const std::vector<std::vector<u8>>& lc) {
    size_t i = 0;
    const bool has_case = std::any_of(lc.begin(), lc.end(), [](const auto& v) { return !v.empty(); });
    for (const auto& f : files)
        for (const auto& r : f.records) {
            if (i >= seqs.size() || r.bases != seqs[i].size())
                throw GncCorruptError("Native layout/sequence length disagreement");
            if (has_case) {
                if (i >= lc.size() || lc[i].size() != seqs[i].size())
                    throw GncCorruptError("Native case/sequence length disagreement");
                for (size_t j = 0; j < seqs[i].size(); ++j)
                    if (lc[i][j]) {
                        if (seqs[i][j] < 'A' || seqs[i][j] > 'Z') throw GncCorruptError("Invalid native lowercase bit");
                        seqs[i][j] = static_cast<char>(seqs[i][j] + 32);
                    }
            }
            ++i;
        }
    if (i != seqs.size() || (!lc.empty() && i != lc.size()))
        throw GncCorruptError("Native layout/sequence record count disagreement");
}
template <class Emit>
static void replay_native_file(const NativeFile& f, const std::vector<std::string>& seqs, size_t& rec, Emit emit) {
    for (const auto& r : f.records) {
        emit(r.header.data(), r.header.size());
        const auto& seq = seqs[rec++];
        size_t pos = 0;
        for (const auto& run : r.runs)
            for (u32 j = 0; j < run.cnt; ++j) {
                if (run.len) emit(seq.data() + pos, run.len);
                pos += run.len;
                if (run.nl == 1)
                    emit("\n", 1);
                else if (run.nl == 2)
                    emit("\r\n", 2);
            }
    }
}

void encode_full_fasta_multi(const std::vector<std::string>& file_paths, const std::string& out_path, const GncOptions& opt,
                             int penalty) {
    FastaData fd;
    bool any_lc = false;
    std::vector<u8> meta_buf;
    put_vint(meta_buf, file_paths.size());

    std::vector<std::string> basenames;
    std::unordered_map<std::string, bool> used_names;
    for (const auto& path : file_paths) {
        auto n = native_basename(path);
        if (!used_names.emplace(n, true).second) throw std::runtime_error("Duplicate native output filename: " + n);
        basenames.push_back(std::move(n));
    }
    for (size_t fi = 0; fi < file_paths.size(); ++fi) {
        const auto& fpath = file_paths[fi];
        const auto& bname = basenames[fi];
        std::vector<u8> raw_bytes = decompress_gzip_if_needed(read_raw_bytes_or_stdin(fpath));
        const size_t fsz = raw_bytes.size();

        put_vint(meta_buf, bname.size());
        meta_buf.insert(meta_buf.end(), bname.begin(), bname.end());

        struct ContigMeta {
            std::string hdr;
            std::vector<LineRun> runs;
        };
        std::vector<ContigMeta> cmetas;
        const char* p = reinterpret_cast<const char*>(raw_bytes.data());
        const char* end = p + fsz;
        ContigMeta cur_cm;
        std::string cur_seq;
        bool has_c = false;

        auto flush_c = [&]() {
            if (!has_c) return;
            fd.total_bases += cur_seq.size();
            fd.seqs.push_back(std::move(cur_seq));
            cmetas.push_back(std::move(cur_cm));
            cur_seq.clear();
            cur_cm = ContigMeta{};
        };

        while (p < end) {
            const char* nl = static_cast<const char*>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
            const char* line_end = nl ? (nl + 1) : end;
            if (*p == '>') {
                flush_c();
                has_c = true;
                cur_cm.hdr.assign(p, static_cast<size_t>(line_end - p));
            } else {
                if (!has_c) throw std::runtime_error("Data before header in Full-FASTA: " + fpath);
                u8 nl_type = 0;
                const char* body_end = line_end;
                if (nl) {
                    if (nl > p && *(nl - 1) == '\r') {
                        nl_type = 2;
                        body_end = nl - 1;
                    } else {
                        nl_type = 1;
                        body_end = nl;
                    }
                }
                u32 blen = static_cast<u32>(body_end - p);
                if (!cur_cm.runs.empty() && cur_cm.runs.back().len == blen && cur_cm.runs.back().nl == nl_type) {
                    cur_cm.runs.back().cnt++;
                } else {
                    cur_cm.runs.push_back({blen, nl_type, 1});
                }
                cur_seq.append(p, blen);
                if (!any_lc) {
                    u8 lower = 0;
                    for (u32 k = 0; k < blen; ++k) lower |= (p[k] >= 'a' && p[k] <= 'z');
                    any_lc = lower != 0;
                }
            }
            p = line_end;
        }
        flush_c();

        put_vint(meta_buf, cmetas.size());
        for (const auto& cm : cmetas) {
            put_vint(meta_buf, cm.hdr.size());
            meta_buf.insert(meta_buf.end(), cm.hdr.begin(), cm.hdr.end());
            put_vint(meta_buf, cm.runs.size());
            for (const auto& r : cm.runs) {
                put_vint(meta_buf, r.len);
                meta_buf.push_back(r.nl);
                put_vint(meta_buf, r.cnt);
            }
        }
    }

    std::vector<std::vector<u8>> lc_seqs;
    if (any_lc) {
        for (auto& row : fd.seqs) {
            auto& mask = lc_seqs.emplace_back(row.size());
            for (size_t i = 0; i < row.size(); ++i) {
                mask[i] = row[i] >= 'a' && row[i] <= 'z';
                if (mask[i]) row[i] -= 'a' - 'A';
            }
        }
    }

    int lvl_m = opt.max_mode ? 22 : 12;
    std::vector<u8> meta_comp = zstd_compress_buf(meta_buf.data(), meta_buf.size(), lvl_m, 1, false);
    bool meta_z = !meta_buf.empty() && meta_comp.size() < meta_buf.size();

    const auto& meta = meta_z ? meta_comp : meta_buf;
    std::vector<u8> out;
    // Compare complete archives, including variable-length framing and any seek table.
    auto consider = [&](const std::vector<u8>& core, std::vector<u8> ext = {}) {
        std::vector<u8> payload = {'G', 'N', 'C', 0, 3, static_cast<u8>(meta_z)};
        put_vint(payload, meta_buf.size());
        put_vint(payload, meta.size());
        put_vint(payload, core.size());
        payload.reserve(payload.size() + meta.size() + core.size());
        payload.insert(payload.end(), meta.begin(), meta.end());
        payload.insert(payload.end(), core.begin(), core.end());
        if (opt.write_seek_index) ext = build_seek_table_tlv(core.data(), core.size());
        const u64 required = core[4] == NATIVE_PANEL ? REQUIRE_NATIVE_PANEL : 0;
        auto candidate = wrap_gnc_container(payload, ext, 0, required);
        if (out.empty() || candidate.size() < out.size()) out = std::move(candidate);
    };

    const auto* masks = any_lc ? &lc_seqs : nullptr;
    auto structural = [&](int cost) {
        std::vector<u8> index;
        auto core = encode_synteny_dag(fd, opt, masks, cost, opt.interval_index ? &index : nullptr);
        consider(core, std::move(index));
    };
    if (penalty != 3) structural(6);
    if (opt.max_mode && penalty != 6) structural(3);
    if ((opt.packed || opt.max_mode) && opt.allow_aligned_panel && !opt.write_seek_index && !any_lc &&
        fd.total_bases <= (1ULL << 34) && should_try_aligned_panel(fd)) {
        consider(encode_aligned_panel(fd, opt, true));
    }
    write_file_atomic(out_path, out.data(), out.size());
}

std::vector<u8> read_binary_file(const std::string& path) { return read_raw_bytes_or_stdin(path); }

// The native wrapper carries a structural core or a carrier panel.
struct ArchiveView {
    u8 top_mode = 0;  // 1, 2, or 3
    u8 core_mode = 0; // 1 or 2
    const u8* core_ptr = nullptr;
    size_t core_len = 0;
    ContainerSlice container;
    std::vector<std::string> file_names;
    std::vector<u32> contig_file_idx;
    std::vector<std::string> contig_headers;
    std::vector<NativeFile> native_files;
};

ArchiveView inspect_archive_wrapper(const u8* data, size_t size, bool require_crc_check = false) {
    ContainerSlice cs = unwrap_gnc_container(data, size, require_crc_check);
    const u8* pbuf = cs.payload_ptr;
    const size_t payload_sz = cs.payload_len;
    if (payload_sz < 5 || std::memcmp(pbuf, "GNC\0", 4) != 0) {
        throw GncCorruptError("Invalid inner GNC payload header");
    }
    ArchiveView av;
    av.container = cs;
    av.top_mode = pbuf[4];
    if (av.top_mode == 1 || av.top_mode == 2) {
        av.core_mode = av.top_mode;
        av.core_ptr = pbuf;
        av.core_len = payload_sz;
        return av;
    }
    if (av.top_mode == 3) {
        size_t pos = 5;
        if (pos >= payload_sz) throw GncCorruptError("Truncated GNC Mode 3 archive");
        u8 mz_byte = pbuf[pos++];
        if (mz_byte > 1u) throw GncCorruptError("Corrupt Mode 3 meta flag");
        bool meta_z = (mz_byte != 0);
        u64 meta_raw_sz64 = get_vint(pbuf, payload_sz, pos);
        u64 meta_cmp_sz64 = get_vint(pbuf, payload_sz, pos);
        u64 core_sz64 = get_vint(pbuf, payload_sz, pos);
        if (meta_raw_sz64 > (1ULL << 32) || meta_cmp_sz64 > payload_sz - pos ||
            core_sz64 > payload_sz - pos - meta_cmp_sz64) {
            throw GncCorruptError("Truncated GNC Mode 3 archive");
        }
        size_t meta_raw_sz = static_cast<size_t>(meta_raw_sz64);
        size_t meta_cmp_sz = static_cast<size_t>(meta_cmp_sz64);
        size_t core_sz = static_cast<size_t>(core_sz64);
        if (!meta_z && meta_cmp_sz != meta_raw_sz) {
            throw GncCorruptError("Corrupt Mode 3 uncompressed meta size");
        }
        std::vector<u8> meta_buf;
        if (meta_z)
            meta_buf = zstd_decompress_buf(pbuf + pos, meta_cmp_sz, meta_raw_sz);
        else if (meta_cmp_sz > 0)
            meta_buf.assign(pbuf + pos, pbuf + pos + meta_cmp_sz);
        av.native_files = parse_native_metadata(meta_buf);
        for (size_t fi = 0; fi < av.native_files.size(); ++fi) {
            const auto& f = av.native_files[fi];
            av.file_names.push_back(f.name);
            for (const auto& r : f.records) {
                std::string hdr = r.header.substr(1);
                while (!hdr.empty() && (hdr.back() == '\n' || hdr.back() == '\r')) hdr.pop_back();
                av.contig_file_idx.push_back(static_cast<u32>(fi));
                av.contig_headers.push_back(std::move(hdr));
            }
        }
        pos += meta_cmp_sz;
        if (core_sz < 5 || std::memcmp(pbuf + pos, "GNC\0", 4) != 0) {
            throw GncCorruptError("Corrupt embedded GNC core");
        }
        const bool panel = (cs.incompat_flags & REQUIRE_NATIVE_PANEL) != 0;
        av.core_mode = panel ? 2 : 1;
        if (pbuf[pos + 4] != (panel ? NATIVE_PANEL : 1) || pos + core_sz != payload_sz) {
            throw GncCorruptError("Unsupported embedded GNC core mode");
        }
        av.core_ptr = pbuf + pos;
        av.core_len = core_sz;
        return av;
    }
    throw GncCorruptError("Unsupported GNC mode");
}

static auto inspect_archive_wrapper(const std::vector<u8>& buf, bool crc = false) {
    return inspect_archive_wrapper(buf.data(), buf.size(), crc);
}

static auto open_archive(const std::string& path, bool crc = false) {
    auto bytes = read_binary_file(path);
    auto view = inspect_archive_wrapper(bytes, crc);
    return std::pair{std::move(bytes), std::move(view)};
}

static size_t parse_uint(std::string_view value) {
    size_t number = 0;
    auto last = value.data() + value.size();
    auto result = std::from_chars(value.data(), last, number);
    if (result.ec != std::errc{} || result.ptr != last)
        throw std::runtime_error("expected a nonnegative integer, got " + std::string(value));
    return number;
}

static std::ostream* output_stream(std::ofstream& file, const std::string& path) {
    if (path.empty()) return &std::cout;
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(path, std::ios::binary);
    return &file;
}

static const char* panel_mode_name(const ArchiveView& av) {
    return av.top_mode == 3 ? "full_fasta_carrier_panel" : "aligned_carrier_panel";
}

static void restore_files(const ArchiveView& av, const std::string& out_dir) {
    if (av.top_mode != 3) throw GncCorruptError("Not a native FASTA archive");
    const auto& files = av.native_files;
    std::vector<std::vector<u8>> lc;
    auto seqs = decode_gnc(av.core_ptr, av.core_len, &lc);
    validate_native_records(files, seqs, lc);

    for (const auto& f : files) {
        auto fp = fs::path(out_dir) / f.name;
        auto st = fs::symlink_status(fp);
        if (fs::exists(st) && !fs::is_regular_file(st))
            throw std::runtime_error("Unsafe native output destination: " + fp.string());
    }
    fs::create_directories(out_dir);
    static std::atomic<u64> stage_id{0};
    fs::path stage;
    do {
        stage = fs::path(out_dir) / (".gnc-extract-" + std::to_string(Clock::now().time_since_epoch().count()) + "-" +
                                     std::to_string(stage_id++));
    } while (!fs::create_directory(stage));
    try {
        size_t rec_i = 0;
        for (const auto& f : files) {
            auto fp = stage / f.name;
            if (fs::exists(fs::symlink_status(fp)))
                throw std::runtime_error("Native filenames collide on destination filesystem");
            std::ofstream out(fp, std::ios::binary | std::ios::trunc);
            if (!out) throw std::runtime_error("Cannot open staged native output: " + fp.string());
            replay_native_file(f, seqs, rec_i, [&](const char* data, size_t n) {
                out.write(data, static_cast<std::streamsize>(n));
                if (!out) throw std::runtime_error("Cannot write native output: " + fp.string());
            });
            out.close();
            if (!out) throw std::runtime_error("Cannot close native output: " + fp.string());
        }
        for (const auto& f : files) {
            auto fp = fs::path(out_dir) / f.name;
            auto st = fs::symlink_status(fp);
            if (fs::exists(st) && !fs::is_regular_file(st)) throw std::runtime_error("Unsafe native destination");
            fs::rename(stage / f.name, fp);
        }
        fs::remove(stage);
    } catch (...) {
        std::error_code ec;
        fs::remove_all(stage, ec);
        throw;
    }
}

// Resolve clean sample/record display names (uses real Mode-3 headers when available, else S0..S{M-1})
// The archive preserves original native headers, but interoperable analytic
// identifiers use a restricted alphabet. @<index> is a reserved stable alias.
static std::string safe_record_label(const std::string& raw) {
    std::string tok = raw.substr(0, raw.find_first_of(" \t"));
    for (char& c : tok) {
        const unsigned char x = static_cast<unsigned char>(c);
        if (!((x >= 'A' && x <= 'Z') || (x >= 'a' && x <= 'z') || (x >= '0' && x <= '9') || x == '_' || x == '.' || x == '-'))
            c = '_';
    }
    return tok;
}
static std::string tsv_escape(const std::string& x) {
    std::string y;
    for (unsigned char c : x) {
        if (c == '\\')
            y += "\\\\";
        else if (c == '\t')
            y += "\\t";
        else if (c == '\n')
            y += "\\n";
        else if (c == '\r')
            y += "\\r";
        else if (c < 32 || c == 127) {
            static const char hex[] = "0123456789ABCDEF";
            y += "\\x";
            y += hex[c >> 4];
            y += hex[c & 15];
        } else
            y += static_cast<char>(c);
    }
    return y;
}
std::vector<std::string> resolve_sample_names(const ArchiveView& av, size_t M) {
    std::vector<std::string> names(M);
    if (av.top_mode == 3 && av.contig_headers.size() == M) {
        std::unordered_map<std::string, size_t> reserved, used;
        for (size_t i = 0; i < M; ++i) {
            const auto& hdr = av.contig_headers[i];
            auto raw = hdr.substr(0, hdr.find_first_of(" \t"));
            names[i] = safe_record_label(hdr);
            if (!raw.empty() && names[i] == raw) reserved.emplace(raw, i);
            if (names[i].empty()) names[i] = "S" + std::to_string(i);
        }
        for (size_t i = 0; i < M; ++i) {
            const std::string base = names[i];
            auto owner = reserved.find(base);
            if (used.count(base) || (owner != reserved.end() && owner->second != i)) {
                std::string candidate = base + "__" + std::to_string(i);
                while (reserved.count(candidate) || used.count(candidate)) candidate += "_";
                names[i] = std::move(candidate);
            }
            used.emplace(names[i], i);
        }
        return names;
    }
    for (size_t i = 0; i < M; ++i) names[i] = "S" + std::to_string(i);
    return names;
}

size_t resolve_single_sample_token(const std::string& tok, const std::vector<std::string>& names, const ArchiveView& av,
                                   size_t M) {
    if (tok.empty()) throw std::runtime_error("empty sample identifier");
    if (tok[0] == '@') {
        if (tok.size() < 2 || tok.find_first_not_of("0123456789", 1) != std::string::npos)
            throw std::runtime_error("invalid @record index");
        size_t idx = std::stoull(tok.substr(1));
        if (idx >= M) throw std::runtime_error("@record index out of bounds");
        return idx;
    }
    for (size_t i = 0; i < names.size(); ++i)
        if (names[i] == tok) return i;
    if (av.top_mode == 3 && av.contig_file_idx.size() == M) {
        size_t found = M;
        for (size_t i = 0; i < M; ++i) {
            if (av.contig_file_idx[i] < av.file_names.size()) {
                const std::string& fn = av.file_names[av.contig_file_idx[i]];
                if (fn == tok || fs::path(fn).stem().string() == tok) {
                    if (found != M) throw std::runtime_error("ambiguous filename; select a record label or @index");
                    found = i;
                }
            }
        }
        if (found != M) return found;
    }
    if (tok.size() >= 2 && (tok[0] == 'S' || tok[0] == 's')) {
        bool all_dig = true;
        for (size_t k = 1; k < tok.size(); ++k)
            if (tok[k] < '0' || tok[k] > '9') {
                all_dig = false;
                break;
            }
        if (all_dig) {
            size_t idx = std::stoull(tok.substr(1));
            if (idx < M) return idx;
        }
    }
    bool all_dig = true;
    for (char c : tok)
        if (c < '0' || c > '9') {
            all_dig = false;
            break;
        }
    if (all_dig) {
        size_t idx = std::stoull(tok);
        if (idx >= M) throw std::runtime_error("record index out of range");
        return idx;
    }
    throw std::runtime_error("unknown sample identifier: " + tok);
}

// Parse TSV/CSV sample metadata file: returns vector<string> of size M with column value per sample
std::vector<std::string> load_metadata_column(const std::string& meta_path, const std::string& col_name,
                                              const std::vector<std::string>& names, const ArchiveView& av, size_t M) {
    std::ifstream in(meta_path);
    if (!in) throw std::runtime_error("Cannot open metadata file: " + meta_path);
    std::string header;
    while (std::getline(in, header)) {
        while (!header.empty() && (header.back() == '\r' || header.back() == '\n')) header.pop_back();
        if (!header.empty() && header[0] != '#') break;
    }
    if (header.empty()) throw std::runtime_error("Empty metadata file: " + meta_path);
    char delim = (header.find('\t') != std::string::npos) ? '\t' : ',';
    auto split_row = [&](const std::string& line) {
        std::vector<std::string> cols;
        size_t p = 0;
        while (p <= line.size()) {
            size_t q = line.find(delim, p);
            cols.push_back(q == std::string::npos ? line.substr(p) : line.substr(p, q - p));
            if (q == std::string::npos) break;
            p = q + 1;
        }
        return cols;
    };
    auto hcols = split_row(header);
    size_t target_col = std::string::npos;
    for (size_t i = 0; i < hcols.size(); ++i)
        if (hcols[i] == col_name) {
            target_col = i;
            break;
        }
    if (target_col == std::string::npos) throw std::runtime_error("Metadata column not found: " + col_name);

    std::vector<std::string> vals(M);
    std::vector<bool> assigned(M, false);
    size_t ignored = 0, row = 1;
    std::string line;
    while (std::getline(in, line)) {
        ++row;
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        auto cols = split_row(line);
        if (cols.size() != hcols.size() || cols[0].empty())
            throw std::runtime_error("Malformed metadata row " + std::to_string(row));
        size_t idx;
        try {
            idx = resolve_single_sample_token(cols[0], names, av, M);
        } catch (const std::runtime_error& e) {
            if (std::string(e.what()).starts_with("unknown sample identifier: ")) {
                ++ignored;
                continue;
            }
            throw;
        }
        if (assigned[idx] && vals[idx] != cols[target_col])
            throw std::runtime_error("Conflicting metadata for " + names[idx]);
        vals[idx] = cols[target_col];
        assigned[idx] = true;
    }
    if (ignored) std::cerr << "Warning: ignored " << ignored << " metadata rows for unknown samples\n";
    return vals;
}
