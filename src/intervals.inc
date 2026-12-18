static std::vector<u8> decode_lit_range_with_exc(const Mode1LiteStreams& st, size_t r0, size_t r1) {
    require_decode("structural literal decoding");
    if (r1 > st.total_lit) r1 = static_cast<size_t>(st.total_lit);
    if (r0 >= r1) return {};
    std::vector<u8> slice;
    if (st.lit_codec_id == 4 || st.lit_codec_id == 5) {
        decode_chunked_literals_range(st.lit_ptr, st.comp_lit_sz, st.total_lit, (st.lit_codec_id == 4), r0, r1, slice);
        // Apply literal exceptions falling in [r0, r1)
        size_t p = 0, cur = 0;
        if (!st.s_exc.empty()) {
            u64 cnt = get_vint(st.s_exc.data(), st.s_exc.size(), p);
            for (u64 i = 0; i < cnt; ++i) {
                u64 gap = get_vint(st.s_exc.data(), st.s_exc.size(), p);
                if (p >= st.s_exc.size()) throw std::runtime_error("truncated lit exc");
                u8 ch = st.s_exc[p++];
                if (gap >= r1 - cur) break;
                cur += static_cast<size_t>(gap);
                if (cur >= r0 && cur < r1) slice[cur - r0] = ch;
                ++cur;
            }
        }
        return slice;
    }
    auto pref = decode_lit_prefix(st, r1);
    return std::vector<u8>(pref.begin() + static_cast<ptrdiff_t>(r0), pref.end());
}

struct PanelPatches {
    const AlignedPanelCompressed& panel;
    std::vector<std::vector<size_t>> groups;
    std::vector<std::pair<u32, u8>> patches;

    explicit PanelPatches(const AlignedPanelCompressed& ap) : panel(ap), groups(ap.m) {
        for (size_t g = 0; g < ap.groups.size(); ++g)
            for (u32 sample : ap.groups[g].carriers) groups[sample].push_back(g);
    }

    void gather(size_t sample) {
        patches.clear();
        for (size_t g : groups[sample]) {
            const auto& items = panel.groups[g].items;
            patches.insert(patches.end(), items.begin(), items.end());
        }
        if (groups[sample].size() < 2) return;
        std::sort(patches.begin(), patches.end());
        for (size_t i = 1; i < patches.size(); ++i)
            if (patches[i - 1].first == patches[i].first) throw GncCorruptError("Overlapping mode2 carrier alleles");
    }

    auto reader() const {
        return [this, next = size_t{0}](size_t pos) mutable -> u8 {
            if (next < patches.size() && patches[next].first == pos) return patches[next++].second;
            return static_cast<u8>(panel.root[pos]);
        };
    }
};

static void visit_records(const ArchiveView& av, auto report) {
    std::vector<std::string> names;
    if (av.core_mode == 2) {
        const auto panel = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        PanelPatches rows(panel);
        names = resolve_sample_names(av, panel.m);
        for (size_t i = 0; i < panel.m; ++i) {
            rows.gather(i);
            auto at = rows.reader();
            report(names[i], [&](auto emit) {
                for (size_t j = 0; j < panel.n; ++j) emit(at(j));
            });
        }
    } else {
        const auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
        names = resolve_sample_names(av, st.num_recs);
        auto visit = [&](size_t i, const StructuralRows& rows) {
            const auto row = rows[i];
            report(names[i], [&](auto emit) {
                for (size_t j = 0; j < row.size(); ++j) emit(row[j]);
            });
        };
        if (st.lit_codec_id == 3)
            StructuralRows(st, st.num_recs, visit);
        else {
            StructuralRows rows(st);
            for (size_t i = 0; i < rows.size(); ++i) visit(i, rows);
        }
    }
}

static void cmd_composition(const std::string& path, bool gaps) {
    const auto [buf, av] = open_archive(path, true);
    if (!direct_symbols(av)) require_decode("structural literal decoding");
    if (!gaps) std::cout << "name\tlength\tA\tC\tG\tT\tN\tother\tGC_fraction\n";
    visit_records(av, [&](const std::string& name, auto scan) {
        u64 n = 0, run = 0;
        std::array<u64, 6> counts{};
        auto flush = [&] {
            if (run) std::cout << name << '\t' << n - run << '\t' << n << '\n';
            run = 0;
        };
        scan([&](u8 c) {
            if (gaps) {
                if (c == 'N')
                    ++run;
                else if (run)
                    flush();
            } else {
                const u8 b = TBL.b2i[c];
                ++counts[b < 4 ? b : (c == 'N' ? 4 : 5)];
            }
            ++n;
        });
        if (gaps) return flush();
        const auto valid = n - counts[4] - counts[5];
        std::cout << name << '\t' << n;
        for (auto v : counts) std::cout << '\t' << v;
        if (valid)
            std::cout << '\t' << double(counts[1] + counts[2]) / valid << '\n';
        else
            std::cout << "\tNA\n";
    });
}

#include "twobit.inc"

void cmd_bed(const std::string& arc_path, const std::string& bed_path, size_t rec_idx, bool all_recs, bool by_name,
             const std::string& out_path, bool twobit) {
    auto regs = read_bed_file(bed_path);
    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    auto extract = [&](size_t count, auto length, auto slice, auto names_for) {
        std::unordered_map<std::string, size_t> ids;
        if (by_name) {
            const auto& names = names_for(count);
            for (size_t i = 0; i < count; ++i) ids.emplace(names[i], i);
        } else if (!all_recs && rec_idx >= count)
            throw std::runtime_error("record index out of range");
        for (const auto& br : regs) {
            if (by_name && !ids.contains(br.chrom)) throw std::runtime_error("unknown BED record: " + br.chrom);
            auto first = by_name ? ids.at(br.chrom) : all_recs ? 0 : rec_idx;
            auto end = all_recs ? count : first + 1;
            for (size_t i = first; i < end; ++i) {
                size_t n = length(i);
                if (by_name && br.end > n) throw std::runtime_error("BED interval outside " + br.chrom);
                auto lo = std::min(n, br.start), hi = std::min(n, br.end);
                auto seq = slice(i, lo, hi);
                if (br.strand == '-') seq = revcomp_str(seq);
                if (by_name)
                    *os << '>' << br.chrom;
                else
                    *os << ">S" << i << '|' << br.name;
                *os << ':' << lo << '-' << hi << '(' << br.strand << ")\n" << seq << '\n';
            }
        }
    };
    if (twobit) {
        TwoBit reader(arc_path);
        return extract(reader.names.size(), [&](size_t i) { return reader.length(i); },
                       [&](size_t i, size_t lo, size_t hi) { return reader.slice(i, lo, hi); },
                       [&](size_t) -> const auto& { return reader.names; });
    }
    const IntervalInput input(arc_path, all_recs ? 0 : regs.size());
    const auto av = input.view();
    if (!direct_symbols(av)) require_decode("structural literal decoding");

    auto names_for = [&](size_t count) { return resolve_sample_names(av, count); };
    const DirectIntervals reader(av);
    extract(reader.size(), [&](size_t i) { return reader.length(i); },
            [&](size_t i, size_t lo, size_t hi) { return reader.slice(i, lo, hi); }, names_for);
}

void cmd_faidx(const std::string& arc_path, const std::vector<std::string>& regions, const std::string& out_path,
               bool all, bool twobit) {
    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    struct Region {
        std::string name;
        size_t first = 0, end = SIZE_MAX;
        bool ranged = false;
    };
    auto parse = [](const std::string& text) {
        Region region{text};
        const auto colon = text.rfind(':');
        if (colon == std::string::npos) return region;
        const auto dash = text.find('-', colon + 1);
        if (dash == std::string::npos) return region;
        region.name.resize(colon);
        const size_t start = parse_uint(text.substr(colon + 1, dash - colon - 1));
        region.first = start ? start - 1 : 0;
        region.end = parse_uint(text.substr(dash + 1));
        if (!start || region.end < start) throw std::runtime_error("expected 1-based inclusive region");
        region.ranged = true;
        return region;
    };
    auto emit_fasta_wrapped = [&](const std::string& name, const Region& r, std::string_view seq) {
        if (r.ranged && seq.empty()) throw std::runtime_error("faidx start exceeds record length");
        std::string hdr = name;
        if (r.ranged) hdr += ":" + std::to_string(r.first + 1) + "-" + std::to_string(r.end);
        (*os) << ">" << hdr << "\n";
        for (size_t i = 0; i < seq.size(); i += 60) {
            size_t n = std::min<size_t>(60, seq.size() - i);
            os->write(seq.data() + i, static_cast<std::streamsize>(n));
            (*os) << "\n";
        }
    };

    if (twobit) {
        if (all || regions.empty()) throw std::runtime_error("twoBit fetch requires regions");
        TwoBit reader(arc_path);
        std::unordered_map<std::string, size_t> ids;
        for (size_t i = 0; i < reader.names.size(); ++i) ids.emplace(reader.names[i], i);
        for (const auto& reg : regions) {
            auto r = parse(reg);
            const auto i = ids.at(r.name);
            r.end = std::min(r.end, reader.length(i));
            emit_fasta_wrapped(r.name, r, reader.slice(i, r.first, r.end));
        }
        return;
    }
    const IntervalInput input(arc_path, regions.size());
    const auto av = input.view();
    if (!direct_symbols(av) && (all || !regions.empty())) require_decode("structural literal decoding");

    if (all) {
        return visit_records(av, [&](const std::string& name, auto scan) {
            *os << '>' << name << '\n';
            std::array<char, 60> line;
            size_t used = 0;
            scan([&](u8 base) {
                line[used++] = static_cast<char>(base);
                if (used == line.size()) {
                    os->write(line.data(), used).put('\n');
                    used = 0;
                }
            });
            if (used) os->write(line.data(), used).put('\n');
        });
    }
    if (regions.empty()) return list_records(av, Listing::Index, *os);
    if (direct_symbols(av)) {
        const DirectIntervals reader(av);
        const auto names = resolve_sample_names(av, reader.size());
        std::unordered_map<std::string, size_t> ids;
        for (size_t i = 0; i < names.size(); ++i) ids.emplace(names[i], i);
        for (const auto& reg : regions) {
            auto r = parse(reg);
            const auto found = ids.find(r.name);
            const size_t i = found != ids.end() && !r.name.starts_with('@') ? found->second
                              : resolve_single_sample_token(r.name, names, av, reader.size());
            const size_t n = reader.length(i);
            r.first = std::min(r.first, n);
            r.end = std::clamp(r.end, r.first, n);
            emit_fasta_wrapped(names[i], r, reader.slice(i, r.first, r.end));
        }
        return;
    }

    std::vector<SeekRecEntry> seek_tbl;
    bool has_tlv_seek = parse_seek_table_tlv(av.container, seek_tbl);
    auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
    size_t M = static_cast<size_t>(st.num_recs);
    auto names = resolve_sample_names(av, M);

    if (!has_tlv_seek || seek_tbl.size() != M)
        seek_tbl = index_records(M, st.ops, st.lens, st.offs, st.snp_cnts, st.tandem_p);

    std::string cached_ref0;
    bool have_ref0 = false;
    auto reconstruct_rec_from_seek = [&](size_t r, const std::string& arena_ref,
                                         const std::vector<u8>& rec_lits) -> std::string {
        const auto& e = seek_tbl[r];
        std::string cur;
        cur.reserve(static_cast<size_t>(e.rec_len));
        size_t op_p = static_cast<size_t>(e.op_start);
        size_t len_p = static_cast<size_t>(e.len_start);
        size_t off_p = static_cast<size_t>(e.off_start);
        size_t sc_p = static_cast<size_t>(e.sc_start);
        size_t sg_p = static_cast<size_t>(e.snp_start);
        size_t sa_p = static_cast<size_t>(e.snp_start);
        size_t tp_p = static_cast<size_t>(e.tp_start);
        size_t lit_p = 0;
        i64 exp_fwd = e.exp_fwd, exp_rc = e.exp_rc;
        while (op_p < st.ops.size()) {
            u8 op = st.ops[op_p++];
            if (op == OP_END_REC) break;
            size_t mlen = static_cast<size_t>(get_vint(st.lens.data(), st.lens.size(), len_p));
            if (op == OP_LIT) {
                if (mlen > rec_lits.size() - lit_p) throw std::runtime_error("faidx lit underrun");
                if (mlen > 0) cur.append(reinterpret_cast<const char*>(rec_lits.data() + lit_p), mlen);
                lit_p += mlen;
            } else if (op == OP_TANDEM) {
                size_t period = static_cast<size_t>(get_vint(st.tandem_p.data(), st.tandem_p.size(), tp_p));
                if (period == 0 || period > cur.size()) throw std::runtime_error("invalid tandem period");
                size_t base = cur.size();
                cur.resize(base + mlen);
                for (size_t k = 0; k < mlen; ++k) cur[base + k] = cur[base + k - period];
            } else {
                const bool reverse = op == OP_COPY_RC || op == OP_COPY_RC_SNP;
                if (!reverse && op != OP_COPY_FWD && op != OP_COPY_FWD_SNP) throw GncCorruptError("unknown faidx operation");
                const auto& src = r == 0 ? cur : arena_ref;
                auto& predictor = reverse ? exp_rc : exp_fwd;
                const i64 delta = zigzag_dec(get_vint(st.offs.data(), st.offs.size(), off_p));
                if (predictor < 0 || delta < -predictor || delta > INT64_MAX - predictor)
                    throw GncCorruptError("invalid faidx offset");
                const u64 offset = predictor + delta;
                if (offset > src.size() || mlen > (reverse ? offset : src.size() - offset))
                    throw GncCorruptError("faidx copy out of bounds");
                const size_t base = cur.size();
                if (reverse) {
                    cur.resize(base + mlen);
                    for (size_t j = 0; j < mlen; ++j)
                        cur[base + j] = static_cast<char>(TBL.comp_ascii[static_cast<u8>(src[offset - 1 - j])]);
                    predictor = offset - mlen;
                } else {
                    cur.append(src, offset, mlen);
                    predictor = offset + mlen;
                }
                if (op == OP_COPY_FWD_SNP || op == OP_COPY_RC_SNP) {
                    const u64 count = get_vint(st.snp_cnts.data(), st.snp_cnts.size(), sc_p);
                    size_t pos = 0;
                    for (u64 j = 0; j < count; ++j) {
                        if (sg_p >= st.snp_gaps_u32.size() || sa_p >= st.snp_alts.size())
                            throw GncCorruptError("faidx substitution stream underrun");
                        const size_t gap = st.snp_gaps_u32[sg_p++];
                        if (gap >= mlen - pos) throw GncCorruptError("faidx substitution out of bounds");
                        pos += gap;
                        char& ch = cur[base + pos++];
                        const u8 code = TBL.b2i[static_cast<u8>(ch)], alt = st.snp_alts[sa_p++];
                        if (code >= 4 || alt >= 3) throw GncCorruptError("invalid faidx substitution");
                        ch = static_cast<char>(TBL.alt_dec[code][alt]);
                    }
                }
            }
        }
        return cur;
    };

    std::optional<StructuralRows> dependencies;
    for (const auto& reg : regions) {
        auto r = parse(reg);
        const size_t idx = resolve_single_sample_token(r.name, names, av, M);
        const auto& e = seek_tbl[idx];
        std::string target;
        if (!dependencies && idx && !e.ref0_only) dependencies.emplace(st);
        auto emit = [&](const auto& seq) {
            r.first = std::min(r.first, seq.size());
            r.end = std::clamp(r.end, r.first, seq.size());
            emit_fasta_wrapped(names[idx], r, seq.substr(r.first, r.end - r.first));
        };
        if (dependencies) {
            emit((*dependencies)[idx]);
        } else {
            std::string_view seq;
            if (!have_ref0) {
                auto lits = decode_lit_range_with_exc(st, 0, seek_tbl[0].lit_len);
                cached_ref0 = reconstruct_rec_from_seek(0, {}, lits);
                have_ref0 = true;
            }
            seq = cached_ref0;
            if (idx) {
                auto lits = decode_lit_range_with_exc(st, e.lit_start, e.lit_start + e.lit_len);
                target = reconstruct_rec_from_seek(idx, cached_ref0, lits);
                seq = target;
            }
            emit(seq);
        }
    }
}
