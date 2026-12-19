static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

// A canonical word occupies at most 62 bits (k <= 31). Keep invalid windows
// separate from the hash domain, which legitimately includes all 64-bit values.
static constexpr u64 INVALID_KMER = UINT64_MAX;

struct RollingCanonicalWord {
    const size_t k;
    const u64 mask;
    const unsigned shift;
    u64 forward = 0, reverse = 0;
    size_t valid = 0;

    explicit RollingCanonicalWord(size_t width)
        : k(width), mask((u64{1} << (2 * width)) - 1), shift(static_cast<unsigned>(2 * (width - 1))) {}

    u64 push(u8 byte) { return push_code(TBL.b2i[byte]); }

    u64 push_code(unsigned base) {
        if (base >= 4) {
            forward = reverse = 0;
            valid = 0;
            return INVALID_KMER;
        }
        forward = ((forward << 2) | base) & mask;
        reverse = (reverse >> 2) | (static_cast<u64>(base ^ 3u) << shift);
        if (valid < k) ++valid;
        return valid == k ? std::min(forward, reverse) : INVALID_KMER;
    }
};

// Longer words need a fingerprint. Two sequential cursors avoid retaining
// the last k letters. Unsigned arithmetic is modulo 2^64.
static void long_words(size_t n, size_t k, auto incoming, auto emit) {
    constexpr u64 base = 0x9e3779b97f4a7c15ull;
    u64 inverse = 1, high = 1;
    for (int i = 0; i < 6; ++i) inverse *= 2 - base * inverse;
    for (size_t j = 1; j < k; ++j) high *= base;
    auto outgoing = incoming;
    u64 f = 0, r = 0;
    size_t valid = 0;
    for (size_t p = 0; p < n; ++p) {
        const auto c = incoming(p);
        if (p >= k) {
            const auto old = outgoing(p - k);
            f -= (old & 3u) * high;
            r -= (3u - (old & 3u));
        }
        f = f * base + (c & 3u);
        r = r * inverse + (3u - (c & 3u)) * high;
        valid = c < 4 ? valid + 1 : 0;
        if (valid >= k) emit(std::min(f, r));
    }
}

static std::vector<u64> collect_words(size_t n, size_t k, size_t limit, auto generate) {
    if (!k || n < k || !limit) return {};
    limit = std::min(limit, n - k + 1);
    std::vector<u64> heap;
    std::unordered_set<u64> present;
    heap.reserve(limit);
    present.reserve(limit);
    auto emit = [&](u64 word) {
        const u64 h = splitmix64(word);
        if (heap.size() == limit && h >= heap.front()) return;
        if (!present.insert(h).second) return;
        if (heap.size() == limit) {
            present.erase(heap.front());
            std::pop_heap(heap.begin(), heap.end());
            heap.pop_back();
        }
        heap.push_back(h);
        std::push_heap(heap.begin(), heap.end());
    };
    generate(emit);
    std::sort_heap(heap.begin(), heap.end());
    return heap;
}

static std::vector<u64> short_sketch(size_t n, size_t k, size_t limit, auto scan) {
    return collect_words(n, k, limit, [&](auto emit) {
        RollingCanonicalWord roll(k);
        scan([&](unsigned code) {
            const u64 word = roll.push_code(code);
            if (word != INVALID_KMER) emit(word);
        });
    });
}

static std::vector<u64> bottom_codes(size_t n, size_t k, size_t limit, auto code_at, auto scan) {
    if (k <= 31) return short_sketch(n, k, limit, scan);
    return collect_words(n, k, limit, [&](auto emit) { long_words(n, k, code_at, emit); });
}

static std::vector<u64> bottom_hashes(size_t n, size_t k, size_t limit, auto byte_at) {
    auto code = [byte_at](size_t i) mutable { return TBL.b2i[static_cast<u8>(byte_at(i))]; };
    return bottom_codes(n, k, limit, code, [&](auto emit) {
        for (size_t i = 0; i < n; ++i) emit(code(i));
    });
}

static std::vector<u64> compute_minhash_sketch(std::string_view seq, size_t k, size_t limit) {
    return bottom_hashes(seq.size(), k, limit, [&](size_t i) { return seq[i]; });
}

// Retain exact occurrence counts for the certified prefix only.
using HashMultiplicity = std::pair<u64, i64>;
static void coalesce_hash_counts(std::vector<HashMultiplicity>& events) {
    std::sort(events.begin(), events.end());
    size_t out = 0;
    for (size_t i = 0; i < events.size();) {
        const u64 hash = events[i].first;
        i64 count = 0;
        do {
            count += events[i++].second;
        } while (i < events.size() && events[i].first == hash);
        if (count != 0) events[out++] = {hash, count};
    }
    events.resize(out);
}

static std::vector<u64> merge_bottom_hashes(const std::vector<HashMultiplicity>& root,
                                            const std::vector<HashMultiplicity>& patch, size_t limit) {
    std::vector<u64> result;
    result.reserve(std::min(limit, root.size() + patch.size()));
    size_t r = 0, p = 0;
    while (result.size() < limit && (r < root.size() || p < patch.size())) {
        u64 hash;
        i64 count;
        if (p == patch.size() || (r < root.size() && root[r].first < patch[p].first)) {
            hash = root[r].first;
            count = root[r++].second;
        } else if (r == root.size() || patch[p].first < root[r].first) {
            hash = patch[p].first;
            count = patch[p++].second;
        } else {
            hash = root[r].first;
            count = root[r++].second + patch[p++].second;
        }
        if (count < 0) throw std::runtime_error("invalid carrier sketch multiplicity");
        if (count > 0) result.push_back(hash);
    }
    return result;
}

static std::vector<std::vector<u64>> sketch_aligned_panel(const AlignedPanelCompressed& panel, size_t k, size_t sketch_size,
                                                          std::string* strategy_out = nullptr) {
    std::vector<std::vector<u64>> result(panel.m);
    if (k == 0 || panel.n < k || sketch_size == 0) {
        if (strategy_out) *strategy_out = "empty";
        return result;
    }
    const size_t windows = panel.n - k + 1;

    PanelPatches rows(panel);
    auto& patches = rows.patches;
    sketch_size = std::min(sketch_size, windows);
    std::vector<size_t> affected(panel.m, 0), ordered;
    auto scan = [&](size_t sample) { result[sample] = bottom_hashes(panel.n, k, sketch_size, rows.reader()); };
    if (k > 31) {
        if (strategy_out) *strategy_out = "virtual_scan";
        for (size_t i = 0; i < panel.m; ++i) {
            rows.gather(i);
            scan(i);
        }
        return result;
    }
    for (size_t i = 1; i < panel.m; ++i) {
        if (rows.groups[i].empty()) continue;
        ordered.push_back(i);
        rows.gather(i);
        size_t end = 0;
        for (const auto& patch : patches) {
            const size_t p = patch.first;
            const size_t lo = p >= k - 1 ? p - (k - 1) : 0;
            const size_t hi = std::min(p + 1, windows);
            affected[i] += hi - std::max(lo, end);
            end = hi;
        }
    }

    // For a fixed number of sparse rows the smallest affected counts minimize
    // both the local sum and the shared prefix. bit_width(x) = ceil(log2(x+1)).
    std::sort(ordered.begin(), ordered.end(),
              [&](size_t a, size_t b) { return affected[a] != affected[b] ? affected[a] < affected[b] : a < b; });
    const auto scan_cost = [&](size_t cap) { return u64(panel.n) * (1 + std::bit_width(cap)); };
    const u64 stream = scan_cost(sketch_size);
    u64 best = stream * (1 + ordered.size()), local = 0;
    size_t take = 0, prefix_size = sketch_size;
    for (size_t j = 0; j < ordered.size(); ++j) {
        const u64 d = affected[ordered[j]];
        local += d * (1 + 4 * std::bit_width(2 * d));
        const size_t cap = std::min<u64>(windows, sketch_size + d);
        const u64 cost = scan_cost(cap) + local + stream * (ordered.size() - j - 1);
        if (cost < best) {
            best = cost;
            take = j + 1;
            prefix_size = cap;
        }
    }
    std::vector<u8> use_prefix(panel.m, 0);
    for (size_t j = 0; j < take; ++j) use_prefix[ordered[j]] = 1;
    if (strategy_out)
        *strategy_out = !take ? "streaming_virtual" : take == ordered.size() ? "certified_prefix" : "hybrid_prefix_virtual";

    std::vector<HashMultiplicity> root_counts;
    u64 cutoff = std::numeric_limits<u64>::max();
    if (take) {
        std::unordered_map<u64, i64> prefix_counts;
        std::priority_queue<u64> largest;
        RollingCanonicalWord root_roll(k);
        for (size_t pos = 0; pos < panel.n; ++pos) {
            const u64 word = root_roll.push(static_cast<u8>(panel.root[pos]));
            if (word == INVALID_KMER) continue;
            const u64 hash = splitmix64(word);
            if (largest.size() == prefix_size && hash > largest.top()) continue;
            auto found = prefix_counts.find(hash);
            if (found != prefix_counts.end()) {
                ++found->second;
                continue;
            }
            if (largest.size() == prefix_size) {
                prefix_counts.erase(largest.top());
                largest.pop();
            }
            largest.push(hash);
            prefix_counts.emplace(hash, 1);
        }
        const bool bounded = prefix_size < windows && largest.size() == prefix_size;
        cutoff = bounded ? largest.top() : std::numeric_limits<u64>::max();
        root_counts.reserve(prefix_counts.size());
        for (const auto& entry : prefix_counts) root_counts.emplace_back(entry.first, entry.second);
        std::sort(root_counts.begin(), root_counts.end());
        result[0] = merge_bottom_hashes(root_counts, {}, sketch_size);
    } else {
        result[0] = compute_minhash_sketch(panel.root, k, sketch_size);
    }

    std::vector<HashMultiplicity> events;
    for (size_t sample = 1; sample < panel.m; ++sample) {
        events.clear();
        rows.gather(sample);
        if (patches.empty()) {
            result[sample] = result[0];
            continue;
        }

        if (!use_prefix[sample]) {
            scan(sample);
            continue;
        }

        size_t first = 0;
        while (first < patches.size()) {
            const size_t pos = patches[first].first;
            const size_t lo = pos >= k - 1 ? pos - (k - 1) : 0;
            size_t hi = std::min(pos, windows - 1);
            size_t last = first + 1;
            while (last < patches.size()) {
                const size_t next = patches[last].first;
                const size_t next_lo = next >= k - 1 ? next - (k - 1) : 0;
                if (next_lo > hi + 1) break;
                hi = std::min(next, windows - 1);
                ++last;
            }
            RollingCanonicalWord roll(k), old_roll(k);
            size_t patch_i = first;
            for (size_t q = lo; q < hi + k; ++q) {
                u8 base = static_cast<u8>(panel.root[q]);
                const u64 old = old_roll.push(base);
                if (patch_i < last && patches[patch_i].first == q) base = patches[patch_i++].second;
                const u64 word = roll.push(base);
                if (q - lo + 1 < k) continue;
                if (old == word) continue;
                if (old != INVALID_KMER) {
                    const u64 hash = splitmix64(old);
                    if (hash <= cutoff) events.emplace_back(hash, -1);
                }
                if (word != INVALID_KMER) {
                    const u64 hash = splitmix64(word);
                    if (hash <= cutoff) events.emplace_back(hash, 1);
                }
            }
            first = last;
        }
        coalesce_hash_counts(events);
        result[sample] = merge_bottom_hashes(root_counts, events, sketch_size);
    }
    return result;
}

static void sketch_records(size_t count, auto sketch) {
    const size_t workers = std::min<size_t>({count, 8, std::thread::hardware_concurrency()});
    std::atomic<size_t> next{0};
    auto work = [&, strict = zero_decode_only] {
        zero_decode_only = strict;
        for (;;) {
            size_t i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= count) break;
            sketch(i);
        }
    };
    std::vector<std::future<void>> tasks;
    for (size_t i = 1; i < workers; ++i) tasks.push_back(std::async(std::launch::async, work));
    work();
    for (auto& task : tasks) task.get();
}

static bool build_archive_sketches(const std::string& arc_path, size_t k, size_t sketch_size,
                                   std::vector<std::string>& names_out, std::vector<std::vector<u64>>& sketches_out,
                                   std::string* strategy_out = nullptr) {
    const auto [buf, av] = open_archive(arc_path, true);
    if (av.core_mode == 2) {
        const auto panel = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        names_out = resolve_sample_names(av, panel.m);
        sketches_out = sketch_aligned_panel(panel, k, sketch_size, strategy_out);
        return true;
    }
    if (av.container.interval_ptr && k <= 31) {
        const IntervalIndex index(av);
        const auto literals = index.packed_literals();
        names_out = resolve_sample_names(av, index.size());
        sketches_out.resize(index.size());
        sketch_records(index.size(), [&](size_t i) {
            const size_t n = index.length(i);
            sketches_out[i] = short_sketch(n, k, sketch_size, [&](auto emit) {
                index.visit(i, 0, n, [&](const auto& p, size_t len) {
                    literals.emit_run(p.source, len, p.step, p.change, p.reverse, emit);
                });
            });
        });
        if (strategy_out) *strategy_out = "packed_scan";
        return true;
    }
    auto st = load_mode1_lite(av.core_ptr, av.core_len, true, true, true, true);
    names_out = resolve_sample_names(av, st.num_recs);
    sketches_out.resize(st.num_recs);
    // Current writers emit period-one tandems. Older general motifs,
    // partial roots and two-cursor hashes use the ordinary packed view.
    if (st.lit_codec_id == 3 && k <= 31 && std::all_of(st.tandem_p.begin(), st.tandem_p.end(), [](u8 p) { return p == 1; })) {
        const auto plan = index_records(st.num_recs, st.ops, st.lens, st.offs, st.snp_cnts, st.tandem_p, st.max_arena,
                                        st.total_lit, st.total_snps);
        if (plan.empty() || plan.front().rec_len <= st.max_arena) {
            StructuralRows sources(st, st.num_recs, {}, &plan);
            sketch_records(plan.size(), [&](size_t i) {
                sketches_out[i] = short_sketch(plan[i].rec_len, k, sketch_size,
                                               [&](auto emit) { sources.stream_codes(st, plan, i, emit); });
            });
            if (strategy_out) *strategy_out = "packed_scan";
            return true;
        }
    }
    auto sketch = [&](size_t i, const StructuralRows& rows) {
        const auto row = rows[i];
        sketches_out[i] = bottom_codes(
            row.size(), k, sketch_size, [row](size_t pos) { return row.code(pos); }, [&](auto emit) { row.each_code(emit); });
    };
    if (st.lit_codec_id == 3) {
        StructuralRows rows(st, st.num_recs, sketch);
        if (strategy_out) *strategy_out = "packed_scan";
        return true;
    }
    StructuralRows seqs(st);
    if (strategy_out) *strategy_out = "decoded_scan";
    for (size_t i = 0; i < seqs.size(); ++i) sketch(i, seqs);
    return false;
}

void cmd_sketch(const std::string& arc_path, size_t k, size_t sketch_size, const std::string& out_path) {
    auto t0 = Clock::now();
    std::vector<std::string> names;
    std::vector<std::vector<u64>> sketches;
    std::string strategy;
    const bool direct = build_archive_sketches(arc_path, k, sketch_size, names, sketches, &strategy);

    std::ofstream fout;
    auto* os = output_stream(fout, out_path);

    (*os) << "{\"k\":" << k << ",\"sketch_size\":" << sketch_size << ",\"num_samples\":" << names.size()
          << ",\"zero_sequence_decode\":" << (direct ? "true" : "false") << ",\"sketch_strategy\":\"" << strategy
          << "\",\"sketches\":[";
    for (size_t i = 0; i < names.size(); ++i) {
        if (i) (*os) << ",";
        (*os) << "{\"sample\":\"" << names[i] << "\",\"record_idx\":" << i << ",\"num_hashes\":" << sketches[i].size()
              << ",\"hashes\":[";
        for (size_t j = 0; j < sketches[i].size(); ++j) {
            if (j) (*os) << ",";
            (*os) << sketches[i][j];
        }
        (*os) << "]}";
    }
    (*os) << "]}\n";

    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    if (!out_path.empty()) {
        gnc_printf("{\"k\":%zu,\"sketch_size\":%zu,\"num_samples\":%zu,\"zero_sequence_decode\":%s,\"sketch_strategy\":\"%"
                   "s\",\"elapsed_ms\":%.4f}\n",
                   k, sketch_size, names.size(), direct ? "true" : "false", strategy.c_str(), ms);
    }
}

void cmd_compare(const std::string& arc1_path, const std::string& arc2_path, size_t k, size_t sketch_size,
                 const std::string& out_path) {
    auto t0 = Clock::now();
    std::vector<std::string> n1, n2;
    std::vector<std::vector<u64>> s1, s2;
    const bool direct1 = build_archive_sketches(arc1_path, k, sketch_size, n1, s1);
    const bool direct2 = build_archive_sketches(arc2_path, k, sketch_size, n2, s2);

    std::ofstream fout;
    if (!out_path.empty()) {
        fout.open(out_path, std::ios::binary);
        if (!fout) throw std::runtime_error("Cannot open compare output: " + out_path);
        fout << "sample1\tsample2\tshared_hashes\tunion_hashes\tjaccard\tcontainment_1in2\tcontainment_2in1\tmash_"
                "distance\test_ani_pct\tdefined\n";
    }

    double sum_j = 0.0, max_j = 0.0, sum_ani = 0.0;
    size_t pairs = 0, valid_pairs = 0;
    for (size_t i = 0; i < s1.size(); ++i) {
        for (size_t j = 0; j < s2.size(); ++j) {
            const auto& a = s1[i];
            const auto& b = s2[j];
            size_t ia = 0, ib = 0, inter = 0, uni = 0;
            while ((ia < a.size() || ib < b.size()) && uni < sketch_size) {
                if (ia < a.size() && (ib == b.size() || a[ia] < b[ib])) {
                    ++ia;
                    ++uni;
                } else if (ib < b.size() && (ia == a.size() || b[ib] < a[ia])) {
                    ++ib;
                    ++uni;
                } else {
                    ++ia;
                    ++ib;
                    ++inter;
                    ++uni;
                }
            }
            // Also exact intersection count for containment
            size_t pa = 0, pb = 0, inter_all = 0;
            while (pa < a.size() && pb < b.size()) {
                if (a[pa] < b[pb])
                    ++pa;
                else if (b[pb] < a[pa])
                    ++pb;
                else {
                    ++inter_all;
                    ++pa;
                    ++pb;
                }
            }
            ++pairs;
            if (a.empty() || b.empty()) {
                if (!out_path.empty())
                    fout << n1[i] << '\t' << n2[j] << '\t' << inter << '\t' << uni << "\tNA\tNA\tNA\tNA\tNA\t0\n";
                continue;
            }
            ++valid_pairs;
            double jac = (uni > 0) ? (static_cast<double>(inter) / static_cast<double>(uni)) : 0.0;
            double c12 = (!a.empty()) ? (static_cast<double>(inter_all) / static_cast<double>(a.size())) : 0.0;
            double c21 = (!b.empty()) ? (static_cast<double>(inter_all) / static_cast<double>(b.size())) : 0.0;
            double mash_d =
                (jac > 0.0) ? std::max(0.0, -1.0 / static_cast<double>(k) * std::log((2.0 * jac) / (1.0 + jac))) : 1.0;
            double est_ani = std::max(0.0, 100.0 * (1.0 - mash_d));
            if (jac > max_j) max_j = jac;
            sum_j += jac;
            sum_ani += est_ani;
            if (!out_path.empty()) {
                char rb[256];
                std::snprintf(rb, sizeof(rb), "%zu\t%zu\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t1\n", inter, uni, jac, c12, c21,
                              mash_d, est_ani);
                fout << n1[i] << "\t" << n2[j] << "\t" << rb;
            }
        }
    }
    auto t1 = Clock::now();
    double ms = elapsed_ms(t0, t1);
    double mean_j = valid_pairs ? sum_j / static_cast<double>(valid_pairs) : 0.;
    double mean_ani = valid_pairs ? sum_ani / static_cast<double>(valid_pairs) : 0.;
    gnc_printf(
        "{\"k\":%zu,\"sketch_size\":%zu,\"samples1\":%zu,\"samples2\":%zu,\"pairs\":%zu,\"valid_pairs\":%zu,\"undefined_"
        "pairs\":%zu,"
        "\"mean_jaccard\":%s,\"max_jaccard\":%s,\"mean_est_ani_pct\":%s,\"zero_sequence_decode\":%s,\"elapsed_ms\":%.4f}\n",
        k, sketch_size, n1.size(), n2.size(), pairs, valid_pairs, pairs - valid_pairs,
        optional_number(mean_j, valid_pairs > 0, 6).c_str(), optional_number(max_j, valid_pairs > 0, 6).c_str(),
        optional_number(mean_ani, valid_pairs > 0, 4).c_str(), (direct1 && direct2) ? "true" : "false", ms);
}
