void usage() {
    std::cerr
        << "GNC v" << version << " (Lossless Pan-Genome Archives for Zero-Decode Analytics)\n"
        << "Usage:\n"
        << "  gnc <command> --zero-decode ...  Reject full decode and literal expansion (packed access and panel root "
           "allowed)\n"
        << "  Archive management:\n"
        << "    gnc pack      <input.fa[.gz]> ... <output.gnc> [--index]  Preserve FASTA and prepare direct queries\n"
        << "    gnc unpack    <input.gnc> <output_dir>          Restore files or canonical sequences.fa\n"
        << "  Compatibility commands and encoder controls:\n"
        << "    gnc c         [-t N] [--max] [--index] [--aligned] [--no-panel] [-l level] <input.fa[.gz]|-> <output.gnc|->\n"
        << "    gnc d         <input.gnc|-> <output.fa|->\n"
        << "    gnc cf        [-t N] [--max [--penalty 3|6]] [--index] [--no-panel] -I <files.txt> <output.gnc>\n"
        << "    gnc df        <input.gnc> <output_dir>\n"
        << "    gnc verify    <input.gnc>                                          (Integrity check + canonical SHA-256)\n"
        << "    gnc append    <in.gnc> <new.fa[.gz]|-> <out.gnc> [--max]           (Incremental cohort append)\n"
        << "    gnc --version                                                      (Print version string)\n"
        << "  Archive analytics (use --zero-decode to enforce direct execution):\n"
        << "    gnc sizes     <input.gnc>                                          (Name and length, chrom.sizes)\n"
        << "    gnc composition <input.gnc>                                        (Base counts and GC fraction, TSV)\n"
        << "    gnc gaps      <input.gnc>                                          (Maximal N runs, BED3)\n"
        << "    gnc list      <input.gnc>                                          (Archive TOC: lengths, files, headers)\n"
        << "    gnc qc        <input.gnc> [--out qc.tsv]                           (Assembly QC: N50/L50/N90/L90/auN)\n"
        << "    gnc stats     <input.gnc>                                          (Pan-genome structure / Mode-2 popgen)\n"
        << "    gnc pangenome <input.gnc> [--out curve.tsv]                        (Core/accessory curve & Heaps' Law "
           "gamma)\n"
        << "    gnc sfs       <input.gnc>                                          (Site Frequency Spectrum, pi, theta_W, "
           "Tajima D)\n"
        << "    gnc window    <input.gnc> [--size W] [--step S] [--with-gc] [--out](Sliding-window diversity & SNP density)\n"
        << "    gnc regions   <input.gnc> --type <inversions|islands|conserved|hotspots> [--min-len N] [--out bed]\n"
        << "    gnc paf       <input.gnc> [--min-len N] [--out synteny.paf]        (Synteny-DAG minimap2 PAF export)\n"
        << "    gnc gfa       <input.gnc> [--with-seq] [--out graph.gfa]           (Pan-genome graph GFA v1.0 export)\n"
        << "    gnc dist      <input.gnc> [--out matrix.tsv]                       (Exact Hamming / ref-SNP distance "
           "matrix)\n"
        << "    gnc ani       <input.gnc> [--out ani.tsv]                          (Pairwise Average Nucleotide Identity %)\n"
        << "    gnc tree      <input.gnc> [--out tree.nwk]                         (Neighbor-Joining Newick phylogenetic "
           "tree)\n"
        << "    gnc cluster   <input.gnc> [--threshold K] [--out clusters.tsv]     (Outbreak/lineage single-linkage SNP "
           "clusters)\n"
        << "    gnc fst       <input.gnc> (--pop1 ... --pop2 ... | --meta F --col C --a V1 --b V2) [--win W] [--out tsv]\n"
        << "    gnc ld        <input.gnc> [--max-dist D] [--min-maf F] [--out tsv] (Pairwise r^2, |D'| & LD decay curve)\n"
        << "    gnc markers   <input.gnc> (--group ... | --meta F --col C --val V) [--min-sens S] [--min-spec P] [--out "
           "tsv]\n"
        << "    gnc gwas      <input.gnc> (--cases ... --controls ... | --meta F --col C --case-val V) [--alpha A] [--out "
           "tsv]\n"
        << "  Variant Export, Random Access, Search & Cross-Archive Comparison:\n"
        << "    gnc vcf       <input.gnc> [--chrom NAME] [--sv] [--samples CSV] [--bgzf] [--out out.vcf[.gz]]\n"
        << "    gnc twobit    <input.gnc> <out.2bit>   (read with faidx or bed --twobit)\n"
        << "    gnc faidx     <input.gnc> [sample[:start-end] ...] [-r regions.txt | --all] [--out sub.fa]\n"
        << "    gnc consensus <input.gnc> [--min-af 0.5] [--out cons.fa]           (Majority-rule population consensus "
           "FASTA)\n"
        << "    gnc search    <input.gnc> (<pat> | -Q queries.fa) [-d 0|1|2] [--rc](Exact & Hamming motif/CRISPR search)\n"
        << "    gnc pcr       <input.gnc> <fwd> <rev> [-d 0|1|2] [--max-len 5000]  (In-silico PCR primer amplicon scan)\n"
        << "    gnc slice     <input.gnc> <idx_or_name> [start end]                (Single-record / coordinate-range slice)\n"
        << "    gnc bed       <input.gnc> <regions.bed> [--by-name|--rec N|--all] [--out fa] (Batch BED extraction w/ '-' "
           "strand RC)\n"
        << "    gnc subset    <input.gnc> <idx_or_names_csv> <out.gnc> [--max]     (Direct cohort sub-archive extraction)\n"
        << "    gnc sketch    <input.gnc> [-k 21] [-s 1000] [--out sketch.json]    (Canonical MinHash bottom-s sketch)\n"
        << "    gnc compare   <arc1.gnc> <arc2.gnc> [-k 21] [-s 1000] [--out tsv]  (Cross-archive Mash distance & "
           "containment)\n"
        << "    gnc coverage  <input.gnc> [--out core.tsv] [--provenance fragments.tsv]                          (Unique "
           "root-core coverage)\n"
        << "    FST/GWAS: --selected-core (Mode 2); GWAS: --nonref-only (historical family); LD: --collapse-alternates.\n"
        << "    Search/PCR/qbench: --search-policy literal|iupac (default literal).\n"
        << "    Use -- before positional arguments beginning with a dash.\n"
        << "    Analytics: --missing-policy acgt|exact|iupac; --min-callable-frac F; --pair-coverage TSV (dist/ani); "
           "--containment-coverage (not tree).\n"
        << "    --aligned asserts substitution coordinates; --allow-unverified-alignment opts in to positional analytics.\n"
        << "    Record aliases: @0, @1, ...; --legacy-projection opts into old event-projection semantics.\n"
        << "    gnc qbench    <input.gnc> <queries.fa> <hamming_d>                 (Aligned carrier-group query latency "
           "bench)\n";
}

static void cmd_qbench(const std::string& path, const std::string& queries, int d) {
    const auto [buf, av] = open_archive(path);
    auto t0 = Clock::now();
    FastPanelDirect fp;
    std::optional<StructuralRows> seqs;
    if (av.core_mode == 2) {
        auto ap = load_aligned_panel_compressed(av.core_ptr, av.core_len);
        fp.build_from_compressed(ap);
    } else
        seqs.emplace(av);
    auto t1 = Clock::now();
    FastaData qfd = read_fasta(queries);
    double build_ms = elapsed_ms(t0, t1);
    std::vector<double> qms;
    size_t total_occ = 0;
    for (const auto& pat : qfd.seqs) {
        auto qs = Clock::now();
        if (av.core_mode == 2) {
            FastPanelDirect::SearchCounts counts;
            fp.search(pat, d, 0, &counts);
            total_occ += counts.occurrences;
        } else
            total_occ += count_matches(*seqs, pat, d);
        auto qe = Clock::now();
        qms.push_back(elapsed_ms(qs, qe));
    }
    std::sort(qms.begin(), qms.end());
    double med = qms.empty() ? 0.0 : qms[qms.size() / 2];
    std::cout << "{\"build_ms\":" << build_ms << ",\"queries\":" << qfd.seqs.size() << ",\"d\":" << d
              << ",\"median_ms\":" << med << ",\"total_occ\":" << total_occ << "}\n";
}

static std::vector<std::string> lines_from(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open list: " + path);
    std::vector<std::string> rows;
    for (std::string line; std::getline(input, line);) {
        if (line.ends_with('\r')) line.pop_back();
        if (!line.empty()) rows.push_back(line);
    }
    if (!input.eof()) throw std::runtime_error("Error reading " + path);
    return rows;
}

// Each command declares its accepted options before opening any files.
// A trailing '=' in a declaration means the next argument is a value.
struct Arguments {
    std::string mode;
    std::vector<std::string> pos;
    std::unordered_map<std::string, std::string> options;

    Arguments(int argc, const char* const* argv) : mode(argv[1]) {
        if (mode == "ls") mode = "list";
        if (mode == "info") mode = "stats";
        if (mode == "check") mode = "verify";
        if (mode == "pg") mode = "pangenome";
        if (mode == "assoc") mode = "gwas";
        static const std::unordered_map<std::string, std::string> spec = {
            {"pack", "--index"},
            {"unpack", ""},
            {"d", ""},
            {"df", ""},
            {"verify", ""},
            {"c", "-t= --max --index --no-panel -l= --aligned"},
            {"cf", "-t= --max --index --no-panel --penalty= -I="},
            {"append", "-t= --max --no-panel --aligned"},
            {"list", ""},
            {"sizes", ""},
            {"composition", ""},
            {"gaps", ""},
            {"qc", "--out="},
            {"pangenome", "--out="},
            {"stats", ""},
            {"sfs", ""},
            {"dist", "--pair-coverage= --out="},
            {"ani", "--pair-coverage= --out="},
            {"tree", "--out="},
            {"coverage", "--provenance= --out="},
            {"paf", "--min-len= --out="},
            {"gfa", "--with-seq --out="},
            {"twobit", ""},
            {"faidx", "--twobit --out= -r= --region-file= --all"},
            {"sketch", "-k= -s= --out="},
            {"compare", "-k= -s= --out="},
            {"cluster", "--threshold= -k= --out="},
            {"fst", "--pop1= --pop2= --meta= --col= --a= --b= --win= --selected-core --out="},
            {"ld", "--max-dist= --min-maf= --max-win-snps= -t= --collapse-alternates --out="},
            {"markers", "--group= --meta= --col= --val= --min-sens= --min-spec= --out="},
            {"gwas",
             "--cases= --controls= --meta= --col= --case-val= --ctrl-val= --alpha= --selected-core --nonref-only --out="},
            {"regions", "--type= --min-len= --win= --top= --out="},
            {"window", "--size= --step= --with-gc --out="},
            {"vcf", "--chrom= --sv --samples= --bgzf --out="},
            {"consensus", "--min-af= --name= --out="},
            {"search", "-d= --max-hits= --rc -Q= --search-policy="},
            {"pcr", "-d= --max-len= --search-policy="},
            {"qbench", "--search-policy="},
            {"slice", ""},
            {"bed", "--twobit --rec= --all --by-name --out="},
            {"subset", "--max"}};
        if (!spec.contains(mode)) throw std::runtime_error("Unknown command: " + mode);
        std::string allowed = spec.at(mode) + " --zero-decode";
        if (one_of({"stats", "dist", "ani", "tree", "cluster", "window", "sfs", "regions", "fst", "ld", "markers", "gwas",
                    "vcf", "consensus", "coverage", "paf", "gfa"}))
            allowed += " --legacy-projection --allow-unverified-alignment --containment-coverage --min-callable-frac= "
                       "--missing-policy=";
        std::istringstream words(allowed);
        std::unordered_map<std::string, bool> needs_value;
        for (std::string token; words >> token;) {
            bool value = token.ends_with('=');
            if (value) token.pop_back();
            needs_value[token] = value;
        }
        bool literal = false;
        for (int i = 2; i < argc; ++i) {
            std::string arg = argv[i];
            if (!literal && arg == "--") {
                literal = true;
                continue;
            }
            if (literal || arg.size() < 2 || arg[0] != '-') {
                pos.push_back(arg);
                continue;
            }
            if (!needs_value.contains(arg)) throw std::runtime_error(mode + ": unknown option " + arg);
            if (arg == "--region-file") arg = "-r";
            if (mode == "cluster" && arg == "-k") arg = "--threshold";
            if (needs_value.at(arg)) {
                if (++i == argc || !*argv[i] || std::string_view(argv[i]).starts_with("--") || needs_value.contains(argv[i]))
                    throw std::runtime_error(arg + " requires a value");
                options[arg] = argv[i];
            } else
                options[arg] = "";
        }
        if (pos.empty()) throw std::runtime_error(mode + " requires an input");
    }

    bool one_of(std::initializer_list<std::string_view> modes) const {
        return std::find(modes.begin(), modes.end(), mode) != modes.end();
    }
    bool has(const std::string& key) const { return options.contains(key); }
    std::string get(const std::string& key, const std::string& fallback = {}) const {
        return has(key) ? options.at(key) : fallback;
    }
    size_t number(const std::string& key, size_t fallback) const { return has(key) ? parse_uint(get(key)) : fallback; }
    int integer(const std::string& key, int fallback) const {
        if (!has(key)) return fallback;
        size_t used;
        auto n = std::stoi(get(key), &used);
        if (used != get(key).size()) throw std::runtime_error("invalid integer for " + key);
        return n;
    }
    double fraction(const std::string& key, double fallback) const {
        if (!has(key)) return fallback;
        size_t used;
        auto x = std::stod(get(key), &used);
        if (used != get(key).size() || !std::isfinite(x) || x < 0 || x > 1)
            throw std::runtime_error(key + " must be in [0, 1]");
        return x;
    }
};

static void configure_queries(const Arguments& a) {
    zero_decode_only = a.has("--zero-decode");
    if (a.one_of({"pack", "unpack", "c", "cf", "d", "df", "append", "verify"}))
        require_decode("archive construction or reconstruction");
    legacy_event_projection = a.has("--legacy-projection");
    allow_unverified_alignment = a.has("--allow-unverified-alignment");
    min_callable_frac = a.fraction("--min-callable-frac", 0.10);
    containment_coverage = a.has("--containment-coverage");
    pair_coverage_path = a.get("--pair-coverage");
    auto policy = a.get("--missing-policy", "acgt");
    if (policy == "acgt")
        missing_policy = MissingPolicy::ACGT;
    else if (policy == "exact")
        missing_policy = MissingPolicy::EXACT;
    else if (policy == "iupac")
        missing_policy = MissingPolicy::IUPAC;
    else
        throw std::runtime_error("--missing-policy must be acgt, exact, or iupac");
    auto search = a.get("--search-policy", "literal");
    if (search != "literal" && search != "iupac") throw std::runtime_error("--search-policy requires literal or iupac");
    search_iupac = search == "iupac";
}

static void encode_command(const Arguments& a) {
    const auto& p = a.pos;
    GncOptions opt;
    opt.threads = std::max(1, a.integer("-t", 1));
    opt.max_mode = a.has("--max");
    opt.zstd_level = a.integer("-l", opt.max_mode ? 19 : opt.zstd_level);
    opt.write_seek_index = a.has("--index");
    opt.aligned_contract = a.has("--aligned");
    opt.allow_aligned_panel = !a.has("--no-panel");
    if (a.mode == "append") return cmd_append(p[0], p[1], p[2], opt);
    if (a.mode == "c") {
        auto bytes = encode_gnc(read_fasta(p[0]), opt);
        return write_file_atomic(p[1], bytes.data(), bytes.size());
    }
    if (!a.has("-I")) throw std::runtime_error("cf requires -I files.txt");
    int penalty = a.integer("--penalty", 0);
    if (a.has("--penalty") && (penalty != 3 && penalty != 6)) throw std::runtime_error("--penalty expects 3 or 6");
    if (penalty && !opt.max_mode) throw std::runtime_error("--penalty requires --max");
    encode_full_fasta_multi(lines_from(a.get("-I")), p[0], opt, penalty);
}

static void dispatch(const Arguments& a) {
    configure_queries(a);
    const auto& p = a.pos;
    const auto& file = p.front();
    const auto& mode = a.mode;
    auto check_output = [&](const std::string& path) {
        std::error_code ec;
        if (!path.empty() && path != "-" && std::filesystem::equivalent(file, path, ec))
            throw std::runtime_error("output would replace input archive");
    };
    if (mode == "twobit") {
        if (p.size() != 2) throw std::runtime_error("twobit requires input and output");
        check_output(p.back());
        const auto [buf, av] = open_archive(file, true);
        if (!direct_symbols(av)) require_decode("structural literal decoding");
        return export_twobit(av, p.back());
    }
    if (mode == "pack") {
        if (p.size() < 2) throw std::runtime_error("pack requires input and output");
        return encode_full_fasta_multi({p.begin(), p.end() - 1}, p.back(), GncOptions{.packed = true, .interval_index = a.has("--index")}, 0);
    }
    const size_t count = a.one_of({"append", "pcr", "subset", "qbench"})                   ? 3
                         : a.one_of({"c", "unpack", "d", "df", "bed", "compare", "slice"}) ? 2
                                                                                           : 1;
    if (!a.one_of({"faidx", "search"}) && p.size() != count && !(mode == "slice" && p.size() == 4))
        throw std::runtime_error(mode + ": wrong argument count");
    if (a.one_of({"c", "cf", "append"})) return encode_command(a);
    if (a.one_of({"unpack", "d", "df"})) {
        const auto [buf, av] = open_archive(file, true);
        if (mode == "df" || (mode == "unpack" && av.top_mode == 3)) return restore_files(av, p[1]);
        if (av.top_mode == 3) throw GncFormatError("Use unpack for native FASTA archives");
        auto rows = decode_gnc(av.core_ptr, av.core_len);
        std::string dest = p[1];
        if (mode == "unpack") {
            fs::create_directories(dest);
            auto fasta = fs::path(dest) / "sequences.fa";
            if (fs::exists(fs::symlink_status(fasta))) throw std::runtime_error("Destination sequences.fa already exists");
            dest = fasta.string();
        }
        return write_canonical_fasta(dest, rows);
    }
    std::string out = a.get("--out");
    check_output(out);
    if (out == "-") out.clear();
    if (mode == "verify") return cmd_verify(file);
    if (a.one_of({"composition", "gaps"})) return cmd_composition(file, mode == "gaps");
    if (a.one_of({"list", "sizes"})) return cmd_list(file, mode == "sizes");
    if (mode == "coverage") return cmd_coverage(file, out, a.get("--provenance"));
    if (mode == "qc") return cmd_qc(file, out);
    if (mode == "pangenome") return cmd_pangenome(file, out);
    if (mode == "paf") return cmd_paf(file, a.number("--min-len", 100), out);
    if (mode == "gfa") return cmd_gfa(file, a.has("--with-seq"), out);
    if (mode == "faidx") {
        std::vector<std::string> regions(p.begin() + 1, p.end());
        if (a.has("-r")) {
            auto more = lines_from(a.get("-r"));
            if (more.empty()) throw std::runtime_error("empty region list");
            regions.insert(regions.end(), more.begin(), more.end());
        }
        if (a.has("--all") && !regions.empty()) throw std::runtime_error("--all conflicts with regions");
        return cmd_faidx(file, regions, out, a.has("--all"), a.has("--twobit"));
    }
    if (a.one_of({"sketch", "compare"})) {
        auto k = a.number("-k", DEFAULT_K), s = a.number("-s", DEFAULT_S);
        if (mode == "sketch") return cmd_sketch(file, k, s, out);
        return cmd_compare(file, p[1], k, s, out);
    }
    if (mode == "ani") return cmd_ani(file, out);
    if (mode == "cluster") return cmd_cluster(file, a.number("--threshold", 10), out);
    if (mode == "ld")
        return cmd_ld(file, a.number("--max-dist", 50000), a.fraction("--min-maf", 0.05), a.number("--max-win-snps", 128),
                      out, std::max(1, a.integer("-t", 1)), a.has("--collapse-alternates"));
    if (a.one_of({"fst", "markers", "gwas"})) {
        const auto meta = a.get("--meta"), col = a.get("--col");
        bool core = a.has("--selected-core");
        if (mode == "fst") {
            if (meta.empty() && (!a.has("--pop1") || !a.has("--pop2")))
                throw std::runtime_error("fst requires --pop1/--pop2 or --meta/--col/--a/--b");
            return cmd_fst(file, a.get("--pop1"), a.get("--pop2"), meta, col, a.get("--a"), a.get("--b"),
                           a.number("--win", 10000), out, core);
        }
        if (mode == "markers") {
            if (meta.empty() && !a.has("--group")) throw std::runtime_error("markers requires --group or --meta/--col/--val");
            return cmd_markers(file, a.get("--group"), meta, col, a.get("--val"), a.fraction("--min-sens", 0.9),
                               a.fraction("--min-spec", 0.9), out);
        }
        if (meta.empty() && (!a.has("--cases") || !a.has("--controls")))
            throw std::runtime_error("gwas requires --cases/--controls or --meta/--col/--case-val");
        return cmd_gwas(file, a.get("--cases"), a.get("--controls"), meta, col, a.get("--case-val"), a.get("--ctrl-val"),
                        a.fraction("--alpha", 0.05), out, legacy_event_projection || a.has("--nonref-only"), core);
    }
    if (mode == "stats") return cmd_stats(file);
    if (mode == "sfs") return cmd_sfs(file);
    if (mode == "regions")
        return cmd_regions(file, a.get("--type", "conserved"), a.number("--min-len", 500), a.number("--win", 1000),
                           a.number("--top", 20), out);
    if (mode == "window")
        return cmd_window(file, a.number("--size", 1000), a.number("--step", 1000), out, a.has("--with-gc"));
    if (mode == "dist") return cmd_dist(file, out);
    if (mode == "tree") return cmd_tree(file, out);
    if (mode == "vcf")
        return cmd_vcf(file, a.get("--chrom", "REF0"), out, a.has("--sv"), a.get("--samples"), a.has("--bgzf"));
    if (mode == "consensus") return cmd_consensus(file, a.fraction("--min-af", 0.5), a.get("--name", "CONSENSUS"), out);
    if (mode == "search") {
        std::vector<std::string> patterns(p.begin() + 1, p.end());
        if (a.has("-Q")) {
            auto queries = read_fasta(a.get("-Q"));
            patterns.insert(patterns.end(), queries.seqs.begin(), queries.seqs.end());
        }
        if (patterns.empty()) throw std::runtime_error("search requires a pattern or -Q FILE");
        return cmd_search_ext(file, patterns, a.integer("-d", 0), a.has("--rc"), a.number("--max-hits", 100));
    }
    if (mode == "pcr") return cmd_pcr(file, p[1], p[2], a.integer("-d", 0), a.number("--max-len", 5000));
    if (mode == "slice") {
        if (p.size() == 2) return cmd_slice(file, p[1], 0, 0, false);
        return cmd_slice(file, p[1], parse_uint(p[2]), parse_uint(p[3]), true);
    }
    if (mode == "bed") {
        if (a.has("--by-name") + a.has("--all") + a.has("--rec") > 1)
            throw std::runtime_error("bed expects only one of --rec, --all and --by-name");
        return cmd_bed(file, p[1], a.number("--rec", 0), a.has("--all"), a.has("--by-name"), out, a.has("--twobit"));
    }
    if (mode == "subset") return cmd_subset(file, p[1], p[2], a.has("--max"));
    if (mode == "qbench") {
        if (p[2].size() != 1 || p[2][0] < '0' || p[2][0] > '2') throw std::runtime_error("qbench supports d=0,1,2");
        return cmd_qbench(file, p[1], p[2][0] - '0');
    }
    throw std::logic_error("unhandled command " + mode);
}

int run_gnc_cli(int argc, const char* const* argv) {
    try {
        if (!argv || argc < 2) {
            usage();
            return 1;
        }
        for (int i = 1; i < argc; ++i)
            if (!argv[i]) throw std::runtime_error("null argument");
        std::string_view mode = argv[1];
        if (mode == "-h" || mode == "--help" || mode == "help") {
            usage();
            return 0;
        }
        if (mode == "-V" || mode == "--version" || mode == "version") {
            std::cout << "gnc " << version << "\n";
            return 0;
        }
        dispatch(Arguments(argc, argv));
        return 0;
    } catch (const GncFormatError& e) {
        std::cerr << "FormatError: " << e.what() << "\n";
        return 3;
    } catch (const GncCorruptError& e) {
        std::cerr << "CorruptError: " << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
