# Two real substitution cohorts

The [specialist comparison](SPECIALISTS.md) reuses these inputs and tests FASTA byte preservation separately.

The [raw trials](cohorts.json), [summary with quartiles](cohorts_summary.csv) and [root audit](cohort_routes.csv) cover 128 systematically selected rows in each of two public studies. Five panels and two choices of first row per panel yield ten timed inputs. The windows share samples. Neither a change of root nor another timing run constitutes an independent cohort.

The warm sketch used less memory than reconstruction and more than a one-row BGZF scan in both orders. BGZF was faster on every warm interval query by median latency. The [synthetic controls](INDEXED.md) include denser cases where direct sketching also loses.

| Original order | Length | Windows changed, mean | Route | BGZF / direct | Decoded heap / direct | XOR / direct |
|---|---:|---:|---|---:|---:|---:|
| Plastid | 154,478 | 1.08% | Prefix | 9.59 | 9.23 | 9.54 |
| Mitochondria | 366,924 | 0.72% | Prefix | 17.66 | 13.89 | 17.86 |
| Fly 1 | 154,478 | 15.74% | Hybrid | 1.24 | 1.11 | 1.17 |
| Fly 2 | 154,478 | 12.66% | Hybrid | 1.56 | 1.45 | 1.55 |
| Fly 3 | 154,478 | 13.59% | Hybrid | 1.37 | 1.30 | 1.38 |

Ratios are medians of paired warm sketch times. Replacing the first row kept the same route category. The smallest heap/direct ratio across both orders was 1.11. Across the original panels, GNC saved 29.4–56.1% against XOR plus Zstandard. Median builds took 89–233 ms for GNC, 139–287 ms for XOR and 2,269–8,545 ms for indexed BGZF. Suites shared one Core Ultra 9 275HX under WSL2. See the [planner sensitivity check](OVERFITTING.md) for additional windows.

## Input contract

- The [1001 Genomes Consortium](https://doi.org/10.1016/j.cell.2016.05.063) [v3.1 call table](https://1001genomes.org/data/GMI-MPI/releases/v3.1/) supplies 1,135 plant columns. We use all 2,842 plastid and 824 mitochondrial sites, including N calls. Columns from each published site overwrite the corresponding one-based [TAIR10](https://plants.ensembl.org/Arabidopsis_thaliana/Info/Index) base. The two rows of results refer to different organelles of the same accessions.
- For the [Drosophila Genetic Reference Panel](https://doi.org/10.1101/gr.171546.113), we use [Gilks's dm6 liftover](https://doi.org/10.5281/zenodo.155396), file `dgrp2.vcf.gz` with 205 fly lines, and [UCSC dm6](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/). The three 2L windows start at zero-based offsets 1, 2 and 3 million and match the plastid length. We require PASS, single canonical REF and ALT, a matching reference base and unique retained positions. We keep 7,270, 5,619 and 6,750 sites and exclude 724, 589 and 655 records respectively. The observed calls are 0/0, 1/1 and `./.`. Missing calls become N. Unexpected genotypes cause an error.
- From each table of C samples, take zero-based columns floor(iC/128) for i from 0 to 127. Use published order, then exchange rows 0 and 64 as a sensitivity check. All coordinates outside retained sites keep the uppercase reference, including positions of excluded records. The timing starts from the resulting rectangular FASTA. The projection omits indels, original identifiers, quality and metadata. Reference fill can increase apparent sharing. The lossless claim applies only to the ordered sequence bytes in these projections.

## Compared algorithms

All methods receive the same FASTA. We verify the four archive round trips and compare every ordered result to the independent [decoded oracle](scripts/decoded_oracle.cpp). All six query paths use a single [benchmark adapter](scripts/indexed_sketch.cpp), including the same serialization and rolling hash, with k = 21 and capacity 1,000. No archive caches a sketch.

| Method | Stored representation | On-demand sketch computation |
|---|---|---|
| gnc | Aligned GNC, max preset | Production planner with prefix reuse and virtual scans |
| decoded | Same GNC bytes | Full reconstruction and bounded heap per row |
| partition | Same GNC bytes | Full reconstruction, partition hash occurrences at twice the capacity, sort and deduplicate the prefix, extend by sorting if needed |
| bgzf | BGZF with both FASTA indexes | HTSlib indexed row reads and bounded heap |
| zstd | Row width and one level-9 Zstandard frame | Decompress the concatenated matrix and use the heap |
| xor | Same frame after XOR of each later row against the first | Reverse the transform and use the heap |

Zstandard and XOR include their root, if applicable, and width in the byte count. Both omit the positional names, which follow from row order. These simple batch controls provide no interval index. GNC and BGZF also answer 1,024-base intervals. The two Zstandard controls use the existing libzstd dependency. All added C++ lives under `benchmarks/scripts`.

Four builds per format and 12 paired trials per cache state use balanced orders. Each query starts a new process. [Cache preparation and timing](INDEXED.md) follow the earlier comparison. Cold means the guest OS file pages were evicted and checked before each query. Build times include indexing. Peak RSS is measured per process. Summary ratios are medians of paired times divided by the direct GNC time. We report timing dispersion without treating technical repeats as independent biological evidence.

## Direct execution check

Use the current build and the five files below in `inputs/`. Run `python3 benchmarks/scripts/check_zero_decode.py inputs --bin ./gnc`. The check rebuilds both core types for each of the ten panel orders. It checks the original panel archive digests and the ordered oracle sketch hashes, requires strict panel success and strict structural refusal, then compares ordinary structural sketches against the same oracle. This is a correctness replay. The timing driver uses a common adapter across methods.

```sh
mkdir -p inputs
base=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/arabidopsis_thaliana/dna
curl -fLSs "$base/Arabidopsis_thaliana.TAIR10.dna.chromosome.Pt.fa.gz" -o inputs/pt.gz
curl -fLSs "$base/Arabidopsis_thaliana.TAIR10.dna.chromosome.Mt.fa.gz" -o inputs/mt.gz
curl -fLSs https://1001genomes.org/data/GMI-MPI/releases/v3.1/chloroplast_mitochondria_variant_calls.txt -o inputs/plants.txt
curl -fLSs https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/dm6.fa.gz -o inputs/dm.gz
curl -fLSs https://zenodo.org/records/155396/files/dgrp2.vcf.gz -o inputs/dgrp.gz
```
