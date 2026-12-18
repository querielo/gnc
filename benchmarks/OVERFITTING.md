# Overfitting and sensitivity before seed recovery

These probes predate [the revised parser](PROVENANCE.md). The original zero-anchor row is retained as a baseline.

The production code stayed fixed for this run. I found no dispatch by collection name, accession, benchmark seed or known input digest in the encoder or query planner. This is a source review and two sensitivity tests. It cannot establish generalization.

## Where tuning can matter

- [Parsing](../src/parse.inc) changes seed sampling and table size with record length. Indexed packing charges a nominal two eight-byte descriptors at four bases per byte. Actual directory widths vary. Length cutoffs, the hash budget and this score can affect both the archive and which coordinates are represented.
- The panel choice uses equal lengths, a row limit, a shift check and sampled column variability. Periodic sampling can miss structured variation. The maximum FASTA encoder compares complete candidate archives for mismatch penalties 3 and 6. This is within-input selection. [Fixed-penalty trials](PENALTIES.md) measure its cost.
- The [sketch planner](../src/sketch.inc) uses an event weight informed by earlier timings. Its choice affects how much work is shared. The certificate for the returned hashes is independent of the weight. The [range experiments](RANGES.md) include a separate read-ahead control.
- Earlier benchmark checks could reject archive growth or a specialist beating GNC. The updated checks retain unfavorable results, verify recovery and compare archive identities for identical builds. A frozen report digest guards published data, independently of method ranking.

## Copy threshold

We halved and doubled the minimum score in temporary builds. All 18 indexed archives unpacked to the input SHA-256. Sizes include retrieval metadata.

| Input | Score 32 | 64 (baseline) | 128 |
|---|---:|---:|---:|
| Toad | 38,168 | 35,636 | 34,071 |
| Fly pair | 2,913,679 | 2,707,588 | 2,476,880 |
| Nematode pair | 2,449,929 | 2,433,302 | 2,428,151 |
| Col-0 | 59,818,947 | 52,788,423 | 50,328,849 |
| Yeast | 45,251,110 | 43,909,588 | 43,320,713 |
| Worm | 39,835,643 | 34,769,817 | 32,304,172 |
| Total bytes | 150,307,476 | 136,644,354 | 130,892,836 |

Score 128 saved another 4.2% over 64 on these known inputs. On a separate labelled divergence series with 144,000 planted anchors, scores 32, 64 and 128 recovered 96,590, 89,476 and 77,697 correct coordinate-and-strand pairs (67.1%, 62.1% and 54.0%). Pooled precision was 100% in all three. Recall was unchanged to three decimals in percent on seven other challenges. All reported symbols agreed with reconstruction. These are different tests. We did not measure coordinate truth on the six real inputs or compare access times across the three scores.

### Which coordinates disappear?

Each row in the [divergence series](divergence.csv) has 36,000 true anchors. Counts below are correct coordinate-and-strand assignments. All reported anchors were correct in this series. A zero count makes precision undefined for that row.

| Substitutions | Structural max | Plain pack | Indexed 32 | Indexed 64 | Indexed 128 |
|---|---:|---:|---:|---:|---:|
| 1% | 35,993 | 35,993 | 35,993 | 35,993 | 35,993 |
| 5% | 36,000 | 35,901 | 35,901 | 35,901 | 35,901 |
| 12% | 28,841 | 25,985 | 24,475 | 17,582 | 5,803 |
| 25% | 1,657 | 754 | 221 | 0 | 0 |

The four rows share one root and have different mutation draws. They illustrate a failure mode. They cannot establish a divergence threshold.

## Planner weight

Three other 154,478-base windows from the same fly study started at 7, 8 and 9 Mb on 2L. We kept the 128-row selection and ran all six orders with warm archives at k = 21 and s = 1,000. Each cell gives median elapsed ms and median peak MiB. All 54 runs agreed on the ordered sketch hashes within each window.

| Window | Weight 2, prefix | 4 (shipped), hybrid | 8, virtual |
|---|---:|---:|---:|
| 7 Mb | 446.8 / 13.0 | 307.3 / 11.6 | 328.7 / 10.9 |
| 8 Mb | 217.5 / 11.0 | 189.5 / 10.5 | 280.5 / 9.9 |
| 9 Mb | 361.7 / 12.2 | 290.0 / 11.4 | 328.2 / 10.8 |

Weight 4 had the lowest median times. Weight 8 used the least memory. Several timing quartiles overlap. The windows share samples and the host ran other suites concurrently. The variants change both constants together, but the packing and coordinate probes never invoke sketching. The sketch probes all read the same aligned archive per window.

## Reproduce

[Raw runs](sensitivity.json) · [Quartiles and sizes](sensitivity_summary.csv) · [Labelled results](score_truth.json) · [Driver](scripts/benchmark_sensitivity.py)

Use the Linux build dependencies, CMake and `measure_process` on PATH. Put the [six range inputs](RANGES.md) and [panel sources](COHORTS.md) together in `$DATA`. To reproduce these historical values, apply [the gap patch](scripts/prior_gaps.patch) followed by [the seed patch](scripts/prior_provenance.patch) in an isolated source copy first. Run from that copy’s root.

```sh
mkdir -p build
python3 -B benchmarks/scripts/benchmark_sensitivity.py "$DATA" build/sensitivity.json
python3 -B benchmarks/scripts/benchmark_sensitivity.py "$DATA" build/score_truth.json --coordinates
python3 -B benchmarks/scripts/summarize_sensitivity.py
```

The last command checks the published files. The first two write fresh reports separately. For a stronger external test, freeze the code and workload first, then repeat on new studies and another host.
