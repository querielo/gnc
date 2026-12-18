# Earlier study of root coordinates under divergence

These observations predate [local gap recovery](GAPS.md). To reproduce this release, apply [the reverse patch](scripts/prior_gaps.patch) to a clean source copy first.

The current parser reuses exact seeds from failed compression matches. For each pending literal it tracks up to eight root offsets and orientations. Two non-overlapping seeds must agree before a diagonal qualifies. Overflow or conflicting chains leave the span literal. Separated chains can survive on either side of a gap. Between them the interval remains unassigned.

For a proposed copy the encoder checks every base in blocks of 128, folding a short final tail into its neighbor. It requires canonical bases, a strict majority of matches and more matches than a constant predictor using the most frequent query symbol. The new path emits ordinary copies and substitution masks. No new fields, query modes or saved sequence copies are needed. Old files keep their previous provenance. Repacking is necessary to obtain new links.

These checks establish agreement with a proposed root span. A copy can still link the wrong repeat or cross a short gap. Coordinates are properties of the parse. Agreement with a labelled source is a separate measurement.

## Development and evaluation

[Prior patch](scripts/prior_provenance.patch) · [Driver](scripts/benchmark_provenance.py) · [Raw observations](provenance.json) · [Summary](provenance_summary.csv) · [Initial experiment](provenance_pilot.json)

We changed the parser after seeing the original eight labelled scenarios. On the divergence series, indexed packing now recovers 35,993, 35,901, 33,268 and 36,000 of 36,000 positions at 1%, 5%, 12% and 25% substitutions respectively. The old counts were 35,993, 35,901, 17,582 and zero. The seven other inputs produced identical archive digests. The 25% result depends on the parse. Plain pack recovered 8,431 and structural max recovered 12,046 there.

The first candidate required one continuous span. We evaluated it on 12 additional roots, three alignments and a whole fly pair. Inserting a gap erased all high-divergence links in that pilot. We then allowed disjoint chains. Those inputs count as development data. The final parser was frozen before examining 12 further roots and a Poales alignment. The current workflow uses this release as its comparator.

### Additional roots

Lengths are sampled from 20,000 through 50,000. Each root supplies two randomly trimmed rows per rate, one per orientation. Coordinates follow the edits independently. The final two related rows combine 25% substitutions with an insertion and deletion. One uses a fixed gap and the other varies both lengths, breakpoint and strand. One unrelated random row per root acts as a negative control.

| Challenge | Expected anchors | Prior recall | Current recall | Current errors |
|---|---:|---:|---:|---:|
| 5% | 819,544 | 99.25% | 99.34% | 0 |
| 12% | 818,928 | 45.36% | 91.79% | 0 |
| 20% | 817,401 | 0.13% | 100% | 0 |
| 25% | 816,601 | 0% | 100% | 0 |
| 30% | 817,801 | 0% | 93.44% | 0 |
| 35% | 818,733 | 0% | 68.33% | 0 |
| 25%, fixed gap | 419,592 | 0% | 85.59% | 0 |
| 25%, variable gap | 417,633 | 0% | 85.50% | 6 |

The final parser made 357,065 assignments in the variable-gap rows. Six disagreed with the label, for 99.998% precision. Per-root recall ranged from zero to 98.5% for variable gaps. One 23,063-anchor row had no predictions. At 35% substitutions the per-root range was zero to 100%. Neither parser reported an anchor in the unrelated rows. Zero predictions give undefined precision. Recall need not decrease monotonically with divergence. Ordinary copies can split a span before enough rejected seeds accumulate to support a chain.

Costs increased on these deliberately divergent panels. Median indexed size across the 12 inputs rose from 144 to 465 kB. Median encode time rose from 11.6 to 30.5 ms. Median coverage time including TSV export rose from 4.1 to 41.6 ms and peak RSS from 6.3 to 18.0 MiB. More reported anchors produce more output. Each build ran once per root in alternating order. Treat these shared-host costs as descriptive.

### Public alignments

We kept every row in source order. The first is the root. We removed alignment dashes and whitespace, uppercased sequences and replaced non-ACGT symbols with N. Both parsers received the resulting ungapped sequences without column labels. We tested the unmodified files separately and recovered all four byte for byte.

For a nonroot canonical base the expected coordinate is the position of the canonical root base in the same source column, if present. A prediction must match both coordinate and strand. Precision divides correct assignments by reported canonical anchors. Recall divides them by expected assignments. Published columns are a reference for agreement, not independently established ancestry.

| Study | Rows | Recall, prior → current | Precision, prior → current | Bytes, prior → current |
|---|---:|---:|---:|---:|
| [Poales mitochondrial coding sequences](https://zenodo.org/records/7618370) | 67 | 96.47 → 98.10% | 99.985 → 99.982% | 35,272 → 37,395 |
| [Armadillo mitochondrial genes](https://zenodo.org/records/11651815) | 80 | 64.04 → 72.46% | 99.923 → 99.842% | 219,669 → 233,885 |
| [Lichen ITS and SSU](https://zenodo.org/records/5092168) | 159 | 63.73 → 63.73% | 99.958 → 99.958% | 36,854 → 36,854 |
| [Monkeyflower telomerase RNA](https://zenodo.org/records/10266656) | 22 | 41.01 → 41.01% | 96.990 → 96.990% | 1,839 → 1,839 |

The two recall gains came with small precision losses. The two shorter alignments saw no gain.

## Six earlier range inputs

The [updated run](updated_ranges.json), [timing and memory table](updated_ranges.csv) and [indexed sketches](updated_ranges_sketch.csv) compare the revised parser with its immediate predecessor. We used the [original interval protocol](RANGES.md#inputs-and-protocol), including 12 workers for the AGC CLI. All six earlier GNC archive digests were reproduced by the control build. All 864 ordered batches and 108 indexed sketches agreed with the references.

| Input | Prior bytes | Current bytes | Default AGC bytes |
|---|---:|---:|---:|
| Toad | 35,636 | 37,829 | 36,066 |
| Fly pair | 2,707,588 | 2,716,852 | 1,840,176 |
| Nematode pair | 2,433,302 | 2,433,302 | 2,454,477 |
| Col-0 | 52,788,423 | 53,253,152 | 35,818,743 |
| Yeast | 43,909,588 | 43,952,719 | 49,598,994 |
| Worm | 34,769,817 | 34,841,680 | 28,142,814 |
| Total | 136,644,354 | 137,235,534 | 117,891,270 |

The additional links cost 0.43% in total and reversed the toad size ranking. Default AGC was smaller on four of six inputs. Indexed GNC had a lower median in 24 of 24 comparisons against the faster AGC configuration, 21 against plain FASTA, and nine against the prior GNC. Small timing differences under shared load do not demonstrate noninferiority.

## Whole assemblies

[Driver](scripts/benchmark_whole.py) · [Trials](whole.json) · [Quartiles, storage and memory](whole.csv) · [Sketches](whole_sketch.csv)

We used all 14,748 records from [droSim1](https://hgdownload.soe.ucsc.edu/goldenPath/droSim1/bigZips/) and [droSec1](https://hgdownload.soe.ucsc.edu/goldenPath/droSec1/bigZips/), 308,997,864 bases in archive order. Sequence lines were uppercased and assigned positional titles. AGC received one file per assembly. Concatenation gives the standardized FASTA used for the other commands. Every archive recovered that file. Unlike the earlier partial pair, both complete assemblies were new to the initial test. The final run reuses them.

We used the [same interval protocol](RANGES.md#inputs-and-protocol) with one worker for both AGC prefetch configurations and GNC. Each median covers six fresh processes with verified guest file residency. The table shows the faster AGC median. All 144 batches matched ordered bases. Each of 18 indexed sketch outputs matched.

| Batch | FASTA ms | Prior GNC ms | Current GNC ms | AGC ms |
|---|---:|---:|---:|---:|
| 32 warm | 7.30 | 7.80 | 8.44 | 26.66 |
| 32 cold | 13.90 | 26.55 | 24.91 | 38.87 |
| 1,000 warm | 16.58 | 14.75 | 14.77 | 723.87 |
| 1,000 cold | 83.51 | 40.94 | 46.43 | 755.85 |

Indexed archives used 59,152,394 bytes before and 59,247,826 after the change. AGC used 61,958,770 bytes. Short batches still favored plain indexed FASTA. The cold 1,000-request median rose by 5.49 ms versus the prior parser. This comparison measures end-to-end CLI latency.

## Same-host rehearsal

An isolated build reproduced the two executable digests and all per-row coordinate counts. The [repeat observations](whole_repeat.json), [timing summary](whole_repeat.csv) and [sketch summary](whole_repeat_sketch.csv) keep this comparison separate. The GNC archive hash was unchanged. For 1,000 intervals the repeat gave 15.57 ms warm and 55.64 ms cold. Both were lower than AGC, while the earlier GNC parser had a lower cold median (48.18 ms). Short cold batches took 35.30 ms compared with 24.91 ms initially. That variation illustrates why a single machine cannot establish portable latency.

## Replication

The [current instructions](GAPS.md#replication) cover this release as the comparator. To regenerate the original comparison in isolation, build the previous version using `prior_gaps.patch` and its predecessor by additionally applying `prior_provenance.patch`. Put those executables on PATH as `gnc` and `gnc-prior` respectively. Use the same input directory with `benchmark_provenance.py` and `benchmark_whole.py`. Each takes the input directory and a fresh JSON result path.
