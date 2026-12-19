# Hosted replication of GNC v1.0.0

[Release workflow run](https://github.com/querielo/gnc/actions/runs/50510635549) · [Replication workflow run](https://github.com/querielo/gnc/actions/runs/50510786095)

Both benchmark jobs used commit 5ec7eac75492995519f9b963b66aa349f3c76ebd.

## Packed sketches

The hosted Linux sketch job ran on a KVM guest with two logical CPUs, reported as an Intel Xeon 6975P-C. The prior local results are from WSL2 on a Core Ultra 9 275HX. The two readers on the hosted runner used identical archives, the same sketch settings (k = 21 and s = 1,000), and six trials per reader in alternating order. All ordered sketch hashes matched the published reference and native FASTA round trips passed.

| Collection | Method | Local median ms | Hosted median ms | Local peak MiB | Hosted peak MiB |
|---|---|---:|---:|---:|---:|
| Col-0 | Direct | 422.0 | 2241.5 | 89.8 | 91.0 |
| Col-0 | Reconstruction | 924.0 | 1624.4 | 713.3 | 706.6 |
| Scurvygrass | Direct | 1215.5 | 4611.8 | 326.2 | 325.9 |
| Scurvygrass | Reconstruction | 1685.5 | 3061.7 | 1101.8 | 1096.6 |

On the hosted runner, direct sketching used about 87% less peak memory on Col-0 and 70% less on scurvygrass. It took about 38% and 51% longer, respectively. The local timing advantage did not replicate. Both runs used the same standardized input bytes, but the prior comparison predates the current parser and produced different archives. The platform and available worker counts also differed. These results do not isolate the effect of hardware. [Raw hosted sketch observations](sketch.json)

## Indexed intervals versus AGC

The hosted interval job ran on an AMD EPYC 9V45 Linux guest and used the full droSim1 and droSec1 assemblies, the same inputs and batch sizes as the local whole-assembly comparison, with one worker per tool. Each entry is the GNC median followed by the faster AGC configuration's median, in milliseconds. “Cold” refers to checked guest page residency.

| Batch | Guest cache | Local first run | Local repeat | Hosted run |
|---|---|---:|---:|---:|
| 32x50 | warm | 7.4 / 26.2 | 7.9 / 27.5 | 9.3 / 29.0 |
| 32x50 | cold | 26.2 / 38.0 | 25.3 / 41.1 | 31.6 / 41.3 |
| 1000x500 | warm | 13.6 / 700.4 | 38.0 / 887.0 | 18.3 / 780.9 |
| 1000x500 | cold | 45.0 / 732.2 | 120.4 / 973.1 | 127.0 / 811.5 |

GNC had lower hosted medians in all four matched comparisons against the faster AGC configuration. The region and reference-output hashes, archive sizes and reconstruction checks matched the local run. All returned intervals agreed with their reference. The held-out coordinate counts and paired intervals also matched the published tables. [Coordinate counts](gaps_summary.csv) [Hosted interval table](whole.csv) · [Raw trials](whole.json) · [Hosted environment](host.txt)
