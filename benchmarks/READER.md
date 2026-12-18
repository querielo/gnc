# Structural reader and direct panel restriction

The structural scan section preserves a historical comparison. The panel subset measurements use the current build.

[Median times, quartiles and memory](reader_summary.csv) · [Structural observations](reader.json) · [Subset observations](restriction.json) · [Operation contract](../paper/query_definitions.md#zero-decode-contract)

See the [current structural scan benchmarks](STREAM.md).

## Scope

We used the five original-order [plant and fly projections](COHORTS.md) and the [complete assembly collections](ASSEMBLIES.md) from three Col-0 and 30 yeast assemblies. SHA-256 checks bind the inputs to earlier studies. The projections share samples within each study. The assemblies have unequal record lengths and include no added alignment. They contain 130 and 469 records respectively.

The pilot used the plastid panel and the first fly window. We fixed the candidate before measuring the two assembly collections. They appeared in earlier compression experiments, so these are additional tests of the reader on known data. The same code handles all collections. The buffer size is fixed at 16 KiB and no cohort identifiers, prediction model or density cutoffs enter the reader.

## Structural scans

We used `c --no-panel -t 1` without a seek index. We timed `bed --all` for the first 1,024 bases of each record, clamped to its length, and `sketch -k 21 -s 1000` for every row. The former is a batch prefix workload. Single random intervals, cold disks, compression time and peak allocator use beyond process RSS are outside this comparison. Both operations need literal bases. Strict zero-decode mode rejects them.

| Implementation | Data access |
|---|---|
| `full` | Same source, compiler flags, codec, output and rolling hash as `reader`. A two-site patch loads all decoded rows before each query. |
| `virtual` | The preceding implementation also expands literal bases. It keeps both row and arena descriptors and resolves each sketch byte individually. |
| `reader` | The measured reader indexes admitted rows by their ending offsets. It reuses temporary storage, copies contiguous literal spans in bulk, and keeps rolling state across blocks. |

We ran the three methods in every permutation for each workload. This gives six observations per method and two appearances in each position. Before timing each command we read and hashed the same archive. The Linux [measurement parent](scripts/measure_process.c) times a fresh child from fork to exit with a monotonic clock and records peak RSS via `wait4`. Time includes archive loading, processing and output. Digests of the captured output are computed after timing. Tests ran under WSL on a shared Core Ultra 9 275HX. Quartiles use linear interpolation at ranks `(n-1)p` starting from zero. Ratios below divide medians. Repetitions describe run-to-run variation on one machine.

All 252 captured outputs matched by SHA-256 within each task and input. For both operations the reader had lower median peak RSS and lower median time than the previous reader on every input. Small differences may reflect host noise.

| Workload | Full time | Previous time | Reader time | Full RSS | Reader RSS |
|---|---:|---:|---:|---:|---:|
| Yeast prefixes | 3.79 s | 3.40 s | 3.33 s | 791 MiB | 383 MiB |
| Yeast sketches | 4.52 s | 5.08 s | 4.42 s | 791 MiB | 383 MiB |
| Plant prefixes | 2.35 s | 2.59 s | 2.24 s | 712 MiB | 468 MiB |
| Plant sketches | 3.11 s | 4.28 s | 3.77 s | 712 MiB | 468 MiB |

For the five 128-record panels, full decoding took 1.70–13.69 times as long for prefixes and 1.11–1.43 times as long for sketches. The reader used 6.8–17.4 MiB across those workloads. On assemblies, literal expansion and descriptor storage remain substantial. Full reconstruction beat the reader for plant sketches by 0.67 seconds at a cost of about 244 MiB extra peak RSS. The trials do not isolate the cost of each optimization.

## Direct panel subsetting

This section uses the [current rerun](restriction.json) and the old row-materializing executable. We selected the odd-numbered rows from 127 down to 1 from each panel, alternating order for six runs per method. We verified all 60 output archives and the decoded sequence order. Each cell reports the median per process.

| Panel | Previous ms | Direct ms | Previous MiB | Direct MiB |
|---|---:|---:|---:|---:|
| chloroplast | 24.88 | 6.51 | 16.64 | 7.56 |
| mitochondria | 53.25 | 7.65 | 30.67 | 8.90 |
| fly-1 | 40.67 | 20.59 | 18.10 | 11.01 |
| fly-2 | 31.61 | 17.21 | 17.79 | 10.14 |
| fly-3 | 37.72 | 21.14 | 18.08 | 10.59 |
