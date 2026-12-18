"""Verify the repeated native interval results and print the CLI medians."""
from statistics import median

from summarize_reader import read

report = read("native_access")
assert set(report["results"]) == {"toad", "plant", "yeast"}
for cohort, data in report["results"].items():
    assert set(data["setup"]) == {"in.fa.fai", "plain.gnc", "indexed.gnc"}
    assert set(data["trials"]) == {"32x50", "1000x500"}
    for size, trials in data["trials"].items():
        assert set(trials) == {"faidx", "bed"}
        for operation, tools in trials.items():
            assert set(tools) == {"baseline", "plain", "indexed"}
            assert len({digest for runs in tools.values() for _, _, digest in runs}) == 1
            for tool, runs in tools.items():
                assert len(runs) == 6 and all(ms > 0 and rss > 0 and len(h) == 64 for ms, rss, h in runs)
                print(cohort, size, operation, tool, round(median(ms for ms, _, _ in runs), 3),
                      median(rss for _, rss, _ in runs))
