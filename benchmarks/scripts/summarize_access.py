"""Check all repeated query digests and print medians in ms and peak KiB."""
from statistics import median

from summarize_reader import read

def check(report):
    assert set(report["results"]) == {"toad", "plant", "yeast"}
    for name, data in report["results"].items():
        assert set(data["trials"]) == {"32x50", "1000x500"}
        for size, trials in data["trials"].items():
            for op in ("faidx", "bed"):
                commands = trials[op]
                assert len(commands) == 3 and sum("--twobit" in cmd for cmd in commands) == 1
                assert len({digest for runs in commands.values() for _, _, digest in runs}) == 1
                for cmd, runs in commands.items():
                    assert len(runs) == 6 and all(ms > 0 and rss > 0 for ms, rss, _ in runs)
                    print(name, size, op, cmd, round(median(t[0] for t in runs), 3), median(t[1] for t in runs))
            for tool, times in trials["persistent_ms"].items():
                assert len(times) == 6 and min(times) > 0
                print(name, size, tool, round(median(times), 3))


primary = read("access")
repeat = read("access_repeat")
assert primary["binaries"] == repeat["binaries"]
for report in (primary, repeat):
    check(report)
