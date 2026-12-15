"""Evaluate Kepler interplanetary gap forecasts and their shifted survey maxima."""

from chainscan import (
    np,
    read,
    write,
    savegzip,
    profile,
    stats,
    defaultdict,
    verify,
    Path,
    hashlib,
)
from beathold import shifted, trials


def shifts():
    return np.column_stack(
        (np.zeros(18), np.random.default_rng(649012).random((18, trials)))
    )


def test(prof, rows, offset):
    maxima = np.full((2, 2, trials), -np.inf)
    out = []
    ev = []
    for r in rows:
        val, events = stats(prof, r)
        both, count = shifted(prof, r, 10.0, 0.0, offset)
        assert val["n"] == count[0] and np.allclose(both[0], [val["pdc"], val["sap"]])
        weak = both.min(axis=1)
        draw = weak[1:]
        i = int(int(r["sign"]) < 0)
        maxima[1, i] = np.maximum(maxima[1, i], draw)
        if r["band"] == "narrow":
            maxima[0, i] = np.maximum(maxima[0, i], draw)
        out.append(
            dict(
                **r,
                **{"held_" + k: v for k, v in val.items()},
                own=int((draw >= weak[0]).sum()),
            )
        )
        ev += events
    return maxima, out, ev


def decide(r, maximum):
    x = float(r["held_score"])
    basic = (
        int(r["held_positive"]) >= 3
        and int(r["held_positive_q"]) >= 2
        and x >= 3.5
        and float(r["held_omit"]) >= 2.0
    )
    a, c = maximum.max(axis=1)
    first = r["band"] == "narrow"
    n = int((a >= x).sum()) if first else ""
    all_ge = int((c >= x).sum())
    return dict(
        r,
        basic=int(basic),
        primary_ge=n,
        all_ge=all_ge,
        primary_pass=int(first and basic and n <= 408),
        all_pass=int(basic and all_ge <= 408),
    )


def run():
    assert (
        hashlib.sha256(Path("chainclocks.csv").read_bytes()).hexdigest()
        == Path("chainsha.txt").read_text().strip()
    )
    allowed = verify("test")
    groups = defaultdict(list)
    for r in read("chainclocks.csv"):
        groups[r["kic"]].append(r)
    maxima = np.full((2, 2, trials), -np.inf)
    out = []
    events = []
    offset = shifts()
    for k, rows in groups.items():
        assert any(a == k for a, q in allowed)
        prof = profile(k, "test")
        m, b, v = test(prof, rows, offset)
        maxima = np.maximum(maxima, m)
        out += b
        events += v
        print(k, len(b), len(v), round(max(x["held_score"] for x in b), 2), flush=True)
    decisions = [decide(q, maxima) for q in out]
    write("chaintest.csv", decisions)
    savegzip("chainevents.csv", events)
    write(
        "chainmax.csv",
        [
            dict(id=i + 1, first_dip=a, first_rise=b, all_dip=c, all_rise=d)
            for i, (a, b, c, d) in enumerate(maxima.reshape(4, trials).T)
        ],
    )
    print(
        "passes",
        sum(v["primary_pass"] for v in decisions),
        sum(v["all_pass"] for v in decisions),
    )


if __name__ == "__main__":
    run()
