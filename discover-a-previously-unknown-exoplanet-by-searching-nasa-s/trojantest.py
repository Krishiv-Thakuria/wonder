"""Pair independent instrument contrasts, saving every random score for the audit."""

from trojanflux import np, read, base, segments, cheops, tess, N
from trojanfetch import digest, hashlib, write
import sys


def metrics(data, sign):
    rows, sim = data
    n = len(rows)
    z = sign * np.array([[v["z1"], v["z2"]] for v in rows]).reshape(n, 2)
    both = z.sum(axis=0) / max(n, 1) ** 0.5
    weak = both.min()
    omit = (z.sum(axis=0) - z.max(axis=0)).min() / (n - 1) ** 0.5 if n >= 2 else 0.0
    same = (z.min(axis=1) > 0).sum()
    null = (sign * sim).min(axis=1)
    return dict(
        n=n,
        files=len(set(v["file_key"] for v in rows)),
        positive=int(same),
        a=both[0],
        b=both[1],
        weak=weak,
        omit=omit,
        ge=int(sum(null >= weak)),
    ), null


def decision(r, sign, a, b):
    x, left = metrics(a, sign)
    y, right = metrics(b, sign)
    joint = min(x["weak"], y["weak"])
    magnitude = np.hypot(max(x["weak"], 0), max(y["weak"], 0))
    basic = (
        min(x["positive"], y["positive"]) >= 3
        and y["files"] >= 2
        and joint >= 2
        and min(x["omit"], y["omit"]) >= 1
        and magnitude >= 4
    )
    paired = np.minimum(left, right)
    return dict(
        **r,
        sign=sign,
        **{"ch_" + k: v for k, v in x.items()},
        **{"ts_" + k: v for k, v in y.items()},
        joint=joint,
        magnitude=magnitude,
        basic=int(basic),
        own=int(sum(paired >= joint)),
    ), paired


def run():
    assert hashlib.sha256((base / "trojanplan.csv").read_bytes()).hexdigest() == digest
    plans = read(base / "trojanplan.csv")
    by, jobs, slots = segments()
    part = "--partial" in sys.argv
    only = next((s for s in sys.argv if s in ("tess", "cheops")), "both")
    peak = np.full(N, -np.inf)
    answers = []
    events = []
    draws = []
    for r in plans:
        k = r["tic"]
        empty = ([], np.zeros((N, 2)))
        a = cheops(r, by[k], slots[r["id"]], partial=part) if only != "tess" else empty
        b = tess(r, by[k], jobs[k], partial=part) if only != "cheops" else empty
        events += a[0] + b[0]
        draws.append(np.column_stack((a[1], b[1])))
        fields = []
        for sign in (1, -1):
            row, sim = decision(r, sign, a, b)
            peak = np.maximum(peak, sim)
            fields.extend(round(float(row[v]), 2) for v in ("ch_weak", "ts_weak"))
            answers.append(row)
        print(
            r["id"], r["planet"], r["side"], len(a[0]), len(b[0]), *fields, flush=True
        )
    if part or only != "both":
        return
    for row in answers:
        row["higher"] = int(sum(peak >= row["joint"]))
        row["passed"] = int(row["basic"] and row["higher"] <= 408)
    write("trojantest.csv", answers)
    write("trojanevents.csv", events)
    write("trojanmax.csv", [dict(draw=i + 1, maximum=x) for i, x in enumerate(peak)])
    for j in range(0, len(draws), 6):
        np.savez_compressed(
            f"trojandraws_{j // 6 + 1}.npz", z=np.stack(draws[j : j + 6])
        )
    print(
        "windows",
        len(events),
        "basic",
        sum(r["basic"] for r in answers),
        "pass",
        sum(r["passed"] for r in answers),
    )
    print("shift cutoff", sorted(peak, reverse=True)[408])


if __name__ == "__main__":
    run()
