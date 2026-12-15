"""Will the full reverse-test implementation register familiar planets in the pilot?"""

from holdback import np, read, write, fetch, shifts, folds, decide, base, trials
from fineback import untrim, center
import sys


def run():
    stars = {v["epic"]: v for v in read(base / "twohosts.csv")}
    peak = np.full(trials, -np.inf)
    allrows = []
    for q in read(base / "backknown.csv"):
        r = stars[q["epic"]]
        c = int(q["campaign"])
        obs, _ = fetch(q["epic"], c)
        v = center(untrim(r, True), q)
        fixed = [dict(q, fit_period=v["period"], fit_epoch=v["epoch"])]
        # Controls retain their own reported transits.
        for mode in ("clean", "plus"):
            metrics, ev, z = folds(None, fixed, obs, mode, shifts(c))
            peak = np.maximum(peak, np.max(z, axis=0))
            allrows.extend(
                [dict(star=q["star"], matched=q["first_tess"], **a) for a in metrics]
            )
    out = [decide(v, peak, peak) for v in allrows]
    write("backexample.csv", out)
    return out


def report(rows):
    assert len(rows) == 60
    for version in ("initial", "fit"):
        for mode in ("clean", "plus"):
            v = [r for r in rows if r["version"] == version and r["flags"] == mode]
            passing = [r["star"] for r in v if int(r["primary_pass"]) == 1]
            print(version, mode, len(passing), passing)
    print(
        "total",
        len({v["epic"] for v in rows if int(v["primary_pass"])}),
        "unexpected",
        sum(int(v["primary_pass"]) and not int(v["matched"]) for v in rows),
    )


if __name__ == "__main__":
    report(read(base / "backexample.csv") if "--offline" in sys.argv else run())
