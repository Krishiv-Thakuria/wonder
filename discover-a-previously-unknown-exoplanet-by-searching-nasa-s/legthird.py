"""Check known eccentric orbits and sensitivity to multiple published time series."""

from collections import Counter

from legalias import model as kepler
from legcheck import base, groups, model, np, points, stats, write
from legorbit import project, read
from legtest import draws, reference


def simplify(rows):
    # Choose one reference or mode per instrument across the full series.
    sizes = Counter((v["instrument"], v["channel"]) for v in rows)
    keep = {}
    for inst, group in sorted(sizes, key=lambda tag: -sizes[tag]):
        keep.setdefault(inst, group)
    purged = [v for v in rows if v["channel"] == keep[v["instrument"]]]
    assert len(purged) == len({(v["day"], v["instrument"]) for v in purged})
    return purged


def diagnostic():
    orig = groups("legvisit.csv")
    old = groups(base / "legprior.csv")
    predictions = groups(base / "legpred.csv")
    checks = read("legcheck.csv")
    target = next(r for r in checks if r["passed"] == "1")
    assert (
        target["name"] == "74156"
        and target["rank"] == "1"
        and sum(int(r["passed"]) for r in checks) == 1
    )
    focus = predictions["74156"][0]
    stars = read(base / "legthree.csv")
    records = []
    restricted = []
    for k, rows in orig.items():
        slim = simplify(rows)
        if k == "74156":
            for label, x in [("original", rows), ("single", slim)]:
                fit = model(x, old[k])
                assert fit is not None
                t, w, Q, y, _ = fit
                _, _, g = points(fit, focus)
                pieces = [
                    project(w * kepler(t, r), Q) for r in stars if r["hostname"] == k
                ]
                known = sum(pieces)
                value = stats(t, y - known, g)[0]
                frac = [g @ z / (g @ g) for z in [y, known, y - known, *pieces]]
                assert abs(frac[0] - sum(frac[2:])) < 1e-6
                if label == "original":
                    assert abs(frac[0] - float(target["factor"])) < 1e-8
                print(label, len(t), np.round(frac, 4), round(value["stat"], 3))
                records.append(
                    dict(
                        series=label,
                        rows=len(t),
                        dates=len({v["day"] for v in x}),
                        measured=frac[0],
                        catalog=frac[1],
                        remaining=frac[2],
                        outer=frac[3],
                        inner=frac[4],
                        left_score=value["stat"],
                        left_gain=value["predict_gain"],
                    )
                )
        if model(slim, old[k]) is None:
            continue
        fit = model(slim, old[k])
        for r in predictions[k]:
            t, y, g = points(fit, r)
            props, b = stats(t, y, g)
            pre = next(x for x in checks if x["name"] == k and x["rank"] == r["rank"])
            restricted.append(
                (
                    dict(
                        name=k,
                        rank=r["rank"],
                        period=r["period"],
                        short=int(bool(pre["restricted_ge"])),
                        dates=len(set(v["day"] for v in slim)),
                        **props,
                    ),
                    b,
                )
            )
    write("legthird.csv", records)
    sim = reference([b for r, b in restricted])
    short = np.array([r["short"] for r, b in restricted]) == 1
    full = sim.max(1)
    small = sim[:, short].max(1)
    for j, (r, b) in enumerate(restricted):
        n = sum(full >= r["stat"] - 1e-10)
        m = sum(small >= r["stat"] - 1e-10) if short[j] else draws
        r.update(
            max_ge=n,
            restricted_ge=m if short[j] else "",
            passed=int(
                (min(n, m) + 1) / (draws + 1) <= 0.025
                and r["consistent"]
                and r["predict_gain"] > 0
            ),
        )
    print(len(restricted), sum(short), sum(r["passed"] for r, b in restricted))
    write("legsingle.csv", [r for r, b in restricted])


if __name__ == "__main__":
    diagnostic()
