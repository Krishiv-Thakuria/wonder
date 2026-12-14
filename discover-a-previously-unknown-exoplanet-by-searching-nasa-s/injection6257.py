"""Inject matched artificial events into actual TESS image windows at other times.
The only choice for this test is target versus catalog companion.
"""

from pixels6257 import (
    inputs,
    load,
    templates,
    response,
    center,
    fits_for,
    np,
    Path,
    clocks,
    ng,
    grid,
    write,
    sys,
)
import csv


def pairs(
    kind,
    f,
    cache,
    pointing=center,
    choices=clocks,
    positions=grid[ng : ng + 2],
    depth=210,
):
    a = load(f, kind, pointing)
    if a is None:
        return []
    sec, t, pos, flux, med, x, y, m = a
    psf, reg, scatter = templates(med, x, y, m, response(f, pointing), positions)
    out = []
    period, epoch, width = choices["signal"]
    assert 0.04 < width < 0.3
    for source in ["actual", "target", "neighbor", "empty"]:
        if source == "actual":
            plans = {"signal": (period, epoch, width)}
            injection = None
        else:
            plans = {
                j: (period, epoch + offset * period, width)
                for j, offset in enumerate(np.linspace(0.08, 0.92, 64))
            }
            injection = {
                "target": depth * psf[0],
                "neighbor": depth * psf[1],
                "empty": None,
            }[source]
        for label, n, loss, err in fits_for(a, plans, injection, choices):
            w = 1 / np.maximum(err, 0.05 * np.median(err)) ** 2
            den = (psf**2) @ w - (psf @ w) ** 2 / w.sum()
            num = psf @ (w * (loss - (w @ loss) / w.sum()))
            out.append(
                dict(
                    sector=sec,
                    kind=kind,
                    source=source,
                    trial=label,
                    cycle=n,
                    num0=num[0],
                    num1=num[1],
                    den0=den[0],
                    den1=den[1],
                )
            )
        if source == "actual" and not out:
            print("no covered event", sec, flush=True)
            return []
    write(str(cache), out)
    print(kind, sec, len(out), flush=True)
    return out


def stats(rows, kind):
    rng = np.random.default_rng(625714)
    sectors = sorted(
        set(r["sector"] for r in rows if kind == "both" or r["kind"] == kind), key=int
    )
    out = []
    for sec in sectors:
        records = [r for r in rows if r["sector"] == sec]
        grouped = {}
        for r in records:
            grouped.setdefault((r["source"], r["trial"]), []).append(
                [float(r[x]) for x in ["num0", "num1", "den0", "den1"]]
            )
        n = len(grouped["actual", "signal"])
        trials = [
            j
            for source, j in grouped
            if source == "empty" and len(grouped[source, j]) == n
        ]
        if not trials:
            print("no count match in sector", sec, flush=True)
            continue
        b = np.array(
            [
                np.sum(grouped[s, j], axis=0)
                for s in ["target", "neighbor", "empty"]
                for j in trials
            ]
        ).reshape(3, len(trials), 4)
        out.append((np.sum(grouped["actual", "signal"], axis=0), b, n))
    if not out:
        return []
    total = sum(a for a, b, n in out)
    count = sum(n for a, b, n in out)
    draws = sum(b[:, rng.integers(0, b.shape[1], size=5000)] for _, b, n in out)

    def score(z):
        return np.maximum(z[..., :2], 0) ** 2 / z[..., 2:]

    observed = score(total)
    margin = observed[0] - observed[1]
    results = []
    for name, a in zip(["target", "neighbor", "empty"], draws):
        q = score(a)
        diff = q[:, 0] - q[:, 1]
        low, median, high = np.percentile(diff, [2.5, 50, 97.5])
        v = dict(
            group=kind,
            sectors=len(out),
            windows=count,
            source=name,
            observed_target=observed[0],
            observed_neighbor=observed[1],
            observed_gap=margin,
            median_gap=median,
            low=low,
            high=high,
            target_wins=sum(diff > 0),
            near_wins=sum(diff < 0),
            at_least_observed_gap=sum(diff >= margin),
            at_least_observed_power=sum(q.max(1) >= max(observed)),
            draws=len(diff),
        )
        print(
            kind,
            count,
            name,
            round(margin, 2),
            v["target_wins"],
            v["near_wins"],
            v["at_least_observed_gap"],
            v["at_least_observed_power"],
            flush=True,
        )
        results.append(v)
    return results


if __name__ == "__main__":
    root = Path("inject6257")
    root.mkdir(exist_ok=True)
    rows = []
    for kind, f in inputs():
        cache = root / (f.stem + ".csv")
        if not cache.exists():
            if "--partial" in sys.argv and not f.exists():
                continue
            pairs(kind, f, cache)
        if cache.exists():
            rows.extend(csv.DictReader(cache.open()))
    results = []
    for kind in ["spoc", "ffi", "both"]:
        results += stats(rows, kind)
    if results:
        write("injected6257.csv", results)
