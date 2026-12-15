"""Apply locked TESS times to a single K2 campaign and test against campaign shifts."""

from collections import defaultdict
from recoverever import fetch, extract, read, write, np, base, Path
from k2search import contrast, standardize
import requests, sys, gzip

tick = 1 / 144
trials = 8192


def shifts(c):
    # Common phase fractions for simultaneous stars, windows and both reductions.
    return np.column_stack(
        (np.zeros(4), np.random.default_rng(720437 + c).random((4, trials)))
    )


def folds(row, pred, obs, mode, offsets):
    # Use fixed boundaries for both flag policies even if the first usable point changes.
    raw = obs[0][np.isfinite(obs[0])]
    lo = np.floor(np.min(raw))
    tgrid = lo + np.arange(1 + int((np.max(raw) - lo) / tick)) * tick
    edge = np.linspace(0, len(tgrid), 5).astype(int)
    data = extract(obs, row, include=mode == "plus")
    signals = {}
    for d in sorted({float(q["width"]) for q in pred}):
        if data is None:
            signals[d] = np.zeros((len(tgrid), 2))
        else:
            signals[d] = standardize(*contrast(*data, tgrid, d))
    events = []
    metrics = []
    draws = []
    for q in pred:
        for version in ("initial", "fit"):
            prefix = "" if version == "initial" else "fit_"
            p, e, d = [
                float(q[k]) for k in (prefix + "period", prefix + "epoch", "width")
            ]
            sign = int(q["sign"])
            z = signals[d]
            key = dict(
                epic=q["epic"],
                tic=q["tic"],
                sign=q["sign"],
                rank=q["rank"],
                version=version,
                flags=mode,
            )
            sums = np.zeros((offsets.shape[1], 2))
            peak = np.full(2, -np.inf)
            n = np.zeros(len(sums), int)
            positive = 0
            covered = 0
            # Round to the nearest 10 minutes, with each grid point owned by one block.
            for b, (i, j) in enumerate(zip(edge, edge[1:])):
                left = lo + (i - 0.5) * tick
                x0 = (e - left + offsets[b] * p) % p
                used = False
                for k in range(1 + int((j - i) * tick / p)):
                    index = i + np.floor((x0 + k * p) / tick).astype(int)
                    hit = index < j
                    point = sign * z[index[hit]]
                    sums[hit] += point
                    valid = (point != 0).any(axis=1)
                    n[hit] += valid
                    if hit[0] and valid[0]:
                        used = True
                        peak = np.maximum(point[0], peak)
                        positive += int(point[0].min() > 0)
                        events.append(
                            dict(
                                **key,
                                quarter=b + 1,
                                btjd=tgrid[index[0]],
                                cor=point[0, 0],
                                pld=point[0, 1],
                            )
                        )
                covered += int(used)
            scores = sums / np.sqrt(np.maximum(1, n))[:, None]
            weak = scores.min(axis=1)
            drop = (sums[0] - peak).min() / np.sqrt(n[0] - 1) if n[0] > 1 else 0.0
            metrics.append(
                dict(
                    **key,
                    period=p,
                    epoch=e,
                    width=d,
                    n=n[0],
                    quarters=covered,
                    positive=positive,
                    cor=scores[0, 0],
                    pld=scores[0, 1],
                    lower=weak[0],
                    drop=drop,
                    own=int((weak[1:] >= weak[0]).sum()),
                )
            )
            draws.append(weak[1:])
    return metrics, events, draws


def decide(v, first, wide):
    threshold = (
        int(v["n"]) >= 4
        and int(v["quarters"]) >= 3
        and int(v["positive"]) >= 3
        and float(v["lower"]) >= 3
        and float(v["drop"]) >= 2
    )
    value = float(v["lower"])
    rankone = int(v["rank"]) == 1
    a = int((first >= value).sum()) if rankone else ""
    b = int((wide >= value).sum())
    return dict(
        v,
        first_exceed=a,
        all_exceed=b,
        primary_pass=int(threshold and rankone and (1 + a) / (trials + 1) <= 0.05),
        wide_pass=int(threshold and (1 + b) / (trials + 1) <= 0.05),
    )


def run():
    hosts = read(base / "backhosts.csv")
    fixed = defaultdict(list)
    for r in read(base / "backpred.csv"):
        fixed[r["epic"]].append(r)
    root = Path("backresults")
    root.mkdir(exist_ok=True)
    files = []
    issues = []
    for r in hosts:
        k = r["epic"]
        c = int(r["campaigns"])
        if not fixed[k]:
            continue
        dest = root / k
        dest.mkdir(exist_ok=True)
        try:
            obs, meta = fetch(k, c)
        except (
            requests.RequestException,
            ValueError,
            KeyError,
            OSError,
            AssertionError,
        ) as ex:
            issues.append(k)
            print("unavailable", k, type(ex).__name__, str(ex)[:100], flush=True)
            continue
        files.append(meta)
        if (dest / "max.npz").exists():
            continue
        values = []
        events = []
        peak = np.full((2, 2, trials), -np.inf)
        offsets = shifts(c)
        for mode in ["clean", "plus"]:
            metrics, ev, z = folds(r, fixed[k], obs, mode, offsets)
            for q, a in zip(metrics, z):
                i = int(int(q["sign"]) < 0)
                peak[1, i] = np.maximum(peak[1, i], a)
                if int(q["rank"]) == 1:
                    peak[0, i] = np.maximum(peak[0, i], a)
            values.extend(metrics)
            events.extend(ev)
        write(dest / "stats.csv", values)
        if events:
            write(dest / "events.csv", events)
        np.savez_compressed(dest / "max.npz", peak=peak)
        print("processed", k, len(values), len(events), flush=True)
    print("unavailable total", len(issues), flush=True)
    if files:
        write("backk2files.csv", files)
    if issues and "--allow-missing" not in sys.argv:
        return
    obs = []
    ev = []
    peak = np.full((2, 2, trials), -np.inf)
    for meta in files:
        dest = root / meta["epic"]
        with np.load(dest / "max.npz") as f:
            peak = np.maximum(peak, f["peak"])
        obs.extend(read(dest / "stats.csv"))
        if (dest / "events.csv").exists():
            ev.extend(read(dest / "events.csv"))
    first, wide = peak.max(axis=1)
    obs = [decide(q, first, wide) for q in obs]
    obs.sort(key=lambda q: -float(q["lower"]))
    write("backtest.csv", obs)
    write("backevents.csv", ev)
    Path("backevents.csv.gz").write_bytes(
        gzip.compress(Path("backevents.csv").read_bytes(), mtime=0)
    )
    write(
        "backmax.csv",
        [
            dict(id=j + 1, top_dip=a, top_rise=b, all_dip=c, all_rise=d)
            for j, (a, b, c, d) in enumerate(peak.reshape(4, trials).T)
        ],
    )
    print(
        "eligible",
        len(files),
        "decisions",
        len(obs),
        "pass",
        sum(r["primary_pass"] for r in obs),
        sum(r["wide_pass"] for r in obs),
    )


if __name__ == "__main__":
    run()
