"""Did a transit prediction find every cycle or just a subset of a faster variation?"""

from holdback import (
    folds,
    shifts,
    fetch,
    extract,
    read,
    write,
    base,
    np,
    contrast,
    tick,
)

targets = [("210935498", "7", 3, 4), ("210463428", "3", 1, 3)]


def analyze(host, forecast, num, den):
    k = host["epic"]
    obs, _ = fetch(k, int(host["campaigns"]))
    summary, events, _ = folds(
        host, [forecast], obs, "clean", shifts(int(host["campaigns"]))
    )
    row = next(r for r in summary if r["version"] == "fit")
    event = np.array([float(r["btjd"]) for r in events if r["version"] == "fit"])
    p, e, d = [row[c] for c in ("period", "epoch", "width")]
    ratio = p * num / den
    anchor = e + p * round((event[0] - e) / p)
    t, y = extract(obs)
    tm, ym = extract(obs, host)
    output = []
    for mode, period in [("trial", p), ("short", ratio)]:
        cycles = np.arange(
            int(np.ceil((t.min() - anchor) / period)),
            1 + int(np.floor((t.max() - anchor) / period)),
        )
        tt = np.floor((anchor + cycles * period) / tick + 0.5) * tick
        allz, good = contrast(t, y, tt, d)
        mz, valid = contrast(tm, ym, tt, d)
        if mode == "trial":
            np.testing.assert_allclose(tt[valid], event, atol=1e-6, rtol=0)
        hits = []
        for j, u in enumerate(tt):
            match = bool(abs(event - u).min() < 1e-6)
            if match:
                hits.append(u)
            output.append(
                dict(
                    epic=k,
                    mode=mode,
                    cycle=cycles[j],
                    btjd=u,
                    selected=int(match),
                    usable=int(good[j]),
                    masked_usable=int(valid[j]),
                    cor=allz[j, 0] if good[j] else "",
                    pld=allz[j, 1] if good[j] else "",
                    masked_cor=mz[j, 0] if valid[j] else "",
                    masked_pld=mz[j, 1] if valid[j] else "",
                )
            )
        np.testing.assert_allclose(hits, event, atol=1e-6, rtol=0)
    ph = ((t - anchor) / ratio + 0.5) % 1 - 0.5
    a = []
    for i in range(80):
        u = -0.5 + (i + 0.5) / 80
        m = abs(ph - u) < 0.5 / 80
        if m.any():
            a.append(
                dict(
                    epic=k,
                    phase=u,
                    n=int(sum(m)),
                    cor=np.median(y[m, 0]),
                    pld=np.median(y[m, 1]),
                    q16=np.percentile(y[m, 0], 16),
                    q84=np.percentile(y[m, 0], 84),
                )
            )
    summaryrow = dict(
        **row, shorter=ratio, anchor=anchor, trial_step=num, short_step=den
    )
    return summaryrow, output, a


def summarize(rows, events):
    for r in rows:
        k = r["epic"]
        group = [v for v in events if v["epic"] == k]
        trial = [v for v in group if v["mode"] == "trial"]
        hits = [v for v in trial if int(v["selected"])]
        print(
            k,
            "period",
            r["period"],
            "faster",
            r["shorter"],
            "trial cycles",
            len(trial),
            "good",
            sum(int(v["usable"]) for v in trial),
            "remaining",
            len(hits),
            "steps",
            sorted(set(np.diff([int(v["cycle"]) for v in hits]))),
        )
        b = [v for v in group if v["mode"] == "short" and int(v["masked_usable"])]
        for flag in (1, 0):
            a = np.array(
                [
                    [float(v["masked_cor"]), float(v["masked_pld"])]
                    for v in b
                    if int(v["selected"]) == flag
                ]
            )
            print(
                "selected" if flag else "additional",
                len(a),
                "dim",
                int(sum(a.min(1) > 0)),
                "median",
                np.round(np.median(a, axis=0), 2),
            )
        if k == "210935498":
            f = np.array([(float(v["btjd"]) - 61.84539) / 1.1829266 % 1 for v in hits])
            print("known phase", f.min(), f.max())


def run():
    hosts = {v["epic"]: v for v in read(base / "backhosts.csv")}
    trials = {
        (v["epic"], v["rank"]): v
        for v in read(base / "backpred.csv")
        if v["sign"] == "1"
    }
    rows = []
    samples = []
    profiles = []
    for k, rank, num, den in targets:
        r, b, a = analyze(hosts[k], trials[k, rank], num, den)
        rows.append(r)
        samples += b
        profiles += a
    write("backcyclepred.csv", rows)
    write("backcycles.csv", samples)
    write("backcyclefold.csv", profiles)
    summarize(rows, samples)


if __name__ == "__main__":
    run()
