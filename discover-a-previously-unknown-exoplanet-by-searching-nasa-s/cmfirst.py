"""How well do the dynamically integrated stellar alternatives predict TESS sector 15?"""

from cmcompare import (
    raw,
    template,
    calibrate,
    eclipse,
    blocks,
    e,
    p,
    pb,
    reference,
    assess,
    mad,
)
from cmcrossing import (
    np,
    stars,
    distances,
    profile,
    stellar_light,
    source,
    statekeys,
    write,
)


def evaluate(b, r, time, exp, sub=41):
    vec = np.array([float(r[k]) for k in statekeys])
    phase = (np.arange(sub) + 0.5) / sub - 0.5
    v = time[:, None] + phase * exp / 1440
    d = distances(b, v.ravel(), vec)
    return (
        profile(b, d, float(r["earth"]), stellar_light(b))
        .sum(0)
        .reshape(v.shape)
        .mean(axis=1)
    )


def run():
    models = source("cmcrossing.csv")
    out = []
    summary = []
    t, y, exp, meta = raw(15)
    assert exp == 30
    scale = calibrate(t, y, exp, template())
    sep = abs(eclipse(t))
    ok = (sep[:-1] > 0.07) & (sep[1:] > 0.07) & (np.diff(t) < 1.05 * exp / 1440)
    noise = mad(np.diff(y, axis=0)[ok], axis=0, scale="normal") / np.sqrt(2)
    # All comparisons use the donor visit's own cadence and timing offsets.
    dates = {}
    for shift in range(-18, 2):
        windows = []
        for n, l, h, tag in blocks(15):
            hour = (t - e - n * p - shift * pb) * 24
            mask = (hour >= l) & (hour <= h) & (sep > 0.047 + exp / 2880)
            if mask.sum() < (12 if tag == "early" else 9):
                break
            ref = reference(t, y, t[mask], 6)
            if ref is None:
                break
            windows.append(
                (t[mask] - shift * pb, hour[mask] - 0.5 * (l + h), y[mask], ref, tag)
            )
        if len(windows) == 2:
            dates[shift] = windows
    print("controls", list(dates), noise, scale, flush=True)
    for r in models:
        label = {k: r[k] for k in ["geometry", "sample", "group"]}
        b = next(b for b in stars if b.name == r["geometry"])
        table = {}
        for shift, windows in dates.items():
            for u, x, v, ref, tag in windows:
                depth = evaluate(b, r, u, exp)
                for i, color in enumerate(["raw", "clean"]):
                    m = depth * scale[i]
                    for k, g in [(0, v), (6, v - ref)]:
                        a = g[:, i] - np.median(g[:, i])
                        z, _ = assess(x, a, m, noise[i], 1)
                        add, _ = assess(x, a - m, m, noise[i], 1)
                        out.append(
                            dict(
                                **label,
                                shift=shift,
                                product=color,
                                cycles=k,
                                block=tag,
                                peak=m.max(),
                                injected=add["gain"],
                                **z,
                            )
                        )
                        table[shift, color, k, tag] = out[-1]
        for color in ["raw", "clean"]:
            for k in (0, 6):

                def pair(s, key):
                    return sum(
                        table[s, color, k, tag][key] for tag in ("early", "later")
                    )

                score = pair(0, "gain")
                worse = sum(pair(s, "injected") <= score for s in dates if s)
                row = dict(
                    **label,
                    product=color,
                    cycles=k,
                    score=score,
                    early=table[0, color, k, "early"]["gain"],
                    later=table[0, color, k, "later"]["gain"],
                    donors=len(dates) - 1,
                    as_bad_injected=worse,
                    rank=1 + sum(pair(s, "gain") >= score for s in dates if s),
                )
                summary.append(row)
                if color == "raw" and k == 6:
                    print(
                        *label.values(),
                        np.round([row["early"], row["later"], score], 2),
                        worse,
                        row["rank"],
                        flush=True,
                    )
    write("cmfirst.csv", summary)
    write("cmfirstparts.csv", out)


if __name__ == "__main__":
    run()
