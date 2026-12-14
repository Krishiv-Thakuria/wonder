"""Repeat the full period search without each sector, then score its untouched windows."""

from broad import inputs, load, BoxLeastSquares, np
from measure import write
from cleanfit import mask
from follow import shape


def search(a):
    t, y, dy, s = a.T
    periods = 1 / np.arange(1 / 18, 1 / 0.72, 0.022 / np.ptp(t))
    b = BoxLeastSquares(t, y, dy).power(
        periods, [0.066, 0.10, 0.133, 0.166, 0.20, 0.233], oversample=4, objective="snr"
    )
    i = np.argmax(b.power)
    return b.period[i], b.transit_time[i], b.duration[i], b.depth[i], b.power[i]


def test(data, p, e, d):
    a = data[mask(data[:, 0])]
    t = a[:, 0]
    # Compare binned depths against flanking intervals by local linear regression.
    out = []
    for n in np.unique(np.rint((t - e) / p)):
        phase = (t - e - p * n) / d
        ix = abs(phase) < 2.1
        x = phase[ix]
        if min(sum(x < -0.7), sum(x > 0.7), sum(abs(x) < 0.35)) < d * 250:
            continue
        X = np.column_stack([1 + x * 0, x, -shape(x, 1.0, 0.1)])
        Y = a[ix, 2:4]
        keep = np.ones(len(x), bool)
        for _ in range(3):
            B = np.linalg.lstsq(X[keep], Y[keep], rcond=None)[0]
            r = Y - X @ B
            keep &= (abs(r) < 8 * np.median(abs(r[keep]), axis=0)).all(axis=1)
        out.append([e + p * n, *B[-1]])
    return out


def run():
    a = load("146282666")
    b = inputs(a)
    rows = []
    for s in sorted(set(b[:, 3])):
        p, e, d, amp, z = search(b[b[:, 3] != s])
        events = test(a[a[:, 1] == s], p, e, d)
        print(
            int(s),
            round(p, 8),
            round(e, 5),
            round(z, 2),
            round(amp, 1),
            np.round(events, 2),
            flush=True,
        )
        for mid, y, raw in events:
            rows.append(
                dict(
                    sector=int(s),
                    period=p,
                    epoch=e,
                    duration=d,
                    train_ppm=amp,
                    train_score=z,
                    mid=mid,
                    corrected=y,
                    raw=raw,
                )
            )
    write("omitted.csv", rows)
    for key in ["corrected", "raw"]:
        q = np.array([r[key] for r in rows])
        print(key, len(q), sum(q > 0), q.mean(), q.std(ddof=1) / np.sqrt(len(q)))


if __name__ == "__main__":
    run()
