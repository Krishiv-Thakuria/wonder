"""Remove oscillations fitted solely on training dates, then rerun the original filters."""

from pairwaves import np, raw, systems, write, param, getdata, sinus, fit
from paircheck import prepare, compare, model


def run():
    tic = "377190161"
    stars, pred, _ = param(1)
    g = stars[tic]
    r = next(
        r
        for r in pred
        if r["tic"] == tic
        and r["kind"] == "fixed"
        and r["sign"] == "1"
        and r["rank"] == "7"
    )
    v = next(v for v in systems(1) if v["tic"] == tic)
    obs = raw(v, "test")
    data, pb, width, p = getdata()
    learn = [d for d in data if d[1] == "train"]
    forecasts = []
    output = []
    for n in [0, 1, 4, 16, 32]:
        if n:
            origin, freq, coef = fit(learn, pb, width, p, 0.4, nmodes=n, training=True)
            for j, f in enumerate(freq):
                a, b = coef[2 * j : 2 * j + 2]
                forecasts.append(
                    dict(
                        n=n,
                        origin=origin,
                        **f,
                        sin1=a[0],
                        sin2=a[1],
                        cos1=b[0],
                        cos2=b[1],
                    )
                )
            print(n, freq[0], flush=True)
            series = [
                (
                    s,
                    t,
                    y
                    - np.column_stack([sinus(t - origin, w["frequency"]) for w in freq])
                    @ coef,
                )
                for s, t, y in obs
            ]
        else:
            series = obs
        fresh, _ = prepare(v, g, series)
        result, events, _ = compare(fresh, model(g, "fixed"), r, None)
        print(
            n,
            result["score"],
            result["positive"],
            np.median([z["sap"] for z in events]),
            flush=True,
        )
        for ev in events:
            output.append(dict(modes=n, score=result["score"], **ev))
    write("rxtrained.csv", forecasts)
    write("rxresidual.csv", output)


if __name__ == "__main__":
    run()
