"""Sensitivity of the HD 156668 follow-up to injections at supplied circular times."""

from legcross import batch, durations, forecasts, individual, np, read, streams, write


def run():
    fore = forecasts()
    library = read("legoptmax.csv")
    out = []
    base = streams()
    pids = np.arange(2, len(fore), 16)
    for level in [0, 100, 250, 500]:
        for i in pids:
            p, e = fore[i]
            key = (p, e, 0.16, level)
            data = streams(key) if level else base
            power, v, n, q = batch(data, fore[i : i + 1], np.zeros((1, len(data))))
            values = power[0, 0, :, 0]
            ok = np.isfinite(values).any()
            b = int(np.argmax(values))
            if not ok:
                b = 2
            s = values[b]
            ge = sum(float(a["maximum"]) >= s - 1.0e-10 for a in library)
            rows = [
                r
                for r in individual(data, fore[i : i + 1])
                if r["width"] == durations[b]
            ]
            positive = sum(min(r["pdc"], r["sap"]) > 0 for r in rows)
            straight = min(v[0, 0, b, 2:])
            out.append(
                dict(
                    id=i,
                    depth=level,
                    n=n[0, 0, b],
                    nq=q[0, 0, b],
                    good=int(ok),
                    width=durations[b],
                    score=s if ok else "",
                    ge=ge,
                    positive=positive,
                    line=straight,
                    passed=int(
                        ok
                        and (ge + 1) < 0.01 * (len(library) + 1)
                        and positive >= 3
                        and straight >= 2
                    ),
                )
            )
        sub = [r for r in out if r["depth"] == level]
        print(
            level,
            len(sub),
            sum(x["good"] for x in sub),
            sum(x["passed"] for x in sub),
            flush=True,
        )
        write("leginject.csv", out)


if __name__ == "__main__":
    run()
