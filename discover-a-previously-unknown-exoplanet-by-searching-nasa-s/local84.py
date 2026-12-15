"""Field-relative comparison of all existing 84-star maxima, including all brightening trials."""

from beatlist import read, write
import numpy as np


def calculate():
    r = read("rotated84.csv")
    a = {(v["tic"], int(v["rep"])): v for v in r}
    keys = sorted(set(v["tic"] for v in r))
    assert len(keys) == 84 and len(r) == len(a) == 84 * 33
    z = np.array(
        [
            [[float(a[k, i][s]) for s in ("dip", "rise")] for i in range(33)]
            for k in keys
        ]
    )

    # The real alignment and all shifts play identical roles in both estimates of scale.
    def scale(data, robust=False):
        if robust:
            c = np.median(data, axis=(1, 2), keepdims=True)
            w = 1.4826 * np.median(abs(data - c), axis=(1, 2), keepdims=True)
        else:
            c = data.mean((1, 2), keepdims=True)
            w = data.std((1, 2), ddof=1, keepdims=True)
        assert (w > 0).all()
        return (data - c) / w

    methods = {
        "direct": z,
        "centered": scale(z),
        "robust": scale(z, True),
        "log": scale(np.log(z)),
    }
    out = []
    maxima = []
    for name, v in methods.items():
        both = v.max((0, 2))
        only = v[:, :, 0].max(0)
        for rep in range(33):
            ix, s = np.unravel_index(v[:, rep, :].argmax(), (len(keys), 2))
            maxima.append(
                dict(
                    method=name,
                    rep=rep,
                    tic=keys[ix],
                    sign=1 - 2 * s,
                    maximum=both[rep],
                    maxdip=only[rep],
                )
            )
        for i, k in enumerate(keys):
            for j, sign in enumerate((1, -1)):
                score = v[i, 0, j]
                out.append(
                    dict(
                        method=name,
                        tic=k,
                        sign=sign,
                        period=a[k, 0]["dip_period" if sign > 0 else "rise_period"],
                        raw=z[i, 0, j],
                        score=score,
                        rank=int(sum((v[:, 0, :] >= score).flatten())),
                        higher=int(sum(both[1:] >= score)),
                        higher_dip=int(sum(only[1:] >= score)),
                    )
                )
        print(name, "shifted median max", round(float(np.median(both[1:])), 2))
        for q in sorted(
            [u for u in out if u["method"] == name], key=lambda u: u["rank"]
        ):
            if q["rank"] <= 4 or (
                q["tic"] in ("229650439", "237204346") and q["sign"] == 1
            ):
                print(
                    q["rank"],
                    q["tic"],
                    q["sign"],
                    round(float(q["score"]), 2),
                    q["higher"],
                    q["higher_dip"],
                )
    write("local84.csv", out)
    write("localmax84.csv", maxima)


if __name__ == "__main__":
    calculate()
