"""Rerun a local fit while omitting each observing sector and varying limb darkening."""

from cmshape import source, write, short, objective, fit, param, loss, array, np
from cmdynamics import initial
from cmvalidate import periods, predict, statekeys


def run():
    rows = []
    future = []
    for row in source("cmshape.csv"):
        if int(row["way"]) != 1:
            continue
        key = row["key"]
        q = array(row, param)
        data = short(key)
        secs = np.unique(data[:, 4]).astype(int)
        for cut in [*secs, -1, -2, -3, -4]:
            ok = data[:, 4] != cut
            ld = 0.45
            if cut == -1:
                ld = 0.2
            if cut == -2:
                ld = 0.7
            if cut == -3:
                ok = data[:, 4] < 76
            if cut == -4:
                ok = ~np.isin(data[:, 4], [16, 58, 76])
            x, delta, n = fit(data[ok], 1, q, ld=ld)
            v = initial(1, x[:6])
            period = periods(v)[0]
            outside = 0
            if not ok.all():
                obj, model, base = objective(data[~ok], 1, ld=ld)
                outside = (loss(base) - loss(obj(x))).sum()
            r = dict(
                key=key,
                way=1,
                omit=cut,
                ld=ld,
                gain=delta,
                other=outside,
                period=period,
                **dict(zip(param, x)),
                **dict(zip(statekeys, v)),
            )
            rows.append(r)
            for cycle in [-13, -12, -11, 19]:
                future.extend([dict(**p, omit=cut) for p in predict(r, cycle)])
            write("cmomit.csv", rows)
            write("cmomit_pred.csv", future)


if __name__ == "__main__":
    run()
