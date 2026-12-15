"""End-to-end positive and negative checks with synthetic signals on the actual additional calendar."""

from legcheck import base, groups, model, np, points, stats, write
from legorbit import basis, read
from legvisit import nights


def test():
    prior, apf, keck, pred = [
        groups(base / p)
        for p in ("legprior.csv", "legapf.csv", "legj.csv", "legpred.csv")
    ]
    table = []
    for s in read("legcoverage.csv"):
        if int(s["eligible"]) == 0:
            continue
        k = s["name"]
        skip = {int(r["day"]) + i for r in keck[k] + apf[k] for i in (-1, 0, 1)}
        obs, _ = nights(k, skip, False)
        assert len({x["day"] for x in obs}) == int(s["days"])
        t = np.array([r["t"] for r in obs])
        channel = np.array([r["channel"] for r in obs])
        x = basis(t, prior[k])
        mu = x @ np.arange(x.shape[1]) + 1e4 * (channel + 1)
        for p in pred[k]:
            a = 2 * np.pi * t / float(p["period"])
            g = np.cos(a) * float(p["cos"]) + np.sin(a) * float(p["sin"])
            checks = []
            for sign in (1, -1):
                data = model(
                    [dict(**r, rv=v) for r, v in zip(obs, mu + sign * g)], prior[k]
                )
                if data is None:
                    break
                _, y, v = points(data, p)
                z, _ = stats(t, y, v)
                checks.append(z)
                assert abs(z["factor"] - sign) < 2e-4, (k, p["period"], z)
                assert z["consistent"] == int(sign > 0)
            if checks:
                table.append(
                    dict(
                        name=k,
                        rank=p["rank"],
                        period=p["period"],
                        n=len(t),
                        factor=checks[0]["factor"],
                        reverse=checks[1]["factor"],
                        clean_stat=checks[0]["stat"],
                    )
                )
    if table:
        print(len(table), max(abs(v["factor"] - 1) for v in table))
        write("legvisitinject.csv", table)


if __name__ == "__main__":
    test()
