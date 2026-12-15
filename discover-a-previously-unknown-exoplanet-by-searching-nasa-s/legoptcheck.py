"""Audit the recorded velocity-to-TESS follow-up with no network access."""

from legcross import columns, forecasts, np, read


def replay():
    windows = read("legwindows.csv")
    ref = np.array([r["maximum"] for r in read("legoptmax.csv")], float)
    assert len(ref) == 4096 and (np.diff(ref) <= 0).all()
    curves = forecasts()
    checks = read("legoptical.csv")
    for r in windows:
        p, e = curves[int(r["id"])]
        t = float(r["time"])
        assert abs(t - e - int(r["cycle"]) * p) < 1.0e-7
        assert abs(t - float(r["center"])) <= 1 / 288 + 1.0e-7
    for r in checks:
        group = [x for x in windows if x["id"] == r["id"] and x["width"] == r["width"]]
        assert (
            len(group) == int(r["n"]) >= 3
            and len(set(x["sector"] for x in group)) == int(r["sectors"]) >= 2
        )
        z = int(r["sign"]) * np.array([[x[k] for k in columns] for x in group], float)
        score = z.sum(0) / np.sqrt(len(z))
        np.testing.assert_allclose(score, [float(r[k]) for k in columns], atol=1e-8)
        assert abs(min(score[:2]) - float(r["score"])) < 1.0e-7
        ge = sum(ref >= min(score[:2]) - 1.0e-10)
        assert ge == int(r["ge"])
        assert not (
            (1 + ge) / 4097 < 0.01
            and sum(z[:, :2].min(1) > 0) >= 3
            and min(score[2:]) >= 2
        )
    for sign in ["1", "-1"]:
        best = max(
            (r for r in checks if r["sign"] == sign), key=lambda x: float(x["score"])
        )
        print("best", sign, best["id"], best["score"], best["ge"])
    for dep in (0, 100, 250, 500):
        data = [r for r in read("leginject.csv") if int(r["depth"]) == dep]
        assert [int(r["id"]) for r in data] == list(range(2, len(curves), 16))
        for r in data:
            good = int(r["good"])
            ge = sum(ref >= float(r["score"]) - 1.0e-10) if good else len(ref)
            assert ge == int(r["ge"])
            assert int(r["passed"]) == int(
                good
                and ge + 1 < 40.97
                and int(r["positive"]) >= 3
                and float(r["line"]) >= 2
            )
        print(
            dep,
            len(data),
            sum(int(r["good"]) for r in data),
            sum(int(r["passed"]) for r in data),
        )
    print("samples", sum(int(r["n"]) for r in read("legfiles.csv")))


if __name__ == "__main__":
    replay()
