"""Exercise a simulated planet and a simulated systematic in the reverse search."""

from holdback import np, folds, shifts, decide, contrast, standardize, tick, extract
from fineback import center
from backward import blocks
from k2search import predict


def test():
    row = dict(
        epic="111111111",
        tic="1",
        periods="",
        masks="2020,553,1",
        radius=".77",
        mass=".83",
    )
    rng = np.random.default_rng(17043)
    p = 3.72323
    e = 1605.972
    d = 0.094

    def depth(t):
        offset = (t - e + p / 2) % p - p / 2
        return 800 * np.clip((0.60 - abs(offset / d)) / 0.2, 0, 1)

    t = np.arange(-157, -79, 0.0204316)
    data = {}
    for s, m in enumerate([1604, 1970, 2495, 3615]):
        u = np.arange(m, m + 25, 1 / 720)
        signal = rng.normal(0, 900, len(u)) - depth(u)
        data[s] = (u, np.stack((signal, signal + rng.normal(0, 250, len(u))), axis=1))
    raw, _ = predict(row, data, make_blocks=blocks)
    q = raw[0]
    assert q["sign"] == 1 and abs(q["period"] - p) < 0.0004
    fine = center({sec: (a, y[:, 0]) for sec, (a, y) in data.items()}, q)
    a = np.median(t)
    ref = e + np.rint((a - e) / p) * p
    for v in [q, fine]:
        delta = abs(
            (ref - v["epoch"] + v["period"] / 2) % v["period"] - v["period"] / 2
        )
        print("epoch error in minutes", round(delta * 1440, 2))
    assert delta < 0.03
    pred = dict(q, fit_epoch=fine["epoch"], fit_period=fine["period"])
    y = 1e6 + rng.normal(0, 350, len(t)) - depth(t)
    flag = rng.choice([0, 1, 2**24], len(t), p=[0.91, 0.05, 0.04])
    flux = np.array([y, y + rng.normal(0, 20, len(t))]).T
    obs = t, flux, flag
    offsets = shifts(5)
    for mode in ["clean", "plus"]:
        signal, ev, z = folds(row, [pred, dict(pred, sign=-1)], obs, mode, offsets)
        v = signal[1]
        assert v["quarters"] == 4 and v["positive"] >= 8 and v["lower"] > 4
        assert np.all(np.array(z[3]) + np.array(z[1]) <= 1.0e-9)
        # Independent per-grid nearest-phase selection for an arbitrary subset of shifts.
        tt, yy = extract(obs, row, mode == "plus")
        grid = (
            np.floor(t.min())
            + np.arange(1 + int((t.max() - np.floor(t.min())) / tick)) * tick
        )
        profiles = standardize(*contrast(tt, yy, grid, float(v["width"])))
        blocks_by_time = np.searchsorted(
            np.linspace(0, len(grid), 5).astype(int)[1:],
            np.arange(len(grid)),
            side="right",
        )
        for j in [0, 1, 3, 10, 27, 81, 714, 1205, 5276, 8192]:
            target = (grid - v["epoch"]) / v["period"] - offsets[blocks_by_time, j]
            ok = abs(target - np.rint(target)) * v["period"] < tick / 2
            sample = profiles[ok]
            n = (sample != 0).any(axis=1).sum()
            expected = sample.sum(axis=0).min() / np.sqrt(max(1, n))
            assert abs(expected - (v["lower"] if j == 0 else z[1][j - 1])) < 1.0e-6
            neg = -sample.sum(axis=0).max() / np.sqrt(max(1, n))
            assert abs(neg - (signal[3]["lower"] if j == 0 else z[3][j - 1])) < 1.0e-6
        top = np.array(z).max(axis=0)
        decision = decide(v, top, top)
        print(
            mode,
            v["n"],
            v["positive"],
            round(v["lower"], 2),
            round(v["drop"], 2),
            decision["all_exceed"],
        )
        assert (
            decision["wide_pass"] == 1 and decide(signal[3], top, top)["wide_pass"] == 0
        )
        for k in ["n", "quarters", "positive", "drop", "lower"]:
            assert not decide(dict(v, **{k: 0}), top, top)["primary_pass"]
        assert not decide(dict(v, rank=2), top, top)["primary_pass"]
        assert not decide(v, np.full_like(top, 100), top)["primary_pass"]

    # A dip imposed on flagged points alone must disappear in the clean series.
    phantom_flag = np.where(depth(t) > 0, 1 << 24, 0)
    phantom = (t, flux, phantom_flag)
    zclean, _, _ = folds(row, [pred], phantom, "clean", offsets)
    zall, _, _ = folds(row, [pred], phantom, "plus", offsets)
    assert zall[1]["lower"] > 4 and zclean[1]["lower"] < 3
    print("Flag-dependent signal", zclean[1]["n"], zall[1]["n"])


if __name__ == "__main__":
    test()
