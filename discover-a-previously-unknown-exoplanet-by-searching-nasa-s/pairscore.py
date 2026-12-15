"""Compare primary and doubled-period fits across the two groups of dates."""

from beatlist import read, write
from pair6257 import np, optimizer
from pairbins import data
from pairpredict import catalog, planet


def choose(c, train):
    candidates = []
    for name in ["pairglobal.csv", "pairpredict.csv"]:
        for r in read(name):
            if (
                int(r["col"]) == c
                and r["train"] == train
                and r.get("kind", "pair") == "pair"
            ):
                candidates.append(dict(**r, file=name))
    assert len(candidates) == 3
    return max(candidates, key=lambda r: float(r["train_gain"]))


def profiles(c, train):
    obs = data(c)
    t, y, s, n, w, proj, minutes = obs
    mask = (
        np.isin(s, list(catalog()[train])) if train != "all" else np.ones(len(t), bool)
    )
    r = choose(c, train)
    objective = optimizer(obs, 4.0, 1.0, 1.0, int(r["parity"]))
    _, _, loss = objective(
        [float(r[k]) for k in ("t0", "drift", "q", "b", "ecc_signed")], True
    )
    current, other = planet((*obs[:4], w * mask, *obs[5:]), c)
    A, B = -proj(other), -proj(loss)
    score_a = w * A * (2 * y - A)
    score_b = w * B * (2 * y - B)
    assert abs(sum(score_a[mask]) - current["score"]) < 0.0001
    assert abs(sum(score_b[mask]) - float(r["train_gain"])) < 0.0001
    if train != "all":
        assert abs(sum(score_b[~mask]) - float(r["test_gain"])) < 0.0001
    return mask, score_a, score_b, A, B, current, r


def compare():
    bysector, stack, summary = [], [], []
    for c in (0, 1):
        t, y, s, n, w, proj, m = data(c)
        for train in ("spoc", "qlp", "all"):
            mask, a, b, A, B, r, ref = profiles(c, train)
            print(
                c,
                train,
                ref["file"],
                "trained",
                round(sum(a[mask]), 3),
                round(sum(b[mask]), 3),
                "held",
                round(sum(a[~mask]), 3),
                round(sum(b[~mask]), 3),
            )
            if train != "all":
                for sec in np.unique(s[~mask]):
                    z = s == sec
                    bysector.append(
                        dict(
                            col=c,
                            train=train,
                            sector=int(sec),
                            n=len(set(n[z])),
                            planet=sum(a[z]),
                            binary=sum(b[z]),
                            delta=sum(a[z] - b[z]),
                        )
                    )
                continue
            dx = t - r["t0"] - r["drift"] * (n - 80) / 80
            for parity in (0, 1):
                for center in np.arange(-6.0, 6.01, 0.5):
                    ix = (n % 2 == parity) & (abs(dx - center) < 0.25)
                    sec, j = np.unique(s[ix], return_inverse=True)
                    if len(sec) < 4:
                        continue
                    weights = w[ix] / w[ix].sum()
                    mu = weights @ y[ix]
                    v = np.bincount(j, weights=weights * (y[ix] - mu))
                    se = np.linalg.norm(v) * np.sqrt(len(sec) / (len(sec) - 1))
                    stack.append(
                        dict(
                            col=c,
                            parity=parity,
                            hour=center,
                            y=mu,
                            se=se,
                            planet=weights @ A[ix],
                            binary=weights @ B[ix],
                            sectors=len(sec),
                            windows=len(set(n[ix])),
                        )
                    )
        for train in ["spoc", "qlp", "both"]:
            z = [
                r
                for r in bysector
                if c == r["col"] and (train == "both" or train == r["train"])
            ]
            assert len(z) == len(set(r["sector"] for r in z))
            d = np.array([r["delta"] for r in z])
            rng = np.random.default_rng(625743)
            trials = rng.choice(d, size=(30000, len(d))).sum(axis=1)
            row = dict(
                col=c,
                train=train,
                sectors=len(z),
                events=sum(r["n"] for r in z),
                planet=sum(r["planet"] for r in z),
                binary=sum(r["binary"] for r in z),
                delta=d.sum(),
                pos=sum(d > 0),
                without_best=d.sum() - max(d),
                lo=np.quantile(trials, 0.025),
                hi=np.quantile(trials, 0.975),
            )
            if train == "both":
                print({k: round(float(v), 2) for k, v in row.items() if k != "train"})
            summary.append(row)
    write("paircompare.csv", summary)
    write("pairbysector.csv", bysector)
    write("pairstack.csv", stack)


if __name__ == "__main__":
    compare()
