"""Synthetic independent observations at unfamiliar dates, without any archive access."""

from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np
import tesspredict as m
import compact109


def check():
    rng = np.random.default_rng(715345)
    p, e = 7.6312384, 141.357
    filenames = []
    with TemporaryDirectory(dir=".") as folder:
        old = compact109.cache
        compact109.cache = Path(folder)
        try:
            for sector, start in [
                (51, 2700.0),
                (53, 2754.0),
                (85, 3638.0),
                (92, 3827.0),
            ]:
                name = f"fake-s{sector:04d}-simulated"
                filenames.append(name)
                t = np.arange(start, start + 26.0, 1 / 720)
                t = t[(t < start + 12.5) | (t > start + 13.4)]
                t = t[rng.uniform(size=len(t)) > 0.06]
                dt = (t - e + p / 2) % p - p / 2
                effect = 460.0 * np.clip((0.0575 - abs(dt)) / 0.018, 0, 1)
                y = (
                    800.0 * np.sin(t * 2 * np.pi / 14)
                    + rng.normal(size=len(t)) * 480.0
                    - effect
                )
                y = np.column_stack(
                    (
                        y,
                        y
                        + 1300.0 * np.sin(t * 2 * np.pi / 9.0)
                        + rng.normal(size=len(t)) * 40.0,
                    )
                )
                np.savez(Path(folder) / (name + ".npz"), t=t, y=y)
            pred = [
                dict(
                    epic="fake",
                    tic="none",
                    sign=s,
                    rank=1,
                    period=7.631227758629107,
                    epoch=141.35416666666666,
                    width=0.09375,
                )
                for s in (1, -1)
            ]
            out, events, controls = m.fold(
                dict(tess=" ".join(filenames), masks="3.3824,3000.,2.4"), pred
            )
            assert controls.shape == (2, m.trials)
            maxima = np.array([controls, controls])
            for r in out:
                m.classify(r, maxima)
                use = [v for v in events if v["sign"] == r["sign"]]
                n = len(use)
                assert n == r["cycles_tess"] and n > 4
                raw = np.array([[v["corrected_z"], v["raw_z"]] for v in use])
                np.testing.assert_allclose(
                    (raw.sum(axis=0) / np.sqrt(n)).min(), r["lower"]
                )
                np.testing.assert_allclose(
                    ((raw.sum(axis=0) - raw.max(axis=0)) / np.sqrt(n - 1)).min(),
                    r["drop"],
                )
                print(
                    "sign",
                    r["sign"],
                    "windows",
                    n,
                    "score",
                    round(r["lower"], 2),
                    "drop",
                    round(r["drop"], 2),
                    "exceed",
                    r["first_exceed"],
                )
            assert out[0]["primary_pass"] == 1 and out[1]["primary_pass"] == 0
            # Avoid counting a rare spike that fails one product after removing one event.
            bad = dict(out[0], drop=1.99)
            m.classify(bad, maxima)
            assert bad["primary_pass"] == 0 and bad["wide_pass"] == 0
        finally:
            compact109.cache = old


if __name__ == "__main__":
    check()
