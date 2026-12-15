"""End-to-end injections into artificial quarterly samples, without using mission flux."""

from chainscan import read, np, Path, scan, profile, ranges
from chainhold import test, decide, shifts
from beatfetch import path, folder
from chainflux import masks
from chainwings import photometry, measure, summarize, key, write
from tempfile import TemporaryDirectory
import os


def simulated(k, p, e, d, sign):
    rng = np.random.default_rng(879117)
    folder.mkdir(exist_ok=True)
    for q in range(18):
        t = np.arange(120 + 81 * q, 198 + 81 * q, 0.020434)
        t = t[rng.random(len(t)) > 0.04]
        delta = abs((t - e + p / 2) % p - p / 2)
        transit = np.clip((0.62 - delta / d) / 0.24, 0, 1)
        y = rng.normal(0, 530, len(t)) - sign * 350 * transit
        for a, b, h in masks(k):
            y -= 2900 * (abs((t - b + a / 2) % a - a / 2) < h / 2)
        raw = y + rng.normal(0, 210, len(t)) + 600 * np.sin(t / 1.4)
        np.savez_compressed(
            path(k, q), t=t, y=(1e5 + np.array([y, raw]) * 0.1).astype("f4")
        )


def run():
    bands = ranges()
    mark = read("chainpred.csv")[0]
    k = mark["kic"]
    here = Path.cwd()
    outputs = []
    with TemporaryDirectory(dir=here) as tmp:
        temp = Path(tmp)
        for name in ["chainmasks.csv", "beatgrid"]:
            (temp / name).symlink_to(here / name)
        try:
            os.chdir(temp)
            for scale, sign in [(0.00022, 1), (-0.0044, -1)]:
                p = float(mark["pred"]) * (1 + scale)
                e = 154.715
                simulated(k, p, e, 0.14, sign)
                train = profile(k, "train")
                fitted, ev = scan(k, train, bands[k])
                assert len(fitted) == len(bands[k]) * 2
                held = profile(k, "test")
                m, data, windows = test(held, fitted, shifts())
                results = [decide(v, m) for v in data]
                accepted = [v for v in results if v["all_pass"]]
                series = photometry(k, masks(k))
                for q in accepted:
                    probe = summarize(
                        measure(series, q, [v for v in windows if key(v) == key(q)])
                    )
                    print(
                        "fitted sign",
                        q["sign"],
                        "left, center, right ppm",
                        probe["usable"],
                        [
                            round(probe[label + "_pdc"])
                            for label in ["left", "center", "right"]
                        ],
                    )
                    if q["sign"] == sign:
                        for col in ("pdc", "sap"):
                            assert sign * probe["center_" + col] > 200
                    elif sign < 0:
                        for col in ("pdc", "sap"):
                            assert abs(probe["center_" + col]) < 100
                            assert probe["left_" + col] < -200
                    outputs.append(dict(injected=sign, true_p=p, **q, **probe))
                    print(
                        "injected",
                        round(p, 6),
                        "direction",
                        sign,
                        "band",
                        q["band"],
                        "recovered",
                        round(q["period"], 6),
                        q["held_n"],
                        "windows score",
                        round(q["held_score"], 2),
                    )
                winner = next(
                    v
                    for v in results
                    if v["slot"] == 1 and v["sign"] == sign and v["band"] == "wide"
                )
                assert winner["all_pass"] == 1 and abs(winner["period"] / p - 1) < 7e-5
                first = next(
                    v
                    for v in results
                    if v["slot"] == 1 and v["sign"] == sign and v["band"] == "narrow"
                )
                assert first["primary_pass"] == int(abs(scale) < 0.001)
                for col in [
                    "held_score",
                    "held_positive",
                    "held_positive_q",
                    "held_omit",
                ]:
                    fake = {
                        key: val
                        for key, val in winner.items()
                        if key
                        not in (
                            "basic",
                            "primary_ge",
                            "all_ge",
                            "primary_pass",
                            "all_pass",
                        )
                    }
                    fake[col] = 0
                    assert not decide(fake, m)["all_pass"]
        finally:
            os.chdir(here)
    assert any(r["injected"] == -1 and r["sign"] == 1 for r in outputs)
    write("chainmock.csv", outputs)


if __name__ == "__main__":
    run()
