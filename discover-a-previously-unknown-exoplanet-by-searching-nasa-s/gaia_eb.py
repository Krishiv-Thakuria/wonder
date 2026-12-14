"""Cross-check positions, periods and eclipse phases on the Gaia DR3 binary list."""

from pathlib import Path
import requests, numpy as np, time, csv, io
from rapid import trial, series


def region(x, y):
    r = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params={
            "-source": "I/358/veb",
            "-c": f"{x} {y}",
            "-c.rs": 150,
            "-out.max": 200,
        },
        timeout=60,
    )
    r.raise_for_status()
    if "Error=" in r.text or "#Column" not in r.text:
        raise ValueError("incomplete catalog response")
    rows = csv.DictReader(
        [l for l in r.text.splitlines() if l and not l.startswith("#")], delimiter="\t"
    )
    return [v for v in rows if v["Source"].strip().isdigit()]


if __name__ == "__main__":
    for name, x, y, period in [
        ("rapid", 207.453977, -63.504977, 0.738573),
        ("hip", 253.376837, -63.235108, 8.028271186),
        ("toi", 35.988173, -34.109948, 9.99498949),
    ]:
        rows = region(x, y)
        for r in rows:
            per = 1 / float(r["Freq"])
            print(name, r["Source"], per, per / period)
            if r["Source"].strip() != "5864390161763043200":
                continue
            print(list(r)[-2:])
            dx = (float(list(r.values())[-2]) - x) * 3600 * np.cos(np.deg2rad(y))
            dy = (float(list(r.values())[-1]) - y) * 3600
            print("east north arcsec", dx, dy, "half period", per / 2)
            for j in [1, 2]:
                epoch = (
                    float(r["TimeRef"]) - 1802.5 + per * float(r["PhaseGauss" + str(j)])
                )
                print(
                    "nearest predicted eclipse offset minutes",
                    ((epoch - 4046.24 + per / 4) % (per / 2) - per / 4) * 1440,
                )
            # Compare published two-Gaussian phase model against TESS with only a free scale and level.
            for sector, t, flux in series():
                phase = (t - float(r["TimeRef"]) + 1802.5) / per
                mag = np.zeros(len(t))
                for j in ["1", "2"]:
                    dt = (phase - float(r["PhaseGauss" + j]) + 0.5) % 1 - 0.5
                    mag += float(r["DepthGauss" + j]) * np.exp(
                        -0.5 * (dt / float(r["sigPhaseGauss" + j])) ** 2
                    )
                loss = 1 - 10 ** (-0.4 * mag)
                i = abs(flux) < 1500
                print(
                    "sector, fitted flux contribution ppm",
                    sector,
                    round(-np.polyfit(loss[i], flux[i], 1)[0], 1),
                )
        print(name, len(rows), "binaries")
        time.sleep(1)
