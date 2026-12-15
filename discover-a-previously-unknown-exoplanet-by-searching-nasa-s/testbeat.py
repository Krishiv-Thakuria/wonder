"""End-to-end injection in a new local sandbox using the same executable and files."""

from pathlib import Path
import os, shutil, tempfile
from beatsweep import np, scan_one
from beatfetch import path, folder
from beatlist import write
from beathold import one
from beatprofile import known


def simulate():
    host = "12345"
    # A short timing cycle with large deviations relative to the transit duration.
    p = 7.168
    epoch = 103.21
    d = 0.14
    phase = 0.58
    cycle = 289.8
    write(
        "beatphases.csv",
        [
            dict(
                kic=host,
                anchor="A",
                mean_p=4.8,
                expected=100,
                half=0.23,
                cycle=cycle,
                phase=phase,
            )
        ],
    )
    write("beatmasks.csv", [dict(kic=host, name="A", p=4.81, t=101, half=0.23)])
    write(
        "beatscan.csv", [dict(kic=host, which="outer", j=3, side=1, lo=7.163, hi=7.173)]
    )
    folder.mkdir()
    rng = np.random.default_rng(74501)
    for q in range(18):
        t = np.arange(104 + 81 * q, 180 + 81 * q, 0.02043)
        u = epoch + np.arange(-1, 211) * p
        loc = u - d * 1.5 * np.sin((u - 800) * 2 * np.pi / cycle + phase)
        occ = abs(t - loc[np.rint((t - epoch) / p).astype(int) + 1]) < d / 2
        anchor = abs((t - 100 + 2.4) % 4.8 - 2.4) < 0.08
        y = 1 + rng.normal(0, 0.00018, len(t)) - 0.00028 * occ - 0.004 * anchor
        flux = np.array([y, y + np.sin(t / 9) * 0.002])
        np.savez(path(host, q), t=t, y=flux)
    assert known(host)[2] == [(4.8, 100.0, 0.23)]
    selection = scan_one(host)
    top = selection[0]
    assert top["mode"] == 1.5 and top["sign"] == 1 and abs(top["period"] - p) < 0.00035
    a, e, s = one(host, selection)
    assert len(a) == 2 and a[0]["own"] == 0 and a[0]["weak"] > 12 and a[0]["nq"] == 6
    assert all(x["q"] % 3 == 1 for x in e)
    print(
        "recovered",
        top["period"],
        top["mode"],
        "durations",
        a[0]["valid"],
        "reserved windows",
        float(a[0]["weak"]),
    )


if __name__ == "__main__":
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory(dir=cwd) as name:
        shutil.copy("beatgrid", name)
        os.chdir(name)
        try:
            simulate()
        finally:
            os.chdir(cwd)
