"""Explicit clock and ephemeris inputs to a Parkes timing reconstruction.
Optional dependency for raw reconstruction only: pint-pulsar==1.1.8.
"""

import os
import sys
import time
from decimal import Decimal as D
from decimal import localcontext
from hashlib import sha256
from io import StringIO
from pathlib import Path

import numpy as np
import requests
from astropy import units as u
from astropy.time import Time

from parkvisits import visits

data = "https://raw.githubusercontent.com/danielreardon/PPTA-DR3/fdbe6eb1c86d4c6cf2f1f518711e44ad1a9fd3fa/analysis_codes/data/all/J1909-3744."
clocks = "https://raw.githubusercontent.com/ipta/pulsar-clock-corrections/4ce03616a02136a5e519c900c7bb8a2cdba66331/T2runtime/clock/"
files = {
    "parkes.tim": (
        data + "tim",
        "f31986c9217d0326b0a0ac034a51162fdc18e322c1261c874a78d124c973cc11",
    ),
    "parkes.par": (
        data + "par",
        "00eabe71929ff387bd08ee1395e7c6459f41f0c161d6bf62222b36d2df8df4bd",
    ),
    "de436.bsp": (
        "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de436.bsp",
        "95ece6c517c57793583744f643facd53b58d6159eff2df335dc3386c59780085",
    ),
    "pks2gps.clk": (
        clocks + "pks2gps.clk",
        "1d553cbc5aff187037f21dbc233f60535c6cbe65438b8d08a0e0802623c5d891",
    ),
    "gps2utc.clk": (
        clocks + "gps2utc.clk",
        "6521e6d8b94c94b28cfad8ff9a611ff5a3373e0c6440b71f5ac40b09b5b9ff3a",
    ),
    "tai2tt_bipm2020.clk": (
        clocks + "tai2tt_bipm2020.clk",
        "5b77068b5fd5407c7349227e27a73400357ba60902659045866ea6cd5023be49",
    ),
}


def download():
    for name, (url, h) in files.items():
        f = Path(name)
        if f.exists():
            assert sha256(f.read_bytes()).hexdigest() == h
            continue
        time.sleep(3)
        r = requests.get(url, timeout=240)
        r.raise_for_status()
        assert sha256(r.content).hexdigest() == h
        f.write_bytes(r.content)
    os.environ["PINT_CLOCK_OVERRIDE"] = str(Path.cwd())


def inputs():
    from pint.models import get_model

    flags, params = [], []
    for line in Path("parkes.par").read_text().splitlines():
        if line.startswith("JUMP "):
            _, key, val, amp, free = line.split()
            label = f"-jn{len(flags)}"
            flags.append((key, val, label))
            params.append(f"JUMP {label} 1 {amp} {free}")
        else:
            params.append(line)
    m = get_model(
        StringIO("\n".join(params) + "\nUNITS TCB\n"), allow_tcb=True, allow_T2=True
    )
    data = ["FORMAT 1"]
    for i, line in enumerate(Path("parkes.tim").read_text().splitlines()[2:]):
        fields = line.split()
        f, t, s, site = fields[1:5]
        assert site == "pks" and 0 < float(s) < 5000 and 53000 < float(t) < 59700
        attr = set(zip(fields[5:], fields[6:]))
        text = " ".join(tag + " 1" for k, v, tag in flags if (k, v) in attr)
        data.append(f"toa{i} {f} {t} {s} pks {text}")
    return m, StringIO("\n".join(data) + "\n")


def correct(t, m):
    delay = m.delay(t)
    spin = m.components["Spindown"]
    approximate = spin.spindown_phase(t, delay).value
    time = Time(t.table["tdb"], scale="tdb")
    origin = m.PEPOCH.quantity.tdb
    with localcontext() as ctx:
        ctx.prec = 40
        f0, f1 = D(float(m.F0.value)), D(float(m.F1.value))
        x, y = D(float(origin.jd1)), D(float(origin.jd2))
        corr = []
        for a, b, d, s in zip(time.jd1, time.jd2, delay.to_value(u.s), approximate):
            dt = ((D(float(a)) - x) + (D(float(b)) - y)) * 86400 - D(float(d))
            phase = dt * (f0 + dt * f1 / 2)
            corr.append(float((phase - D(float(s))) / f0) * 1e6)
    return np.array(corr)


def run():
    download()
    from loguru import logger
    from pint.residuals import Residuals
    from pint.solar_system_ephemerides import load_kernel
    from pint.toa import get_TOAs

    logger.remove()
    logger.add(sys.stderr, level="WARNING")
    m, lines = inputs()
    load_kernel("de436", path=str(Path("de436.bsp").resolve()))
    t = get_TOAs(
        lines, model=m, usepickle=False, bipm_version="BIPM2020", include_bipm=True
    )
    assert len(t) == 9644 and m.BINARY.value == "ELL1"
    r = Residuals(t, m, track_mode="nearest")
    y = r.time_resids.to_value(u.us)
    matrix = m.designmatrix(t)[0]
    result = dict(
        y=y,
        sig=t.get_errors().to_value(u.us),
        t=t.get_mjds().value,
        f=t.get_freqs().value,
        X=matrix,
    )
    change = correct(t, m)
    print("Spin correction standard deviation (us)", change.std())
    visits(result, change)


if __name__ == "__main__":
    run()
