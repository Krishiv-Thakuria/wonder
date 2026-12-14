"""Compare standard long-cadence light curves using the same inclusion thresholds."""

from pixel108 import np, glob, fits, test, P, E, D


def curves(key):
    for f in sorted(glob.glob("kplr009573539-*_llc.fits")):
        a = fits.getdata(f, 1)
        t, y = a["TIME"], a[key].astype(float)
        ok = (a["SAP_QUALITY"] == 0) & np.isfinite(t + y)
        ok &= (
            abs((t - 129.09371 + 10.04556377 / 2) % 10.04556377 - 10.04556377 / 2)
            > 0.135
        )
        if sum(ok) > 0:
            yield t[ok], np.repeat(y[ok, None], 2, axis=1), np.array([True, False])


for key in ["SAP_FLUX", "PDCSAP_FLUX"]:
    data = list(curves(key))
    assert len(data) == 18
    for deg in [1, 2]:
        q = test(data, deg=deg)
        z = q[~np.isin(q[:, 0], [0, 4]), 2]
        print(
            key,
            deg,
            len(z),
            z.round(1),
            np.round([z.mean(), z.std(ddof=1) / np.sqrt(len(z))], 1),
        )
