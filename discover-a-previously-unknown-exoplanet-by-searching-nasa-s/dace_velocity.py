"""Compare DACE HARPS standard and telluric-corrected reductions."""

import numpy as np, requests, json
from pathlib import Path
from astropy.timeseries import LombScargle


def read():
    path = Path("gjparsed.json")
    if not path.exists():
        url = "https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/HD17970/timeseries/radial-velocities"
        r = requests.get(
            url,
            headers={"Accept": "application/json"},
            params={"limit": 10000, "filters": "{}", "sort": "{}"},
            timeout=60,
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    d = {
        p["variableName"]: next(
            (np.array(v) for k, v in p.items() if k.endswith("Values") and v), []
        )
        for p in json.loads(path.read_text())["parameters"]
    }
    data = []
    for label in ["POSTDRS_A", "POSTDRS_TELL_CORR_A"]:
        k = (d["source_product_file_ext"] == label) & d["drs_qc"]
        x = np.array(
            [
                d[key][k].astype(float)
                for key in "rjd rv rv_err cal_berv ccf_bispan ccf_fwhm ccf_contrast spectro_rhk spectro_halpha".split()
            ]
        )
        data.append(x[:, x[0].argsort()])
    assert np.allclose(data[0][0], data[1][0], rtol=0, atol=1e-5)
    return data


def analyze(a):
    t, y, err, berv, bis, fwhm, contrast, rhk, ha = a
    e = np.hypot(err, 1.25)

    def basis(z):
        return np.column_stack([np.sin(z), np.cos(z)])

    base = np.column_stack([np.ones(len(t)), t > 57174, (t - t.mean()) / 1000])

    def fit(mat, y=y):
        h = np.linalg.lstsq(mat / e[:, None], y / e, rcond=None)[0]
        return h, np.sum(((y - mat @ h) / e) ** 2)

    for label, extra in [
        ("plain", []),
        ("berv", [berv, berv**2]),
        ("activity", [bis, fwhm, contrast, rhk, ha]),
        ("annual", [basis(2 * np.pi * j * t / 365.25) for j in range(1, 6)]),
    ]:
        mat = np.column_stack([base, *extra])
        h, chi = fit(mat)
        ls = LombScargle(t, y - mat @ h, e)
        f, power = ls.autopower(
            minimum_frequency=1 / 300, maximum_frequency=1 / 2, samples_per_peak=10
        )
        print(label, "highest", round(1 / f[power.argmax()], 4), "fixed fits", end=" ")
        for p in [72.3, 40.57]:
            full = np.column_stack([mat, basis(2 * np.pi * t / p)])
            v, c = fit(full)
            print(np.round([np.linalg.norm(v[-2:]), chi - c], 2), end=" ")
        print()
    for vals in [y, bis, fwhm, contrast, rhk, ha]:
        v, c = fit(base, vals)
        _, z = fit(np.column_stack([base, basis(2 * np.pi * t / 72.30)]), vals)
        print(round(1 - z / c, 3), end=" ")
    print()


if __name__ == "__main__":
    a, b = read()
    for z in [a, b]:
        print("epochs", len(z[0]))
        analyze(z)
    diff = a[1] - b[1]
    print("standard minus telluric correction scatter", diff.std())
