"""HIP 82633 actual earlier full-frame windows at unchanged R32 timing."""

from hipcheck import *


def check(t, y, P=P, E=E, D=D):
    out = []
    for n in np.unique(np.rint((t - E) / P)):
        x = (t - E - n * P) / D
        m = abs(x) < 2.3
        u = x[m]
        v = y[m]
        need = 0.30 * D / np.median(np.diff(t))
        if min(sum(u < -0.85), sum(u > 0.85), sum(abs(u) < 0.35)) < need:
            continue
        A = np.column_stack([u * 0 + 1, u, -np.clip((0.5 - abs(u)) / 0.17, 0, 1)])
        ok = np.ones(len(v), bool)
        for _ in range(3):
            beta = np.linalg.lstsq(A[ok], v[ok], rcond=None)[0]
            r = v - A @ beta
            ok &= abs(r) < 6 * 1.4826 * np.median(abs(r[ok]))
        out.append([n, beta[-1]])
    return np.array(out).reshape(-1, 2)


if __name__ == "__main__":
    for f in sorted(glob.glob("*447536804*llc.fits")):
        s = int(f.split("_s0")[1].split("-")[0])
        a = fits.getdata(f, 1)
        print("sector", s)
        name = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        for field in [name, "SAP_FLUX", name + "_SML", name + "_LAG"]:
            y = a[field].astype(float)
            ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"] + y)
            z = check(a["TIME"][ok], 1e6 * (y[ok] / np.median(y[ok]) - 1))
            if len(z):
                print(field, z[:, 0].astype(int), np.round(z[:, 1], 1))
