"""Test transit windows at the same spacecraft times in comparison stars."""

from earlier_test import frozen, Path, np, base, csv
from astropy.io import fits
from hipqlp import check
from measure import write


def load(name, masks):
    with fits.open(name) as h:
        a = h[1].data
        t = a["TIME"].astype(float)
        u = t - a["TIMECORR"].astype(float)
        y = a["PDCSAP_FLUX"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(u + y)
        for mask in masks.split("|"):
            period, epoch, hours = map(float, mask.split(","))
            ok &= abs((t - (epoch - 2457000) + period / 2) % period - period / 2) > max(
                0.06, 0.9 * hours / 24
            )
        hdr = h[0].header
        return (
            hdr["CAMERA"],
            hdr["CCD"],
            t[ok],
            u[ok],
            1e6 * (y[ok] / np.median(y[ok]) - 1),
        )


def measurements(k, n=32):
    trial = frozen(k)
    p, e, d = [float(trial[z]) for z in ["period", "epoch", "width"]]
    masks = {}
    targets = {}
    for l in (base / "additional.tsv").read_text().splitlines()[:n]:
        star, mask, names = l.split()
        masks[star] = mask
        targets[star] = {int(f.split("-")[1][1:]): f for f in names.split(",")}
    events = []
    for s, name in targets[k].items():
        camera, ccd, t, u, y = load(name, masks[k])
        times = []
        for j in np.unique(np.rint((t - e) / p)):
            mid = e + p * j
            if min(abs(t - mid)) > 0.04:
                continue
            center = np.interp(mid, t, u)
            times.append((j, center))
        curves = []
        if not times:
            continue
        for star, files in targets.items():
            if s not in files:
                continue
            cam, det, _, x, v = load(files[s], masks[star])
            curves.append((star, cam, det, x, v))
        for j, center in times:
            ref = []
            for star, cam, det, x, v in curves:
                # Only the predicted event, excluding other cycles in this sector.
                ok = abs(x - center) < 2.35 * d
                if ok.sum() < 100:
                    continue
                q = check(x[ok], v[ok], 100, center, d)
                if not q.size:
                    continue
                ref.append((star, cam, det, q[0, 1]))
            if not any(r[0] == k for r in ref):
                continue
            dep = next(r[3] for r in ref if r[0] == k)
            others = [r[3] for r in ref if r[0] != k]
            same = [r[3] for r in ref if r[0] != k and r[1] == camera]
            if len(others) < 5:
                continue
            events.append(
                dict(
                    tic=k,
                    sector=s,
                    cycle=j,
                    depth=dep,
                    n=len(others),
                    median=np.median(others),
                    positive=sum(z > 0 for z in others),
                    camera_n=len(same),
                    camera_median=np.median(same) if same else np.nan,
                )
            )
    return events


if __name__ == "__main__":
    rows = []
    for k in ["229455001", "441739020", "219857012", "236817690"]:
        z = measurements(k)
        rows += z
        print(k, len(z), flush=True)
        for key in ["depth", "median", "camera_median"]:
            a = np.array([q[key] for q in z])
            print(
                key,
                round(np.nanmean(a), 2),
                sum(a > 0),
                np.isfinite(a).sum(),
                flush=True,
            )
    write("aligned.csv", rows)
