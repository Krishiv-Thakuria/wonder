"""Direct measurement of CM Dra transit windows without binary-phase subtraction."""

from cmextra import filename, fits, load, Path, base, read, np, write
from cmclean import pb, ep, ab, pos, rad, pi
from cmjudge import source, chord
from scipy.stats import median_abs_deviation as mad

leader = next(
    r
    for r in source("cmdra_predictions.csv")
    if (r["way"], r["sign"], r["rank"]) == ("-1", "1", "1")
)
p, e = [float(leader[k]) for k in ["p", "e"]]
ap = ab * (p / pb) ** (2 / 3)


def series(s):
    if s == 15:
        path = Path("hlsp_qlp_tess_ffi_s0015-0000000199574208_tess_v01_llc.fits")
        with fits.open(path) as h:
            a = h[1].data
            ok = a["QUALITY"] == 0
            y = np.column_stack([a[k][ok] for k in ["KSPSAP_FLUX", "SAP_FLUX"]]).astype(
                float
            )
            return a["TIME"][ok].astype(float), (y - 1) * 1.0e6, 30.0
    t, y = load(filename(s))
    return t, y, 2.0


def tracks(t, k, way=-1, period=p, epoch=e):
    return ap * np.sin(2 * pi * (t - epoch) / period) - way * ab * pos(t)[k]


def predicted(s, way=-1, period=p, epoch=e):
    t, y, exp = series(s)
    for n in range(
        int(np.ceil((t[0] - epoch - 0.6) / period)),
        int(np.floor((t[-1] - epoch + 0.6) / period)) + 1,
    ):
        mid = epoch + n * period
        u = mid + np.arange(-0.56, 0.5601, 1 / 14400)
        for k in [0, 1]:
            dx = tracks(u, k, way, period, epoch)
            # Full stellar radius defines the reference shoulders. A grazing
            # pass or a turn can create additional narrow windows.
            hit = abs(dx) < rad[k]
            ix = np.flatnonzero(hit)
            for g in np.split(ix, np.where(np.diff(ix) > 1)[0] + 1):
                if len(g) < 1:
                    continue
                when = (u[g[0]] + u[g[-1]]) / 2
                dur = len(g) / 14400
                yield k, n, when, dur


def measure(t, y, exp, k, n, when, dur, flag=True):
    x = (t - when) * 1440
    width = dur * 1440
    w = max(50.0, width)
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    good = (sep > 0.046 + exp / 2880) & np.isfinite(y).all(1)
    core = abs(x) < width / 2
    ok = good & (abs(x) <= max(2 * w, 130))
    if not (ok & core).any():
        return None
    # Excise both stars' predicted crossings from sidebands.
    off = ok & (abs(x) > 0.61 * width + exp * 0.5)
    for j in range(2):
        off &= abs(tracks(t, j)) > rad[j] * 1.14
    if sum(off) < 4:
        return None
    A = np.column_stack([np.ones(len(t)), x / w])
    original = off.copy()
    for _ in range(3):
        if sum(off) < 4:
            return None
        line = np.linalg.lstsq(A[off], y[off], rcond=None)[0]
        res = y - A @ line
        sig = mad(res[off], scale="normal", axis=0)
        use = (abs(res) < np.maximum(320.0, sig) * 4).all(1)
        off = original & use
    left = (off & (x < 0)).sum()
    right = (off & (x > 0)).sum()
    if sum(off) < 4:
        return None
    H = ok & core
    M = np.mean(A[H], axis=0)
    factor = (1 / sum(H) + M @ np.linalg.pinv(A[off].T @ A[off]) @ M) ** 0.5
    dep = -np.mean(res[H], 0)
    err = sig * factor
    return (
        dict(
            star=k + 1,
            cycle=n,
            center=when,
            minutes=width,
            n=sum(H),
            left=left,
            right=right,
            coverage=sum(H) * exp / width,
            pdc=dep[0],
            sap=dep[1],
            pdc_err=err[0],
            sap_err=err[1],
        ),
        x[ok],
        res[ok],
        H[ok],
        off[ok],
    )


def run():
    out = []
    data = []
    for s in sorted(
        [int(v["sector"]) for v in read(base / "cmdra_files.csv") if v["set"] != "omit"]
        + [15, 86]
    ):
        phase = "extra" if s in (15, 86) else ("search" if s < 76 else "test")
        t, y, exp = series(s)
        for k, n, c, d in predicted(s):
            r = measure(t, y, exp, k, n, c, d)
            if r is None:
                continue
            a, x, res, inside, off = r
            out.append(dict(sector=s, phase=phase, **a))
            for u, z, b, h in zip(x, res, inside, off):
                data.append(
                    dict(
                        sector=s,
                        phase=phase,
                        star=k + 1,
                        cycle=n,
                        center=c,
                        minutes=d * 1440,
                        offset=u,
                        in_window=int(b),
                        ref=int(h),
                        pdc=z[0],
                        sap=z[1],
                    )
                )
    write("cmwindow.csv", out)
    write("cmresid.csv", data)
    for phase in ["extra", "search", "test"]:
        a = [v for v in out if v["phase"] == phase]
        print(phase, len(a), sum(min(v["pdc"], v["sap"]) > 0 for v in a))
        for v in a:
            print(
                v["sector"],
                v["cycle"],
                v["star"],
                round(v["minutes"]),
                v["n"],
                v["left"],
                v["right"],
                round(v["pdc"]),
                round(v["sap"]),
                round(v["sap_err"]),
            )


if __name__ == "__main__":
    run()
