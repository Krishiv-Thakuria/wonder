"""Locate four broad fast-survey clocks in the corresponding two-minute images."""

from emberbridge import read, write, base, np
from neighbors1438 import tic
import json, io, hashlib, time, requests, sys
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS

targets = [52104043, 61965938, 389926045, 194436160]


def fetch(info):
    name = info["file"].split("-a_fast")[0] + "-s_tp.fits"
    sec, k = name.split("-")[1:3]
    path = "/".join(k[i : i + 4] for i in range(0, 16, 4))
    time.sleep(5)
    r = requests.get(
        f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{path}/{name}",
        timeout=200,
    )
    r.raise_for_status()
    sha = hashlib.sha256(r.content).hexdigest()
    with fits.open(io.BytesIO(r.content)) as h:
        assert int(h[0].header["TICID"]) == int(k)
        d = h[1].data
        use = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
        t = d["TIME"][use].astype(float)
        y = np.nan_to_num(d["FLUX"][use].astype(float))
        ap = (h[2].data & 2) != 0
        w = WCS(h[2].header)
    return name, sha, t, y, ap, w


def field(k, w, t):
    tag = "where" + str(k)
    f = Path("cone" + tag + ".json")
    if not f.exists():
        v = next(r for r in read(base / "emberstars.csv") if int(r["tic"]) == k)
        tic(k, float(v["ra"]), float(v["dec"]), 0.01, tag)
    out = []
    dt = (np.mean(t) + 2457000 - 2451545) / 365.25
    for r in json.loads(f.read_text())["data"]:
        if r["Tmag"] is None or r["Tmag"] > 17.8:
            continue
        ra = r["ra"] + (r["pmRA"] or 0) * dt / 3.6e6 / np.cos(np.deg2rad(r["dec"]))
        dec = r["dec"] + (r["pmDEC"] or 0) * dt / 3.6e6
        x, y = w.world_to_pixel_values(ra, dec)
        out.append(
            dict(
                field=k,
                tic=r["ID"],
                tmag=r["Tmag"],
                gaia=r.get("GAIA"),
                ra=ra,
                dec=dec,
                x=float(x),
                y=float(y),
            )
        )
    return out


def run(k, info):
    p, e = [float(info[x]) for x in ["period", "epoch"]]
    filename, sha, t, y, ap, w = fetch(info)
    stars = field(k, w, t)
    xy = np.array([[r["x"], r["y"]] for r in stars])
    idx = next(i for i, r in enumerate(stars) if int(r["tic"]) == k)
    yy, xx = np.indices(ap.shape)
    coords = np.stack([xx, yy], axis=-1)
    results = []
    pixels = []
    curve = []
    u = (t - e) / p
    phase = np.rint(u * 80).astype(int) % 80
    flux = y[:, ap].sum(1)
    for j in range(80):
        v = flux[phase == j]
        curve.append(
            dict(tic=k, phase=j / 80, n=len(v), median=np.median(v), scatter=np.std(v))
        )
    for which in [0] if k == 52104043 else [0, 1]:
        half = which * 0.5
        off = 0.50 if k == 52104043 else 0.25
        # Compare three windows, within +/-0.055 cycles of each phase center.
        data = []
        for n in range(round(u.min()), round(u.max()) + 1):
            s = u - n - half
            low = y[abs(s) < 0.055]
            pre = y[abs(s + off) < 0.055]
            post = y[abs(s - off) < 0.055]
            if min(map(len, [low, pre, post])) < 0.07 * p * 720:
                continue
            data.append(
                0.5 * (np.median(pre, 0) + np.median(post, 0)) - np.median(low, 0)
            )
        data = np.array(data)
        assert len(data) >= 5
        z = np.median(data, 0)
        for i, j in np.ndindex(ap.shape):
            pixels.append(
                dict(
                    field=k,
                    which=which,
                    row=i,
                    col=j,
                    ap=int(ap[i, j]),
                    diff=z[i, j],
                    ref=np.median(y[:, i, j]),
                )
            )
        rng = np.random.default_rng(921)
        boot = np.array(
            [
                np.median(data[rng.integers(len(data), size=len(data))], 0)
                for _ in range(300)
            ]
        )
        for radius in [1.9, 2.6, 3.3]:
            within = np.linalg.norm(coords - xy[idx], axis=2) < radius

            def center(d):
                return d[:, within] @ coords[within] / d[:, within].sum(1)[:, None]

            x = center(z[None])[0]
            err = center(boot).std(0)
            dist = np.linalg.norm(x - xy, axis=1)
            q = dist.argmin()
            results.append(
                dict(
                    field=k,
                    file=filename,
                    sha=sha,
                    p=p,
                    e=e,
                    which=which,
                    n=len(data),
                    radius=radius,
                    x=x[0],
                    y=x[1],
                    sx=err[0],
                    sy=err[1],
                    wd=dist[idx],
                    nearest=stars[q]["tic"],
                    dist=dist[q],
                    aperture=np.median(data[:, ap].sum(1)),
                    fraction=np.median(data[:, ap].sum(1)) / np.median(flux),
                )
            )
            print(
                k,
                which,
                radius,
                len(data),
                stars[q]["tic"],
                np.round([dist[idx], dist[q], *err], 3),
                flush=True,
            )
    for name, records in zip(
        ["stars", "pix", "curve", "fit"], [stars, pixels, curve, results]
    ):
        write(f"whereparts/{k}_{name}.csv", records)


def main():
    Path("whereparts").mkdir(exist_ok=True)
    f = Path("emberwhereinput.csv")
    if not f.exists():
        write(f, [v for v in read("emberpeek_medium.csv") if int(v["tic"]) in targets])
    inputs = read(f)
    for k in targets:
        if not Path(f"whereparts/{k}_fit.csv").exists():
            try:
                run(k, next(v for v in inputs if int(v["tic"]) == k))
            except requests.RequestException as ex:
                print("retry", k, str(ex)[:130], flush=True)
    for name in ["stars", "pix", "curve", "fit"]:
        write(
            f"emberwhere{name}.csv",
            [r for k in targets for r in read(f"whereparts/{k}_{name}.csv")],
        )


if __name__ == "__main__":
    main()
