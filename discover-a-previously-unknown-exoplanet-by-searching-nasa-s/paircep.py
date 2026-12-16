"""Transfer a light curve observed by OGLE to the TIC 30313682 TESS aperture."""

from pair303 import np, raw, systems, write, param, prepare, compare, model, Path, csv
from pairwaves import sinus
import requests, time, hashlib
from astropy.coordinates import SkyCoord

site = "https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/cep/"
name = "OGLE-LMC-CEP-0451"


def get():
    info = []
    files = []
    for src, filename in [
        ("ident.dat", "ident.dat"),
        ("cepF.dat", "cepF.dat"),
        ("phot/I/" + name + ".dat", "0451.dat"),
    ]:
        f = Path("ogle303_" + filename)
        if not f.exists():
            time.sleep(3)
            r = requests.get(site + src, timeout=100)
            r.raise_for_status()
            assert len(r.content) < 5000000 and not r.content.startswith(b"<")
            f.write_bytes(r.content)
        info.append(
            dict(url=site + src, sha=hashlib.sha256(f.read_bytes()).hexdigest())
        )
        files.append(f)
    write("paircepsources.csv", info)
    tag = next(
        v.split() for v in files[0].read_text().splitlines() if v.startswith(name)
    )
    tab = next(
        v.split() for v in files[1].read_text().splitlines() if v.startswith(name)
    )
    target = SkyCoord("04:56:45.77 -66:53:27.4", unit=("hourangle", "deg"))
    other = SkyCoord(tag[2], tag[3], unit=("hourangle", "deg"))
    p = float(tab[3])
    epoch = float(tab[5]) - (2457000 - 2450000)
    print(
        "offset",
        target.separation(other).arcsec,
        "period",
        p,
        "epoch",
        epoch,
        flush=True,
    )
    x, m, err = np.loadtxt(files[-1]).T
    use = (err > 0) & (err < 0.04) & (abs(m - np.median(m)) < 0.7)
    print(len(x), sum(use))

    def basis(t):
        return np.column_stack(
            [np.ones(len(t))] + [sinus(t - epoch, k / p) for k in range(1, 7)]
        )

    # Use the two time bases as printed apart from the Julian date offsets.
    # Ignore sub-minute to minute-scale heliocentric and time system corrections.
    h = basis(x[use] - (2457000 - 2450000))
    y = 10 ** (-0.4 * (m[use] - np.median(m[use])))
    coef = np.linalg.lstsq(h, y, rcond=None)[0]

    def predict(t):
        return basis(t) @ coef / coef[0] - 1.0

    return predict, p, epoch


def run():
    tic = "30313682"
    predict, period, epoch = get()
    stars, allrows, _ = param(6)
    clocks = [r for r in allrows if r["tic"] == tic and r["kind"] == "fixed"]
    g = stars[tic]
    v = next(r for r in systems(6) if r["tic"] == tic)
    avoid = [
        r
        for r in clocks
        if int(r["rank"]) <= 2
        or min(abs(float(r["p"]) - p) for p in (26, 28, 35.5, 40)) < 0.5
    ]
    rows = []
    parts = []
    obs = raw(v, "test")
    for mode, series in [("train", raw(v, "train")), ("test", obs)]:
        for s, t, y in series:
            k = abs(((t - g["ep"]) / g["pb"] + 0.25) % 0.5 - 0.25) > 0.067
            k &= (abs(y - np.median(y[k], axis=0)) < 18000).all(1)
            for r in avoid:
                p, e = float(r["p"]), float(r["e"])
                k &= abs((t - e + 0.5 * p) % p - 0.5 * p) > 0.4
            x = t[k]
            f = predict(x)
            extra = [
                np.maximum(
                    0,
                    1
                    - abs(
                        x[:, None]
                        - np.arange(np.floor(x.min()), np.ceil(x.max()) + 2, 2)
                    )
                    / 2,
                )
            ]
            X = np.column_stack([sinus(x, i / g["pb"]) for i in range(1, 6)] + extra)
            X = X[:, np.linalg.norm(X, axis=0) > 1.0]
            data = np.column_stack([f, y[k]])
            z = data - X @ np.linalg.lstsq(X, data, rcond=0.001)[0]
            att = z[:, 0] @ z[:, 1:] / (z[:, 0] @ z[:, 0])
            rows.append(dict(mode=mode, sector=s, n=len(x), pdc=att[0], sap=att[1]))
            phase = np.rint((x - epoch) / period * 50).astype(int) % 50
            cleaned = (
                y[k] - X @ np.linalg.lstsq(X, y[k] - att * f[:, None], rcond=0.001)[0]
            )
            for i in np.unique(phase):
                a = phase == i
                parts.append(
                    dict(
                        mode=mode,
                        sector=s,
                        phase=i / 50,
                        n=sum(a),
                        predicted=f[a].mean(),
                        pdc=cleaned[a, 0].mean(),
                        sap=cleaned[a, 1].mean(),
                    )
                )
    write("paircepscale.csv", rows)
    write("paircepphase.csv", parts)
    scale = np.array(
        [
            np.median([r[f] for r in rows if r["mode"] == "train"])
            for f in ["pdc", "sap"]
        ]
    )
    print("training scale", scale, flush=True)
    for mode in ["train", "test"]:
        u = [r for r in parts if r["mode"] == mode]
        folded = np.array(
            [
                [
                    np.median([r[f] for r in u if r["phase"] == i / 50])
                    for f in ["predicted", "pdc", "sap"]
                ]
                for i in range(50)
            ]
        )
        print(
            mode,
            np.corrcoef(folded.T)[0],
            np.array([[r["pdc"], r["sap"]] for r in rows if r["mode"] == mode]).min(0),
        )
    out = []
    held = list(csv.DictReader(Path("pairheld6.csv").open()))
    for method in ["train", "sector"]:
        seq = []
        for s, t, y in obs:
            if method == "train":
                amp = scale
            else:
                a = next(r for r in rows if r["sector"] == s)
                amp = np.array([a["pdc"], a["sap"]])
            seq.append((s, t, y - amp * predict(t)[:, None]))
        fresh, _ = prepare(v, g, seq)
        for r in clocks:
            prev = next(
                u
                for u in held
                if all(r[k] == u[k] for k in ["tic", "kind", "rank", "sign"])
            )
            score, _, _ = compare(fresh, model(g, "fixed"), r, None)
            rec = dict(
                method=method,
                sign=r["sign"],
                rank=r["rank"],
                period=r["p"],
                cycles=float(r["p"]) / period,
                passing=prev["passed"],
                before=prev["score"],
                after=score["score"],
            )
            out.append(rec)
            if rec["passing"] == "1" or (r["sign"] == "1" and float(prev["score"]) > 6):
                print(
                    method,
                    r["sign"],
                    r["rank"],
                    round(float(rec["before"]), 2),
                    round(rec["after"], 2),
                    round(rec["cycles"], 5),
                )
    write("paircep.csv", out)


if __name__ == "__main__":
    run()
