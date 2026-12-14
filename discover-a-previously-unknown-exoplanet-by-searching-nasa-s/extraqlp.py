"""Use the first retained trial of the indicated kind and evaluate unseen QLP dates."""

from joint_qlp import Path, csv, base, np, fits, check, write


def run():
    out = []
    for k, file in [
        ("121714456", "triples480.csv"),
        ("139328314", "triples480.csv"),
        ("449113075", "vetted480.csv"),
        ("339547085", "checks480.csv"),
    ]:
        r = next(
            r
            for r in csv.DictReader(open(base / file))
            if r["tic"] == k and float(r.get("sign", 1)) == 1
        )
        p, e, d = (
            float(r.get("period", r.get("p"))),
            float(r["epoch"]),
            float(r.get("width", r.get("duration"))),
        )
        prior = {
            int(f.split("-")[1][1:])
            for f in (base / "oldfiles.txt").read_text().splitlines()
            if int(f.split("-")[2]) == int(k)
        }
        for f in sorted(Path(".").glob("*0" + k + "*llc.fits")):
            s = fits.getheader(f)["SECTOR"]
            if s in prior:
                continue
            a = fits.getdata(f, 1)
            for key in [
                "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
                "SAP_FLUX",
            ]:
                t = a["TIME"]
                y = a[key].astype(float)
                ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
                if sum(ok) < 100:
                    continue
                for n, z in check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, d):
                    out.append(dict(tic=k, sector=s, cycle=int(n), col=key, depth=z))
    if out:
        write("extraqlp.csv", out)


def summary():
    a = [r for f in ["qlp480.csv", "extraqlp.csv"] for r in csv.DictReader(open(f))]
    for k in sorted({v["tic"] for v in a}):
        for raw in [True, False]:
            x = [
                float(v["depth"])
                for v in a
                if v["tic"] == k and (v["col"] == "SAP_FLUX") == raw
            ]
            print(k, raw, len(x), sum(y > 0 for y in x), round(np.mean(x), 1))


if __name__ == "__main__":
    run()
    summary()
