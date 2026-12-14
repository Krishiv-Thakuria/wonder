"""QLP at separate dates for three early-ranked survey fields."""

from extended import eligible, split, inputs, Path
from gj_near import get
from hipqlp import check, fits, np
from measure import write
import csv, requests


def go():
    results = []
    for r in csv.DictReader(Path(__file__).with_name("extras54.csv").open()):
        k = r["tic"]
        line = next(q for q in eligible if q.startswith(k + "\t"))
        _, masks, _, _ = inputs(line)
        used = {int(f.split("-")[1][1:]) for f in sum(split(line), [])}
        sectors = {
            "317597583": [19],
            "293954617": [74],
            "278683844": [*range(1, 14), 97, 98],
        }[k]
        assert not used.intersection(sectors)
        p, e, d = map(float, [r["period"], r["epoch"], r["duration"]])
        for s in sectors:
            try:
                f = get(int(k), s)
            except requests.HTTPError as ex:
                print(k, s, ex.response.status_code, flush=True)
                continue
            a = fits.getdata(f, 1)
            t = a["TIME"]
            for col in [
                "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
                "SAP_FLUX",
            ]:
                y = a[col].astype(float)
                ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
                for per, epoch, h in masks:
                    ok &= abs((t - epoch + per / 2) % per - per / 2) > max(0.1, h / 24)
                if sum(ok) < 50:
                    continue
                z = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, d)
                print(k, s, col, len(z), z[:, 1].round(1), flush=True)
                for cycle, v in z:
                    results.append(
                        dict(tic=k, sector=s, product=col, cycle=int(cycle), ppm=v)
                    )
            if results:
                write("extra54events.csv", results)


if __name__ == "__main__":
    go()
