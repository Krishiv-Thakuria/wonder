"""One-sided Gaia rank comparison at visits predicted only by the fit omitting S16."""

from cmother import targets, source, clean, write, np, retrieve
from itertools import combinations
from scipy.stats import rankdata
from math import comb


def measure():
    forecasts = source("cmvisit_predictions.csv")
    out = []
    for k, target in enumerate(targets):
        data, sha = retrieve("cmfield" + str(k), target)
        assert sha == source("cmvisits_files.csv")[k]["sha"]
        obs = {str(v["transit_id"]): j for j, v in enumerate(data)}
        unique = [
            r
            for r in forecasts
            if r["band"] == "g"
            and r["k"] == str(k)
            and r["omit"] == "16"
            and r["model"] == "sap"
            and r["eclipse"] == "0"
        ]
        flux, err = map(clean, [data["g_flux"], data["g_flux_error"]])
        use = [r for r in unique if np.isfinite(flux[obs[r["transit"]]])]
        hit = np.array([float(r["star_gap"]) < 1 for r in use])
        order = np.array([obs[v["transit"]] for v in use])
        y = flux[order]
        base = np.median(y[~hit])
        r = rankdata(y, method="average")
        for j, item in enumerate(use):
            flags = {
                col: str(data[col][order[j]])
                for col in data.colnames
                if col.startswith("g_") and "flag" in col
            }
            out.append(
                dict(
                    **item,
                    inside=int(hit[j]),
                    ppm=(1 - y[j] / base) * 1e6,
                    err_ppm=err[order[j]] / base * 1.0e6,
                    rank=r[j],
                    n=len(y),
                    **flags,
                )
            )
    write("cmgrank.csv", out)
    return out


def test(records):
    for k in range(3):
        rows = [v for v in records if int(v["k"]) == k]
        ranks = [float(v["rank"]) for v in rows]
        predicted = [v for v in rows if int(v["inside"])]
        if len(predicted) != 4:
            print(k, "coverage insufficient", len(predicted))
            continue
        value = sum(float(v["rank"]) for v in predicted)
        raw = sum(sum(a) <= value for a in combinations(ranks, 4)) / comb(len(rows), 4)
        loss = [float(v["ppm"]) for v in predicted]
        print(
            k,
            len(rows),
            "rank sum",
            value,
            "p",
            raw,
            "adjusted",
            min(1.0, 14 * raw),
            "dimming",
            np.round(loss, 1),
            "flag",
            min(loss) > 0 and 14 * raw <= 0.05,
        )


if __name__ == "__main__":
    import sys

    test(source("cmgrank.csv") if "--saved" in sys.argv else measure())
