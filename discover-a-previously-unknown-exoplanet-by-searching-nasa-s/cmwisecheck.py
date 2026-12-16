"""Check the NEOWISE samples at the already projected times."""

from cmwise import query, np, write
from cmshape import source
from scipy.stats import median_abs_deviation
from itertools import combinations


def main():
    a = source("cmwisetimes.csv")
    v, info = query(True)
    obs = {r["source_id"]: r for r in v}
    assert len(v) == len(obs)
    write("cmwisefluxsource.csv", [info])
    trials = []
    records = []
    for visit in sorted(
        set(
            int(r["visit"])
            for r in a
            if int(r["keep"]) and float(r["plane_sap6"]) > 500
        )
    ):
        rows = [r for r in a if int(r["keep"]) and int(r["visit"]) == visit]
        flux = [obs[r["source_id"]] for r in rows]
        assert all(
            abs(float(x["mjd"]) - float(r["mjd"])) < 1.0e-7 for x, r in zip(flux, rows)
        )
        model = np.array([float(r["plane_sap6"]) for r in rows])
        hit = model > 500
        prediction = -2500 * np.log10(1 - model[hit] * 1.0e-6)
        for j in "21":
            key = "w" + j
            mag, err = (
                np.array(
                    [[float(r[key + k]) for k in ["mpro", "sigmpro"]] for r in flux]
                ).T
                * 1000
            )

            def difference(mask):
                return mag[mask].mean() - np.median(mag[~mask])

            d = difference(hit)
            q = np.array(
                [
                    difference(np.isin(np.arange(len(hit)), p))
                    for p in combinations(range(len(hit)), sum(hit))
                ]
            )
            n = sum(hit)
            rec = dict(
                visit=visit,
                band=key,
                n=n,
                off=len(hit) - n,
                expected=prediction.mean(),
                measured=d,
                single_error=np.linalg.norm(err[hit]) / n,
                scatter=median_abs_deviation(q, scale="normal"),
                as_faint=sum(q >= d - 1e-8),
                draws=len(q),
                saturated=sum(
                    float(v[key + "sat"]) > 0
                    for v in rows
                    if float(v["plane_sap6"]) > 500
                ),
            )
            print(visit, j, rec)
            trials.append(rec)
            for i, r in enumerate(rows):
                records.append(
                    dict(
                        visit=visit,
                        band=key,
                        source_id=r["source_id"],
                        btjd=r["btjd"],
                        on=int(hit[i]),
                        ppm=model[i],
                        mag=mag[i] / 1000,
                        error=err[i] / 1000,
                        relative_mmag=mag[i] - np.median(mag[~hit]),
                    )
                )
    write("cmwisecheck.csv", trials)
    write("cmwiseobs.csv", records)


if __name__ == "__main__":
    main()
