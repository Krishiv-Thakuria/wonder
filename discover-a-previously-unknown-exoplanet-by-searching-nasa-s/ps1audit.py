"""Check historical coverage and differential photometry using only the published tables."""

from pathlib import Path
from statistics import median
import csv


def rows(name):
    with Path(__file__).with_name(name + ".csv").open() as f:
        return list(csv.DictReader(f))


def check():
    a = rows("ps1checks")
    w = rows("warplist")
    s = rows("ps1stamps")
    stars = rows("ps1stars")
    pairs = rows("ps1ratios")
    assert len(a) == 536 and len(w) == 385 and len(s) == 134
    assert sum(int(x["inside"]) for x in w) == 7
    assert min(abs(float(x["offset_hours"])) for x in w if x["toi"] == "6257") > 7
    assert len({v["name"] for v in s}) == 134
    assert not any(
        r["has_epoch_photometry"].lower() == "true" for r in rows("gaia_ps1")
    )
    assert sum(int(x["in_transit"]) for x in s) == 7
    assert sum(int(x["in_transit"]) * int(x["target"]) for x in s) == 3
    for r in s:
        if r["in_transit"] != "1" or r["target"] != "1":
            continue
        candidates = [d for d in pairs if d["test"] == r["name"]]
        assert all(int(v["n"]) >= 3 for v in candidates)
        for pair in candidates:

            def flux(name):
                t = [p for p in stars if p["name"] == name]
                target = next(v for v in t if v["target"] == "1")
                ref = {
                    v["source"]: v
                    for v in t
                    if v["target"] == "0" and float(v["sn"]) > 20
                }
                return target, ref

            x, c = flux(pair["test"])
            y, d = flux(pair["other"])
            assert float(y["overlap"]) < 0.05 and x["band"] == y["band"]
            common = c.keys() & d.keys()
            assert len(common) == int(pair["n"])
            for key in ("quad", "plane", "ap"):
                scale = median(
                    float(c[i][key]) / float(d[i][key])
                    for i in common
                    if min(float(c[i][key]), float(d[i][key])) > 0
                )
                loss = 1 - float(x[key]) / float(y[key]) / scale
                assert abs(loss - float(pair[key])) < 0.000001
        dates = {int(float(v["other_mjd"])) for v in candidates}
        print(
            r["toi"],
            r["hours"],
            len(candidates),
            len(dates),
            *(
                round(median(float(v[key]) for v in candidates) * 100, 2)
                for key in ("quad", "plane", "ap")
            ),
        )


if __name__ == "__main__":
    check()
