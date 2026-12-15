"""Supplement masks for systems with large transit timing variations."""

from sunpredict import manifests, read, rows_for, select, series, stars, write
from sunrise import Path, base


def augmented(k, normal):
    extra = []
    for r in read(base / "beatphases.csv"):
        if r["kic"] != k:
            continue
        extra.append(
            {"p": r["mean_p"], "t": r["expected"], "dur": float(r["half"]) * 24 / 1.1}
        )
    return normal + extra


def join():
    m = stars()
    pool = manifests()
    predictions = read(
        "sunpredict.csv" if Path("sunpredict.csv").exists() else base / "sunpredict.csv"
    )
    rows = []
    summary = []
    for k, files in sorted(pool.items()):
        if len(files) < 8:
            continue
        initial = [r for r in predictions if r["kic"] == k]
        targets = augmented(k, m[k])
        if len(targets) == len(m[k]):
            continue
        a = series(rows_for(k, files, "train"), targets)
        extra = select(k, a, targets)
        rows.extend(extra)
        for sign in [1, -1]:
            u = next((r for r in initial if int(r["sign"]) == sign), None)
            v = next((r for r in extra if int(r["sign"]) == sign), None)
            if u and v:
                summary.append(
                    {
                        "kic": k,
                        "sign": sign,
                        "initial_p": u["p"],
                        "initial_z": u["z"],
                        "new_p": v["p"],
                        "new_z": v["z"],
                        "n": len(a),
                    }
                )
        print(k, len(extra), round(extra[0]["z"], 2), flush=True)
    write("suntiming.csv", rows)
    write("sunchange.csv", summary)
    print("forecasts", len(predictions), len(rows))


if __name__ == "__main__":
    join()
