"""Condense recent predictions without using older photometry."""

from lateprofile import read, write, Path, np
import gzip, shutil


def merit(r):
    return min(float(r["weak"]), float(r["linear"]) + 1.0, float(r["drop"]) + 1.6)


def choose(rows):
    out = []
    for sign in [1, -1]:
        candidates = sorted(
            [r for r in rows if int(r["sign"]) == sign], key=lambda r: -merit(r)
        )
        used = []
        for r in candidates:
            p = float(r["new_p"])
            # Avoid using the entire budget on integer multiples of one signal.
            if any(
                abs(p / q - round(p / q)) < 0.0015 or abs(q / p - round(q / p)) < 0.0015
                for q in used
            ):
                continue
            used.append(p)
            out.append(dict(**r, priority_rank=len(used), merit=merit(r)))
            if len(used) == 4:
                break
    return out


def gather():
    fields = read("latestars.csv")
    folder = Path("latework")
    top = []
    pred = []
    controls = []
    events = []
    for i, v in enumerate(fields):
        stem = folder / v["tic"]
        rows = read(stem.with_suffix(".csv"))
        assert len(rows) == 20
        pred += rows
        top += choose(rows)
        events += read(stem.with_suffix(".events"))
        if i % 4 == 1:
            controls += read(stem.with_suffix(".fake"))
    write("latepred.csv", pred)
    write("latecontrol.csv", controls)
    write("latechosen.csv", top)
    write("lateevents.csv", events)
    with (
        open("lateevents.csv", "rb") as src,
        gzip.GzipFile("lateevents.csv.gz", "wb", mtime=0) as dest,
    ):
        shutil.copyfileobj(src, dest)
    print("peaks, windows, forecasts", len(pred), len(events), len(top))
    print(
        "injected clocks",
        len(controls),
        "recovered",
        sum(int(r["recovered"]) for r in controls),
    )
    for sign in ["1", "-1"]:
        s = sorted([r for r in top if r["sign"] == sign], key=merit, reverse=True)
        print(
            "sign",
            sign,
            len(s),
            "over six",
            sum(merit(x) > 6 for x in s),
            "top",
            [
                (v["tic"], round(float(v["new_p"]), 6), round(merit(v), 3))
                for v in s[:5]
            ],
        )


if __name__ == "__main__":
    gather()
