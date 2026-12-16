"""Compare photometric loss at a grid of subpixel positions using the Kepler calibrations."""

from kestloss import load, grid, response, precision, locate, windows, folded, write, np
from daypairs import source, meta
from kestcompanions import url, requests, csv, Path, sha256


def catalog():
    g = source("k196gaia.csv")
    d = sorted(
        (
            np.hypot(
                (float(v["ra"]) - 284.968509) * 3600 * np.cos(np.deg2rad(42.0792)),
                (float(v["dec"]) - 42.0792) * 3600,
            ),
            v["source_id"],
        )
        for v in g
    )
    print("Gaia", len(g), d[:2], flush=True)
    path = Path("furlan8.tsv")
    if not path.is_file():
        r = requests.get(url, timeout=100)
        r.raise_for_status()
        assert "DKmag" in r.text
        path.write_bytes(r.content)
    data = [v for v in path.read_text().splitlines() if v and not v.startswith("#")]
    rows = list(csv.DictReader([data[0]] + data[3:], delimiter="\t"))
    print(
        "Furlan table 8",
        len(rows),
        sha256("\n".join(data).encode()).hexdigest(),
        [v["Sep"] for v in rows if int(v["KOI"]) == 612],
    )


def run():
    catalog()
    r, m, _ = meta("6587002")
    tracks = [dict(name="trial", p=float(r["p"]), e=float(r["e"]), d=float(r["width"]))]
    tracks.extend(
        dict(
            name=v["name"][-1], p=float(v["p"]), e=float(v["t"]), d=float(v["dur"]) / 24
        )
        for v in m
    )
    target = np.vstack([np.zeros((1, 2)), grid])
    out = {}
    events = []
    calibration = []
    for file in source("k196files.csv"):
        q, ch, xy, uv, det, J, t, y, pos, ap = load(file["name"])
        fn, f0, offset, err = response(ch, xy, det, J, uv, y)
        pred = fn(target)
        y = y / f0 * 1e6
        inside = np.array([folded(t, r) < 1.15 * r["d"] for r in tracks])
        cov = precision(t, y, pos, ~inside.any(0))
        pre = pred @ cov
        den = (pre * pred).sum(1)
        calibration.append(
            dict(
                q=q,
                channel=ch,
                fitted=f0,
                error=err,
                x=offset[0],
                y=offset[1],
                encircled=pred[0].sum(),
            )
        )
        for j, track in enumerate(tracks):
            good = ~np.delete(inside, j, axis=0).any(0)
            for how in ["linear", "point"]:
                for sh in range(83 if j == 0 else 1):
                    trial = dict(track, e=track["e"] + sh * track["p"] / 83)
                    ok = good & ~inside[0] if sh else good
                    vals = list(windows(t, y, pos, trial, ok, how))
                    if not vals:
                        continue
                    tot = sum(info * df for _, _, df, info in vals)
                    w = sum(v[-1] for v in vals)
                    tag = (track["name"], how, sh)
                    if tag not in out:
                        out[tag] = np.zeros((18, 2, len(pred)))
                    out[tag][q] = [pre @ tot, den * w]
                    if sh == 0:
                        for n, tm, df, info in vals:
                            events.append(
                                dict(
                                    name=track["name"],
                                    how=how,
                                    q=q,
                                    cycle=n,
                                    sample=file["sample"],
                                    time=tm,
                                    num=pre[0] @ df * info,
                                    den=den[0] * info,
                                )
                            )
        print(q, ch, round(err, 3), flush=True)
    rows = []
    maps = []
    qs = {int(v["q"]): v["sample"] for v in source("k196files.csv")}
    for (name, how, sh), terms in out.items():
        for group in ["both", "train", "check"]:
            used = [k for k, sample in qs.items() if group == "both" or group == sample]
            agg = terms[used].sum(0)
            num, den = agg
            if den[0] <= 0:
                continue
            x, y, best, amp, base = locate(agg)
            score = num[0] / np.sqrt(den[0])
            rows.append(
                dict(
                    name=name,
                    how=how,
                    shift=sh,
                    group=group,
                    east=x,
                    north=y,
                    peak=best,
                    amp=amp,
                    target=base[0],
                    score=score,
                )
            )
            if group == "both" and not sh:
                power = np.maximum(num[1:], 0) ** 2 / np.maximum(1e-30, den[1:])
                maps.extend(
                    dict(
                        name=name, how=how, x=round(p[0], 2), y=round(p[1], 2), power=z
                    )
                    for p, z in zip(grid, power)
                )
    write("k196location.csv", rows)
    write("k196maps.csv", maps)
    write("k196centers.csv", calibration)
    write("k196events.csv", events)


if __name__ == "__main__":
    run()
