"""Which future tests are most stable when the disputed sector is left out?"""

from cmnext import e, p, ep, pb, to_utc
from cmelliptic import (
    np,
    calibration,
    stars,
    source,
    write,
    profile,
    propagate,
    day,
    statekeys,
)
from scipy.ndimage import label


def predict(b, r, t, light, h):
    delay = day * b.ab
    v = np.array([float(r[f]) for f in statekeys])
    S, C = np.sin(b.inc), np.cos(b.inc)

    def location(times):
        X, Y, Z = propagate(b, times, v, h)[:, :3].T
        return X, Y * S + Z * C, Z * S - Y * C

    _, _, z = location(t)
    _, _, z = location(t + z * delay)
    x, y, z = location(t + z * delay)
    coords = []
    for a, rad in zip(b.ratio * [-1, 1], b.rad):
        _, Z = b.pair(t)
        X, Z = b.pair(t + a * delay * Z * S)
        coords.append(np.hypot(x - a * X, y - a * Z * C) * b.ab / rad + 100 * (z < 0))
    return profile(b, np.stack(coords), float(r["earth"]), light)


def main():
    table = source("cmelliptic.csv")
    cycles = np.arange(75, 94)
    grid = e + p * cycles[:, None] + np.arange(-1080, 1081) / 1440
    clear = abs((grid - ep + pb / 4) % (pb / 2) - pb / 4) > 0.051
    tags = []
    values = []
    summary = []
    table_out = []
    for omit in ["none", "26", "16-26-86", "16", "86", "56"]:
        for b in stars:
            light = calibration(
                b, [] if omit == "none" else list(map(int, omit.split("-")))
            )
            for model in ["low", "shape"]:
                r = max(
                    (
                        r
                        for r in table
                        if r["omit"] == omit
                        and r["geometry"] == b.name
                        and r["model"] == model
                    ),
                    key=lambda r: float(r["penalized"]),
                )
                t = grid.ravel()
                a = predict(b, r, t, light, 0.025)
                ref = predict(b, r, t, light, 0.0125)
                delta = abs(a - ref).max()
                tag = dict(omit=omit, geometry=b.name, model=model, seed=r["seed"])
                flux = ref.reshape(2, *grid.shape)
                z = flux.sum(0)
                values.append(z)
                tags.append(tag)
                for i, n in enumerate(cycles):
                    info = dict(**tag, cycle=n, step_error=delta)
                    k = np.argmin(abs(grid[i] - 4413.994278))
                    info["jan_1151"] = z[i, k] if n == 75 else ""
                    for j in range(2):
                        v = flux[j, i] * clear[i]
                        w = v.argmax()
                        info.update(
                            {
                                f"peak{j + 1}": v[w],
                                f"center{j + 1}": grid[i, w] if v[w] > 0 else "",
                                f"minutes{j + 1}": sum(v >= 700),
                            }
                        )
                    summary.append(info)
                print(
                    omit,
                    b.name,
                    model,
                    round(delta, 4),
                    round(z[0, np.argmin(abs(grid[0] - 4413.994278))]),
                    np.round(np.max(flux[:, 6] * clear[6], 1), 1),
                    flush=True,
                )
    write("cmoptions.csv", summary)
    z = np.array(values)
    full = np.array([v["omit"] == "none" for v in tags])
    no26 = np.array([v["omit"] == "26" for v in tags])
    for i, n in enumerate(cycles):
        depth = z[:, i, :]
        score = (depth >= 700).sum(0)
        peak = max(score[clear[i]])
        ids, nr = label((score >= max(12, peak - 1)) & clear[i])
        for j in range(1, nr + 1):
            idx = np.flatnonzero(ids == j)
            if len(idx) < 5:
                continue
            k = idx[len(idx) // 2]
            times = grid[i, [idx[0], k, idx[-1]]]
            start, mid, end = to_utc(times)
            rec = dict(
                cycle=n,
                start=start,
                mid=mid,
                end=end,
                minutes=len(idx),
                btjd=times[1],
                count=score[k],
                all6=sum(depth[full, k] >= 700),
                no26=sum(depth[no26, k] >= 700),
                minimum=depth[:, k].min(),
                median=np.median(depth[:, k]),
                maximum=depth[:, k].max(),
            )
            table_out.append(rec)
    write("cmoptionsdates.csv", table_out)
    rows = []
    for n in [75, 81]:
        i = list(cycles).index(n)
        for k in range(0, len(grid[i]), 2):
            rows.append(
                dict(
                    cycle=n,
                    btjd=grid[i, k],
                    clear=int(clear[i, k]),
                    **{
                        f"{v['geometry']}_{v['model']}_{v['omit']}": z[m, i, k]
                        for m, v in enumerate(tags[:12])
                    },
                )
            )
    write("cmoptionsgrid.csv", rows)


if __name__ == "__main__":
    main()
