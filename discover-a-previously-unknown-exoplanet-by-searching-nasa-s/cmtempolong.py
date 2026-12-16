"""Compare slow relative motion with a short dip on four earlier blocks."""

from cmtempo import (
    np,
    source,
    write,
    p,
    e,
    collect,
    cache,
)
from cmshape import (
    losses,
    array,
    statekeys,
    pair,
    ratio,
    ab,
    trajectory,
    loss,
)
from cmjoint import blocks, ep, pb, load, reference, mad
from cmshape import residual


def run():
    cache.mkdir(exist_ok=True)
    out = []
    for s, n in ((24, -13), (25, -12), (26, -11)):
        name = next(
            r["name"] for r in source("cmdra_files.csv") if int(r["sector"]) == s
        )
        collect(name)
        t, y = load(name)
        sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
        T = e + p * n
        hour = (t - T) * 24
        sig = mad(np.diff(y[sep > 0.064], axis=0), axis=0, scale="normal") / np.sqrt(2)
        grid = T + np.arange(-14500, 14501) / 14400
        for r in source("cmquiet_sap6.csv"):
            if r["omit"] != str(s):
                continue
            v = array(r, statekeys)
            z = losses(grid, v, float(r["earth"]), h=0.025)[1]
            idx = np.flatnonzero(z > 0.01)
            parts = np.split(idx, 1 + np.flatnonzero(np.diff(idx) > 1))
            for j, (lo, hi) in enumerate(blocks(s)):
                q = (hour >= lo) & (hour <= hi) & (sep > 0.047 + 1 / 1440)
                u = t[q]
                dt = (u - np.mean(u)) * 6
                which = np.argmax(
                    [((grid[a] >= min(u)) & (grid[a] <= max(u))).sum() for a in parts]
                )
                k = parts[which]
                high = k[z[k] >= 0.5 * max(z[k])]
                mid = (grid[high[0]] + grid[high[-1]]) * 0.5
                fwhm = 0.1 * len(high)
                ts = mid + np.array([-1.0, 0.0, 1.0]) / 1440
                proj = pair(ts)[0] * ratio[1]
                km = 695700 * ab / 120.0
                vs = np.diff(proj[[0, 2]])[0] * km
                vp = np.diff(trajectory(ts, v, 0.025)[[0, 2], 0])[0] * km
                # Keep this transit's original profile, peak and timing.
                profile = np.zeros_like(z)
                profile[k] = z[k]
                time = u[:, None] + np.arange(-2, 3) * (0.4 / 1440)
                physical = np.interp(time, grid, profile).mean(1)
                trial = np.interp(
                    (time - mid) * fwhm / 50.0, grid - mid, profile, left=0, right=0
                ).mean(1)
                for w in (0, 6):
                    raw = y[q] - reference(t, y, u, w) if w else y[q]
                    for m, key in enumerate(("pdc", "sap")):

                        def obj(h):
                            return loss(
                                residual(
                                    dt, raw[:, m] + h, sig[m], np.zeros(len(u), int)
                                )
                            ).sum()

                        zero = obj(0)
                        out.append(
                            dict(
                                sector=s,
                                block=j,
                                model=r["group"],
                                ref=w,
                                key=key,
                                mid=mid,
                                width=fwhm,
                                star=vs,
                                planet=vp,
                                relative=abs(vs - vp),
                                n=len(u),
                                before=int((u < grid[k[0]]).sum()),
                                after=int((u > grid[k[-1]]).sum()),
                                pred=zero - obj(physical),
                                short=zero - obj(trial),
                            )
                        )
    write("cmtempolong.csv", out)
    for r in out:
        if r["key"] == "sap" and r["ref"] == 6:
            print(
                r["sector"],
                r["block"],
                r["model"],
                *[
                    round(r[k], 2)
                    for k in ("width", "relative", "before", "after", "pred", "short")
                ],
            )


if __name__ == "__main__":
    run()
