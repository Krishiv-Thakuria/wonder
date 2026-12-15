"""Choose comparison stars using only brightness, geometry and the known Gaia times."""

from beatlist import read, write
from dr4photo import sources, np
from astropy.coordinates import SkyCoord
import astropy.units as u


def project(origin, other, angle):
    def point(row):
        return SkyCoord(float(row["ra"]), float(row["dec"]), unit="deg")

    e, n = point(origin).spherical_offsets_to(point(other))
    x, y = e.to_value(u.deg), n.to_value(u.deg)
    a = np.deg2rad(angle)
    return x * np.sin(a) + y * np.cos(a), x * np.cos(a) - y * np.sin(a)


def plan():
    sources_by_id = {r["source_id"]: r for r in read("dr4source.csv")}
    field = read("dr4field.csv")
    theta = {
        r["transit_id"]: float(r["angle"])
        for r in read("dr4pixels.csv")
        if r["af"] == "5"
    }
    spec = []
    choices = []
    for v in read("dr4result.csv"):
        k = v["star"]
        if not (
            (k in ("1438f", "6257f", "6257b") and int(v["core"]))
            or (k == "6257f" and float(v["model0"]) > 10)
        ):
            continue
        tid = v["transit_id"]
        angle = theta[tid]
        assert np.isfinite(angle)
        center = sources_by_id[str(sources[k])]
        partner = sources_by_id[
            str(sources[k[:-1] + ("b" if k.endswith("f") else "f")])
        ]
        x, y = project(center, partner, angle)
        event = dict(
            star=k,
            transit_id=tid,
            btjd=v["btjd"],
            angle=angle,
            along_pair=3600 * x,
            across_pair=3600 * y,
        )
        spec.append(event)
        items = []
        for r in field:
            mag = float(r["phot_g_mean_mag"])
            diff = mag - float(center["phot_g_mean_mag"])
            if (
                abs(diff) > (0.78 if k.endswith("b") else 0.51)
                or int(r["source_id"]) in sources.values()
            ):
                continue
            along, across = project(center, r, angle)
            # Keep controls near the path across the same row. Broader along scan for scarce bright stars.
            score = (
                (across / 0.035) ** 2
                + (along / (0.70 if k.endswith("b") else 0.095)) ** 2
                + (diff / 0.54) ** 2
            )
            items.append(
                dict(
                    **event,
                    id=r["source_id"],
                    G=mag,
                    along=along,
                    across=across,
                    score=score,
                )
            )
        choices += sorted(items, key=lambda z: z["score"])[:18]
    print(
        len(spec),
        "events",
        len(choices),
        "comparisons",
        len(set(z["id"] for z in choices)),
        "stars",
    )
    write("dr4geometry.csv", spec)
    write("dr4controls.csv", choices)


if __name__ == "__main__":
    plan()
