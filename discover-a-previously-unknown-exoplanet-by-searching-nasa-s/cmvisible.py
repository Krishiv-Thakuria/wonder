"""Approximate sky altitude during the shared cores of the near-term CM Draconis predictions."""

from cmnext import np, Time, SkyCoord, source, write, u
from astropy.coordinates import AltAz, EarthLocation, get_sun

# Illustrative geographical locations, not telescope bookings.
places = [
    ("Berkeley", 37.87, -122.26),
    ("Flagstaff", 35.20, -111.65),
    ("Honolulu", 21.31, -157.86),
    ("Tenerife", 28.30, -16.51),
    ("Athens", 37.98, 23.73),
    ("Leh", 34.16, 77.58),
    ("Daejeon", 36.35, 127.38),
    ("Tokyo", 35.68, 139.69),
    ("Almaty", 43.24, 76.95),
    ("Delhi", 28.61, 77.21),
    ("Ulaanbaatar", 47.92, 106.92),
    ("London", 51.51, -0.13),
]


def run():
    rows = source("cmnextwindows.csv")
    coords = SkyCoord(248.569, 57.1713, unit="deg")
    times = Time(
        [r[k] for r in rows for k in ["start_utc", "mid_utc", "end_utc"]], scale="utc"
    )
    sun = get_sun(times)
    out = []
    for name, lat, lon in places:
        place = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg)
        frame = AltAz(obstime=times, location=place, pressure=0 * u.hPa)
        alt = coords.transform_to(frame).alt.deg.reshape(-1, 3)
        daylight = sun.transform_to(frame).alt.deg.reshape(-1, 3)
        for r, h, z in zip(rows, alt, daylight):
            out.append(
                dict(
                    location=name,
                    latitude=lat,
                    longitude=lon,
                    cycle=r["cycle"],
                    start_utc=r["start_utc"],
                    mid_utc=r["mid_utc"],
                    end_utc=r["end_utc"],
                    minutes=r["minutes"],
                    min_alt=h.min(),
                    middle=h[1],
                    max_sun=z.max(),
                    usable=int(h.min() >= 30 and z.max() <= -15),
                )
            )
    for r in rows:
        print(
            r["mid_utc"][:16],
            r["minutes"],
            [
                (v["location"], round(v["min_alt"]))
                for v in out
                if v["mid_utc"] == r["mid_utc"] and v["usable"]
            ],
        )
    write("cmvisible.csv", out)


if __name__ == "__main__":
    run()
