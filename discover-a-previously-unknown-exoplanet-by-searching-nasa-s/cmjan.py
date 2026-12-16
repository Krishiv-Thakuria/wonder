"""A California follow-up window for CM Draconis in January 2027."""

from cmnext import (
    Time,
    np,
    c,
    get_body_barycentric,
    SkyCoord,
    u,
    fits,
    depth,
    ep,
    pb,
    write,
)
from cmvisible import AltAz, EarthLocation, get_sun


def run():
    loc = EarthLocation.from_geodetic(-122.26 * u.deg, 37.87 * u.deg)
    coord = SkyCoord(248.569, 57.1713, unit="deg")
    m = np.arange(0, 421)
    clock = Time("2027-01-08T08:00:00", scale="utc") + m * u.min
    xyz = get_body_barycentric("earth", clock).xyz
    dt = (np.dot(coord.cartesian.xyz.value, xyz) / c).to_value(u.day)
    t = clock.tdb.jd - 2457000 + dt
    frame = AltAz(obstime=clock, location=loc, pressure=0 * u.hPa)
    alt = coord.transform_to(frame).alt.deg
    sun = get_sun(clock).transform_to(frame).alt.deg
    safe = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
    curves = {label: depth(t, r, h=0.025).sum(0) for label, r in fits()}
    write(
        "cmjan.csv",
        [
            dict(
                pst_min=m[j],
                utc=clock[j].isot,
                btjd=t[j],
                alt=alt[j],
                sun=sun[j],
                clear=int(safe[j]),
                **{k: v[j] for k, v in curves.items()},
            )
            for j in range(len(m))
        ],
    )
    for j in range(0, 421, 30):
        print(
            j,
            round(alt[j]),
            round(sun[j]),
            safe[j],
            *[
                round(v[j])
                for k, v in curves.items()
                if k.endswith("sap6") or k == "original"
            ],
        )
    print("BJD", t[[220, 242]])


if __name__ == "__main__":
    run()
