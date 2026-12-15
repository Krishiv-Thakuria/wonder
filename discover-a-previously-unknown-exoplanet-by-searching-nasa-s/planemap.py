"""Calculate unconstrained nominal pixel positions for all 13 additional pointings."""

from tess_stars2px import TESS_Spacecraft_Pointing_Data
from planeextra import np, read, write, where


def check():
    rows = []
    for r in read("planexfiles.csv"):
        k, s = r["tic"], int(r["sector"])
        ra, dec = where[k]
        sc = TESS_Spacecraft_Pointing_Data(trySector=s)
        cam, ccd, _, _, x, y = sc.fpgObjs[0].radec2pix(np.array([ra]), np.array([dec]))
        assert len(x) == 1
        # Same zero-based to one-based conversion and science limits as tess-point.
        x, y = float(x[0] + 45), float(y[0] + 1)
        margin = min(x - 44, 2093 - x, y, 2049 - y)
        rows.append(
            dict(
                tic=k,
                sector=s,
                camera=int(cam[0]),
                ccd=int(ccd[0]),
                col=x,
                row=y,
                margin=margin,
                got_qlp=int(r["n"]) > 0,
            )
        )
        print(k, s, round(margin, 2), r["n"])
    write("planemap.csv", rows)
    print("Agreements", sum((r["margin"] > 0) == r["got_qlp"] for r in rows))


if __name__ == "__main__":
    check()
