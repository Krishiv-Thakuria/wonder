"""Stack actual ZTF red-band pixels on the nearest TIC neighbor in sky coordinates."""

from ztf1438 import np, ra, dec, csv, fits, Path
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def images(r):
    f = Path("stamps", r["filefracday"] + ".fits")
    a = fits.getdata(f).astype(float)
    h = fits.getheader(f)
    w = WCS(h)
    factor = 10 ** (0.4 * (20 - h["MAGZP"]))
    x, y = w.all_world2pix(ra, dec, 0)
    j, i = np.indices(a.shape)
    u, v = i - x, j - y
    mask = (np.hypot(u, v) < 6) & (np.hypot(u, v) > 2.5)
    Z = np.column_stack([z[mask] for z in [np.ones_like(u), u, v, u * u, v * v, u * v]])
    bg = np.linalg.lstsq(Z, a[mask], rcond=None)[0]
    local = a - (
        bg[0] + bg[1] * u + bg[2] * v + bg[3] * u * u + bg[4] * v * v + bg[5] * u * v
    )

    def sample(img, lim):
        q = np.arange(-lim, lim + 0.01, 0.2)
        dx, dy = np.meshgrid(-q, q)
        xx, yy = w.all_world2pix(
            ra + dx / 3600 / np.cos(np.radians(dec)), dec + dy / 3600, 0
        )
        return map_coordinates(img, [yy, xx], order=1, mode="nearest") * factor

    return sample(a - np.nanmedian(a), 19), sample(local, 5)


def main():
    a = list(csv.DictReader(open("ground1438.csv")))
    vals = [[], []]
    for t, r in zip(a[::2], a[1::2]):
        if (
            t["filtercode"] == "zg"
            or max(abs(float(t["dt"])), abs(float(t["old"]))) > 30
        ):
            continue
        for j, v in enumerate([t, r]):
            vals[j].append(images(v))
    print("red pairs", len(vals[0]))
    full = np.median([q[0] for q in vals[0] + vals[1]], 0)
    stamps = [np.mean([q[1] for q in arr], 0) for arr in vals]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.9))
    fig.subplots_adjust(left=0.03, right=0.97, top=0.81, bottom=0.17, wspace=0.07)
    for i, (ax, label) in enumerate(
        zip(
            axes,
            [
                "Field around the neighbor",
                "During predicted dips",
                "Away from predicted dips",
            ],
        )
    ):
        ax.set_title(label, fontsize=12, loc="left", pad=9)
        ax.axis("off")
        if i == 0:
            ax.imshow(
                np.arcsinh(full / 0.005),
                origin="lower",
                cmap="gray",
                extent=(-19, 19, -19, 19),
                vmin=-1.4,
                vmax=5.6,
            )
            ax.add_patch(Circle((0, 0), 3, fill=False, edgecolor="#ffcf62", lw=1.4))
            ax.text(
                -16,
                13,
                "TOI-1438",
                color="white",
                fontsize=10,
                bbox={"facecolor": "black", "alpha": 0.7, "edgecolor": "none"},
            )
            ax.text(0, -6, "TIC 1718261084", color="#ffcf62", ha="center", fontsize=10)
            ax.plot([-16, -6], [-15, -15], lw=2, color="white")
            ax.text(-11, -13, "10″", ha="center", color="white")
        else:
            im = stamps[i - 1]
            ax.imshow(
                im,
                origin="lower",
                cmap="gray",
                extent=(-5, 5, -5, 5),
                vmin=-0.026,
                vmax=0.135,
            )
            ax.add_patch(Circle((0, 0), 2, fill=False, edgecolor="#ffcf62", lw=1))
            ax.plot([-4, -2], [-4, -4], lw=2, color="white")
            ax.text(-3, -3.5, "2″", color="white", ha="center")
            y, x = np.unravel_index(np.argmax(im[12:39, 12:39]), (27, 27))
            print(
                label,
                "peak x,y arcsec",
                round((x - 13) * 0.2, 2),
                round((y - 13) * 0.2, 2),
            )
    fig.text(
        0.03,
        0.91,
        "Palomar   /   Testing the closest cataloged neighbor",
        fontsize=18,
        weight="bold",
        color="#142736",
    )
    fig.text(
        0.03,
        0.112,
        f"ZTF  •  {len(vals[0])} paired r and i exposures per close-up. North up, east left. The neighbor stays visible in both stacks.",
        fontsize=11,
    )
    fig.text(
        0.03,
        0.05,
        "Close-ups show mean calibrated pixel flux on the same scale after local background removal. The wider view uses a separate stretch.",
        fontsize=9,
    )
    fig.savefig("ztf1438.png", dpi=170)


if __name__ == "__main__":
    main()
