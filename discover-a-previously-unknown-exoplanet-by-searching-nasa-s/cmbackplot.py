"""Measured images with predicted CM Dra motion overlaid."""

from cmbacksky import image, sky, pixel, np
from scipy.ndimage import map_coordinates
from scipy.stats import median_abs_deviation as mad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def run():
    bg = "#101b29"
    fg = "#f7f9fb"
    ice = "#acc6d9"
    orange = "#ffac57"
    mint = "#79f5d3"
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 6.98), facecolor=bg)
    fig.subplots_adjust(top=0.79, bottom=0.117, left=0.039, right=0.961, wspace=0.065)
    fig.text(
        0.04,
        0.94,
        "CM DRACONIS     /     ARCHIVAL IMAGES",
        color=mint,
        fontsize=10,
        weight="bold",
    )
    fig.text(
        0.04,
        0.87,
        "What was behind the stars before they moved?",
        color=fg,
        fontsize=20,
        weight="bold",
    )
    for ax, (band, span, dx, dy, year, title) in zip(
        axes,
        [
            ("dss", 55, 14, -12, 1991.5, "1991   ·   Palomar Sky Survey II, red"),
            ("i", 21, 4, -4, 2012.2, "Pan-STARRS   ·   i band, stacked"),
        ],
    ):
        d, w, h = image(band)
        a = np.linspace(-span, span, 740)
        xx, yy = np.meshgrid(a + dx, a + dy)
        x, y = pixel(w, xx, yy)
        stamp = map_coordinates(d, [y, x], order=1, cval=np.nan)
        # Only the display stretch differs. No fitted or interpolated sources.
        center = np.nanmedian(stamp)
        sd = mad(stamp, scale="normal", axis=None, nan_policy="omit")
        white = 6.0 if band == "i" else 4.6
        v = np.arcsinh((stamp - center) / (1.3 * sd))
        ext = [span + dx, dx - span, dy - span, dy + span]
        ax.imshow(
            v[:, ::-1],
            extent=ext,
            cmap="gray",
            origin="lower",
            vmin=-1.1,
            vmax=white,
            interpolation="nearest",
        )
        ax.set_title(title, loc="left", fontsize=12, pad=10, weight="bold", color=fg)
        ax.set_axis_off()
        q = sky(np.linspace(2019.7, 2024.95, 50))
        ax.plot(*q, color=orange, lw=1.5, solid_capstyle="round")
        ax.add_patch(Circle(sky(2022.8), 4, edgecolor=orange, fill=False, lw=1.5))
        point = sky(year)
        for sx in [-1, 1]:
            for sy in [-1, 1]:
                f = span * 0.103
                X, Y = point + np.array([sx, sy]) * f
                ax.plot(
                    [X - sx * f * 0.45, X, X],
                    [Y, Y, Y - sy * f * 0.45],
                    color=mint,
                    lw=1.4,
                )
        length = 20 if band == "dss" else 5
        x0, y0 = dx + span * 0.87, dy - span * 0.86
        ax.plot([x0, x0 - length], [y0, y0], color=fg, lw=2.2)
        ax.text(
            x0 - length / 2,
            y0 + span * 0.05,
            f"{length}″",
            fontsize=10,
            color="white",
            weight="bold",
            ha="center",
        )
    fig.text(
        0.04,
        0.075,
        "Teal brackets mark the earlier position of CM Dra. Orange traces its 2019–24 path. The circle has a 4″ radius.",
        color=fg,
        fontsize=10,
    )
    fig.text(
        0.04,
        0.034,
        "North is up, east is left. Scales differ. Images from the Digitized Sky Survey and Pan-STARRS via STScI.",
        color=ice,
        fontsize=9.6,
    )
    fig.savefig("cmback.png", dpi=148)
    plt.close(fig)


if __name__ == "__main__":
    run()
