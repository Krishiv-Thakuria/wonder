"""Show cutout pixel values around each neighbor. Dark gray marks extreme negatives."""

import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from zpair import read, base, np, fits, Path


def run():
    rows = read(base / "zpair_status.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 5))
    color = plt.colormaps["RdBu_r"].copy()
    color.set_bad("#232C3A")
    for ax, tag in zip(axes, ["6257", "1438"]):
        v = next(
            r
            for r in rows
            if r["tag"] == tag and r["role"] == "test" and r["band"] == "zr"
        )
        a = fits.getdata(Path("sub" + tag) / (v["file"] + ".fits"))
        x, y = float(v["x"]), float(v["y"])
        q = (a - float(v["sky"])) / float(v["sig"])
        im = ax.imshow(
            np.ma.masked_less(q, -40),
            vmin=-5,
            vmax=5,
            interpolation="nearest",
            origin="lower",
            cmap=color,
        )
        ax.add_patch(Circle((x, y), 2, edgecolor="#F5BD23", lw=2, fill=False))
        ax.set(xlim=(x - 20, x + 20), ylim=(y - 20, y + 20), xticks=[], yticks=[])
        ax.set_title("TOI-" + tag + "  ·  " + v["file"][:8], fontsize=12, pad=10)
    fig.subplots_adjust(left=0.03, right=0.863, top=0.81, bottom=0.105, wspace=0.075)
    fig.text(
        0.03,
        0.909,
        "Where can Palomar measure the faint neighbor?",
        size=17,
        weight="bold",
        color="#172D40",
    )
    fig.text(
        0.03,
        0.045,
        "Gold ring marks each star. Dark gray marks unusable pixels. One r-band exposure per field.",
        size=10,
    )
    fig.colorbar(
        im,
        cax=fig.add_axes([0.887, 0.167, 0.017, 0.595]),
        label="Residual / sky scatter",
    )
    fig.savefig("zmask.png", dpi=160)


if __name__ == "__main__":
    run()
