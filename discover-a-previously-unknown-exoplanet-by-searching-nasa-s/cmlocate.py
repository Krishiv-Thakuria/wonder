"""Place the missing light using moments about the binary eclipse and shifted comparisons."""

from cmwindow import source, write, np
import matplotlib.pyplot as plt


def rows():
    r = source("cmpixel.csv")
    return np.array(
        [tuple(float(x) for x in q.values()) for q in r],
        dtype=[(key, float) for key in r[0]],
    )


def locate(a, point=1, star=0, skip=0):
    # Give each predicted star-and-sector the same weight.
    rng = np.random.default_rng(7871)
    A = a[(a["pointing"] == point) & (a["sector"] != skip)]
    if star:
        A = A[A["star"] == star]
    B = A[A["shift"] == 0]
    assert len(B) >= 2
    null = np.zeros((32768, 3))
    support = 0
    for s in np.unique(B["sector"]):
        x = A[A["sector"] == s]
        n = sum(x["shift"] == 0)
        steps = [k for k in np.unique(x["shift"]) if k and sum(x["shift"] == k) == n]
        assert len(steps) > 2
        controls = np.array(
            [
                [np.sum(x[k][x["shift"] == j]) for k in ["depth", "east", "north"]]
                for j in steps
            ]
        )
        null += controls[rng.integers(len(steps), size=len(null))]
        support += len(steps)
    null /= len(B)
    d, x, y = [B[k].mean() for k in ["depth", "east", "north"]]
    noise = null - np.median(null, axis=0)

    def resample(dx, dy):
        u = (dx * d + noise[:, 1]) / (d + noise[:, 0])
        v = (dy * d + noise[:, 2]) / (d + noise[:, 0])
        r = np.hypot(u, v)
        return np.percentile(r, [5, 50, 95]), u, v

    # Inject an equal observed aperture loss at each displaced sky position.
    spatial = {}
    for kind in ["wd", "faint"]:
        dx = B[kind + "_e"].mean()
        dy = B[kind + "_n"].mean()
        rad, u, v = resample(dx, dy)
        spatial.update({kind + "_x": dx, kind + "_y": dy, kind + "_low": rad[0]})
    radii, u, v = resample(0.0, 0.0)
    return (
        dict(
            pointing=point,
            star=star,
            exclude=skip,
            windows=len(B),
            controls=support,
            inner=B["inner"].mean(),
            mid=B["mid"].mean(),
            ppm=d,
            sap=B["sap"].mean(),
            wide=B["wide"].mean(),
            null50=np.median(null[:, 0]),
            null95=np.percentile(null[:, 0], 95),
            east=x / d,
            north=y / d,
            offset=np.hypot(x, y) / d,
            r50=radii[1],
            r95=radii[2],
            **spatial,
        ),
        u,
        v,
    )


def plot(a):
    b = source("cmimages.csv")
    correct = a[(a["pointing"] == 1) & (a["shift"] == 0)]
    sec = sorted(np.unique(correct["sector"]).astype(int))
    m, u, v = locate(a)
    f = plt.figure(figsize=(11, 7.8))
    f.text(
        0.052,
        0.93,
        "Which star is losing light?",
        weight="bold",
        fontsize=20,
        color="#132E42",
    )
    f.text(
        0.052,
        0.875,
        "CM Draconis  /  Position measured relative to the eclipses of the two red dwarfs",
        fontsize=12,
        color="#3E5967",
    )
    ax = f.add_axes([0.088, 0.18, 0.40, 0.62])
    ax.scatter(u[::8], v[::8], s=4, color="#C4CFD6", alpha=0.6, edgecolor="none")
    ax.axhline(0, color="#A2ACB2", lw=0.7, zorder=-1)
    ax.axvline(0, color="#A2ACB2", lw=0.7, zorder=-1)
    for key, lab in [("wd", "White dwarf"), ("faint", "Fainter star")]:
        x = m[key + "_x"]
        y = m[key + "_y"]
        ax.scatter(x, y, marker="D", s=38, color="#BC6329")
        ax.text(
            x - 1.3, y - 0.3, lab, ha="right", va="center", fontsize=10, color="#9D4816"
        )
    ax.scatter(
        m["east"], m["north"], marker="x", s=94, lw=2.3, color="#025E69", zorder=8
    )
    ax.annotate(
        "Measured loss",
        xy=(m["east"], m["north"]),
        xytext=(-16, 10),
        color="#025E69",
        size=11,
        weight="bold",
        arrowprops={"arrowstyle": "-", "color": "#025E69", "shrinkB": 7},
    )
    ax.set_aspect("equal")
    ax.set(
        xlim=(-18, 18),
        ylim=(-17, 23),
        xlabel="East offset (arcsec)",
        ylabel="North offset (arcsec)",
    )
    ax.tick_params(labelsize=9, length=0, pad=5)
    for sp in ax.spines.values():
        sp.set_color("#C9D2D5")
    keys = ["drop", "binary", "wd", "faint"]
    labels = ["Observed", "Binary", "White dwarf", "Fainter star"]
    ht = min(0.10, 0.68 / len(sec))
    for n, s in enumerate(sec):
        c = [r for r in b if int(r["sector"]) == s]
        for k, (key, label) in enumerate(zip(keys, labels)):
            p = f.add_axes([0.553 + k * 0.096, 0.806 - ht * (n + 1), 0.092, ht * 0.93])
            x, y = np.array([[int(r["col"]), int(r["row"])] for r in c]).T
            z = np.zeros((y.max() - y.min() + 1, x.max() - x.min() + 1))
            np.add.at(z, (y - y.min(), x - x.min()), [float(r[key]) for r in c])
            z = z / max(z.max(), 1.0e-9)
            p.imshow(
                z,
                origin="lower",
                vmin=-0.35,
                vmax=1,
                cmap="cividis",
                interpolation="nearest",
            )
            p.set_xticks([])
            p.set_yticks([])
            if not k:
                p.set_ylabel(
                    f"S{s}", rotation=0, labelpad=18, va="center", weight="bold", size=9
                )
            if not n:
                p.set_title(label, fontsize=9, pad=10, weight="bold")
            for sp in p.spines.values():
                sp.set_visible(False)
    f.text(
        0.052,
        0.087,
        "Gray points show simulated losses on the binary using noise measured at other times. Diamonds show the expected",
        size=10,
        color="#445E6B",
    )
    f.text(
        0.052,
        0.063,
        "offsets for two neighboring stars after aperture losses. Images show relative brightness loss, each scaled to its peak.",
        size=10,
        color="#445E6B",
    )
    f.text(
        0.052,
        0.026,
        "NASA TESS  •  Gaia DR4  •  Telescope orientation changes between visits. This test cannot separate the two stars in CM Draconis.",
        size=9,
        color="#566875",
    )
    f.savefig("cmlocate.png", dpi=168)


if __name__ == "__main__":
    a = rows()
    out = []
    for point in [1, 0]:
        for star in [0, 1, 2]:
            for skip in (
                [0] + list(np.unique(a["sector"]).astype(int))
                if not star and len(np.unique(a["sector"])) >= 3
                else [0]
            ):
                m, u, v = locate(a, point, star, skip)
                out.append(m)
                if not skip:
                    print(point, star, np.round(list(m.values())[3:], 2))
    write("cmlocate.csv", out)
    plot(a)
