"""Assemble four Kepler pixel tests, or verify published sufficient statistics offline."""

import sys
from hashlib import sha256

import matplotlib.pyplot as plt

from kestloss import Path, leads, np, read, write


def pack():
    for tag in ("stars", "meta", "windows", "summary", "sources", "map", "lib"):
        data = []
        for v in leads:
            f = Path("locate") / (v["kic"] + tag + ".csv")
            if (
                tag == "lib"
                and len(read(Path("locate") / (v["kic"] + "stars.csv"))) == 1
            ):
                continue
            data += read(f)
        write("kest" + tag + ".csv", data)
    for v in read("kestfiles.csv") + read("kestprf.csv"):
        assert sha256(Path(v["file"]).read_bytes()).hexdigest() == v["sha"]


def audit():
    files = read("kestfiles.csv")
    assert len({v["file"] for v in files}) == 72
    assert {v["channel"] for v in files} == {v["channel"] for v in read("kestprf.csv")}
    fig, axes = plt.subplots(2, 2, figsize=(8.2, 8.6))
    fig.subplots_adjust(
        left=0.085, bottom=0.14, right=0.965, top=0.90, hspace=0.37, wspace=0.20
    )
    fig.suptitle("Where did the light disappear?", fontsize=18, weight="bold", y=0.982)
    fig.text(
        0.5,
        0.937,
        "Kepler pixel fits at four fixed periods     /     sky offsets in arcseconds",
        ha="center",
        color="#344454",
    )
    summary = read("kestsummary.csv")
    events = read("kestwindows.csv")
    sources = read("kestsources.csv")
    for ax, v in zip(axes.ravel(), leads):
        k = v["kic"]

        def sel(rows):
            return [x for x in rows if x["kic"] == k]

        stars = sel(read("keststars.csv"))
        assert sorted(int(x["q"]) for x in sel(files)) == list(range(18))
        meta = sel(read("kestmeta.csv"))
        err = np.array([float(x["err"]) for x in meta])
        print(
            v["name"],
            len(meta),
            "quarters",
            sum(int(x["n"]) for x in meta),
            "frames, median image mismatch",
            round(np.median(err), 4),
        )
        rows = sel(summary)
        windows = sel(events)
        prim = [x for x in sel(sources) if x["source"] == stars[0]["source"]]
        for a in rows:
            z = [
                x for x in windows if a["name"] == x["name"] and a["kind"] == x["kind"]
            ]
            assert len(z) == int(a["n"])
            used = [x for x in z if x["q"] != a["omit"]]
            num, den = (sum(float(x[t]) for x in used) for t in ("num", "den"))
            stat = next(
                x for x in prim if all(a[t] == x[t] for t in ("name", "kind", "omit"))
            )
            np.testing.assert_allclose(
                [num, den, num / den, num / np.sqrt(den), max(num, 0) ** 2 / den],
                [
                    float(stat["num"]),
                    float(stat["den"]),
                    float(a["amplitude"]),
                    float(a["signed_score"]),
                    float(stat["power"]),
                ],
                rtol=1e-8,
                atol=1e-9,
            )
        trial = [x for x in rows if x["name"] == "trial"]
        for kind in ("point", "linear"):
            g = [x for x in trial if x["kind"] == kind]
            u = g[0]
            assert u["omit"] == "-1"
            print(
                kind,
                u["n"],
                np.round(
                    [
                        float(u[t])
                        for t in ("amplitude", "signed_score", "east", "north")
                    ],
                    2,
                ),
                "drop one",
                [
                    (round(min(y), 2), round(max(y), 2))
                    for y in [
                        [float(x[t]) for x in g[1:]]
                        for t in ("amplitude", "east", "north")
                    ]
                ],
            )
        data = sel(read("kestmap.csv"))
        s = np.array([float(x["power"]) for x in data]).reshape(41, 41)
        x0, y0 = np.unravel_index(s.argmax(), s.shape)[::-1]
        a = next(x for x in trial if x["kind"] == "point" and x["omit"] == "-1")
        np.testing.assert_allclose(
            [x0 * 0.2 - 4, y0 * 0.2 - 4, s.max() - s[20, 20]],
            [float(a[t]) for t in ("east", "north", "gain")],
            atol=1.0e-8,
        )
        im = ax.imshow(
            s / s.max(),
            extent=(-4.1, 4.1, -4.1, 4.1),
            origin="lower",
            cmap="viridis",
            vmin=0,
            vmax=1,
        )
        ax.set_title(
            v["name"] + "    /    " + format(float(v["period"]), ".3f") + " days",
            fontsize=11,
            weight="bold",
            loc="left",
        )
        ax.scatter(0, 0, marker="+", s=210, c="white", lw=2, zorder=4)
        controls = [
            r
            for r in rows
            if r["kind"] == "point" and r["name"] != "trial" and r["omit"] == "-1"
        ]
        ax.scatter(
            *np.array([[float(r[t]) for t in ("east", "north")] for r in controls]).T,
            s=34,
            marker="s",
            facecolors="none",
            edgecolors="black",
            lw=1.05,
            label="Catalog signals",
        )
        ax.scatter(
            float(a["east"]),
            float(a["north"]),
            facecolors="none",
            edgecolors="#ed4524",
            lw=2.1,
            s=132,
            label="Best fit",
        )
        for z in read("kestao.csv"):
            if int(z["KOI"]) == int(controls[0]["name"][1:6]):
                ang = np.radians(float(z["PA"]))
                sep = float(z["Sep"])
                ax.scatter(
                    sep * np.sin(ang),
                    sep * np.cos(ang),
                    c="white",
                    edgecolors="#14213d",
                    marker="*",
                    s=128,
                    zorder=5,
                )
        ax.set(
            xticks=[-4, -2, 0, 2, 4],
            yticks=[-4, -2, 0, 2, 4],
            xlim=(4.1, -4.1),
            ylim=(-4.1, 4.1),
        )
    fig.text(0.015, 0.525, "North ↑", rotation=90, va="center")
    fig.text(
        0.5,
        0.088,
        "← East      ·      +  reference star      ★  close companion      □  catalog fit      ○  trial fit",
        ha="center",
        fontsize=10,
    )
    bar = fig.colorbar(
        im,
        cax=fig.add_axes([0.18, 0.049, 0.64, 0.014]),
        orientation="horizontal",
        ticks=[0, 0.5, 1],
    )
    bar.ax.set_xticklabels(["0", "Relative fit improvement over zero loss", "Peak"])
    fig.savefig("kestmap.png", dpi=175)
    print(len(events), "window rows checked across", len(summary), "fits")


if __name__ == "__main__":
    if "--pack" in sys.argv:
        pack()
    audit()
