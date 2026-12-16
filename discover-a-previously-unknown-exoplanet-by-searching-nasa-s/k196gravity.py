"""Verify the model comparisons and plot shifts of transit times around Kepler-196."""

from k196maps import read, plt, np


def run():
    fits = read("k196timing.csv")
    times = read("k196centers_model.csv")
    score = read("k196compare.csv")
    alt = read("k196adjust.csv")
    selected = [v for v in fits if float(v["b_mass"]) <= 5.0]
    assert len(selected) == 63 and all(
        float(v["step_delta"]) < 0.012 and float(v["err"]) < 0.0001 for v in selected
    )
    assert len(fits) == 123
    print("Converged", sum(float(v["err"]) < 0.0001 for v in fits), "of", len(fits))
    ink = "#142d46"
    colors = ["#00726f", "#c4511e"]
    fig, ax = plt.subplots(2, 1, figsize=(10.6, 6.5), sharex=True, facecolor="#faf9f5")
    fig.subplots_adjust(left=0.12, bottom=0.255, right=0.954, top=0.735, hspace=0.42)
    fig.text(
        0.055,
        0.91,
        "How close orbits could shift the transit times",
        fontsize=21,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.055,
        0.84,
        "Illustrative simulation  /  Kepler-196 b at 3 Earth masses and the proposed object at half an Earth mass",
        color=ink,
        size=11,
    )
    for j, label in enumerate(["b", "trial"]):
        q = [
            v
            for v in times
            if v["name"] == label and v["b_mass"] == "3.0" and v["trial_mass"] == "0.5"
        ]
        t = np.array([float(v["linear"]) for v in q])
        y = np.array([float(v["delay"]) for v in q])
        used = np.array([int(v["measured"]) == 1 for v in q])
        rms = np.sqrt(np.mean(y[used] ** 2))
        r = next(
            v for v in selected if v["b_mass"] == "3.0" and v["trial_mass"] == "0.5"
        )
        assert np.isclose(float(r[label + "_sample"]), rms)
        print(label, "timing RMS", round(rms, 2))
        for v in [score, alt]:
            vals = [
                float(z["change"])
                for z in v
                if z["name"] == label
                and z["trial_mass"] == "0.5"
                and z["b_mass"] == "3.0"
                and z.get("sample", "both") == "both"
            ]
            assert len(vals) == 4
            print("range", np.round([min(vals), max(vals)], 2))
        a = ax[j]
        a.set_facecolor("none")
        for spine in a.spines.values():
            spine.set_visible(False)
        a.axhline(0, color="#8399a5", lw=1)
        a.plot(t, y, color=colors[j], lw=1.5)
        a.scatter(t[used], y[used], color=colors[j], s=16)
        title = "Kepler-196 b" if not j else "Proposed 22.916-day object"
        a.set_title(
            title + f"    /    {rms:.1f} minutes RMS",
            loc="left",
            color=ink,
            size=11,
            weight="bold",
        )
        a.grid(axis="y", color="#dfe5e8", lw=0.7)
        a.set_ylabel("Minutes", color=ink)
        a.tick_params(length=0, pad=6, labelcolor=ink)
    ax[1].set_xlabel("Kepler time (BKJD)", color=ink, labelpad=9)
    fig.text(
        0.055,
        0.098,
        "Dots mark simulated times for cycles used in the detector analysis. Zero is the best straight-line schedule.",
        color=ink,
        size=10,
    )
    fig.text(
        0.055,
        0.048,
        "The two panels use different scales. The masses and circular starting orbits are assumptions.",
        color=ink,
        size=10,
    )
    fig.savefig("k196gravity.png", dpi=128)


if __name__ == "__main__":
    run()
