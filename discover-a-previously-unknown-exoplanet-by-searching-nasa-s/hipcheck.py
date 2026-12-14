"""TIC 447536804, frozen prediction, raw flux and pointing checks."""

from motion import *
from measure import write
from rapid import plt

P, E, D = 8.028271186151134, 4075.107654590132, 0.12375


def summary2(q):
    return np.array(
        [len(q), sum(q > 0), q.mean(), q.std(ddof=1) / np.sqrt(len(q))]
    ).round(2)


def sample(data, epoch=E, width=D, method=1):
    rows = []
    for s, a in data:
        q = measure(a, P, epoch, width, method)
        if len(q):
            rows.append(np.column_stack([q, np.full(len(q), s)]))
    return np.vstack(rows)


def plot(data):
    fig, axs = plt.subplots(1, 2, figsize=(9, 4), layout="constrained", sharey=True)
    for ax, recent in zip(axs, [True, False]):
        pairs = []
        for s, a in data:
            if (s >= 100) != recent:
                continue
            t = a[:, 0]
            for n in np.unique(np.round((t - E) / P)):
                u = (t - E - n * P) * 24
                i = abs(u) < 7
                u = u[i]
                y = a[i, 2]
                b = abs(u) > 2.35
                if min(sum(u < -2.35), sum(u > 2.35), sum(abs(u) < 1.2)) < 25:
                    continue
                z = y - np.polyval(np.polyfit(u[b], y[b], 1), u)
                pairs.extend(zip(u, z))
        x, y = np.array(pairs).T
        for h in np.arange(-5.5, 5.51, 0.5):
            z = y[abs(x - h) < 0.25]
            if len(z) > 2:
                ax.errorbar(
                    h,
                    np.mean(z),
                    np.std(z) / np.sqrt(len(z)),
                    color="#146789",
                    ms=4,
                    fmt="o",
                )
        ax.axhline(0, color="gray", lw=0.7)
        ax.axvspan(-D * 12, D * 12, color="#faad43", alpha=0.2)
        ax.set(
            title="Sectors 100–103" if recent else "Sectors 12 and 39",
            xlabel="Hours from predicted center",
        )
    axs[0].set_ylabel("Relative flux (ppm)")
    fig.suptitle("HIP 82633    /    fixed period 8.028271 days")
    fig.savefig("hip.png", dpi=160)


if __name__ == "__main__":
    data = [loadfile(f) for f in sorted(glob.glob("*447536804-*_lc.fits"))]
    assert len(data) == 6
    q = sample(data)
    np.savetxt(
        "hip.csv",
        q,
        delimiter=",",
        header="cycle,sap_ppm,pdc_ppm,east_mas,north_mas,sector",
        fmt="%.6f",
    )
    for method in [0, 1, 2]:
        z = sample(data, method=method)
        print("pointing", method, summary2(z[:, 1]), summary2(z[:, 2]))
    for k in [3, 4]:
        print("centroid", k, summary2(q[:, k]))
    for sub in [
        q[q[:, 5] < 100],
        q[q[:, 5] >= 100],
        q[q[:, 0] % 2 == 0],
        q[q[:, 0] % 2 == 1],
        sample(data, E + P / 2),
    ]:
        print("group", summary2(sub[:, 2]), summary2(sub[:, 1]))
    for d in [0.07, 0.10, 0.14, 0.18, 0.22]:
        print("width", d, summary2(sample(data, width=d)[:, 2]))
    plot(data)
