"""Test whether short-template events extend across a large fraction of a cycle."""

from emberflank import read, base, write, np, retrieve, one


def run():
    windows = []
    bins = []
    summary = []
    for r in read(base / "emberblendinput.csv"):
        t, y, m, h = retrieve(r["file"])
        assert h == r["sha"]
        a = one(t, y, r)
        windows.extend(a)
        p, e = [float(r[k]) for k in ("period", "epoch")]
        u = np.rint((t - e) / p * 240).astype(int) % 240
        # Number of samples crossing half depth in the contiguous central trough
        f = np.array([np.median(y[u == j], axis=0) for j in range(240)])
        for j, (s, c) in enumerate(f):
            bins.append(dict(tic=r["tic"], phase=j / 240, n=sum(u == j), sap=s, pdc=c))
        ref = np.percentile(f[:, 0], 95)
        center = np.median(f[[-1, 0, 1], 0])
        half = (ref + center) / 2
        left, right = 0, 0
        if f[0, 0] < half:
            while left > -119 and f[left - 1, 0] < half:
                left -= 1
            while right < 119 and f[right + 1, 0] < half:
                right += 1
        mins = (
            (right - left + 1) * p * 1440 / 240
            if f[0, 0] < half and p / 240 < float(r["duration"])
            else np.nan
        )
        flux = np.median(y[:, 0]) * m[0]
        ratio = float(r["sap_loss"]) / flux
        row = dict(
            tic=r["tic"],
            days=p,
            mins=p * 1440,
            template=float(r["duration"]) * 1440,
            ref=ref,
            minimum=center,
            half_minutes=mins,
            target_flux=flux,
            depth_fraction=ratio,
        )
        summary.append(row)
        print(r["tic"], np.round(list(row.values())[1:], 4))
    write("emberblend.csv", summary)
    write("emberblendbins.csv", bins)
    write("emberblendwindows.csv", windows)


if __name__ == "__main__":
    run()
