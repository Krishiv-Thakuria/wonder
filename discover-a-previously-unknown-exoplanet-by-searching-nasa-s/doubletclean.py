"""Clean full-frame binary photometry at either native cadence."""

from doubletlist import systems, Path, filename, np, read, write
from twinclean import (
    eclipses,
    centered,
    background,
    pos,
    gaussian_filter1d,
    uniform_filter1d,
    median_filter,
    mad,
)


def fetch(r, mode, table):
    source = {v["name"]: v for v in table if v["tic"] == r["tic"]}
    obs = []
    for s in map(int, r[mode].split()):
        name = filename(r["tic"], s)
        if name not in source:
            return None
        if int(source[name]["n"]) < 800:
            continue
        with np.load(Path("qlpcache") / (name + ".npz")) as f:
            assert str(f["sha"]) == source[name]["sha"] and len(f["t"]) == int(
                source[name]["n"]
            )
            obs.append((s, f["t"], f["y"].astype(float)))
    return obs


def profile(ph, z, ok, nb):
    j = np.rint(ph * nb).astype(int) % nb
    # Masked phase bins contribute no weight.
    n = np.bincount(j[ok], minlength=nb)
    w = np.minimum(n, 70.0) * (n >= 4)
    a = np.zeros((nb, 2))
    for k in np.flatnonzero(w):
        a[k] = np.median(z[ok & (j == k)], axis=0)

    def blur(x):
        return gaussian_filter1d(x, 1.4, mode="wrap", axis=0)

    q = blur(w[:, None] * a) / blur(w[:, None]).clip(1e-5)
    return np.column_stack(
        [np.interp(ph * nb % nb, np.arange(nb), y, period=nb) for y in q.T]
    )


def clean(t, y, g):
    # Poor-quality gaps can outnumber consecutive measurements.
    cadence = np.percentile(np.diff(t), 15)
    assert min(abs(cadence * 86400 - n) for n in (600, 200)) < 0.3
    ph = (t - g["ep"]) / g["pb"]
    half = g["mask"] + 0.6 * cadence / g["pb"]
    mask = (abs(centered(ph)) > half) & (abs(centered(ph - g["phase"])) > half)
    t, y, ph = t[mask], y[mask], ph[mask]
    if len(t) < 450:
        return None
    # A separate clock for trend estimation only, retaining actual timestamps for the planet.
    dj = np.rint(np.diff(t) / cadence).astype(int)
    assert np.all(dj > 0)
    clock = np.r_[0, np.cumsum(dj)] / 720
    noise = mad(np.diff(y, axis=0)[dj == 1], axis=0, scale="normal") / np.sqrt(2)
    if not np.isfinite(noise).all() or noise.min() <= 0:
        return None
    width = int(round(0.047 / cadence)) * 2 + 1
    high = ((y - median_filter(y, (width, 1), mode="nearest")) / noise).min(1)
    hot = t[(high > 6.5) | (uniform_filter1d(high.clip(-3, 9), 3) > 4.3)]
    quiet = np.searchsorted(hot, t - 42 / 1440) == np.searchsorted(
        hot, t + 9 / 1440, side="right"
    )
    ok = quiet.copy()
    if ok.sum() < 300:
        return None
    nb = int(np.clip(g["pb"] / cadence * 0.7, 64, 240))
    # Learn repeating variability first, then alternate the orbital and temporal trends.
    sky = np.zeros_like(y)
    for step in range(3):
        binary = profile(ph, y - sky, ok, nb)
        f = y - binary
        sky, q = background(clock, f, ok, 0.19 / (cadence * 720))
        z = f - sky
        ok = quiet & q & (abs(z / noise) < 4.5).all(axis=1)
        if ok.sum() < 300:
            return None
    ok = quiet & q
    sd = mad(z[ok], axis=0, scale="normal")
    if min(sd) <= 0 or not np.isfinite(sd).all():
        return None
    return t[ok], z[ok], sd


def prepare(obs, g, plant=None):
    data = []
    for s, t, y in obs:
        if plant is not None:
            y = y - plant(t)[:, None]
        v = clean(t, y, g)
        if v is not None:
            data.append((s, *v))
    return data


def audit(r, obs):
    if len(obs) < 2:
        return "coverage", None, []
    try:
        g, times = eclipses(r, obs)
    except (AssertionError, ValueError, np.linalg.LinAlgError):
        return "clock", None, []
    if (
        len(times) < 4
        or len({v["sector"] for v in times}) < 2
        or g["maxmin"] > 20
        or abs(g["phase"] - 0.5) > 0.015
        or g["mask"] > 0.14
    ):
        return "eclipse", None, times
    g.update(da=0.80 * r["ra"] / g["ab"], db=0.80 * r["rb"] / g["ab"])
    return "ok", g, times


def run():
    status = []
    stars = []
    clocks = []
    sizes = []
    files = read(Path("doublettrain.csv"))
    for r in systems():
        obs = fetch(r, "train", files)
        if obs is None:
            continue
        code, g, seq = audit(r, obs)
        clocks.extend(seq)
        if code == "ok":
            data = prepare(obs, g)
            if len(data) < 2:
                code = "clean"
            else:
                stars.append(g)
                for s, t, z, sd in data:
                    sizes.append(
                        dict(tic=r["tic"], sector=s, n=len(t), corr=sd[0], sap=sd[1])
                    )
        status.append(dict(tic=r["tic"], status=code, available=len(obs)))
        print(
            r["tic"],
            code,
            len(obs),
            [len(t) for s, t, y, q in data] if code == "ok" else "",
            flush=True,
        )
    if stars:
        write("doubletstars.csv", stars)
        write("doubletstatus.csv", status)
        write("doubletclock.csv", clocks)
        write("doubletclean.csv", sizes)


if __name__ == "__main__":
    run()
