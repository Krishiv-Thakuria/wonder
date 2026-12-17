"""Use other listed short flares in CM Dra to estimate the shape of the late S26 peak."""

from cmreview import read, np, score, cho_solve, cho_factor, csv
from cmreviewcatalog import catalog
from cmreviewbank import unpack
from cmquick import FILES
from cmreview import hashlib, Path, urlopen


def readobs(s):
    if s == 56:
        f, sha = FILES[56]
    else:
        row = next(r for r in read("cmdra_search.csv") if int(r["sector"]) == s)
        f, sha = row["name"], row["sha"]
    cache = Path("compact109") / (f + ".npz")
    if cache.is_file():
        with np.load(cache) as z:
            assert str(z["sha"]) == sha
            return z["t"], z["y"].astype(float)
    path = Path(f)
    if not path.is_file():
        with urlopen(
            f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04}/0000/0001/9957/4208/{f}",
            timeout=120,
        ) as response:
            b = response.read()
        assert hashlib.sha256(b).hexdigest() == sha
        with path.open("xb") as out:
            out.write(b)
    b = path.read_bytes()
    assert hashlib.sha256(b).hexdigest() == sha
    a = unpack(f, b)
    return a[:, 0], a[:, 1:].astype("f4").astype(float)


from cmquick import BINARY, ECLIPSE
from cmreviewcounts import save


def train():
    selected = catalog()
    (event,) = [r for r in selected if r["peak_time"] == "2011.697766"]
    series = {}
    curves = []
    grid = np.arange(-32, 62, 2)
    for r in selected:
        s = int(r["sector"])
        if (
            s == 26
            or not r.get("timescale")
            or float(r["timescale"]) > 2 * float(event["timescale"])
        ):
            continue
        peak = float(r["peak_time"])
        if abs((peak - ECLIPSE + BINARY / 4) % (BINARY / 2) - BINARY / 4) < 0.105:
            continue
        if s not in series:
            series[s] = readobs(s)
        t, y = series[s]
        u = (t - peak) * 1440
        region = abs(u) < 0.3
        if sum(region) != 1:
            continue
        h = np.argmin(abs(u))
        ids = h + grid // 2
        if min(ids) < 0 or max(ids) >= len(t) or np.max(abs(u[ids] - grid)) > 0.3:
            continue
        flux = y[ids, 1]
        off = (grid <= -12) | (grid >= 40)
        flux = flux - np.polyval(np.polyfit(grid[off], flux[off], 1), grid)
        height = flux[grid == 0][0]
        if height < 3000:
            continue
        curves.append(flux / height)
    template = np.median(curves, axis=0)
    template[(grid < -4) | (grid > 32)] = 0
    template = np.maximum(template, 0)
    save(
        "cmreviewpulse.csv",
        [
            dict(minutes=x, relative=y, events=len(curves))
            for x, y in zip(grid, template)
        ],
    )
    print(len(curves), np.round(template, 3))


def compare():
    data = [
        r for r in read("cmreviewdata.csv") if r["sector"] == "26" and r["part"] == "2"
    ]

    def col(k):
        return np.array([float(r[k]) for r in data])

    t, y = col("time"), col("ppm")
    ph = (t - 2011.697766) * 1440
    shape = read("cmreviewpulse.csv")
    grid, vals = np.array(
        [(float(r["minutes"]), float(r["relative"])) for r in shape]
    ).T
    z = np.interp(ph, grid, vals)
    names = list(data[0])[4:10]
    M = np.column_stack([col(k) for k in names])
    g = score(t, y, M)
    dt = abs(t[:, None] - t[None, :]) * 1440 * np.sqrt(3)
    C = np.eye(len(y)) * 2137529.337023552
    for scale, v in [(4, 163146.66816885298), (360, 4098159.0234627593)]:
        C += v * (1 + dt / scale) * np.exp(-dt / scale)
    X = np.column_stack([np.ones(len(t)), t - t.mean()])
    W = cho_solve(cho_factor(C), np.column_stack([X, z]))
    v = W[:, 2] - W[:, :2] @ np.linalg.solve(X.T @ W[:, :2], X.T @ W[:, 2])
    info = z @ v
    amplitudes = np.maximum(0, v @ np.column_stack([y, y[:, None] + M]) / info)
    delta = g + info * (amplitudes[1:] ** 2 - amplitudes[0] ** 2)
    print(np.round(amplitudes, 1), np.round(delta, 2))
    save(
        "cmreviewpulsefit.csv",
        [
            dict(model=k, original=a, adjusted=b, peak_null=amplitudes[0], peak_model=h)
            for k, a, b, h in zip(names, g, delta, amplitudes[1:])
        ],
    )


if __name__ == "__main__":
    train()
    compare()
