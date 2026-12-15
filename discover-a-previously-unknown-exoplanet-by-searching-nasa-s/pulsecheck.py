"""Score fixed early-orbit delays on the later part of each pulsar's monitoring span."""

from hashlib import sha256
from pathlib import Path

from legtest import draws, reference
from pulsemodel import model, np, project, read, records, wave, write

digest = "9e2422a3d82fe24268393cd023651e5eb52266811107c9db43bca6c28e8948bd"


def metric(block, u):
    ids, i = np.unique(block, return_inverse=True)
    v = np.bincount(i, weights=u)
    scale = np.linalg.norm(v)
    assert scale > 0
    return dict(zip(ids, v / scale)), sum(v) / scale, np.max(v)


def compare(rows, r, info):
    d, raw = model(rows, info)
    t, w, q, z, f = d
    assert np.all(np.floor(t + 56000.5) >= int(info["split"]))
    assert len(rows) == int(info["late_rows"])
    g = project(
        w * wave(t, 1 / float(r["period"]), float(r["cos"]), float(r["sin"])), q
    )
    norm = g @ g
    assert norm > 0
    u = z * g
    days = np.floor(t + 0.5)
    front = days <= np.median(np.unique(days))
    lo = f < 1000.0
    low, high = [len(np.unique(days[m])) for m in (lo, ~lo)]
    a, stat, best = metric(np.floor(t / 60), u)
    b, second, _ = metric(np.floor(t / 120), u)
    amp = sum(u) / norm
    bands = low < 8 or high < 8 or (sum(u[lo]) > 0 and sum(u[~lo]) > 0)
    gain = (2 * sum(u) - norm) / (z @ z)
    consistent = (
        gain > 0
        and 1 / 3 <= amp <= 3
        and u[front].sum() > 0
        and u[~front].sum() > 0
        and sum(u) > best
        and g @ raw > 0
        and bands
    )
    record = dict(
        **r,
        late_n=len(t),
        late_days=len(set(days)),
        n60=len(a),
        n120=len(b),
        df_late=len(t) - q.shape[1],
        stat=stat,
        stat120=second,
        scale=amp,
        raw=g @ raw / norm,
        gain=gain,
        first=sum(u[front]) / norm,
        last=sum(u[~front]) / norm,
        after_top=(sum(u) - best) / norm,
        nlow=low,
        nhigh=high,
        low_part=sum(u[lo]) / norm,
        high_part=sum(u[~lo]) / norm,
        consistent=int(consistent),
    )
    return record, a, b


def run():
    assert sha256(Path("pulsepred.csv").read_bytes()).hexdigest() == digest
    info = {v["name"]: v for v in read("pulseinfo.csv")}
    obs = records("pulselate.csv")
    results = []
    blocks, coarse = [], []
    for r in read("pulsepred.csv"):
        k = r["name"]
        v, a, b = compare(obs[k], r, info[k])
        results.append(v)
        blocks.append(a)
        coarse.append(b)
    assert len(results) == 124
    matrix = reference(blocks)
    largest = matrix.max(1)
    alt = reference(coarse).max(1)
    for j, r in enumerate(results):
        n = int(sum(largest >= r["stat"] - 1.0e-10))
        m = int(sum(alt >= r["stat120"] - 1.0e-10))
        r.update(
            local_ge=int(sum(matrix[:, j] >= r["stat"] - 1.0e-10)),
            max_ge=n,
            coarse_ge=m,
            passed=int(
                r["consistent"]
                and (n + 1) / (draws + 1) <= 0.05
                and (m + 1) / (draws + 1) <= 0.05
            ),
        )
    write("pulsetest.csv", results)
    print(
        "consistent",
        sum(r["consistent"] for r in results),
        "passed",
        sum(r["passed"] for r in results),
        "thresholds",
        np.quantile(largest, 0.95),
        np.quantile(alt, 0.95),
    )
    for r in sorted(results, key=lambda x: -x["stat"])[:6]:
        print(
            r["name"],
            round(float(r["period"]), 4),
            np.round([r["stat"], r["stat120"], r["scale"], r["raw"]], 3),
            r["max_ge"],
            r["coarse_ge"],
            r["consistent"],
        )


if __name__ == "__main__":
    run()
