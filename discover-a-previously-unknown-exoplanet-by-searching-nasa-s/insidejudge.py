"""Score each unopened set independently, then combine without retuning."""

from insidesearch import (
    prefix,
    source,
    targetlist,
    groups,
    series,
    parts,
    summarize,
    remove,
    np,
    write,
    sys,
)
from suncheck import summ, bins, direct

B = 131072


def training(r):
    return (
        float(r["z"]) >= 5.2
        and float(r["stat"]) >= 4.5
        and int(r["nq"]) >= 5
        and float(r["positive"]) >= 0.65 * float(r["nq"])
        and float(r["residual"]) >= 3.5
    )


def assess(a, r):
    sign = int(r["sign"])
    m, qs = parts(a, r, sign)
    direct(a, r, m * np.array([sign, sign, 1, 1, 1, 1])[None, :, None])
    wave, _ = parts(remove(a, r, int(r["harmonic"])), r, sign)
    return m, wave, qs


def joined(a, b):
    return np.minimum(summ(np.concatenate([a, b])), 2.0 + np.minimum(summ(a), summ(b)))


def evaluate(k, a, b, forecasts, previous=None):
    final = previous is not None
    detail = []
    rng = np.random.default_rng([int(k), 960040])
    shift = {q: rng.integers(0, bins, B) for q, *_ in a + b}
    maximum = np.full(B, -1e6)
    results = []
    for r in forecasts:
        name = {x: r[x] for x in ["kic", "sign", "rank", "p", "e", "width"]}
        label = (k, r["sign"], r["rank"])

        def test(data):
            if data:
                return assess(data, r)
            zero = np.zeros((1, 6, bins))
            return zero, zero, [-1]

        u, uw, uq = test(a)
        m, w, qq = test(b) if final else (u, uw, uq)
        info = summarize(m)
        for q, x in zip(qq, m):
            detail.append(
                dict(
                    **name,
                    q=q,
                    **dict(
                        zip(
                            ["corr", "raw", "info", "num_cor", "num_raw", "den"],
                            x[:, 0],
                        )
                    ),
                )
            )
        result = dict(
            **name, eligible=int(training(r)), **info, residual=summarize(w)["stat"]
        )
        if final:
            row = previous[label]
            assert row["p"] == r["p"] and row["e"] == r["e"]
            np.testing.assert_allclose(float(row["stat"]), summarize(u)["stat"])
            stat = joined(u[:, :, :1], m[:, :, :1])[0]
            reduced = joined(uw[:, :, :1], w[:, :, :1])[0]
            total = summarize(np.concatenate([u, m]))
            result.update(
                check=row["stat"],
                combined=stat,
                clean=reduced,
                depth_all=total["depth"],
                sap_all=total["sap"],
                signs=total["positive"],
                quarters=total["nq"],
            )
            shift[-1] = np.zeros(B, dtype=int)
            for i in range(0, B, 4096):

                def rotate(t, qs):
                    return np.stack(
                        [y[:3, shift[q][i : i + 4096]] for q, y in zip(qs, t)]
                    )

                vals = joined(rotate(u, uq), rotate(m, qq))
                maximum[i : i + 4096] = np.maximum(maximum[i : i + 4096], vals)
        results.append(result)
    if final:
        for r in results:
            ge = int(sum(maximum >= r["combined"]))
            adjusted = min(1.0, 256 * (ge + 1) / (B + 1))
            passed = (
                r["eligible"]
                and r["combined"] >= 4.4
                and r["clean"] >= 3.5
                and r["signs"] >= 0.65 * r["quarters"]
                and adjusted <= 0.05
            )
            r.update(ge=ge, adjusted=adjusted, passed=int(passed))
    return results, detail


def measure(batch, final=False):
    tag = prefix(batch)
    stage = "confirm" if final else "check"
    pred = source(tag + "pred.csv")
    targets = {r["kic"]: r for r in targetlist(batch)}
    tables = {
        s: groups(batch, s)
        for s in (["train", "check", "confirm"] if final else ["train", "check"])
    }
    hashes = set()
    names = set()
    idx = source(tag + "index.csv")
    assert len({v["kic"] for v in idx}) == 32
    for name, table in tables.items():
        visits = [r for v in table.values() for r in v]
        fs = {v["name"] for v in visits}
        assert fs == {
            v["name"]
            for v in idx
            if v["kic"] in tables["train"] and v["sample"] == name
        }
        assert not hashes.intersection(
            r["sha"] for r in visits
        ) and not fs.intersection(names)
        hashes.update(r["sha"] for r in visits)
        names.update(fs)
        print(name, len(table), len(fs), sum(int(r["n"]) for r in visits), flush=True)
    assert len(names) == len(hashes)
    previous = (
        {(v["kic"], v["sign"], v["rank"]): v for v in source(tag + "checkscore.csv")}
        if final
        else {}
    )
    out = []
    detail = []
    for k in tables["train"]:
        forecasts = [r for r in pred if r["kic"] == k]
        if not forecasts:
            continue
        assert len(forecasts) == 10
        a = series(tables["check"][k], targets[k])
        b = series(tables["confirm"][k], targets[k]) if final else []
        results, details = evaluate(k, a, b, forecasts, previous if final else None)
        detail.extend(details)
        print(
            k,
            len(a),
            len(b),
            sum(v["eligible"] for v in results),
            sum(v.get("passed", 0) for v in results),
            flush=True,
        )
        out.extend(results)
    assert len(out) == len(pred)
    write(tag + stage + "score.csv", out)
    write(tag + stage + "parts.csv", detail)
    for sign in ["1", "-1"]:
        rows = [r for r in out if r["eligible"] and r["sign"] == sign]
        print(
            sign,
            len(rows),
            sum(r["stat"] >= 2.4 for r in rows),
            sum(r.get("passed", 0) for r in rows),
        )


if __name__ == "__main__":
    measure(int(sys.argv[1]), "--final" in sys.argv)
