"""Test both masked searches on the same reserved Kepler quarters."""

from suncheck import bins, parts, summ, summarize
from sunrise import base, manifests, np, read, rows_for, series, stars, write
from suntiming import augmented

draws = 65536


def run():
    pool = manifests()
    fields = read(base / "sunfields.csv")
    masks = stars()
    lists = [read(base / f) for f in ["sunpredict.csv", "suntiming.csv"]]
    output = []
    quarters = []
    for i, field in enumerate(fields):
        k = field["kic"]
        rows = rows_for(k, pool[k], "check")
        assert len(rows) == int(field["check"])
        rng = np.random.default_rng(int(k) + 16820)
        shifts = {int(r["q"]): rng.integers(0, bins, draws) for r in rows}
        maximum = np.full(draws, -1e6)
        table = []
        for method, source in enumerate(lists):
            trials = [r for r in source if r["kic"] == k]
            if not trials:
                continue
            m = augmented(k, masks[k]) if method else masks[k]
            a = series(rows, m)
            for r in trials:
                s = int(r["sign"])
                bank, qs = parts(a, r, s)
                observed = summarize(bank)
                b = np.array([v[:3, u] for v, u in zip(bank, [shifts[q] for q in qs])])
                assert b.shape == (len(qs), 3, draws)
                scores = summ(b)
                maximum = np.maximum(maximum, scores)
                tag = {"kic": k, "method": method, "sign": s, "rank": r["rank"]}
                for q, v in zip(qs, bank):
                    quarters.append(
                        dict(
                            **tag,
                            q=q,
                            c=v[0, 0],
                            r=v[1, 0],
                            info=v[2, 0],
                            pdc_num=v[3, 0],
                            sap_num=v[4, 0],
                            weight=v[5, 0],
                        )
                    )
                table.append(
                    dict(
                        **tag,
                        p=r["p"],
                        e=r["e"],
                        width=r["width"],
                        fourier=r["z"],
                        training=r["stat"],
                        individual=int(sum(scores >= observed["stat"])),
                        **observed,
                    )
                )
        for v in table:
            ge = int((maximum >= v["stat"]).sum())
            adj = min(1, (ge + 1) * len(fields) / (draws + 1))
            ok = (
                adj <= 0.05
                and float(v["fourier"]) >= 5.5
                and float(v["training"]) >= 4
                and v["stat"] >= 4
                and v["positive"] >= 0.75 * v["nq"]
                and v["nq"] >= 2
            )
            v.update(ge=ge, adjusted=adj, passed=int(ok))
        output.extend(table)
        print(
            i,
            k,
            len(table),
            round(max(r["stat"] for r in table), 2),
            sum(r["passed"] for r in table),
            flush=True,
        )
    write("sunhold.csv", output)
    write("sunquarters_hold.csv", quarters)


if __name__ == "__main__":
    run()
