"""Audit convergence, admissibility and photometric changes for the eccentric models."""

from k196maps import read, np
from collections import Counter


def run():
    info = read("k196ecc.csv")
    summary = read("k196eccscore.csv")
    circular = read("k196compare.csv")
    for mass in [3.0, 5.0]:
        cases = [v for v in info if float(v["b_mass"]) == mass]
        assert len(cases) == 1025
        print("mass", mass, Counter(v["status"] for v in cases))
        ok = [r for r in cases if r["status"] == "ok"]
        assert all(
            float(r["step_delta"]) <= 0.1
            and max(float(r[k]) for k in ["eb", "ex"]) <= 0.03
            for r in ok
        )
        ids = {r["index"] for r in ok}
        print(
            "smallest RMS in minutes",
            *[round(min(float(r[k]) for r in ok), 2) for k in ["brms", "xrms"]],
        )
        for order in ["1", "2"]:
            for key in ["pdc", "sap"]:
                a = [
                    r
                    for r in summary
                    if float(r["b_mass"]) == mass
                    and r["order"] == order
                    and r["key"] == key
                ]
                assert len(a) == 2 * len(ids)
                both = np.zeros(len(ids))
                for label in ["trial", "b"]:
                    b = {r["index"]: r for r in a if r["name"] == label}
                    assert set(b) == ids
                    circ = next(
                        v
                        for v in circular
                        if v["sample"] == "both"
                        and float(v["b_mass"]) == mass
                        and v["trial_mass"] == "0.5"
                        and v["order"] == order
                        and v["key"] == key
                        and v["name"] == label
                    )
                    assert abs(float(circ["score"]) - float(b["0"]["score"])) < 0.001
                    ref = [
                        float(v["score"]) ** 2 - float(v["change"]) for v in b.values()
                    ]
                    assert np.ptp(ref) < 1e-6
                    both += np.array([float(b[r["index"]]["change"]) for r in ok])
                print(
                    order,
                    key,
                    "best change",
                    round(both.max(), 2),
                    "index",
                    ok[both.argmax()]["index"],
                    "better",
                    sum(both > 0),
                )


if __name__ == "__main__":
    run()
