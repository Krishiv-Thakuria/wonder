"""Recompute the Kepler reserved-sector decisions using the stored event tables."""

from beatlock import ledger, key, read, np, defaultdict
from bisect import bisect_left


def verify():
    allowed = ledger("test")
    clocks = {key(r): r for r in read("beatpred.csv")}
    anchors = {r["kic"]: r for r in read("beatphases.csv")}
    controls = {r["kic"] for r in read("beatstars.csv") if r["hidden"]}
    a = read("beattest.csv")
    assert len(a) == len(clocks) == len({key(r) for r in a})
    dist = read("beatmax.csv")
    assert len(dist) == 8192
    cuts = {
        tag: sorted(max(float(r[tag + "_dip"]), float(r[tag + "_rise"])) for r in dist)
        for tag in ("first", "all")
    }
    assert all(x <= y for x, y in zip(cuts["first"], cuts["all"]))
    tails = defaultdict(list)
    for v in read("beattails.csv"):
        tail = tails[v["kic"]]
        assert int(v["position"]) == 1 + len(tail)
        tail.append(float(v["maximum"]))
    for v in tails.values():
        assert len(v) == 32 and v == sorted(v, reverse=True)
    assert len(tails) == 44
    events = defaultdict(list)
    for r in read("beatevents.csv"):
        assert (r["kic"], int(r["q"])) in allowed and key(r) in clocks
        events[key(r)].append(r)
    for r in a:
        k = r["kic"]
        assert all(r[f] == x for f, x in clocks[key(r)].items())
        control = k in controls
        assert int(r["control"]) == control
        b = anchors[k]
        p, e, d, m = map(float, (r["period"], r["epoch"], r["width"], r["mode"]))
        rows = events[key(r)]
        t = np.array([float(x["t"]) for x in rows])
        u = e + p * np.rint((t - e) / p)
        mid = u - m * d * np.sin(
            (u - 800) * 2 * np.pi / float(b["cycle"]) + float(b["phase"])
        )
        assert (np.abs(mid - t) <= 0.0105).all() and (np.diff(t) > 0).all()
        n = len(t)
        nq = len(set(x["q"] for x in rows))
        assert int(r["valid"]) == n and int(r["nq"]) == nq
        z = np.array([[float(x["pdc"]), float(x["sap"])] for x in rows]).reshape(-1, 2)
        positive = int(sum(z.min(axis=1) > 0))
        both = z.sum(axis=0) / np.sqrt(max(1, n))
        assert positive == int(r["positive"]) and np.allclose(
            both, [float(r["held_pdc"]), float(r["held_sap"])]
        )
        omit = (z.sum(0) - z.max(0)).min() / np.sqrt(n - 1) if n > 1 else 0.0
        assert np.isclose(min(both), float(r["weak"])) and np.isclose(
            omit, float(r["omit"])
        )
        weak = float(r["weak"])
        basic = positive >= 3 and nq >= 2 and weak >= 3.5 and omit >= 2.0
        assert int(r["basic"]) == basic
        for tag in ("first", "all"):
            apply = not control and (tag == "all" or int(r["rank"]) == 1)
            ge = 8192 - bisect_left(cuts[tag], weak)
            assert r[tag + "_ge"] == (str(ge) if apply else "")
            assert int(r[tag + "_pass"]) == (apply and basic and ge <= 408)
        if not control:
            ge = sum(v >= weak for v in tails[k])
            assert min(32, int(r["field_ge"])) == ge
            assert int(r["field_flag"]) == (basic and ge <= 8)
        else:
            assert not int(r["field_flag"])
    print("predictions", len(a), "windows", sum(len(z) for z in events.values()))
    print("cutoffs", cuts["first"][-409], cuts["all"][-409])
    for ctrl in (0, 1):
        for sign in (1, -1):
            b = [r for r in a if int(r["sign"]) == sign and int(r["control"]) == ctrl]
            print(
                "control",
                ctrl,
                "sign",
                sign,
                "n",
                len(b),
                [
                    sum(int(r[f]) for r in b)
                    for f in ("basic", "first_pass", "all_pass", "field_flag")
                ],
            )
            if ctrl:
                print(
                    "leading clocks above basic",
                    sum(int(r["rank"]) == 1 and int(r["basic"]) for r in b),
                )
            else:
                print(
                    [
                        (r["kic"], r["rank"], round(float(r["weak"]), 2), r["field_ge"])
                        for r in sorted(b, key=lambda x: -float(x["weak"]))[:6]
                    ]
                )


if __name__ == "__main__":
    verify()
