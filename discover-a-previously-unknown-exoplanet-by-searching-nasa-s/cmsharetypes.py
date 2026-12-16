"""How sensitive is the timing comparison to geometry and the way the light is processed?"""

from cmshare import source, data, check, np, dates, statekeys, write
from cmshape import array


def main():
    out = []
    ref = {r["sector"]: r for r in source("cmsharevisits.csv") if int(r["run"]) == 0}
    for channel in ["sap6", "sap0", "pdc6", "pdc0"]:
        d = data(channel[:3], int(channel[3]))
        for group in ["plane", "tilt", "radial", "free"]:
            path = (
                f"cmleave_{channel}.csv"
                if group == "free"
                else f"cmquiet_{channel}.csv"
            )
            params = [r for r in source(path) if r.get("group", "free") == group]
            rows = []
            for s in dates:
                if s in [24, 25]:
                    continue
                a = d[d[:, 4] == s]
                r = next(v for v in params if v["omit"] == str(s))
                control = dict(
                    n=len(a), sector=s, earth=r["earth"], gain=r["test"], run=0, shift=0
                )
                v = check(control, a, array(r, statekeys))
                if group == "plane" and channel == "sap6":
                    for k, x in v.items():
                        assert abs(float(x) - float(ref[str(s)][k])) < 1e-6, (
                            s,
                            k,
                            x,
                            ref[str(s)][k],
                        )
                rows.append(dict(channel=channel, model=group, **v))

            def improvement(exclude=[]):
                return round(
                    sum(v["change"] for v in rows if v["sector"] not in exclude), 2
                )

            print(
                channel,
                group,
                improvement(),
                improvement([26]),
                improvement([16, 26]),
                improvement([16, 26, 86]),
                sum(q["change"] > 0 for q in rows),
                flush=True,
            )
            out.extend(rows)
    write("cmsharetypes.csv", out)


if __name__ == "__main__":
    main()
