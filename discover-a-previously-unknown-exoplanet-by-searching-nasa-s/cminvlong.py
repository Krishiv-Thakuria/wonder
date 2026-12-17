"""Score the previously excluded long events using fits to the 13 short pairs."""

from cminvlight import read, write, period, epoch, signal, flux, np, evaluate


def tracks(omitted):
    a = [
        r
        for r in read("cminvlight.csv")
        if (r["sector"], r["side"], r["noise"], r["chosen"])
        == (str(omitted), "1", "1500", "1")
    ]
    assert len(a) == 10
    for r in a:
        x = np.array(
            [
                1 / float(r["period"]),
                float(r["phase"]),
                (float(r["epoch"]) - epoch) * 1440,
                (float(r["outer"]) - period) * 1440,
            ]
        )
        yield r, x


def run():
    rows = []
    trials = [
        z
        for s in (56, 16, 52, 57, 58, 59, 76, 78, 79, 82, 83, 84, 85, 86)
        for z in tracks(s)
    ]
    for visit, n in [(24, -13), (25, -12), (26, -11)]:
        u, y, cycle, c = flux(visit, "sap", n)
        assert cycle == n
        m = np.column_stack([signal(x, int(r["unequal"]), u, n, c) for r, x in trials])
        for sign, amp, U, I in evaluate(u, y, m):
            for i, (r, x) in enumerate(trials):
                v = m[sign * u > 0, i]
                rows.append(
                    dict(
                        omit=0 if r["sector"] == "56" else int(r["sector"]),
                        rank=r["rank"],
                        unequal=r["unequal"],
                        period=r["period"],
                        sector=visit,
                        side=sign,
                        n=len(v),
                        exposures=sum(v > 700),
                        noise=amp,
                        U=U[i],
                        I=I[i],
                        gain=2 * U[i] - I[i],
                    )
                )
    write("cminvlong.csv", rows)
    for tag in ("0", "1"):
        for rank in range(1, 6):
            a = [
                r
                for r in rows
                if r["rank"] == str(rank)
                and r["unequal"] == tag
                and r["noise"] == 1500
                and r["omit"] == 0
            ]
            print(
                tag,
                rank,
                [int(r["exposures"]) for r in a],
                np.round([r["gain"] for r in a], 1),
                round(sum(r["gain"] for r in a), 1),
            )


if __name__ == "__main__":
    run()
