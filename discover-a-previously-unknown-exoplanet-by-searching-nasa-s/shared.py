"""Compare the top isolated events to stars on the same camera and dates."""

from spaced import *


def coincidences(rows):
    events = groups([f for r in rows for f in r.split()[-1].split(",")])
    byfield = {}
    for r in rows:
        for filename in r.split()[-1].split(","):
            h = fits.getheader(filename)
            byfield[(int(r.split()[0]), h["SECTOR"])] = h["CAMERA"]
    for r in events:
        r["cam"] = byfield[(r["tic"], r["sector"])]
    events.sort(key=lambda r: r["t"])
    t = np.array([r["t"] for r in events])
    for r in events:
        width = min(0.16, 0.5 * r["d"])
        i, j = np.searchsorted(t, [r["t"] - width, r["t"] + width])
        r["same"] = sum(
            v["tic"] != r["tic"] and v["sign"] == r["sign"] for v in events[i:j]
        )
        r["camera"] = sum(
            v["tic"] != r["tic"] and v["sign"] == r["sign"] and v["cam"] == r["cam"]
            for v in events[i:j]
        )
    return events


if __name__ == "__main__":
    rows = (
        Path(sys.argv[1]).read_text().splitlines()[int(sys.argv[2]) : int(sys.argv[3])]
    )
    events = coincidences(rows)
    triples = []
    for r in csv.DictReader(open("pairs.csv")):
        if int(r["count"]) != 3:
            continue
        k = int(r["tic"])
        s = int(r["sign"])
        p = float(r["p"])
        e = float(r["epoch"])
        ev = [x for x in events if x["tic"] == k and x["sign"] == s]
        q = [min(ev, key=lambda x: abs(x["t"] - e - i * p)) for i in range(3)]
        for i, obs in enumerate(q):
            for key in ["t", "same", "camera"]:
                r[key + str(i)] = obs[key]
        triples.append(r)
        print(
            k,
            s,
            round(p, 3),
            [int(x["same"]) for x in q],
            [int(x["camera"]) for x in q],
        )
    if triples:
        write("triples.csv", triples)
