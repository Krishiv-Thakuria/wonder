"""Select a disjoint set of long-baseline small-planet hosts and reserve sectors."""

from files109 import catalog, Path, defaultdict
from measure import write
import csv

base = Path(__file__).parent


def read(file):
    return list(csv.DictReader(open(file, encoding="utf-8-sig")))


def sector(name):
    return int(name.split("-")[1][1:])


def choose():
    skip = {
        r.split()[0]
        for f in ["additional.tsv", "batch.tsv", "hosts.txt"]
        for r in (base / f).read_text().splitlines()
        if r.strip()
    }
    rows = defaultdict(list)
    masks = defaultdict(set)
    periods = defaultdict(set)
    for f in ["toi", "ctoi", "ps"]:
        for r in read(f + ".csv"):
            k = r.get("TIC ID", r.get("tic_id", "")).replace("TIC ", "")
            if k in skip:
                continue
            p = float(r.get("Period (days)", r.get("pl_orbper", "")) or 0)
            if p <= 0:
                continue
            periods[k].add(p)
            if f == "ps":
                continue
            epoch = float(r.get("Epoch (BJD)", r.get("Transit Epoch (BJD)", "")) or 0)
            dur = float(r.get("Duration (hours)", r.get("Duration (hrs)", "")) or 0)
            if 2400000 < epoch < 2500000 and dur < 24 * p / 3:
                masks[k].add((p, epoch - 2457000, dur if dur > 0 else 2.0))
            if (
                f == "toi"
                and r["TFOPWG Disposition"] in ("KP", "CP", "PC")
                and 0 < float(r["Planet Radius (R_Earth)"] or 0) < 4
                and 0 < float(r["Stellar Radius (R_Sun)"] or 0) < 1.5
                and float(r["TESS Mag"] or 99) < 15
            ):
                rows[k].append(r)
    files = catalog(select=rows)
    out = []
    for k, rr in rows.items():
        fs = files[k]
        if len(fs) < 10 or sector(fs[-1]) - sector(fs[0]) < 24 or not masks[k]:
            continue
        r = rr[0]
        R = float(r["Stellar Radius (R_Sun)"])
        mag = float(r["TESS Mag"])
        mass = float(r["Stellar Mass (M_Sun)"] or 0)
        if not 0.06 < mass < 3:
            mass = R
        proxy = R**2 * 10 ** (0.2 * (mag - 10)) / len(fs) ** 0.5
        test = fs[1::3]
        train = [f for f in fs if f not in test]
        assert len(test) >= 3 and not set(train).intersection(test)
        out.append(
            dict(
                tic=k,
                toi=r["TOI"].split(".")[0],
                n=len(fs),
                radius=R,
                mass=mass,
                mag=mag,
                small=len(rr),
                proxy=proxy,
                periods=" ".join(map(str, sorted(periods[k]))),
                masks="|".join(",".join(map(str, u)) for u in sorted(masks[k])),
                train=" ".join(train),
                test=" ".join(test),
            )
        )
    out.sort(key=lambda r: (r["proxy"], r["tic"]))
    return out


if __name__ == "__main__":
    data = choose()
    print("eligible", len(data), sum(r["n"] for r in data), flush=True)
    # Bound the number of archive transfers in the first experiment.
    first = data[:60]
    print(
        "first",
        len(first),
        sum(len(r["train"].split()) for r in first),
        sum(len(r["test"].split()) for r in first),
        flush=True,
    )
    if first:
        write("sample109.csv", first)
