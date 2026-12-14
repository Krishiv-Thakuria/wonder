"""Repeat the synthetic position check for TOI-1438 and the 13.7 arcsec neighbor."""

from injection6257 import pairs, stats, Path, np, csv, write
from rv1438 import P, E
from tpf1438 import names
from transit1438 import known

if __name__ == "__main__":
    root = Path("inject1438")
    root.mkdir(exist_ok=True)
    center = (280.923772, 74.93784)
    clocks = {"signal": (P, E, 0.07)}
    for j, (p, e) in enumerate(known):
        clocks["known" + str(j)] = (p, e, [1.04, 1.67][j] / 24)
    tab = list(csv.DictReader(Path(__file__).with_name("neighbors1438.csv").open()))
    positions = np.array([[float(r["east"]), float(r["north"])] for r in tab[:2]])
    rows = []
    for f in sorted(names()):
        cache = root / (Path(f).stem + ".csv")
        if not cache.exists():
            pairs("spoc", f, cache, center, clocks, positions, 107)
        if cache.exists():
            rows.extend(csv.DictReader(cache.open()))
    write("injected1438.csv", stats(rows, "spoc"))
