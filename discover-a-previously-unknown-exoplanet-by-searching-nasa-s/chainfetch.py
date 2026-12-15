"""Access only one set of quarters per invocation for the 51 catalog-selected fields."""

from beatfetch import run, path, leg, quarter
from beatlist import read, Path
import hashlib, sys


def verify(mode):
    expected = {r["kic"] for r in read("chainstars.csv")}
    # KIC 10788461 has just the Q10 light curve in both public directories.
    # It has no training dates and therefore cannot generate a forecast.
    if mode == "train":
        listing = Path("quarters/10788461.txt")
        if listing.exists():
            assert listing.read_text().split() == ["2011271113734"]
        expected.remove("10788461")
    rows = read("chainfiles_" + mode + ".csv")
    assert {v["kic"] for v in rows} == expected
    assert (
        len(rows)
        == len({r["sha"] for r in rows})
        == len({(r["kic"], r["q"]) for r in rows})
    )
    for v in rows:
        assert len(v["sha"]) == 64 and v["name"].startswith(
            "kplr" + v["kic"].zfill(9) + "-"
        )
        stamp = v["name"].split("-")[1].split("_")[0]
        assert int(v["q"]) == quarter[stamp] and mode == leg(quarter[stamp])
    print(
        mode,
        len(rows),
        "Kepler products",
        sum(int(v["n"]) for v in rows),
        "clean samples",
    )
    return {(r["kic"], int(r["q"])) for r in rows}


def fetch(mode):
    assert mode in ("train", "test")
    assert (
        hashlib.sha256(Path("chainpred.csv").read_bytes()).hexdigest()
        == "aa547faa71c993b1c978eaaa3a4eec100054cbdae37ec951d7f9793b2f091bd5"
    )
    stars = read("chainstars.csv")
    if mode == "train":
        assert all(
            not path(k["kic"], q).exists() for k in stars for q in range(1, 18, 3)
        )
    else:
        assert Path("chainclocks.csv").exists()
        assert (
            hashlib.sha256(Path("chainclocks.csv").read_bytes()).hexdigest()
            == Path("chainsha.txt").read_text().strip()
        )
    run(mode, fields="chainstars.csv", prefix="chainfiles_")
    verify(mode)


if __name__ == "__main__":
    fetch(sys.argv[1])
