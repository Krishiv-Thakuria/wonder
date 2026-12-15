"""APF-selected predictions for follow-up before comparing any DACE velocities."""

from legdace import base
from legorbit import read, write

if __name__ == "__main__":
    a = [
        r
        for r in read(base / "legtest.csv")
        if r["consistent"] == "1" and float(r["predict_gain"]) > 0
    ]
    assert len(a) == 11
    print(len(a))
    write("legshort.csv", sorted(a, key=lambda r: -float(r["stat"])))
