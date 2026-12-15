"""Run the matched binary-phase search. Only the training split is read here."""

from cbphase import Path, read, write, scan
from cbscan import select
import sys


def run():
    control = "--controls" in sys.argv
    tag = "phasecontrol" if control else "phase"
    fields = read("cbcontrols.csv" if control else "cbstars.csv")
    folder = Path("phases")
    folder.mkdir(exist_ok=True)
    rows = []
    for v in fields:
        k = v["kic"]
        f = folder / (k + ".csv")
        if not f.is_file():
            if "--ready" in sys.argv:
                ids = [
                    a.split()[1]
                    for a in Path("cbtrain.log").read_text().splitlines()
                    if len(a.split()) == 4 and a.split()[0].isdigit()
                ]
                if k not in ids or k == ids[-1]:
                    break
            z = scan(v)
            if not z:
                continue
            tmp = f.with_suffix(".tmp")
            write(tmp, z)
            tmp.replace(f)
        rows += read(f)
    if rows:
        preds = select(fields, rows)
        write(tag + "grid.csv", rows)
        write(tag + "pred.csv", preds)
        print(len(preds), "forecasts", len({v["kic"] for v in preds}), "fields")


if __name__ == "__main__":
    run()
