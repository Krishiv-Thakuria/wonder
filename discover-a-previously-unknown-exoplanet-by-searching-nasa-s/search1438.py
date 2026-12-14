"""Single-host rerun after transit1438 downloads the light curves."""
from resonant import run, stars, folder, Path

row = next(v for v in stars if v.startswith("229650439\t"))
if __name__ == "__main__":
    Path(folder).mkdir(exist_ok=True)
    run(row)
