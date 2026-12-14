import requests

for name, coords in [
    ("tic616", "15.305480327 -45.299131"),
    ("tic484", "284.39430 46.24908"),
]:
    r = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params={
            "-source": "IV/39/tic82",
            "-c": coords,
            "-c.rs": 30,
            "-out": "TIC,RAJ2000,DEJ2000,TYC,GAIA,2MASS,Tmag",
        },
        timeout=150,
    )
    print(name, r.status_code, flush=True)
    rows = [s for s in r.text.splitlines() if s.strip() and s.split()[0].isdigit()]
    print(rows[:4], flush=True)
    if rows:
        open(name + ".tsv", "w").write("\n".join(rows) + "\n")
