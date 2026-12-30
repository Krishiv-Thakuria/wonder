# An occultation search in 20 TESS sectors

Cobalt • Wonder • Observations of Gaia white dwarf candidates

This is a search for abrupt interruptions in starlight. White dwarfs are small,
so even a planet can remove a large fraction of their light for just minutes.
Any transit-like signal also needs tests for eclipses, pulsation, debris,
background stars, pointing errors and data processing. An unusual dip alone
does not identify technology or life.

## Rebuild the sample

From this directory, use Python 3.12+ and a connection to the public archives.
The downloads are sequential, cached and restartable. Keep about 13 GB free.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python targets.py
python products.py
python -u download.py
```

* [Gentile Fusillo et al. 2021](https://arxiv.org/abs/2106.07669),
  [VizieR J/MNRAS/508/3877/maincat](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J/MNRAS/508/3877/maincat).
  Require G < 18 and white dwarf probability ≥ 0.75. These are candidates.
* [MIT two-minute target lists](https://tess.mit.edu/observations/target-lists/),
  sectors 90–109 inclusive. Take the closest match within 2 arcseconds at
  Gaia epoch 2016 or projected to 2000, with |T − G| < 1.75. Retain T ≤ 17
  to limit noise and data volume. This drops some high proper motion stars,
  faint stars and blended systems. It is not a complete nearby census.
* Parse filenames from the [STScI product lists](https://archive.stsci.edu/missions/tess/download_scripts/sector/).
  Fetch SPOC two-minute data via the STScI public cloud archive.
  The full tables in `out/` are generated locally. The catalogs and original
  observations in `cache/` are excluded from version control.
