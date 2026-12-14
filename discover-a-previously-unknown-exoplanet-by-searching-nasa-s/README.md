# Transit search in TESS sectors 98–109

[Strongest lead so far — TIC 146282666](UPDATE.md)

## First screen

The 12 single-sector [SPOC threshold crossing tables](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) yielded 13,948 rows. After an exact TIC veto against ExoFOP TOIs and community TOIs and the NASA Exoplanet Archive composite planet table, 83 stars passed the exploratory cuts in screen.py. This is a selection of previously triggered signals, not a novel planet list. Missing identifiers and unlisted binaries can survive the veto.

We prioritized recurrence across rows and then model signal-to-noise. Multiple triggers can also occur within a sector. For each of the first 25 stars we used its strongest passing trigger and all available sector 98–109 two-minute SPOC light curves (59 files). No sector was reserved in this first diagnostic.

From the challenge folder with Python 3.11+:

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install numpy scipy astropy requests matplotlib
python products.py
python measure.py
```

Compare recomputed.csv to [diagnostics.csv](diagnostics.csv). products.txt freezes the MAST product names and SHA256 digests. The original seeds are in seeds.csv. To independently rebuild selection with changing live catalogs, run `python catalogs.py`, `curl -fLsS https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html -o tce.html`, `python download.py`, then `python screen.py` in this folder. Compare selected.csv to seeds.csv. Catalog contents can change.

## Reading the diagnostics

Time is BTJD, period in days, duration in hours. Use quality-zero cadences. For each event compare median flux within ±0.32 durations to the average of two sidebands at 0.65–1.6 durations on either side. Require at least 28% of a duration and five points in each window. Repeat at half phase. Report means and standard errors across events. Depth, raw aperture depth and half-phase depth are in ppm. Centroid displacements are in approximate milliarcseconds at 21 arcsec/pixel. Odd-even z is the difference of means divided by combined standard error. Errors omit correlated noise, selection effects and timing uncertainty.

15 of 25 have a half-phase deficit larger than the selected dip and five times its own standard error. For example TIC 215336337 shows ~3,168 ppm at the seed and ~30,177 ppm halfway around. This strongly suggests selecting the shallower eclipse of a binary. These are caution flags, not classifications. A quiet half-phase alone cannot validate any survivor. The weak event in TIC 301956357 merits a separate check of stellar variability and contamination.

Data from NASA TESS, MAST, ExoFOP and NASA Exoplanet Archive. No new planet is claimed.

## Additional-planet scan

Run catalogs.py and download.py as above, then hosts.py and residual.py. Use a separate cache directory for each run if preserving results. Scripts expect their inputs in the current directory. The 44 targets in hosts.txt have at least four light curves in the sector range and a TOI marked CP, PC or KP under four Earth radii. The TOI ephemerides are masked before a box least squares search. Some masks miss known signals due to period drift or catalog inaccuracies. Five peaks per star are reported in residuals.csv, with a check against each final sector excluded from period fitting. SNR is a white-noise heuristic, not a false alarm probability.

Exploratory lead TIC 146282666, period 9.989752281917676 d and BTJD 4187.952096232565, selected after inspecting sector 107 scores. Test this fixed prediction in sectors 3, 30 and 97. The host has TOI 4298.01 with a nominal 722.26 d separation. Check aliases, noise and whether these signals are related before interpreting.

[Ground-based Doppler search and transit windows](RV.md)
