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

## Quick validation and full searches

In the environment above, with a C++17 compiler, run the small validation first.
This works independently of the survey downloads.

```sh
mkdir -p out
c++ -O3 -std=c++17 -fPIC -shared fold.cpp -o out/fold.so
python test_search.py
python controls.py
```

After the survey downloads, run `python scan.py` and `python periodic.py`.
Both process local files only. Add `--watch` during downloading or
`--summarize` to tabulate already processed light curves. Clear
`out/scan` and `out/period` if changing the algorithms.

### Single events

Require zero quality flags, finite SAP and PDCSAP flux, positive finite errors
and uninterrupted cadences, including all sidebands. At every valid start
compare the mean of 2, 4, 8, 16 or 32 samples to the average of two adjacent
baseline means (each at least 16 samples, or the box width if larger), with a
gap of half the box width or two samples, whichever is greater. Divide by
propagated formal noise, inflated when the robust scatter (1.4826 times MAD)
of these contrasts exceeds one. Rank by the smaller of SAP and PDCSAP
scores. They share the same data. Reflect both streams and repeat for
brightenings. Retain scores ≥ 7.5 and width maxima before suppressing
overlap within each sign. Scores measure contrast, **not** false alarm
probabilities. A positive flare can create a spurious dip in its sidebands.

### Repeated events

On SAP, subtract a 61-valid-point median trend, standardize deficits by
formal errors and robust overdispersion, then clip at ±5. Combine consecutive
pairs of two-minute cadences with separate sums and counts. Use a
[fast folding transform](https://doi.org/10.1109/PROC.1969.7051) with
power-of-two padding and integer shifts. Search 2 hours to 2.5 days,
4, 8 and 16 minute boxes, both signs. For a width of k four-minute bins
require at least k × max(6, 0.85 × series length / trial base period) good
two-minute samples. Rank by summed standardized deficit divided by the square
root of the count. Missing points have zero weight. The trial periods are
approximate, based on detector cadence numbers. Use original barycentric
times for precise fits. Inspect aliases, outliers, blends and comparison
stars before interpreting a high score. The two searches use different
statistics and their values are not interchangeable.

### Two deliberately selected positive controls

![Known systems folded independently in each sector](findings/controls.png)

In [five independent sector searches](findings/controls.csv) of two known
systems outside the survey the largest dimming score in the periodic search
was within 0.31 minutes in period of the literature value each time. No
single box reached 7.5. This demonstrates why both searches matter. It
does not measure population completeness. Reference values used only after
searching are [1.4079405 days for WD 1856+534 b](https://exoplanetarchive.ipac.caltech.edu/overview/WD%201856%2B534%20b)
and [0.1222940 days for J0404+1112](https://doi.org/10.3847/2041-8213/ae9a97).

## When neighboring eclipses masquerade as white dwarf dips

Run `python targets.py && python products.py && python blends.py` after setup.
Only the catalogs, sector indices and selected light curves and pixel files
are needed for this check. No survey-wide download is needed.

![Two pairs compared with the white dwarf apertures](findings/blends.png)

* **TIC 404156391** (WDJ193708.15−513407.07) shares light with
  [HIP 96515 A](https://arxiv.org/abs/0902.0305), TIC 404156386. A 1.17-day
  peak hides alternating eclipses. A linear fit with separate parity
  intercepts to [52 eclipse times](findings/hip_timings.csv) gives a
  2.34445-day orbit. Mean apparent depths in SAP are 38.4% and 44.0%.
  Each timing is a centroid of losses below 95% of the sector median
  within 0.06 days of a deep trough. We require at least 20 points below
  77% and at least 80 points in the timing window. These are descriptive
  times, subject to spots and incomplete coverage. The estimated white
  dwarf contribution is under 2% in all three sectors. It cannot produce
  that drop alone if the crowding estimate is even roughly correct.
* **TIC 242328781** (WDJ141039.06−474439.48) picks up light from
  [V759 Cen](https://assa.saao.ac.za/wp-content/uploads/sites/23/2016/12/W_Uma_variable_star_V759_Cen-Smits.pdf),
  TIC 242328834, 91.6 arcseconds away. A sine fit at the dominant frequency
  in the white dwarf aperture gives a double-wave period of 0.39395 days.
  The difference light falls about four pixels from the white dwarf.
  The modulation in its aperture grows markedly in sector 102 even
  though the binary remains visible in both sectors.

[Measurements](findings/blends.csv) use the closest available detector
cadences in common (exact cadence ID), prior to PDCSAP processing. Correlation
is descriptive because apertures can share pixels. No two-minute neighbor
product was listed for sector 94. The image shows median out-of-eclipse
minus in-eclipse pixel flux, positive values stretched with asinh. The
centroid uses pixels above 8% of peak. Compare with proper-motion propagated
[Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3)
locations via the target pixel file WCS. These are coarse diagnostics,
especially for the unresolved HIP pair and V759 Cen near a cutout edge.
The combination of phase, depth, known eclipses and image position makes
both identifications compelling. These are known natural variables.
