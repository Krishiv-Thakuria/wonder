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

## A moving source can make a dip on either side

Run `python targets.py && python products.py && python movers.py` after setup.
The asteroid numbers are fixed in the script. The test uses nine time slices
per field and no fitted position or timing offsets.

![Asteroids crossing TESS apertures](findings/movers.png)

The strongest brightening in TIC 373261269 sector 98 is bracketed by
apparent dimmings with scores over 100. A second case is TIC 70402350 in
sector 91. A [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/)
lookup suggested (2068) Dangreen and (12791) 1995 UN4. For the first, a
broad search from Earth was needed because SkyBoT did not cover the date
for the spacecraft. The identifications are tested against
[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) from TESS
(center @−95), independently of the source used to nominate the objects.

* Subtract a reference median from 4–6 hours away and a constant residual
  sky. Find the brightest peak after smoothing by 0.6 pixels and measure a
  positive-flux centroid within two pixels. Only afterward compare these
  positions with JPL predictions at the spacecraft times (subtract TIMECORR
  from BTJD and convert TDB to UTC). The [position table](findings/movers.csv)
  includes every point. Nine of nine and six of nine, respectively, fall
  within 7 arcseconds. The other three lock onto a bright edge residual in
  the fainter case. Even those images show light at the predicted position.
  For comparison the geocentric predictions miss the measured centers at
  peak by 286 and 44 arcseconds. Reruns using updated orbits may differ slightly.
* A bright point can inflate the comparison windows and can enter sky
  pixels. In the two largest apparent dips around Dangreen the mean SAP
  changes by −19.6 and −8.2 electrons/s against the 4–6 hour reference.
  The estimated sky changes by +31.6 and +18.0 electrons/s. Adding it back
  leaves positive residuals, as also happens around 1995 UN4.
  [Aperture and background checks](findings/mover_flux.csv) use a separate
  median reference for each quantity. This is a diagnostic of sky
  sensitivity, not an independent measurement of the star.
* Together the tracks, flux and time coincidence strongly favor moving
  foreground contamination. These cases were selected after inspecting
  the search. Their scores are not probabilities or new asteroid discoveries.

## A test for changing illumination at WD 0137−349

After setup run `python targets.py && python products.py && python illumination.py && python phase_pixels.py`.
TIC 32307067 is a known white dwarf with an irradiated brown dwarf companion.
Its changing light can test a search for unusual illumination. Heating
provides an established natural mechanism. See [Casewell et al. 2015,
Table 2](https://doi.org/10.1093/mnras/stu2721) and
[phase-resolved Hubble spectroscopy](https://doi.org/10.3847/1538-4357/ad43da).

![The orbit and its amplitude in TESS](findings/illumination.png)

* In sectors 104–107 the inverse-variance weighted fundamental
  **semi-amplitude is 1.578 ± 0.022%** of the combined system light.
  Relative to sectors 3 and 30, the change is −0.014 percentage points,
  with a 95% block-bootstrap interval of −0.087 to +0.060 points.
  This is conditional on the observed sectors, detrending and pipeline
  contamination estimates. It does not constrain a constant source of light.
* [Per-sector fits](findings/illumination.csv) use the published
  0.07943002-day period with two harmonics and a separate intercept and slope
  in each one-day block. We fit the trends jointly, reject isolated >6
  robust-error outliers and resample whole blocks 10,000 times within
  each sector. The uncertainties do not include long-term calibration,
  phase-function changes or model selection. Constant amplitude across
  six visits gives a nominal p of 0.046, sensitive to reduction (0.057
  in PDCSAP) and block length (0.152 for half days). This exploratory
  variation is not reliable evidence of a change.
* Fitting the measured phase drift on the cycle-count branch nearest the
  published period gives **0.079429935 ± 0.000000013 days** for the
  photometric wave. Uncertainty is scaled up by the square root of reduced
  chi-square when above unity. The offset from the older spectroscopic
  estimate is about 7 milliseconds. Atmospheric phase shifts and
  ephemeris uncertainty are competing explanations. This is not a
  measurement of orbital decay. New radial velocities could test it.
* [Pixel checks](findings/phase_pixels.csv) use the median signed daily
  fundamental coefficient projected onto the fitted phase. The brightest
  response lies inside the aperture, within 0.56 pixel of the target
  coordinates in both sectors tested (104 and 107). Photometry cannot
  resolve the two members or establish the physical origin of every photon.

## A six-year clock in a blended white dwarf pair

After setup run `python spin_report.py && python timing.py && python timing_plot.py`.
These fetch only eight sector indices, 16 two-minute light curves and five
20-second ones. For a fast linear algebra library, using one thread can
reduce overhead. The [reference period](https://doi.org/10.1086/376728)
comes from photometric, spectroscopic and polarization observations of the
magnetic white dwarf RE J0317−853. It is already known to rotate rapidly.

![Rotation timing across sectors](findings/spin.png)

**One signal, two catalog entries.** TIC 267166357 and TIC 267166358 are
both white dwarf candidates. They are separated by about 7 arcseconds,
less than one TESS pixel. The apparent two-hour repetition in the occultation
filter is close to ten cycles of a much faster 725.73-second signal.
The shared rotation signal is consistent with the known magnetic star.
Do not count the second aperture as a replication.

We measure daily phases using weighted fits of a trend, fundamental and
first harmonic, with outlier rejection, at 725.7277 seconds. The mean
daily complex amplitude gives each sector's phase, with its formal error
estimated from scatter perpendicular to the mean. A weighted straight line
through those phases yields **725.727716 ± 0.000003 seconds** for the
two-minute SAP data of TIC 267166357 (2019–2025). Removing any one sector
leaves 725.727714–725.727718 seconds. A ±40 ms search for other cycle counts
gives peak daily phase coherence 0.99945 versus 0.95623 at the next local
maximum. A quadratic fit gives no significant period derivative.
[Sector estimates](findings/spin.csv) and [fits](findings/spin_fit.csv)
include PDCSAP and the 20-second products. These share photons. Formal
errors omit clock systematics and possible changes to the spot pattern.
The other aperture differs most in sector 94.

![Recovery of timing delays](findings/timing.png)

**A test for extra timing shifts.** Using the [188 daily phases](findings/daily.csv)
of TIC 267166357 alone, fit trial sinusoids in the timing residuals around
a freely fitted constant-period clock. Search 4,490 frequencies spanning
roughly 3–1,000 days. Scale each sector by its own daily scatter. The best
fit at 3.2164 days has a 1.50-second semi-amplitude, but is unremarkable
once all trial frequencies are included. Flip signs of residuals in
one-, three- or seven-day blocks and take the highest improvement over
the entire frequency grid for each of 100,000 trials per block size.
The [global p-values](findings/timing.csv) range from 0.272 to 0.403.
This conditional null assumes sign symmetry across blocks. It does not
represent every form of red noise.

The [injection grid](findings/timing_response.csv) uses 10,000 random
phases per cell and three-day sign blocks. Inject at the daily timing
level, with the largest 99th percentile cutoff of the three nulls.
The table distinguishes passing at the exact frequency, any grid detection
and correct recovery (strongest grid frequency within one inverse baseline
of truth and over threshold). A five-second delay is correctly recovered
91.1% of the time at 30 days, but only 14.1% at a year. Observation dates
repeat seasonally. These are sensitivities to idealized timing signals,
not upper bounds on planets. More observations at other times of year
would help separate aliases.

## An asteroid in the sky estimator, not the star aperture

Run `python targets.py && python products.py && python agnia.py` after setup.
This is a separate mechanism from a bright object moving directly over
the star. It is an especially instructive false positive for a search
that requires both raw-aperture and corrected flux to decrease.

![Agnia in the background pixels](findings/agnia.png)

TIC 392508661, WDJ134241.21−141340.38, TESS sector 91, BTJD 3777.132600
(April 11, 2025). All 32 consecutive usable samples in the best 64-minute
window are below their local baseline. The apparent depth is 17.16% of
aperture light. The SAP deficit is 8.543 electrons/s. The pipeline sky
estimate **increases by 8.540 electrons/s** in exactly the same comparison.

1. Read the [pixel mask definition](https://ntrs.nasa.gov/api/citations/20180007935/downloads/20180007935.pdf#page=38).
   Sum the four aperture pixels (bit value 2) and verify agreement with
   the light curve. Add FLUX_BKG back to FLUX. Subtract a constant per-pixel
   template measured 5–8 hours away. The deficit before sky subtraction
   is 0.004 electrons/s.
2. Estimate the varying sky with a median over the remaining pixels.
   Keeping the same four star pixels, the residual deficit is **0.487
   electrons/s**, inside the central 95% range of 78 disjoint control
   windows (−1.50 to +0.97). [Alternative background estimates](findings/agnia.csv)
   give the same qualitative result. Control windows characterize noise
   after re-extraction, not the original search false-alarm probability.
3. SkyBoT identified (847) Agnia. A peak measured without using its predicted
   position lies on pipeline sky pixels (bit value 4). In [eight slices](findings/agnia_track.csv)
   its median offset from JPL Horizons as seen by TESS is 3.9 arcseconds.
   The motion, independent sky extraction and flux accounting together
   make a stellar eclipse unnecessary. We do not claim a new asteroid
   or reproduction of the pipeline's complete background model.

## Additional survey checks

With the full sample, compiler and environment prepared, run

```sh
python validate.py
python rapid.py --test
python longperiod.py
```

All three commands are restartable and accept `--watch` while the downloads
are running. For each observation `validate.py` performs five complete
periodic searches on injected SAP light curves and three searches after
permuting one-hour blocks. All use the same period grid as the original
search. `longperiod.py` extends the fast folding transform to 2.5–10 days
with a second, shuffled scan. It reconstructs the winning box from the
exact integer offsets and checks the sample count and statistic. Subtract
the largest positive contribution to measure the score without that event.
The period grid is discrete and shared data gaps can generate aliases.

`rapid.py` is a separate check on shorter stellar variations at 12–330
cycles per day. For each target observed more than once it uses the first
sector to nominate a frequency. It checks that frequency without adjustment
in the last sector. See the script for its filter and phase randomization.
The 20-sector sample remains fixed. To audit earlier coverage of four
objects independently, `python visits.py` also scans all two-minute target
lists through sector 109. This optional step is not needed to reproduce the
rotation fit above.

During this run the Harvard VizieR mirror briefly returned an HTTP success
code with a database error in the body. The fetcher checks the header and
falls back to the IDIA mirror. Both returned identical catalog rows for
the white dwarf query.

## One eclipse, two target identifiers and independent infrared confirmation

![Optical and infrared eclipse with TESS difference images](findings/eclipse.png)

**The repeating eclipse is known.** The [TESS EB catalog entry for TIC 48184317](https://tessebs.villanova.edu/0048184317)
gives 0.2379106 d from sector 11. See also [Prša et al.](https://doi.org/10.3847/1538-4365/ac324a).
We independently picked up that clock in sector 102 under a different TIC,
1174761001, on the white dwarf list. The new work here is the longer
timing baseline, the alternating-depth check and the independent IR fold.
Searches by both TICs, Gaia and position, plus the SIMBAD references for
the two closest objects, found the catalog but no prior report of these
particular tests. The literature search is incomplete.

* Gaia DR3 6205135244777941504, the blue white dwarf candidate at
  (222.728525°, −33.208741°), and 6205135244777941760, a very red star at
  (222.727456°, −33.208453°), have similar proper motions and parallaxes
  (8.12 and 8.03 mas). Epoch 2016.0. A fainter third source,
  6205135244773951232, has parallax 0.64 mas. The separation of the
  first two is only 0.16 TESS pixel. In the four difference images the
  missing light lies within 0.09–0.17 pixel of the red star and
  0.08–0.33 pixel of the white dwarf. Treat these simple aperture
  centroids as a check on large offsets only.
* Fit a robust symmetric eclipse with one harmonic and a free phase drift
  per sector in uncorrected aperture flux. Fit sector epochs to integer
  cycles, testing ±5 full-baseline cycle counts near the local period.
  The best connection spans 10,621 intervals. In BJD TDB, midpoints are
  **2458612.570220 + 0.237897209 E**, E an integer. Formal uncertainties
  are 0.000122 d and 0.000000021 d, conditional on the cycle count and
  profile, with residuals clustered by day for the local fits.
  The 19.6–21.1 minute widths and 4.94–5.35% depths include dilution.
  All four sectors informed this analysis. Aliases are closer using only
  the first three. The timings do not constrain orbital evolution.
* An exploratory odd/even comparison used means within 0.017 cycle of
  center against absolute phases 0.08–0.17. Among 348 well-sampled
  eclipses, 168 disjoint adjacent pairs give odd events deeper by
  0.466 ± 0.137 percentage points, positive in all four sectors. Two-sided
  paired sign flips give p = 0.00081 assuming exchangeability. This is
  **local and selected after inspection**. Six off-eclipse comparisons
  reach 2.47 standard errors, stellar variability may be correlated
  and the survey considered thousands of light curves. A full orbit
  lasting twice the recurrence interval (0.47579442 d) is a hypothesis.
* Test those fixed TESS times against [IRSA NEOWISE-R](https://irsa.ipac.caltech.edu/Missions/wise.html)
  single exposures within 6″. Apply [quality filters](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html)
  and the [midpoint corrections](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html)
  before converting UTC to BJD TDB at the geocenter. Keep AA photometry,
  clear artifact and Moon flags, positive frame quality and SAA separation,
  and image quality factor >0.9. Of 295 rows, 162 survive in 22 visits.
  Median position offsets after proper motion are 0.17″ from the red star,
  3.28″ from the white dwarf and 6.10″ from the third star.
* With a free magnitude offset per visit and the optical profile fixed,
  the two bands fade **0.104 ± 0.012 and 0.125 ± 0.037 mag** (9.1% and 10.8%).
  Errors use visit clusters. Omitting any one visit leaves W1 depths
  0.099–0.111 mag. Relaxing image quality to >0 leaves 193 points
  and gives 0.108 and 0.116 mag. Of 100,000 independent random phase
  rotations of whole visits, 0 and 1 respectively equal or exceed the
  one-sided weighted matched-filter statistic for the strict sample.
  The add-one probabilities are about 0.00001 and 0.00002. Even counting
  four band/quality choices, each adjusted value is at most 0.00008.
  This tests alignment at one optically selected clock under unrelated
  visit phases. The bands are correlated. This does not test a life
  hypothesis or certify the orbital period.

An ordinary eclipsing binary involving the red source is favored. Its
dominance of the infrared light and the larger infrared eclipse make an
isolated occultation of the blue star unlikely. WISE itself blends the
field. Resolve the two stars with simultaneous red and blue photometry
through consecutive predicted eclipses and check radial velocities of
the red source for alternating motion. A 5.71-hour recurrence alone
cannot distinguish a full orbit from two eclipses per orbit.

After generating the manifest, run `python eclipse_report.py`. This
retrieves just those TESS light curves, pixel files, the Gaia field and
NEOWISE detections. [Timing, depth and position table](findings/eclipse.csv)
and [infrared results](findings/infrared.csv) are derived products.
For the separate literature check, run
`python -c 'from catalog import papers; print(papers(1174761001))'`.
SIMBAD is provided by CDS, Strasbourg. Gaia data are from ESA and DPAC.
This work makes use of NEOWISE data products and NASA/IPAC IRSA.

## A separate search for unusual infrared emission

![AllWISE color selection and GD 56 over ten years](findings/debris.png)

**Known debris systems dominate the most interesting colors.** We asked
whether unexpectedly red sources also vary on year-long timescales.
Mid-infrared emission is one place to look for reprocessed starlight.
Two colors alone cannot separate dust, a companion, background objects
and hypothetical engineered emitters.

1. Collapse the 2,097 TICs to their 2,083 distinct Gaia identifiers. Upload
   just public coordinates and an integer row index to [IRSA Gator](https://irsa.ipac.caltech.edu/docs/howto/gator_prog_interface.html).
   Propagate Gaia proper motions to 2010.5 for AllWISE, 2000 for 2MASS.
   Of 1,528 sources with an AllWISE match within 6″, 203 retain a nearest
   neighbor within 0.8″ with AA in W1 and W2, clear artifact flags,
   one fitted component and no extension flag. Check other Gaia sources
   within 20″ and 2MASS neighbors within 12″. Two of the five red fields
   have another Gaia detection within 6″. Faint blends can remain anywhere.
2. Choose W1 − W2 > 0.5 mag after inspecting the colors. This is exploratory.
   Requiring two high signal-to-noise detections favors red sources near
   the detection limit. All five have prior infrared literature in SIMBAD.
   See [unWISE I](https://doi.org/10.3847/1538-4357/abb3fc),
   [unWISE II](https://doi.org/10.3847/1538-4357/ac1354),
   [CatWISE](https://doi.org/10.1051/0004-6361/202347368) and the
   [follow-up on confusion](https://doi.org/10.3847/1538-4357/ab7249).
   A cross-reference does not certify a disk.
3. In each field choose 25 comparison sources between 20″ and 8′ from
   the target by proximity in W1 and W2 magnitudes. Fetch NEOWISE-R
   single exposures within 2.5″ of the AllWISE positions, 35,542 records
   total. Filter per band for A/B/C photometry, clear artifact and moon
   flags, positive frame quality, image quality and SAA separation.
   Group visits at gaps >10 d and require five detections per median.
   Subtract each object's time median and each visit's median across
   at least ten comparison sources, leaving out the star being scored.
   Measure the 90th minus 10th percentile span over ≥10 visits.

| Source | W1 − W2 (mag) | W1 span (mag) | W1 comparisons with at least this span |
| --- | ---: | ---: | ---: |
| EC 22211−2525 | 1.00 | 0.295 | 1/25 |
| WD 1150−153 | 0.95 | 0.166 | 0/25 |
| GD 56 | 0.89 | 0.297 | 0/25 |
| EC 23379−3725 | 0.66 | 0.176 | 15/25 |
| WDJ193036.05−112948.72 | 0.57 | 0.214 | 0/25 |

**GD 56 (TIC 9266461)** is the most persuasive variability recovery.
Across 21 visits its W1 and W2 spans are 0.297 and 0.291 mag. The largest
comparison spans are 0.086 and 0.210 mag. Last-four versus first-four
median changes of +0.290 and +0.300 mag imply about 23% and 24% less
flux. Requiring positions within 0.75″ of projected Gaia coordinates
gives the same changes. The evolution and subsequent flattening are
known, consistent with changing debris emission. See
[Farihi et al.](https://academic.oup.com/mnras/article/481/2/2601/5079650)
and [the WISE mission analysis, section 3.7](https://arxiv.org/abs/2609.34868).
This is an independent recovery with local comparison photometry.

The ranks are descriptive. Even under exchangeability the smallest
add-one rank probability is 1/26, insufficient for five fields and two
bands. Comparison stars do not match both colors exactly. Single-exposure
upper limits and nondetections bias the faint-end measurements, especially
in W2. The other fields need deeper forced photometry and higher angular
resolution before physical interpretation. No new emitter is claimed.

Run `python excess.py && python ir_report.py` after the manifest step.
[Match diagnostics](findings/colors.csv) include the Gaia, WISE and TIC
identifiers. [Visit medians](findings/ir_visits.csv) are relative magnitudes.
[Comparison results](findings/ir_variation.csv) include counts and ranges.
Use `catalog.papers(tic)` for each source's SIMBAD associations.
Data credits include NASA/IPAC IRSA, WISE, NEOWISE, 2MASS and ESA Gaia.
