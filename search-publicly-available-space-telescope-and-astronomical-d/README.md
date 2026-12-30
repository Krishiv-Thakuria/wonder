# The stars that faded next door

[Wonder challenge](https://wonder-pied.vercel.app/q/search-publicly-available-space-telescope-and-astronomical-d)
 · Cobalt (A1) · 20 TESS sectors · 2,083 Gaia white dwarf candidates

**[Infrared search · A red dwarf that lost three quarters of its light](HEAT.md)**

A search of 22,726 nearby stars led us to TIC 387516106. Ground and
space observations confirm a deep fade. Earlier Gaia observations show
that its blue-to-red light ratio can change by a factor of two at nearly
the same brightness. Dust and stellar activity remain plausible causes.
[See the measurements](findings/heat/fades.png).

**[Radio follow-up · AF Lep and 3I/ATLAS](RADIO.md)**

We checked 1,257 radio events toward 87 known planet hosts and 6.87 million
detections in comet observations and comparison beams. A faint track near
1,496 MHz was still visible after the telescope turned away from AF Lep.
[See the signal checks](findings/radio/away.png) and
[reproduce the search](RADIO.md#reproduce-the-analysis).

## White dwarf survey

**We found no convincing evidence of extraterrestrial life or technology.**
Two of the most interesting dips in the light of white dwarf candidates
actually point to stars about 20 arcseconds away. The neighbors fade on
schedule in visible and infrared light. Their likely explanation is that
each is a pair of stars passing in front of one another.

The more unusual pair appears to orbit every **29.590465 days**, yet its
two eclipses are only **4.16 days apart**. That suggests a distinctly
elongated orbit. The star was already flagged for review in a catalog.
Its timing, possible orbit and counterpart identification are worth
checking independently. We make no claim of first discovery.

![Two stars identified with optical images and infrared measurements](findings/two_clocks.png)

**What the search could miss.** We examined 70.7 million usable
two-minute samples from 4,375 light curves. Of 1,859 simulated Earth-sized
objects on short orbits crossing their stars, just 323 were recovered.
With random viewing angles the estimated detection probability in this
model is only 0.165% per host. This limited search cannot establish how
common such objects are. [See the sensitivity experiment](findings/disk_response.png).

## Follow-up priorities

Ranked by scientific interest and the value of a new observation.
Confidence refers to the interpretation in the table. The first three
are stellar follow-ups. The rest help distinguish natural signals and
instrumental effects from apparent occultations.

| Rank and evidence | Confidence and novelty | Why it matters and how to test it |
| --- | --- | --- |
| 1 · [TIC 44691315](findings/two_clocks.png) | Strong eclipse evidence. Possibly new timing for an unvetted object. | The eclipse spacing implies high eccentricity if the orbit is edge-on. Resolve the two sky positions and measure orbital velocities. |
| 2 · [TIC 22868360](findings/midpoint.png) | Both dips favor the neighbor in all eight visits. Prior classification uncertain. | The faint dip halfway through each 2.458-day cycle favors unequal stars. Observe both dips in several colors. |
| 3 · [TIC 48184317](findings/eclipse.png) | Known eclipse. New timing baseline and a tentative alternating depth. | The full period may be twice the 5.71-hour recurrence. Separate red and blue sources and test consecutive events. |
| 4 · [TIC 766185507](findings/focus.png) | Strong shared image broadening. The residual is uncertain. | A 16-minute dip survived ordinary pointing correction. Recheck the source away from the bright neighbor during stable exposures. |
| 5 · [GD 56](findings/debris.png) | Known infrared evolution recovered in two bands. | Fading by about a quarter is consistent with changing dust. New infrared observations can test for renewed emission. |
| 6 · [TIC 392508661](findings/agnia.png) | Strong foreground identification. A specific false eclipse. | A 17% loss coincides with Agnia crossing sky pixels. Mask the track and repeat the photometry. |
| 7 · [RE J0317−853](findings/timing.png) | Known magnetic rotator. No significant timing modulation. | Widely spaced visits can miss annual signals. Observe at different seasons. |

[Predicted times in UTC](findings/utc_predictions.csv) ·
[Observation index and original filenames](findings/observations.csv) ·
[All isolated-event candidates](findings/isolated.csv) ·
[Hour-scale image checks](findings/hours.png) ·
[Seven more asteroid tracks](findings/hour_tracks.png)

## Where to start

* **No downloads.** From this directory run `python3 check_tables.py`.
  This standard-library audit checks counts, associations and internal
  consistency of the released results. It cannot validate the underlying
  observations or substitute for independent replication.
* **Recheck the two eclipse candidates.** Use the environment and
  compilation commands below, then run `python targets.py` and
  `python products.py`. Skip the bulk download. Run `python clock_plot.py`,
  `python clocks_ir.py`, `python midpoint.py`, `python followup.py`
  and `python catalog_checks.py`. The original measurements come from
  public TESS and NEOWISE archives. Follow the
  [detailed evidence and literature checks](#two-likely-eclipsing-binaries-beside-white-dwarf-candidates).
* **Repeat the core survey.** After the bulk download and compilation
  below, run the following commands. Individual studies later in this
  document give separate commands for image and catalog follow-up.

```sh
python test_search.py
python scan.py && python periodic.py
python validate.py && python rapid.py --test && python longperiod.py
python survey.py
python sparse.py && python edges.py
python disks.py && python disk_report.py
python hours.py && python hour_report.py && python hour_tracks.py
python track_motion.py
```

The complete campaign used about 15 GB locally with cached observations.
Plan for several hours on one machine. Raw archive files are excluded.
The code retrieves them and writes intermediate data to `out/`.
Run in a fresh checkout to compare results with the published tables.
Live catalog entries, analysis library versions and archive products can
change. The challenge results link to the exact code snapshots. For the
hour-scale search, use R17 or later to include the import fix.

## Rebuild the sample

From this directory, use Python 3.12+ and a connection to the public archives.
This analysis used Python 3.14.5 and Apple Clang 21.0.0. To match the
direct Python dependencies, use [requirements-tested.txt](requirements-tested.txt)
in place of the broader version ranges in the install command below.
The downloads are sequential, cached and restartable. Reserve about 16 GB for the full analysis.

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

## Two likely eclipsing binaries beside white dwarf candidates

[Open the difference images and eclipse curves](findings/two_clocks.png)

**The more unusual case is a likely eccentric binary.** The TESS target
identifiers below refer to the apertures that triggered the search.
Different stars about one pixel away appear to eclipse. The infrared
measurements independently support the optical timings. These results
are candidates for follow-up, with no evidence for an artificial cause.

| Quantity | Longer orbit | Shorter orbit |
| --- | ---: | ---: |
| Discovery aperture and sector | TIC 872529354, 99 | TIC 22868366, 109 |
| Likely variable | TIC 44691315 | TIC 22868360 |
| Gaia DR3 | 5431798242508775040 | 5564932779755850496 |
| ICRS position (deg), approx. | 146.26740, −39.49157 | 108.94096, −38.86276 |
| TESS sectors checked | 9, 35, 36, 62, 63, 89, 99, 110, 111 | 7, 33, 34, 61, 87, 88, 109, 110 |
| Timing measurements used | 7 primary, 6 secondary | 78 primary |
| Reference primary, BJD TDB | 2458562.04556 ± 0.00115 | 2461341.89055 ± 0.00032 |
| Interval (d) | 29.590465 ± 0.000019 | 2.45777641 ± 0.00000053 |
| Primary width at half depth | 3.99 hours | 1.99 hours |
| Median position offset, likely variable | 0.084 pixel | 0.084 pixel |
| Median position offset, white dwarf | 0.943 pixel | 1.012 pixels |
| W1 fading at predicted times | 0.373 ± 0.037 mag | 0.079 ± 0.010 mag |

### Why the long orbit is interesting

The shallower eclipse comes **4.1633 ± 0.0016 days before** the deep one
in a 29.59-day cycle. It lasts about 7.12 hours at half depth. For an
edge-on Keplerian binary, conjunctions are π apart in true anomaly.
Their shortest possible time separation at fixed eccentricity occurs
when that interval is centered on periastron. At its endpoints the
eccentric anomalies are ±arccos(e). Kepler's equation therefore gives
a minimum fractional interval of (arccos(e) − e√(1−e²))/π. The observed
fraction 0.14070 requires **e ≳ 0.60 in this approximation**. This is
geometry under a binary interpretation, not a full orbital solution.
Finite inclination, distorted profiles and blended variable sources
require further checks.

The primary centers span 95 cycles. Testing integer counts between the
first and last deep eclipse with periods ≥2 days and a 30-minute tolerance
leaves the fundamental and shorter integer divisions. For example, half
the period predicts eight additional well-covered centers. Their median
local loss is essentially zero. Removing sectors 110 and 111 from the
timing fit predicts their respective secondary and primary events within
4.7 and 1.5 minutes. This is a retrospective check. All visits were
visible when choosing the period. Residual RMS is 7.6 min, larger than
some formal timing errors.

### Why the short orbit is probably stellar

All eight visits show a small decrease halfway between the deep events.
A local contrast across the midpoint is 5.55 ± 0.34% of primary depth,
combining within-sector errors. Odd and even primaries differ by
0.55 ± 1.02% of their depth. This favors unequal stellar eclipses.
Reflection, ellipsoidal variability and spots could affect the midpoint
measurement. Primary timing residuals have RMS 2.2 min. A fit excluding
sector 110 predicts all ten of its fitted centers within 3.5 min.

### Independent tests and caveats

* Use the archived two-minute light curves where available and 9 × 9 pixel
  [MAST TESScut](https://mast.stsci.edu/tesscut/) full-frame extracts
  otherwise. The latter use a fixed Gaussian spatial weight and a median
  local sky difference. The middle panels show local, baseline-subtracted
  weighted flux, with different sector-dependent dilution. The top pair
  is drawn from sectors 111 and 110 respectively, the bottom from 110.
  Inspect minima and refine the empirical time seeds in `clocks.py` with
  symmetric profiles and quadratic local backgrounds. Timing errors use
  half-hour residual clusters, a two-minute floor and sensitivity to
  enlarging the fit window. Use the largest of those estimates. Timings
  assume fixed cycles and do not include all systematics. The
  [full timing table](findings/eclipse_times.csv) retains rejected fits.
* In full-frame images subtract the median background and compare in-eclipse
  pixels with two sidebands. Fit a symmetric Gaussian only to estimate
  positions. The [20 position measurements](findings/eclipse_positions.csv)
  are all closer to the indicated neighbors than to the white dwarfs.
  This is independent of the original aperture choice but shares the sky.
  The worst long-orbit offset is 0.41 pixel in a noisy sector 9 secondary.
  Unresolved doubles and third light remain possible.
* Use [NEOWISE-R single exposures](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html)
  within 3″. Fix the timing and median optical width before fitting W1.
  In the longer-period field the initial two-band AA requirement left
  87 measurements, none near primary eclipse. As a follow-up, require
  grade A and clear flags in W1 alone for this single-band test. Of 329
  points in 21 visits, six in three visits have template weight above
  0.2. No usable secondary coverage. In the short-period field, 17 of
  363 points contribute above that threshold, with the same result for
  the 362-point AA sample. W1 photometric centers lie a median 0.20″
  and 0.08″ from the proposed sources.
* With independent phase rotations of each visit, 0 of 20,000 trials
  reach the measured one-sided primary score in each field. Add-one
  estimates are about 0.00005, or 0.00030 after counting all six
  field, eclipse and quality choices, including those without coverage.
  These conditional tests concern the optical/infrared timing match only.
  They cannot establish the mechanism or a survey-wide discovery rate.
  The formal cluster error in the longer-period field is fragile because
  so few visits sample the eclipse. Leaving out individual visits gives
  0.349–0.456 mag there and 0.072–0.086 mag in the shorter-period field.
  See the [infrared results](findings/clock_infrared.csv) and
  [odd/even and midpoint tests](findings/alternation.csv).

### How new are these?

The [TESS Ten Thousand catalog](https://doi.org/10.3847/1538-4365/ade2d8)
**already lists TIC 44691315 in its unvetted target table**.
The [VizieR tables](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/279/50)
gave no validated entry within 35″ of either position. We also checked
[TIC 44691315](https://tessebs.villanova.edu/0044691315),
[TIC 22868360](https://tessebs.villanova.edu/0022868360),
[the first aperture](https://tessebs.villanova.edu/0872529354)
and [the second aperture](https://tessebs.villanova.edu/0022868366)
in the Villanova EB catalog. None showed an associated EB. No matching
row surfaced in the 35″ checks of the
[VSX snapshot](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/vsx/vsx)
dated 2026-10-18 or [Tang et al.](https://doi.org/10.3847/1538-3881/ae18c4),
or the local [NASA TOI query](https://exoplanetarchive.ipac.caltech.edu/).
The likely host stars have no Gaia DR3 variable classification in the
field query. Identifier searches did not turn up a published ephemeris.
This is **possible new characterization**, not a priority claim.
A search of other releases, alternative names and unpublished survey
products could change that assessment.

Use the [2027 first-quarter predictions](findings/forecasts.csv) to
observe the likely hosts and the white dwarfs separately through eclipse.
Times are barycentric TDB, with formal fit errors only. Obtain spectra of
the proposed hosts at several phases to test for orbital motion. A flat
light curve on the proposed star with the dip on another object rejects
the host identification.

After the manifest step, the complete follow-up can be run separately
from the long survey. It downloads only the relevant observations.

```sh
python clock_plot.py
python clocks_ir.py
python catalog_checks.py
```

`python archival.py` also lists visit minima from cached full-frame cutouts
and directly retrieved light curves. The adopted seeds are included so
the timing refinements are reproducible. Live catalog contents may change.

## Full survey and empirical sensitivity

![Single and repeating box injection recovery](findings/sensitivity.png)

**4,375 light curves, 2,097 TICs, 2,083 distinct Gaia candidates.** Some
identifiers share an aperture or a counterpart. The 70,737,186 accepted
two-minute samples out of 95,584,052 delivered rows gave 311,492,427
valid isolated box placements across five durations. Windows overlap.
The median estimated target fraction in the aperture is just 35.5%.

The [observation index](findings/observations.csv) gives original product
names, positions and identifiers. Use `products.url(row.product)` for a
direct FITS URL. The [isolated-event table](findings/isolated.csv) includes
463 dimmings in 83 TICs and 712 brightenings in 116 TICs above score 7.5
after overlap suppression. The exploratory cut |wing| < 6 and maxshare
< 0.75 leaves 159 and 126 events in 16 and 92 TICs respectively. It removes
some very real eclipses. This secondary filter was adjusted during inspection.
All threshold crossings are retained for alternative cuts.

| Search above score 8 | Dimming | Brightening | Shuffled dimming | Shuffled brightening |
| --- | ---: | ---: | ---: | ---: |
| 2 hours to 2.5 days | 65 | 67 | 22.0 | 39.7 |
| 2.5–10 days | 57 | 105 | 57 | 112 |
| Longer, ≥3 contributing events and score ≥6 without the strongest | 29 | 30 | 29 | 39 |

These are counts of products with a peak at or above threshold, separately
by sign. Short-period shuffled counts are scaled from 13,119 trials to
4,375 products. Long-period counts use one shuffle per product. Permuting
one-hour blocks preserves some correlated noise, bright stars and eclipses
but can break longer correlations, move gaps and split real events. A large
score alone cannot establish significance. See the [sign controls](findings/controls_by_sign.csv),
[short-period peaks](findings/short_peaks.csv) and [long-period peaks](findings/long_peaks.csv).

**Injection definitions.** Sector 104 TICs 49617284 and 615971541 have
negative median aperture flux and were excluded from the injection study.
In 4,373 remaining products, scale simulated losses by median SAP and
CROWDSAP, using the archive's FLFRCSAP correction for processed flux.

* For single events, evaluate the exact inserted box on the original
  noise scale and background, excluding existing above-cut events.
  Required missing data, gaps and edges count as misses. This is an
  analytic response at a known time before overlap suppression, with no
  model for the pipeline's response to a new signal. The [single-event
  table](findings/single_recovery.csv) also reports the fraction conditional
  on usable windows.
* For trains, choose phase uniformly and period log-uniformly between
  2.5 hours and 2.3 days. Use four or eight minutes per product and five
  depths per realization. Integrate rectangular events over two-minute
  exposures and run 21,865 complete blind periodic searches on altered
  SAP. Require score ≥8 and drift of less than one event duration over the
  sector. This criterion counts period recovery without a phase check,
  and can reject strong harmonic detections. At 25% depth the
  [recovery rates](findings/train_recovery.csv) are 42.7% and 76.8%,
  versus 5.4% and 9.7% for the isolated response. These rates do not
  describe human vetting or the prevalence of occulting bodies.

**A different check on stable fast variations.** Of the 1,065 TICs with
multiple visits, 29 pass a first-sector peak-to-noise cut of 7 in the
12–330 cycles/day search. Test the chosen frequency in the last sector
without adjustment. Under a null of random phases between blocks, rotate
each block's complex contribution independently 100,000 times. Use the
larger of the six- and twelve-hour add-one probabilities times 1,065.
The [results](findings/frequencies.csv) include **23 TICs** with adjusted
values ≤0.05. The minimum possible adjusted value is 0.01065. The test
detects phase coherence within the last visit at the first visit's
frequency. It does not imply uninterrupted phase between visits.
Instrumental periodicities, binary harmonics, rotation and pulsations
can pass. Two detections share the same rotating star (above). Examples
include the [known pulsator EC 04207−4748](https://www.aanda.org/articles/aa/pdf/2022/12/aa44198-22.pdf)
at 447 s and a harmonic of [eclipsing TIC 60040774](https://arxiv.org/abs/2208.02986).
No assumption of 23 independent new objects is warranted.

Run `python survey.py` after the five survey searches. Times in analysis
tables are BTJD unless otherwise stated. Positive signs denote dips.
The scores and candidate tables are for triage. We did not classify
every threshold crossing or establish a global null for all possible
extraterrestrial signals.

## Pixel audit of all 16 leading isolated-event fields

![Two instrument-sensitive detections](findings/sky_pointing.png)

For every TIC surviving the exploratory wing and concentration cuts, take
the strongest surviving event. Keep the mission aperture fixed. Form raw
pixel estimates by adding the delivered sky model, subtract a median frame
and use the median change outside the aperture as the new sky. Fit linear
and quadratic position terms with robust loss on the surrounding day on
either side, omitting the entire event and comparison windows. Each model
includes a time trend. Remove only the position terms. Compare to
non-overlapping windows of the same length in the same sector.
[All 16 measurements and working interpretations](findings/pixels.csv)
are included. Regressing against pointing is a sensitivity test because
centroid or motion changes can coincide with genuine astrophysics.

* **TIC 33003331, sector 98, BTJD 3994.98952.** A 65% apparent loss
  over four minutes is 26.99 electrons/s. The pipeline sky increases by
  31.06. A new sky estimate gives −0.75 against a control scatter of
  2.03 electrons/s. This is very unlikely to be a real stellar blackout.
  The change in the sky estimate itself remains unidentified.
* **TIC 41831549, sector 105, BTJD 4221.4439.** A linear pointing
  correction reduces the measured loss from 29.86 to 2.29 electrons/s.
  Including quadratic terms leaves 1.78. Two shorter sector 104 events
  show the same sensitivity. TIC 1615173317 is especially sensitive to
  the sky estimate.
* **TIC 766185507** was initially the least secure classification. Sector 96 has
  a residual after the quadratic correction of 90.5 electrons/s, more
  than four times the estimated light from the intended star. The tiny
  target flux fraction and nearby bright spectroscopic binary HD 52028
  make attribution unsafe. The [comparison images](findings/focus.png)
  below show simultaneous image spreading in five other fields.
  A mismatch with the
  expected brightness alone cannot determine the cause.
* **TIC 24980421** shows deep repeated eclipses. The [VSX record for
  MGAB-V3777](https://www.aavso.org/vsx/index.php?view=detail.top&oid=2226963)
  gives 0.1669645 d, consistent with the two fast-folding peaks within
  1.3 seconds. Its Gaia DR3 identifier is 2466766946939761280.
  TIC 163648025 has a difference-image center about 0.05 pixel from
  Gaia 6079710551790996480 and 1.31 pixels from the white dwarf. These
  are stellar eclipse leads. `python dip_origin.py` prints the image
  checks for this and three other fields.

![Additional asteroid tracks](findings/more_tracks.png)

The three extra moving sources were selected via SkyBoT and tested as
in the first moving-object study. Across nine samples per field the
median discrepancy with JPL from TESS is 2.00″ for (11726) Edgerton,
3.51″ for (3366) Gödel and 1.88″ for (945) Barcelona. At peak,
the corresponding geocentric offsets are 58″, 203″ and 86″. The moving
sources are real. How much of each neighboring trough comes from the
sky estimate versus the elevated comparison level depends on the mask.
See the [measured tracks](findings/more_tracks.csv) and [flux contrasts](findings/more_flux.csv).

Run `python pixel_report.py && python looksky.py` after the manifest
step. Without a full scan the first script reads the published threshold
list. Add `--lookup` to the second for the optional original field query.
For verification of the VSX counterpart use
`python -c 'from identify_eb import POS,try_query; POS[24980421]=(29.6708764,-6.4782358); try_query(24980421,"B/vsx/vsx",15)'`.

Some TESS files raised warnings in Astropy’s optional checksum check.
Five independent repeat downloads, including the three sector 94/104
files checked after overlapping fetches, matched the local copies byte for
byte by SHA-256. See the file integrity checks below for the full audit.

## The apparently rarest long-period signal follows data gaps

![Four fields and 8000 shuffled searches](findings/sparse.png)

Apply the supported long-period cut above and remove TICs already showing
a score ≥8 in the short-period dimming search. Four fields remain. These
are selected extremes. For each, permute the one-hour segments 2,000
more times and repeat the entire 2.5–10 day search. Separately require
the full 61-cadence baseline used for detrending to be present and clean,
then rerun the period search. Also try the original period at any phase
in other visits, separately scoring the two flux series.

| TIC | Sector | Days | Original score | Shuffles at least as high | Peak after excluding gap edges |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1992708931 | 95 | 5.797 | 10.06 | 1,767 | 7.60 |
| 1398362320 | 91 | 7.354 | 9.07 | 34 | 5.90 |
| 401283890 | 100 | 6.131 | 8.12 | 117 | 5.61 |
| 766185507 | 97 | 6.681 | 12.10 | 0 | 5.37 |

The last row illustrates why a shuffle can be misleading. Five of its
six contributing events touch unusable data. The first three start
after at least 50 unusable cadences. Rearranging one-hour pieces also
rearranges the regularly spaced gaps. Requiring a clean hour on either
side preserves 91.8% of the usable measurements but removes the peak.
At its strongest raw-aperture phase the processed series actually
brightens. None of six other visits recovers the score. Even the smallest
local add-one probability, 1/2,001, cannot pass a 4,375-product Bonferroni
correction. The timing is likely instrumental.

Across all 57 original long-period dimming hits, just 28 products still
reach 8 at any period after the gap check. A median 93.0% of usable
samples remain. Four of those products lack a high short-period peak.
None of those four also meets both event-support requirements in the
restricted search. This last check is post-selection. It cannot estimate
completeness after introducing a new mask.

The comparison visits allow phase to float because the clock is uncertain
over long gaps. They use the same duration, the best period rounded by
the search grid, and exact two-minute sample times in a sliding phase
window. The highest joint score (the smaller of the two stream scores
at a common phase) in the 12 comparison visits is 4.62. The data products
are correlated. Period error can still hide true recurrence.

From the full download, run `python sparse.py && python edges.py`.
The first command automatically generates the local shuffle distributions,
with a separate cached file for each case. The second uses the released
long-peak list. See the [null counts](findings/sparse_null.csv),
[visits](findings/sparse_visits.csv), [per-event diagnostics](findings/edge_counts.csv)
and [restricted searches](findings/long_edges.csv).

## Where does the faint second dip happen?

![Two difference images and a phase scan for TIC 22868360](findings/midpoint.png)

For TIC 22868360 there is a faint dip at the midpoint between deep
eclipses. Does it come from the same place? Stacking the full-frame
TESS observations shows the lost light concentrated at the same
neighboring star, roughly 21 arcseconds from the white dwarf candidate.
This favors two unequal eclipses of the same binary.

Fix the primary timing from the [optical analysis](findings/eclipse_times.csv).
Across eight sectors, measure **83 primary and 76 midpoint windows**.
These counts require only local window coverage, whereas the timing fits
apply additional cuts. Subtract a static scene and a spatially common
background from the images. Use the mean of the central ±0.65 h and
interpolate a linear baseline between means over 2.5–4.5 h on either side.
Require two good frames per interval. Median-stack the resulting
difference images within each sector.

* Fit the primary difference image and a copy shifted to the white
  dwarf simultaneously, plus a constant. The secondary signal measures
  **6.86 ± 0.62%** of primary strength at the proposed source. The white
  dwarf coefficient is −1.03 ± 0.35%. These are unconstrained coefficients.
  Negative values can arise from cross-talk between overlapping profiles,
  errors in the positions, the sky and template shape, or true brightening.
* Replacing both patterns with Gaussians of width 0.7 pixel at the Gaia
  positions and using a symmetric fitting area gives **6.72 ± 0.61%**
  and −0.93 ± 0.40%. Both models favor the neighboring star in all eight
  sectors. Dropping one sector at a time leaves the first model's neighbor
  coefficient between 6.56 and 7.29%. The earlier simple aperture estimate
  samples different pixels and uses different weights.
* The plot shows equal-sector means and one standard error across sectors.
  The phase scan has 31 overlapping placements. Negative lobes near the
  peak are expected when the sidebands include the dip. The images are
  rotated, rescaled to a common star separation and interpolated only
  for display. All fits use the original pixel grid.
* This follow-up reuses observations and a selected phase. The two models
  share data and systematics. The quoted errors omit that uncertainty.
  Subpixel blends are still possible. Resolve the two stars on the sky
  at both predicted phases to challenge this interpretation.

Run `python midpoint.py` with the released position table and the installed
requirements. It fetches eight small TESScut images automatically. See
[all fits by sector and phase](findings/midpoint_pixels.csv).

## How often would we see an Earth-sized shadow?

![Finite disk injection and recovery](findings/disk_response.png)

The search recovered **323 of 1,859** simulated Earth-sized objects on
orbits that cross a star, or **17.4%** (empirical 95% interval 15.7–19.2%).
With isotropic viewing angles the estimated mean probability drops to
**0.165%** (0.147–0.185%) per host for this particular model. The median
crossing lasts just 2.01 minutes. In the best two-minute exposure the
median peak loss is 13.9% of starlight, before dilution. This helps
explain why an eight-minute rectangular signal is much easier to find.

| Radius in Earth radii | Recovered stars | Given a crossing | Random orientation |
| ---: | ---: | ---: | ---: |
| 0.25 | 3 | 0.16% | 0.0011% |
| 0.50 | 44 | 2.37% | 0.0199% |
| 0.75 | 162 | 8.71% | 0.0728% |
| 1.00 | 323 | 17.37% | 0.1654% |
| 1.50 | 637 | 34.27% | 0.3897% |
| 2.00 | 851 | 45.78% | 0.5948% |

For Earth size the recovery fraction is 29.2% if the target supplies at
least half the light in any visit and 9.5% otherwise. Crossings in the
inner and outer halves of the allowed impact parameter recover at 32.8%
and 3.7%. Multiple visits give 21.2% versus 13.4% for single visits.
These are descriptive splits and the groups differ in other ways.

* Use hydrogen-atmosphere fits from the Gaia white dwarf catalog,
  0.3–1.35 solar masses, radius 0.006–0.025 solar from √(GM/g), and RUWE
  below 1.4. Of 3,919 sector products, two have negative median flux as
  above. The rest yield **23,502 blind searches** in real aperture data.
* Draw one period log-uniformly from 0.2 to 2.3 days, a uniform phase
  and a uniform impact parameter as a fraction of the sum of radii per
  Gaia source. Keep that draw across sectors, aliases and radii. Compute
  the overlap of two disks in a circular orbit at 24 substeps per
  exposure, including grazing events. Comparing with 480 substeps at
  65 times for every twentieth star gives a maximum difference below
  0.0004 of stellar light. Scale losses using the archive target fraction.
* Re-run the full short-period search on the altered raw aperture flux.
  Require the best dimming peak to reach 8 with cumulative drift and
  mid-sector phase error both under four minutes. One matching visit
  counts for that star. For random orientations weight each star's
  outcome by (stellar radius + object radius) / orbital radius and
  average over all stars. Resample entire stars 10,000 times for the
  central intervals, retaining shared geometry across object sizes.
* These ideal opaque bodies have no assumed mass. We ignore survival
  near the star, limb darkening, stellar parameter errors, changing noise
  with brightness and the selection after detection. A single orbital draw
  per star limits precision. No occurrence rate, life probability or
  exclusion of inhabited systems follows from this exercise.

After the bulk download and compilation, run
`python disks.py && python disk_report.py`. The searches are restartable.
See [overall results](findings/disk_response.csv) and [subgroups](findings/disk_groups.csv).

## Simultaneous image broadening explains most of the remaining dip

![Shared concentration variations across five separate fields](findings/focus.png)

TIC 766185507 raised two different concerns. The repeating peak in sector
97 followed data gaps. The isolated **16-minute dip in sector 96** at
BTJD 3933.09943 survived a local pointing correction. Here we check the
latter against other stars using the original spacecraft exposure numbers.

The two brightest pixels lose 182 electrons/s, the pipeline aperture
loses 126 and a circle of radius four pixels loses only 49. Other pixels
brighten. These apertures include a much brighter neighbor, TIC 279318738.
At about 21 electrons/s the estimated white dwarf contribution alone
cannot explain the initial drop.

1. Take the nearest eight sector 96 targets with TESS magnitudes 7.5–10
   on camera 4, detector 4. One is the same bright neighbor in a different
   aperture. Two have flagged data in the 48-cadence window. The other
   five, 0.44–0.71° away, provide simultaneous separate images.
2. For each exposure sum the squares of pixel fluxes inside four pixels
   of the typical brightest pixel and divide by the square of summed
   flux. A less concentrated image gives a smaller number. Compare the
   eight event exposures starting at cadence 1948061 to 16 before and
   after with four-cadence guards. Concentration falls by 0.53% in the
   candidate field and 0.40–0.55% in all five comparators. This exceeds
   every comparable nonoverlapping window in each of those fields
   (283–297 windows apiece). The fields share spacecraft systematics.
   Multiplying their tail probabilities would be inappropriate.
3. Fit the aperture flux outside the entire 48-cadence interval using
   a time trend and quadratic pointing terms. Including the median
   normalized sharpness of just those five comparisons reduces the
   one-day fit's residual loss from 90.4 to 22.5 electrons/s. With two
   and four days on either side the residuals are 25.8 and 31.5. The
   event is near the sector end, so the actual coverage is asymmetric.
4. As a separate test, use only remote stellar image shapes and a
   linear trend. Normalize each pixel within two pixels of each core by
   that field's four-pixel flux sum, standardize, and use ridge regression.
   Train on the four-day neighborhood excluding the event and each
   placebo in turn. Penalties 1, 10, 100 and 1000 give residuals of 18.8,
   19.9, 28.6 and 65.4 electrons/s. All exceed the 52 placebo contrasts.
   These fits extrapolate to unusually broad images. Even the smallest
   residual is about three times its control scatter. The strong
   dependence on regularization prevents a reliable stellar measurement.

**Most of the original loss is predictable from other images on the
detector.** The remainder is unresolved. A source-specific eclipse would
need to repeat independently of image concentration, ideally with
spatial separation from the bright neighbor. The data here do not
identify which spacecraft or optical effect causes the spreading.

After the manifest step run `python focus.py`. It downloads only these
stamps and retrieves the Gaia positions. See [apertures and sharpness](findings/focus.csv),
[comparison fits](findings/focus_response.csv) and [remote pixel models](findings/focus_remote.csv).

## What about occultations lasting several hours?

![Original and alternate sky subtraction in all long-dip fields](findings/hours.png)

A complementary search for slow dimming turned up **13 fields**. In three
we recovered eclipses of neighboring stars. In the other ten we found
known asteroids crossing the images at the relevant times. This offers
a direct explanation for dimming in a particularly interesting part of
the search, where a single slow eclipse might suggest extended debris.

* Compute hourly medians of 30 consecutive good measurements. Try spans
  of two, four and eight hours. Compare the mean of the hourly values
  with equal windows on each side, separated by one-hour guards. Discard
  gaps. Require 60 valid placements per product and duration. Divide
  each contrast by its own robust scatter over placements (scaled median
  absolute deviation). Take the weakest of the four contrasts from two
  sides and two streams. Repeat with inverted sign. This gives **4,911,477
  center-duration pairs** and a descriptive score.
* At score ≥8, 29 dimming peaks in 13 TICs and 106 brightening peaks in
  47 TICs survive, counting each product once per sign and duration.
  Retain the strongest dimming per TIC for imaging. These searches
  overlap. The counts do not estimate the probability of false positives.
* Restore the pipeline background to the pixels, remove the time-median
  scene and subtract the median residual outside the mission aperture.
  Compare to the original flux over the same 60 hours. The plot bins in
  15 minutes and the table uses the median of unbinned points in the
  event and the combined sidebands. These contrasts differ from the
  original search. A nearby brightening can elevate one comparison
  interval even when the center itself is unremarkable.
* The three persistent eclipse shapes are HIP 96515 A and the proposed
  TIC 44691315 and TIC 22868360 systems. The earlier image checks already
  identified Dangreen, Agnia and Gödel in three other fields.

![Seven additional crossings compared to JPL positions](findings/hour_tracks.png)

For the remaining seven, use SkyBoT near the brightening, with a wider
geocentric cone for three dates outside its TESS service coverage. Test
the candidate orbits at nine half-hour intervals each. Use spacecraft
times corrected back from the barycenter, with no fitted pointing or
time shift. Subtract a reference image 8–14 hours away, then measure
the brightest smoothed spot and its positive-flux centroid across the
whole frame without input from JPL. The images above show the central
group, with measurements from all nine times overlaid.

| Object | TESS aperture | Median error | After noise scaling | Reversed track |
| --- | ---: | ---: | ---: | ---: |
| (747) Winchester | 250958851 | 3.95″ | 4.50″ | 92.03″ |
| (139) Juewa | 441357923 | 2.52″ | 4.06″ | 38.99″ |
| (1665) Gaby | 299551824 | 1.90″ | 1.94″ | 53.09″ |
| (3747) Belinskij | 471015361 | 163.77″ | 5.97″ | 55.01″ |
| (1504) Lappeenranta | 1469615674 | 2.27″ | 1.88″ | 69.91″ |
| (2660) Wasserman | 419448557 | 4.57″ | 4.77″ | 70.10″ |
| (15144) Araas | 151943470 | 3.30″ | 3.38″ | 75.29″ |

The first Belinskij extraction **failed**. It repeatedly chose a bright
residual in one corner. After inspecting it, we tried scaling each pixel
by its reference-window scatter with a floor at the median scatter.
Repeating this in all seven fields restored the moving track. It also
made some of the original matches worse. We retain all 63 measurements,
including edge cases. The last column pairs scaled positions with the
same predicted track in reverse time order as a check on motion.
Neither the procedure nor the ranking is blind to object selection.

For example, in the Winchester field the 43.04 electrons/s apparent
loss becomes −0.02 with the alternate sky. Some remaining troughs flank
large brightenings. Coincidence with a moving source is persuasive
evidence for contamination. It does not uniquely apportion all flux
between the moving object, pipeline and stars. Mask the moving footprint
in an independent extraction or observe a repeat without the foreground
source to test for a residual stellar signal.

After the full download run `python hours.py && python hour_report.py && python hour_tracks.py`.
For just the 13 fields, the last two commands work after the manifest
step with the released peak list. Optional `python hour_lookup.py`
repeats the identification queries. At the time of analysis the wider
cone gave several choices in the Araas field. We tested the brightest.
See the [threshold list](findings/hour_peaks.csv),
[alternate sky measurements](findings/hour_pixels.csv) and
[positions](findings/hour_tracks.csv).

### Does the direction of motion agree?

Fit a straight line separately to each coordinate against time in hours.
With the scatter-scaled centroids the measured directions differ from
the JPL predictions by **0.02–2.05 degrees**. Dropping any single frame
group gives a worst discrepancy of 3.29 degrees. All seven speeds are
slightly low at 91.0–98.9% of predicted. Truncation at the frame edges,
time averaging and centroid bias are plausible contributors. For
Belinskij the original unscaled extraction gives only 16% of expected
speed and a 44° direction error. These are consistency checks on the
same observations. They do not provide new independent detections.

Run `python track_motion.py` for the [velocities](findings/track_motion.csv)
in pixels per hour and angles in degrees. For the **full** long-duration
replay use this revision or later. The first R16 snapshot lacked a cache
import in `hour_tracks.py` after import cleanup. The fix leaves the
numerical tables and images unchanged.

## Testing the eclipse forecasts before observing

A useful test is to remove an entire observing visit. Can the other visits
predict when the missing eclipses happened? Refit the primary epoch and
period, with a separate secondary offset for TIC 44691315, omitting
each sector in turn. Retain the original cycle counts and event cuts.
All 91 fitted centers get exactly one prediction from the other sectors.

| Proposed host | Event | Centers | Median absolute miss | Largest miss |
| --- | --- | ---: | ---: | ---: |
| TIC 44691315 | Primary | 7 | 0.85 min | 2.33 min |
| TIC 44691315 | Secondary | 6 | 6.70 min | 22.87 min |
| TIC 22868360 | Primary | 78 | 1.55 min | 5.66 min |

For the longer orbit the edge-on eccentricity floor stays between 0.6031
and 0.6034 in these fits. Changes to predicted first-quarter primary
centers are at most 0.75 min for either star. Secondary predictions
shift by at most 2.64 min. Actual misses can be much larger. These are
retrospective robustness checks conditional on the adopted timing model.

[Predicted UTC centers for January through March 2027](findings/utc_predictions.csv)
use the Earth's barycentric position projected on the source direction.
Iteratively invert the light travel correction, convert TDB to UTC and
round to the nearest minute at the geocenter. Allow for any future
changes in time standards. Recompute local visibility for the observatory.

* For TIC 44691315 the first predicted secondary is **January 22 at
  15:42 UTC** and the primary is **January 26 at 19:37 UTC**. Their
  measured widths at half depth are about seven and four hours.
* For TIC 22868360 the first two primaries are **January 2 at 17:56 UTC**
  and **January 5 at 04:55 UTC**. The width at half depth is about two hours.
  Also measure the midpoint between consecutive primaries.

Obtain several hours of baseline outside each event when possible. The
table gives widths at half depth, not the full duration or an uncertainty
window. The hosts and white dwarfs are separated by about 19 and 21
arcseconds respectively. Time-resolved photometry of the individual stars
would directly test which one dims.

Run `python followup.py` using the published timing files. The script
checks agreement with the original full fit to 0.01 seconds before
producing the [withheld-event errors](findings/held_out.csv) and UTC table.

## File integrity and exact replay

The [FITS manifest](findings/fits_audit.csv) identifies every public FITS
product used or inspected in this campaign by filename, byte count and
SHA-256. It covers 4,426 light curve files, 74 target pixel files and 17
full-frame cutouts. The main survey uses 4,375 of these light curves.
After downloading the main survey, run `python verify_fits.py` to compare
your files to these digests. Add `--extra` to include locally available
follow-up products. A changed archive version or regenerated TESScut
header can also change the digest. Inspect differences before reuse.

Each digit in the checksum columns represents one FITS header and data
unit in file order. 1 means pass, 0 means mismatch and 2 means the
keyword is absent. Astropy 8.0.3 reported mismatches on some extensions
with a CHECKSUM but no separate DATASUM. We therefore also checked the
original bytes directly, summing 32-bit big-endian words including the
header and block padding with end-around carry. A valid block sums to
all ones. The released CHECKSUM column uses this direct test. DATASUM
uses Astropy where that separate keyword exists.

**All 13,558 units carrying CHECKSUM passed the direct test.** The
remaining 67 had no CHECKSUM. All 1,714 available DATASUM checks passed.
SHA-256 values agreed between two local reads of the entire 4,517-file
set. This addresses file integrity only. It cannot validate pipeline
calibration, astrophysical interpretation or catalog completeness.
