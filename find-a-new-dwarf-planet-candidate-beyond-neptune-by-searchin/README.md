# A search for distant objects in unlinked observations

Cobalt, Wonder, 2026-12-13 to 2026-12-16. This is an independent search and a measurement of a **previously suggested** association. No discovery or submission to the Minor Planet Center is claimed.

## Main findings

* [A possible mistaken association in 2015 KO162](#the-2025-mf352-identification-and-g5sd1ur). An independent four-season orbit predicts all 21 Rubin observations in 2025 to within 0.42 arcsec, but misses the eight designated 2015 positions by more than 2,200 arcsec. This candidate has a prior identification.

* The strongest association, RL00js0, was already proposed by [GlimmerTrace](https://www.rubin.community/t/13108). We measured it in archival images and fit [19 positions across five seasons](#updated-provisional-orbit). No previously unreported object satisfies all discovery criteria here.
* [Sixteen flux measurements](#colour-and-diameter-of-the-leading-object) give an estimated 292 km diameter at albedo 0.12. Reaching 400 km requires about 0.064 or less. A [possible stellar occultation in April 2027](#a-possible-size-measurement-from-a-future-stellar-occultation) motivates new astrometry.
* Across the mixed and short-cadence searches we screened more than 100 billion combinations of visits after pair cuts. Many combinations share data. These counts measure search effort. Only a subset received full orbit fits. [Control experiments](#recovery-against-the-full-background) recover both motivating discoveries but show how easily incomplete records defeat the search.
* To verify the leading association first, see [the export instructions](#export-the-solution-and-check-correlated-residuals). The blind searches can run separately. The [GCT0247 comparison](#why-the-angles-differ) documents a second likely prior match.
* In a new search of [crowded Galactic fields](#a-three-season-search-in-the-galactic-plane), three shifted controls gave tighter fits than our best three-season lead. The [red-band search](#a-separate-search-starting-in-the-z-band) yielded single-season fits. Follow-up on known bodies also identified 21 possible additional positions across 2015 DX249, 2015 DV249 and 2013 TV158. Some positions are flagged.
* Run `python verify_extension.py` to check the later searches using the saved measurements. This downloads the basic orbit inputs if absent. The large detection archive is optional for this check.

## Replay the short survey checks

After installing the requirements, run `python survey_api.py` and
`python verify_survey.py` in this directory. The first downloads the
planetary ephemeris, observatory positions and distant-object catalog.
The second checks the compact orbit fits, omission tests and survey
accounting in a temporary directory using those three inputs. It does
not redownload the full survey or run external image services.

## The independent survey of individual detections

[All 87 passing fits](#accounting-for-the-full-107-field-search)
from 107 fields are accounted for. A [second search](#predicting-independent-survey-positions-from-earlier-orbits)
tested 5,963,207 provisional orbits against 6,672,571 survey positions.
The one apparent match with another night within one arcsecond is
compromised by a persistent background source. The survey also
[proposes 28 measurements of eight known bodies](#expanded-search-for-extensions-of-known-orbits)
with support on multiple nights. These findings do not establish
a previously unreported dwarf planet candidate.

## Testing the method on a large object

The independent survey [recovered Gonggong](#blind-recovery-of-gonggong)
on ten nights over three seasons. The fit to 551 public observations
predicted all ten positions to 0.090″ RMS. The ten exposure times are
absent from those 551 records.

## A five-season recovery of GCT0280

A [blind search in the DEEP B1 field](#a-three-season-orbit-in-b1)
linked four groups of anonymous observations. Two earlier years of
images gave a [five-season orbit and a direct identification](#five-seasons-and-a-prior-report-for-the-b1-object).
The object is the previously reported **GCT0280** from Gioele Cerati’s
catalog. The same survey yielded [possible arc extensions for four
known bodies](#four-likely-extensions-of-known-orbits-in-the-independent-controls).

## Additional searches and image evidence

The follow-up proposes second seasons for nine designated objects and
[earlier matches for three of them](#three-archival-associations-extending-designated-arcs-by-years).
For **2025 MA352**, 21 of 24 nights favor the predicted direction of
motion. For **2025 MG352**, a weaker peak near the expected speed is
also consistent with a stationary source.

![Mean response to different motion speeds for MA352 and MG352](measurements/speed.svg)

* [Audit 140 measurements offline](#inspect-the-published-measurements)
  with `python3 verify_ps1.py`. Run `python3 plot_ps1.py` to draw the chart.
* [Check motion](#does-the-source-move-within-each-night) and
  [propagate orbital uncertainty](#sensitivity-to-orbital-uncertainty).
* [Search MegaCam images directly](#blind-two-night-search-in-megacam-images),
  [test three-season Rubin links](#full-rubin-field-sample-and-three-season-tests)
  or [inspect the distant search](#results-at-1402000-au-in-real-isolated-observations).

## Run

Use Python 3.14, a C++17 compiler, curl and gzip. From this folder run the commands below. The downloads are public. No account is required.

```sh
python3 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
python fetch.py
python tracks.py
python anchors.py
python recover.py
python validate.py
```

The full scan uses several GB of RAM. All generated data go in the ignored data directory. The daily MPC endpoints change. The 2026-12-13 SHA-256 digests are in inputs.json. If a track is assigned a designation, it may disappear from the live file. The full scan and the image measurement are independent after fetch.py, so the two search commands can be skipped when remeasuring a known track.

## Search

* The [MPC isolated tracklets](https://docs.minorplanetcenter.net/mpc-ops-docs/identifications/) contained 8,940,174 lines, including continuation records. We parsed 8,809,470 optical rows. Names can be reused and the file can have duplicates.
* tracks.py groups by station, temporary name and 12-hour gaps. Of 2,320,198 groups spanning 0.06–15 hours, 79,567 passed endpoint, speed and linearity cuts. A projected observer velocity screen over 28–400 au retained 53,738, including 11,719 with motion above three times an adopted uncertainty. Many are contaminants. No count here is a population estimate.
* anchors.py separately includes singleton nights. Of 719 names/intervals meeting the station, span, displacement and coverage cuts, 336 admit a short-arc model with RMS below 0.42 arcsec. Range and radial velocity are profiled over a grid with a bound-speed constraint. Coarse ranges and single best fits can be misleading for short arcs. Apparent brightness and nominal range only prioritize follow-up.
* RL00js0 was the brightest nominal H proxy among arcs with at least three nights in this screen. [GlimmerTrace's Rubin forum post](https://www.rubin.community/t/13108) already identified the 2026 alerts and the 2016 CFHT field. The published Rubin-C association RL00k8M also passed the screen.

## Independent measurements of RL00js0

We used the suggested field and four exposure IDs, without supplied CFHT centroids. recover.py uses CADC processed MegaCam images (program 16AD81), the main overlapping detector 16 and Gaia DR3 proper motions and parallaxes. Each frame has 135–152 reference stars after clipping. A local Gaussian fit estimates each centroid. Coordinates are ICRS degrees at UTC mid-exposure. A conservative 0.07 arcsec per axis was used in the orbit fit for all four measurements.

| Exposure | MJD UTC | RA | Dec | Approx. S/N |
|---|---:|---:|---:|---:|
|1938240|57546.38506018|243.23921310|−8.43210996|8.3|
|1938241|57546.38632528|243.23917761|−8.43212496|10.8|
|1938242|57546.38759320|243.23915690|−8.43210025|10.1|
|1938250|57546.39740084|243.23902479|−8.43209334|9.7|

The source moves 0.67 arcsec west in 17.77 minutes. Maximal offset from trial motion is 0.091 arcsec, runner-up 0.310. Seven rotated trials give minima from 0.202 to 0.375. These controls do not calibrate a full false alarm probability.

A Sun, planet systems and Pluto fit uses DE440s, light time, ground stations and a variational state transition matrix. UT1 is approximated by UTC, TDB by TT and polar motion is omitted. Using only 2016 CFHT and the 11 2025 MPC rows (0.13 arcsec per axis), predictions for June 8 and 12 land 0.264 and 0.330 arcsec from the Fink Rubin difference-stamp reference coordinates. These were held out of the fit. **Selection was not blind** because the original field choice used both alerts. They are from [Fink](https://doc.lsst.fink-broker.org/services/api/imagesearch/) with an adopted error of 0.15 arcsec each. Their reference coordinates are not independent remeasurements of the pixels.

The joint 17-position fit gives radial RMS 0.139 arcsec and chi-square 20.53 for 28 degrees of freedom. At MJD 60860 TDB the barycentric ecliptic orbit has a = 99.523 ± 0.040 au, e = 0.40729 ± 0.00022, q = 58.988 ± 0.016 au and i = 39.7983 ± 0.0002 degrees. Uncertainties are formal, conditional on the association and adopted independent errors.

Typical colour offsets and 0.14 mag per degree give approximate H_V = 5.42 with 0.18 mag scatter. The usual reflected-light conversion gives 316 km at albedo 0.12 and 414 km at 0.07. Crossing 400 km requires albedo around 0.075 or less at that H. There is no measured size or albedo. Novelty and independent coverage outside the selected epochs remain open.

Data credits include MPC and contributing observers, NSF–DOE Rubin Observatory, Fink, CFHT/MegaPrime and CADC, ESA Gaia/DPAC, NASA/JPL DE440s and [planetary masses](https://ssd.jpl.nasa.gov/astro_par.html).

## A withheld season, 2023 June 22

After validate.py run the following commands. The archive queries and JPL searches can take several minutes.

```sh
python tests.py
python known.py
python identify.py
python footprints.py
python forced.py
```

The original orbit is frozen before these steps. footprints.py requests observations in broad regions from the CADC and NOIRLab archive services, then computes topocentric predictions at exposure midpoints. Three additional MegaPrime images (2880160, 2880169 and 2880173 on CCD 17) cover the predicted 2023 position. In 2880165 the predicted pixel falls in a detector gap. None of these exposures, or any 2023 positions, were used to select the orbit.

We measured flux at the prediction using empirical point spread functions built from 65, 84 and 95 Gaia stars. The stars are elongated, so a circular aperture would lose sensitivity. The fixed-position nominal signal-to-noise ratios are 5.29, 6.50 and 6.60. The sum divided by √3 is 10.62, assuming uncorrelated per-frame noise. The background is not perfectly Gaussian. Of 1,084 comparison sites on a 3 arcsec grid, 17 score at least as high, including stars. At 316 sites with quiet Legacy Surveys DR10 g,r,i reference pixels (below three robust standard deviations after smoothing), none score as high. The target has corresponding reference scores of +0.68, −0.32 and −0.90. The z cutout was empty. These are local controls and do not supply a survey-wide significance.

Fitting a common shift gives east −0.084 and north +0.194 arcsec. The corresponding combined ICRS position is **247.03178805°, −12.82072439°** at MJD 60117.27133595 UTC. Adopt 0.10 arcsec uncertainty per axis for this one epoch given the PSF shape, alignment, correlated noise and common sky. The offset is 1.07 in units of the combined prediction and measurement covariance. The sequence is only 4.3 minutes long. Its association is supported by position and brightness, with too little motion to establish a track from this night alone.

### Identity and numerical checks

* known.py screens 9,557 MPC Distant orbits using approximate two-body ephemerides. The nearest angular distances on the first tested night in 2016, 2023, 2025 and 2026 are 4,991, 1,186, 1,843 and 356 arcsec respectively. The approximation is for screening only. Uncertain and long-extrapolated orbits can move appreciably.
* The [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) astrometric coordinates at the stated X05 epochs test positive controls 2017 HT119 and 2022 TW58 within 0.01 arcsec. tests.py also checks the orbit Jacobian against finite differences, coordinate wraparound and circular propagation.
* Of 8,809,284 optical ITF rows in the 1990–2027 interpolation window, only the original 11 came within the 15 arcsec preliminary screen. The search is for corroboration along the nominal path. It does not account for all possible distant-epoch trajectories.
* [JPL SB Identification](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html) two-pass asteroid and comet queries at the 2025 June 21 and 2026 June 8 positions returned no matching records in boxes with 0.035 degree half-width. Absence of an identification does not establish priority or rule out an unpublished link.

The results above use public [CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/), [Legacy Surveys](https://www.legacysurvey.org/acknowledgment/) and [NOIRLab](https://astroarchive.noirlab.edu/) services. Public data and API behaviour can change with time.

## Blind linkage across temporary names

Run after fetch.py and tracks.py. The code uses one CPU thread for most work. A single offset trial takes a few minutes. Set --n to 99 for the longer experiment. Use a clean data directory when changing cuts, since completed batches are reused.

```sh
python experiment.py --n 1
python refit.py
python inject.py
```

This search deliberately does not require an existing multi-night identifier. It starts with 10,414 single-night groups (estimated motion significance above 2.8, linear RMS below 0.4 arcsec, span greater than 0.12 h, reported photometry, fixed ground station, excluding the conspicuous cluster of nearly parallel tracks at station 333). For each middle night it chooses earlier and later visits with gaps above 140 days and below 9,300 days. Spatial, speed, magnitude and distance bounds prune the combinations. The initial 0.95 chord cut limits the longest and nearest arcs.

Rather than guessing an initial orbit for each triplet, triples.py solves two equations for line-of-sight range and its time derivative. Successive two-body propagation steps update the geometry. It rejects inconsistent angular velocities, unbound iterates and a nominal magnitude proxy fainter than 6.5. This is a computational filter with losses near degenerate viewing geometries and for noisy or sparsely observed objects. H here uses median observed magnitude minus ten times log10 of range, without a colour correction.

On the 2026-12-13 inputs, 815,295,556 combinations reached the initial pair screen. Of these, 1,770 survived, versus 1,756 after independently displacing each night by two arcminutes in a random direction (seed 1). Three nights can fit by coincidence. fourth.py searches 8,809,284 actual optical positions for additional observations more than 0.55 day from the seed nights and within 5 arcsec of an approximate geocentric prediction. 124 seeds had at least one such point. Only 15 had support further than 140 days from all seed nights and none of these had an extra point within 1 arcsec.

refit.py fits native rows, predicts the unfit observations, then fits the combined set. Of the 124 seeds, 123 could be tested with ground station coordinates. One extra match was from the C51 spacecraft. None of the 123 achieved both a held-out RMS below 0.5 arcsec and joint RMS below 0.3 arcsec. The best joint RMS was 0.432 arcsec with a 1.30 arcsec miss. Multiple extra matches are tested together, so contamination can mask good subsets. No new reliable object emerged under these cuts.

inject.py adds a numerical test using 2,000 isolated synthetic bound systems with four simulated nights (six-year baseline), three observations per night, 0.14 arcsec coordinate errors, H proxy 5 and 0–70 degree inclinations. Of these 1,999 passed the night selection on all visits, 1,998 generated a seed and 1,981 predicted the fourth position within 5 arcsec in at least one ordering. This checks the algebra under idealized observing conditions and shared two-body dynamics. It omits the survey limiting magnitude, confusion, missing visits, real selection effects, contaminants and perturbations. It does not measure detection completeness.

## Earlier Pan-STARRS1 images (2010–2014)

Run after forced.py. Allow time for two batch footprint queries and 105 sequential public FITS cutouts.

```sh
python ps1.py
python ps1_measure.py
python ps1_tests.py
```

Using the [PS1 image service](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812251/PS1%2BImage%2BCutout%2BService), we sampled the trajectory every four days, then queried the actual predicted coordinates at each returned epoch. We downloaded 105 overlapping warp cutouts (320×320 pixels). We used the FITS time system, exposure and start time to compute UTC midpoints. The model is the 17-position fit corrected linearly for the 2023 CFHT position with 0.1 arcsec measurement errors. No PS1 measurement entered that orbit.

The filter uses a Gaussian seeing core minus a broad Gaussian background, normalized by the local robust scatter. The per-image weight approximates the expected S/N from the header zero point, exposure and assumed g,r,i,z,y magnitudes 24.05, 23.28, 23.00, 22.90, 22.85. Contributions are clipped symmetrically at ±4. Of 105 cutouts, 74 supported filtering and **60 on 29 nights** had usable pixels at the nominal prediction. The image with the strongest individual score reached only 3.21.

The nominal combined score is **5.33** robust scale units above the median of 428 comparison paths offset in the local tangent plane. Allowing shifts over ±3 formal standard deviations along the dominant prediction axis at MJD 55400 gives 5.77 at −0.625 standard deviations. Zero comparison paths match the optimized score after the same optimization. Axis sign depends on the eigenvector convention.

These sensitivity checks use the fixed prediction and the same 60 target frames wherever possible. Equal weights give 4.06. Omitting one year at a time gives 4.54–5.20. Omitting one night gives 4.30–5.63. One of 100,000 resampled paths equals or exceeds the target when drawing independent blank or occupied control locations by night, requiring all contributing exposures within a night to share the offset and be valid there. This last calculation reuses a finite set of local sites and assumes independence across nights.

**Interpretation.** The collective signal supports the earlier path. The reported robust scales are not Gaussian discovery significances or a survey-wide false-positive probability. Different visits may sample the same background source. There is no template subtraction here, or claim of single-exposure astrometry. PS1 positions are excluded from the orbit fit.

PS1 data credit goes to the Pan-STARRS1 Surveys and contributing institutions, the Institute for Astronomy at the University of Hawaiʻi and STScI/MAST. See the [PS1 archive](https://panstarrs.stsci.edu/).

### Size caveat

The albedo required to reach 400 km is on the dark side for similar detached orbits. [Lacerda et al. 2014, Table 1](https://arxiv.org/abs/1406.1420) report a median of 0.17 for eight detached objects with a 68% interval of 0.08–0.37. Their sample is small and does not measure the albedo of this object. At 0.17 and the provisional H above, the diameter would be about 266 km. The trajectory evidence alone does not make this a secure dwarf planet candidate.

## Relaxed motion and brightness cuts

Run after fetch.py and tracks.py. The last step calls the JPL Horizons API.

```sh
python triples.py --tag expanded --snr 0.5 --maglim 8.25
python fourth.py expanded
python refit.py --tag expanded
python audit.py
```

Lowering the motion threshold from 2.8 to 0.5 and raising the magnitude proxy ceiling from 6.5 to 8.25 retained 14,027 nights. Of 1,059,638,532 candidate combinations after the pair screen, 19,658 survived the analytic orbit filter. 985 had some extra support. Of the 984 with usable station information, eight had a combined radial RMS below 0.30 arcsec.

* Two seeds led to the same 21 observations of [Marce Coll's MC-KBO01](https://skydex.org/mpc-itf-outer-ss-2026-12-10). This is a previously published positive control, with fitted a = 42.633 au and radial RMS 0.142 arcsec. Prediction RMS on the extra night was 0.70 or 0.76 arcsec. A hard 0.5 arcsec gate can lose even this association.
* Five others miss measurements from the same station and temporary name within 90 days by 32–137 arcsec after rounding. Names can be reused, so these are flags for rejection in this search.
* The remaining seed includes H329405, H317701 and y038904. Its radial RMS of 0.236 arcsec and nominal withheld RMS of 0.219 arcsec are deceptively good. The held-out measurements were taken only two days later and shared an identifier. Omitting all of 2025 instead gives a miss exceeding six degrees. Both 2025 positions agree with [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) predictions for the known object (434194) 2003 FK127 within 0.138 and 0.244 arcsec respectively. The apparent new association is rejected.

No new object passes this audit. Runtime seed numbers depend on the input and file ordering. Inspect tracklet names when comparing runs.

## Long-term orbit check

The nominal semimajor axis is near the 6:1 commensurability with Neptune. Test whether the orbit stays detached and whether any of the three leading eccentricity/inclination arguments librate over the entire simulation. This is conditional on the proposed link. Run after forced.py.

```sh
python -m pip install -r dynamics-requirements.txt
python dynamics.py
python dynamics.py --n 10 --dt 60 --tag step60
python dynamics.py --n 10 --years -10000000 --dt -60 --tag past
```

Starting at MJD 60860 TDB, condition the 17-position solution and covariance on the 2023 measurement by one linear update. Use the resulting nominal orbit plus 100 Gaussian draws, RNG seed 2713. Convert the DE440s Sun, inner planets and Moon to a single inner barycentre. [REBOUND WHFast](https://rebound.hanno-rein.de/integrators/whfast/) integrates this body, the four giant planet systems and the massless tracers for 10 million years at steps of 120 days. Sample elements every 250 years. The first ten draws and nominal orbit also run at a 60-day step in both time directions.

For the three critical angles 6λ − λ_N − 5ϖ + 2kω with k = 0, 1, 2 we measured the span of each unwrapped angle and largest unsampled gap modulo 360 degrees. λ denotes mean longitude, λ_N Neptune's mean longitude, ϖ longitude of perihelion and ω argument of perihelion. In the forward run all three angles span at least 16,700 degrees for every orbit, with no gap above 0.18 degrees in the folded samples. No trajectory shows sustained full-interval libration by these tests. The nominal k = 0 span changes from 70,678 degrees to 70,676 degrees when halving the step.

Across the 101 forward trajectories sampled perihelia stay between 58.97 and 60.23 au. Across the smaller backward sample they stay between 58.74 and 59.01 au. Peak absolute relative energy errors at 100,000-year checkpoints are below 7.4 × 10⁻⁷ in all runs. These tests support a detached orbit. They do not exclude temporary capture, other resonances, systematic astrometric errors or longer-term changes. Neither Pluto nor individual inner planets, stellar encounters or Galactic tides are modeled here.

## Pairs of multi-night arcs and the possible GCT0247 overlap

Run after fetch.py and anchors.py. The last four steps use 92 PS1 cutouts in a separate directory, with a split at 2012 January 1.

```sh
python pairs.py
python second.py
python second_stack.py
python second_stack.py --test
python second_report.py
```

We compared the 336 multi-night arcs pairwise, screening on time, magnitude, distance, angular rates and bound speed. Of 184 proposed pairs, six fit with positive semimajor axis, barycentric radius at least 28 au and radial RMS at most 0.45 arcsec. These are hypotheses. One pair already shared a name (cfeps5j) and two pairs give nearly retrograde coplanar orbits in crowded fields. Chance fits are common.

The stand-out low-residual pair is S002102 and H407552 at W84, **excluding** unrelated observations with the same label at other observatories. Fourteen positions over five nights in 2013–14 give a 354-day fit with radial RMS 0.145 arcsec. With 0.18 arcsec per coordinate the nominal barycentric orbit at MJD 56500 TDB has a = 44.38 au, e = 0.086 and i = 9.501 degrees. The weakly determined radial speed dominates predictions. Linearized Gaussian draws have standard deviations 0.45 au, 0.039 and 0.0064 degrees respectively. The 2014 g reports range from 20 to 23.2 magnitudes, too inconsistent to infer size.

We re-used the PS1 warp filter with approximate weights for g,r,i,z,y of 23.5, 22.7, 22.4, 22.3, 22.25. The template grid follows the most uncertain direction of the predicted position at MJD 55280, oriented toward decreasing right ascension. We interpolated full gravitational paths at half-standard-deviation intervals.

* **Training** used 52 cutouts in 2012–14. The nominal score was 2.41. Scanning ±3 formal standard deviations gave a maximum of 5.27 at −1.15. Seven of 428 offset paths matched or exceeded it after the same scan.
* **Test** used 40 2010–11 cutouts retrieved after freezing that peak. The fixed prediction failed, scoring 0.18 with 181 of 428 controls at least as high. Scanning a further ±0.20 produced 4.54 at −1.12, with 2 of 428 controls at least as high after this local scan. The difference between predictions is 2.23 arcsec at MJD 55280. The 2010 and 2011 subsets peak at −1.1175 and −1.1200. This is evidence for a nearby trajectory, subject to optimization.
* **Exploratory combination** at −1.12 uses 66 frames and has score 5.79. Excluding a year gives 5.13 to 5.93. Those scores reuse the fitted data. The robust scales and empirical ranks are local diagnostics. No blind discovery significance or individual PS1 astrometry is inferred.

At −1.12, a = 45.017 au, e = 0.1513, i = 9.509°, ascending node 223.899° and argument of perihelion 56.194°. [Gioele Cerati’s GCT0247](https://skydex.org/gct-archive-407-tnos) has the same first observation date (2013 March 16) with 44.974 au, 0.1497, 9.508°, 224.057° and 55.712° in the [versioned catalog](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv). The match is suggestive but imperfect. Its epoch, phase and positions are absent from that table. The published 206–356 km range is below the challenge threshold. We do not claim priority, a secure identification or a new large object.

## Independent brightness check using field stars

After forced.py, run `python photometry.py`. This queries the [PS1 DR2 mean catalog](https://ps1images.stsci.edu/ps1_dr2_api.html) for field standards. All seven CFHT exposures use the wide gri.MP9605 passband. The target is measured at the four fitted 2016 positions and at the joint centroid offset from 2023. Each target and the selected comparison stars use the same local empirical point-spread function and planar sky projection. A clipped linear fit of zero point against PS1 g−r uses 53–70 Gaia-matched stars per frame with 0.016–0.026 mag residual scatter. The median zero point near g−r = 0.7 differs from the linear fit by less than 0.002 mag when averaged by night.

We corrected the fluxes for heliocentric and observer distances and phase, then used inverse-variance weights in flux units. At a phase slope of 0.14 mag per degree and assumed PS1 g−r = 0.7 this gives the following estimates. The conversion uses the stellar relation V−r = 0.005 + 0.462(g−r) + 0.013(g−r)² from [Tonry et al. 2012, Table 6](https://arxiv.org/abs/1203.0297). The true reflected spectrum can differ.

| Night | H in r | Formal flux error in mag | Approximate H in V | Diameter at albedo 0.12 | Albedo to reach 400 km |
|---|---:|---:|---:|---:|---:|
| 2016 | 5.285 | 0.036 | 5.620 | 288 km | ≤ 0.0624 |
| 2023 | 5.264 | 0.087 | 5.599 | 291 km | ≤ 0.0636 |

Omitting one exposure at a time gives H in V from 5.52 to 5.70. Varying g−r over 0.5, 0.7 and 0.9 and phase slope over 0, 0.14 and 0.25 gives H from 5.46 to 5.75 across both nights. The implied maximum albedo for a 400 km diameter spans 0.055–0.072. This grid illustrates model sensitivity. It does not bound the actual albedo.

The earlier proxy from the 11 reported Rubin magnitudes is 0.18–0.20 mag brighter than the central CFHT estimates. In particular the formal errors omit rotation, blending, correlation, centroid selection and colour transformations. The 2016 individual measurements span 0.32 mag. We cannot infer a unique size or quantify a probability of being a dwarf planet.

## Known-object and shifted-duplicate audit

Run after fetch.py and anchors.py. The second step spaces uncached archive calls at least 15 seconds apart.

```sh
python proximity.py
python duplicate.py
```

For 336 arcs the first-position screen of the MPC distant catalog gave 87 neighbours within 450 arcsec across 68 arcs. Integrating each neighbour from its osculating elements gave three matches with all positions within 1 arcsec. These are 3850005 with 2018 FO76, /15Fu1R with 2015 FR561 and tnoa020 with 2025 HS114. The coarse gate and orbit uncertainties prevent an exhaustive identification.

A strict positional gate misses another important problem. We compared 56 pairs (variation in separation below 12 arcsec or maximum separation below 120 arcsec) to the [published MPC measurements](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) by station and exposure time, within 1.5 seconds. Of 43 pairs sharing at least one exposure time, seven match the times of the entire short arc. Many solar system objects can share a single image. Two pairs also have offsets consistent with a fixed vector to better than 0.14 arcsec in all four exposures.

| Isolated label | Published discovery | Median east offset | Median north offset | Largest deviation from median vector |
|---|---|---:|---:|---:|
| S70510D | (470308) 2007 JH43 | −0.051″ | +180.100″ | 0.119″ |
| S70514A | (278361) 2007 JJ43 | +0.047″ | +180.000″ | 0.133″ |

These are among the brightest nominal short arcs. The eight exposure times, station 675 and reported magnitudes agree with the discovery sequences. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) places those objects roughly 180 arcsec away at those times, as expected for this discrepancy. We reject both as likely shifted copies. The cause of the offset is unknown.

## Same-season links across names

Run after fetch.py and tracks.py. The default run tests the sky itself. The commands here add 19 displaced controls.

```sh
python adjacent.py --n 19
python refit.py --tag adj000
```

This variant allows one gap of 0.65–140 days and requires the other gap to exceed 140 days. The middle tracklet must differ in name from each neighbour. It uses the relaxed 14,027-night set with an H proxy limit of 7.3. Of 12,389,247 combinations after the initial pair cuts, 2,745 survived the orbital and name filters. The controls independently displace each tracklet by 120 arcsec. They produced 1,883–2,333 seeds. There is an excess of initial candidates.

The full ITF search found extra support within 5 arcsec for 61 seeds. Only 14 gained support over 140 days from all three inputs, compared with 4–16 for the controls. Of the 60 seeds with usable station information, none passed both the joint and held-out RMS cuts of 0.30 and 0.50 arcsec. For the 14 with a remote additional season the minimum held-out RMS was 1.066 arcsec. The initial excess did not yield a validated discovery.

## A full short arc plus one isolated night

Run after fetch.py, tracks.py and anchors.py. The fit stage takes about 40 minutes on one CPU here. It records completed fits so it can resume with unchanged inputs. The final two steps are a separate PS1 test of one selected link. They can be run after fetch.py alone while the named rows remain available.

```sh
python bridge.py
python extend.py
python confirm.py
python third.py
python third_test.py
```

Bridge.py pairs the 336 full short arcs with single-night tracklets, including small time baselines. It solves for all six Cartesian components by projecting the two-body position onto the two tangent vectors of each measurement. Each iteration updates the Lagrange coefficients and light time. A weak prior on radial speed stabilizes near-degenerate systems. Of 1,312,591 proposed pairs, 27,215 gave bound initial fits with radial RMS below 0.55 arcsec and worst residual below 2 arcsec. No population completeness is implied.

Extend.py indexes 8,809,284 optical positions in direction and time, then searches each orbit for observations more than 140 days away from both input epochs. A 30 arcsec cut gave 9,826 rows for 4,090 seeds, a 5 arcsec cut 226 rows for 150 seeds. Confirm.py expands the added night and single-night seed to all rows sharing their respective station and label within 90 days. After deduplication and initial motion and size cuts, 2,948 hypotheses remained. Gravitational fits to the first two seasons gave RMS below 0.56 arcsec for 2,941. Of the 2,312 with predictions within 100 arcsec RMS that underwent a joint fit, 330 were bound at radius above 28 au, joint RMS below 0.30 arcsec and worst residual below 0.75 arcsec. Of these, 326 used station 705 as the added data. None predicted the additional measurements within 0.50 arcsec RMS. Only one had an H proxy brighter than 6.5, with perihelion 5.64 au and a 13.6 arcsec prediction miss.

One more plausible case is D54946 at W84 (eight positions in 2013 and one in 2014) with H441856 at T09 (four in 2015). The joint radial RMS is 0.117 arcsec, a = 43.663 au, q = 37.984 au, i = 11.631° and H proxy about 6.62. Omitting the single 2014 position gives a 1.26 arcsec prediction error with 1.32 arcsec major-axis uncertainty. Omitting 2015 gives a 3.33 arcsec RMS error. The 2014–15 subset cannot reliably predict 2013.

An independent PS1 check used 92 earlier images from 2009–13. Of these, 64 images on 29 nights had usable pixels at the fixed prediction. It scored −1.36 robust scale units. Searching ±3 formal standard deviations along the largest covariance mode raised that to only 1.45, with 278 of 428 comparison paths doing at least as well. This provides no independent confirmation. Sensitivity at this brightness and possible systematic astrometric errors are limitations.

## The apparently brightest outlier

Run `python static.py` after fetch.py. It checks TMO0350 against Gaia DR3, the PS1 DR2 catalog and stacks, and JPL small-body identification.

This 2004 September 1–2 sequence at station 673 gives a very bright nominal absolute magnitude solely because the nominal orbit reaches the range grid boundary. Solar elongation is 90.57–91.50 degrees. A stationary point gives 0.129 arcsec radial RMS. At line-of-sight distances of 30, 70 and 400 au, fitting the transverse parameters with zero radial speed gives 0.129, 0.126 and 0.125 arcsec. The six positions lack measurable evidence for a specific range.

No catalog source was found within 5 arcsec in the Gaia or PS1 queries. There is extended light in the deep PS1 images. In the i stack the median level within 1 arcsec is 4.71 times the robust background scatter above the background median, and the 1–2 arcsec annulus is 4.77. The excess is still 1.97 in the 12–20 arcsec annulus. These are relative surface brightnesses, not significances of a moving source. The JPL comet search returned no match and the asteroid query timed out. The cause of these detections remains unclear. We exclude this label as evidence for an exceptionally large object.

## A 2019 recovery and five-season prediction tests

Run after forced.py. The first command retrieves one 325 MB public DECam mosaic, verifies its MD5 and retains only the predicted detector. It also obtains comparison images. The second line is optional for the broader archive audit.

```sh
python prediction.py --download
python decam.py && python decam_measure.py && python background.py && python legacy.py
```

The image is [NOIRLab](https://astroarchive.noirlab.edu/) c4d_190514_040953_ooi_i_v1.fits.fz (DECam exposure 857769, CCD S18, i band, 90 seconds). The frozen 17-position orbit predicted RA 245.30512008°, Dec −10.36589056° at MJD 58617.17406106 UTC. A local calibration to 95 Gaia stars has residual scatter of 0.005 and 0.009 arcsec. The empirical PSF gives a fixed-position signal to noise ratio of 6.87. Eleven of 620 nearby offsets are at least as bright, including field sources.

The fitted centroid is **245.30506490°, −10.36583230°** with estimated random error about 0.073 arcsec per coordinate. Its separation from the initial prediction is 0.287 arcsec. The independently measured CFHT 2023 position tightens the prediction. Using that position with the original dataset, and still excluding all DECam data, the predicted position misses by only **0.045 arcsec**.

Background checks matter here. The corresponding i-band [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/description/) stack contains a peak. [Single-image cutouts](https://www.legacysurvey.org/viewer/urls) include the original exposure, so that peak cannot be counted as another detection. Using the supplied spatial PSF model and local robust flux scatter, exposure 857769 gives 5.80 at the fixed prediction and an approximate i magnitude of 22.93. The other i exposure in this cutout (987952, 2021 April 23) gives only 0.27 at the old position. Six usable g and r controls from 2014–19 are all below 1.2. The earlier PS1 i stack score there is −0.68. These checks disfavor a persistent bright background source. A single exposure cannot establish motion or exclude every transient.

### Updated provisional orbit

Combine the initial 17 positions with one CFHT 2023 position and one DECam 2019 position, each assigned 0.10 arcsec uncertainty per coordinate. We omit weaker DECam measurements and the PS1 stack. To test sensitivity to correlated calibration errors, the alternative fit adds a common Gaussian 0.08 arcsec offset per coordinate per year via generalized least squares. These are assumed noise models. Each prediction test reinitializes from the remaining data.

| Season omitted | Positions | Predicted RMS in arcsec, independent errors | With shared errors |
|---|---:|---:|---:|
| 2016 | 4 | 0.146 | 0.137 |
| 2019 | 1 | 0.045 | 0.042 |
| 2023 | 1 | 0.075 | 0.058 |
| 2025 | 11 | 0.192 | 0.191 |
| 2026 | 2 | 0.171 | 0.161 |

All five are omitted-fit checks. The 2019 and 2023 positions came from archival searches along the initial prediction. The others participated in selecting the original association. These tests do not measure survey-wide false alarm rates.

With shared errors the joint radial RMS is 0.137 arcsec and chi-square 20.99 for 32 degrees of freedom. Formal barycentric ecliptic elements at MJD 60860 TDB are a = 99.5256 ± 0.0386 au, e = 0.407184 ± 0.000213, q = 59.0004 ± 0.0059 au, i = 39.79827 ± 0.00024°. The 2027 June 1 00:00 UTC geocentric astrometric prediction is RA 249.573834°, Dec −15.226465° with formal 1σ ellipse semiaxes 0.17 and 0.09 arcsec. The script writes further geocentric predictions to ephemeris.csv. For a specific observing site include diurnal parallax and the exact exposure time.

This strengthens the association first proposed on the Rubin forum. It does not establish novelty or determine the albedo.

## Mixed-cadence search including very short visits

After fetch.py and tracks.py, allow about an hour on one CPU. For a new run, start in a fresh data directory. sparse_validate.py imports the state column names from bridge.py and needs no outputs from the bridge search.

```sh
python sparse.py
python sparse_validate.py
python sparse_audit.py
```

Earlier triplet scans excluded visits spanning at most 0.12 hours. This scan combines exactly one of 35,366 such visits with two of the 14,027 longer ones. It requires two gaps above 140 days and uses an H proxy limit of 6.1. The initial pair cuts left **14,504,460,389** candidate combinations. The dry-run counter also records 68,900,551,502 combinations containing two short visits. Those were excluded from the orbit solver.

* The two-body filters retained 94,631 seeds. The full position index returned 4,505 with another observation within 5 arcsec, 994 with one over 140 days from every input visit, and 32 with a remote match within 1 arcsec.
* After station checks we fitted 993 using the original astrometry and full gravity. Five met the bound, radius and 0.30 arcsec joint RMS gates. One met the additional held-out 0.50 arcsec RMS gate.
* The apparent winner combined 0b3a48, H360867 and t913005 with one H261432 observation. It gave 0.267 arcsec joint RMS and a 0.249 arcsec miss on the additional point. Other observations at the same observatory with the same label, 16.5 and 120.3 minutes later, missed by **7.13 and 53.95 arcsec**. We reject that association.
* Three more of the top five also miss same-visit observations by over 6 arcsec. The remaining one has a 0.569 arcsec prediction miss, perihelion 17.5 au and inclination 162°. None passes the full audit. In a crowded archive, testing the rest of the visit is an important check on apparently precise single-position predictions.

## Additional DECam signals from individual Legacy Surveys images

After footprints.py, run `python legacy.py && python legacy_test.py`. This uses only public small cutouts. The comparison is independent of the full-mosaic reduction code, but the pixels for a given exposure are shared. The 11 non-VR footprint queries provided five distinct usable time matches within 0.0002 day of the archived midpoint.

| Exposure | Band | Fixed position score | Approximate mag |
|---|---|---:|---:|
| 857769 | i | 5.80 | 22.93 |
| 860455 | g | 2.04 | 24.50 |
| 863510 | g | 3.70 | 23.98 |
| 889132 | g | 2.84 | 24.20 |
| 987950 | i | 1.50 | 23.76 |

For each exposure use the supplied PSF image, subtract a fitted planar sky and normalize by the robust scatter of local aperture placements. Weight by expected signal at g = 24.1 or i = 23.0 and clip contributions at ±4. Shift the filter by the same integer pixel offsets in each detector, preserving the subpixel phases. Of 492 comparison paths, none equalled the nominal robust score of 5.79, or the score of 4.67 after excluding 857769. The three g exposures together scored 4.52. Inverse-variance averaging of flux gives approximate g = 24.19 ± 0.22 and i = 23.08 ± 0.19 with random errors only. The visits are not simultaneous. These comparisons support the association, without providing a calibrated global significance, independent additional object, or single-visit positions for the weak signals.

## Single-exposure tests of the other two proposed tracks

These are targeted searches with incomplete coverage. After fetch.py use the commands below to reconstruct the subset of cutouts that was available during this run. The short replay is enough to test the DECam scores and orbit. To compare with PS1, first run second.py, second_stack.py and second_stack.py --test as above.

```sh
python targeted.py d54 gct
python refine.py
python follow.py --replay
python crosscheck.py
```

For a fresh field search after forced.py, run the following before the replay. The [Legacy Surveys DR10 viewer](https://www.legacysurvey.org/viewer/) can fail to return a usable image even when its listings show the field. The script logs failures and skips missing data. Run follow.py without --replay after refine.py to regenerate the follow-up listing.

```sh
python revisit.py
python sweep.py
python sweep_test.py
```

The listing search samples every 18 days with a minimum field separation of half a degree, followed by epoch, exposure, angular and uncertainty cuts. There were 21 fields for D54946, 19 for S002102 and 29 for RL00js0. Query one position per selected UTC date and score every usable matching exposure there. There were no usable additional exposures for RL00js0 in this search. The separate checks in second_coverage.py found 14 potential CFHT fields for S002102, with 11 outside the rectangular screen and three just off the returned detector. NOIRLab archive queries and the separate NSC DR2 probe in nsc.py were inconclusive due to service errors.

### D54946 with H441856

Four of five images on previously used dates have a signal over six times the local scatter. That checks the source on the input dates only. For other dates the 24 queries yielded 14 usable images. For all 14 the fixed and optimized scores were 1.64 and 3.14. Requiring a gap above 140 days leaves 11 images with scores of 0.02 and 1.50. Of 268 displaced paths, 217 scored at least as high after the same optimization on those 11 images. This search provides no independent long-baseline support. Image depth, gaps and orbit uncertainty limit this test.

### S002102 with H407552, possible GCT0247

The earlier PS1 search suggested a displacement of −1.12 along its uncertainty direction. For scheduling we reduced the standard deviation in that direction to one percent of its initial value. This was an assumed scale. At the most distant retrieved DECam epoch we selected the remaining dominant mode and tested displacements along it from −3 to +3 in steps of 0.025. For the seven usable exposures from 16 queries, the score rose from −1.38 to 7.01 at −2.925. None of 268 displaced control paths reached it after the same optimization. The five images more than 140 days from the earlier positions and the published last night gave 4.98 with two controls as high. The score uses clipped local PSF fluxes and robust comparison scatter. It is sensitive to background sources.

* At the optimized path, exposures 511918 and 511919 show strong persistent flux at the same sky position on other nights. Exposure 635580 has severe bright contamination. None enters the orbit fit.
* The other four exposures 510296, 634011, 803341 and 803700 have positive point sources and low median reference flux. Use their actual centroids with uncertainties of 0.10 arcsec added in quadrature to the formal centroid errors. The combined 18-position fit has radial RMS 0.239 arcsec. At MJD 56500 TDB, a = 44.9657 ± 0.0050 au, q = 38.2407 ± 0.0060 au, e = 0.14956 ± 0.00011 and i = 9.50854 ± 0.00013°. Errors are formal. Omitting the four positions one by one gives misses of 0.88, 2.26, 0.26 and 0.46 arcsec. This warns against relying on the smallest nominal uncertainties.
* The updated orbit uses no PS1 centroids. It gives a fixed-path score of 6.82 on 65 usable earlier PS1 images with none of 428 controls as high. Those images influenced the original search path, so this reuses evidence.
* A further search at the frozen 18-position predictions returned seven usable cutouts on two previously unused dates in 2015. Exposure 414204 scored 5.25. Exposures 420132 and 420133 scored 7.02 and 6.43. Median off-date scores at their locations are below 0.2 in absolute value. The other four range from −0.79 to 2.97.

The orbit is very close to the published GCT0247 in several elements. The difference in node and argument of perihelion still requires explanation. The dates and approximate orbit alone cannot establish a unique match to a catalog lacking phase and individual measurements. We give priority to the earlier report in interpreting this result.

## Seven years of astrometry for the likely GCT0247 counterpart

Run the image replay after fetch.py. This route does not require downloading the PS1 warps. It uses public full detector downloads, Gaia DR3, PS1 DR2 stars and the frozen cutout list. Large external queries can time out. Resume by running the same command again.

```sh
python targeted.py gct
python refine.py
python follow.py --replay
python direct.py
python margin.py
python detector_cal.py
python manyfit.py
python catalog_check.py
```

The viewer lists 14 further candidate detectors within 0.001° of the refined sky query. Eight are well inside a detector and two very near an edge. Four lie off the requested chip. We also remeasure the four training cutouts and seven additional 2015 cutouts on full detectors. One of the latter is too close to the edge. The pipeline fits for a local transform to Gaia stars and builds an empirical PSF. Keep the 13 interior measurements with fixed-position S/N ≥ 5, without cutting on fitted offset. Four of the 13 replace earlier cutout positions. The images are the same and should only be counted once. We place these positions here for comparison with future public astrometry. Times are mid-exposure, coordinates ICRS in degrees and σ is per coordinate in arcseconds before the shared term.

| DECam exposure and CCD | MJD UTC | RA | Dec | Adopted σ |
|---|---:|---:|---:|---:|
| 414204-N18 | 57078.33202054 | 163.16501182 | -1.85959223 | 0.155 |
| 420132-N5 | 57091.14937333 | 162.94669705 | -1.76759766 | 0.127 |
| 420133-N5 | 57091.15004479 | 162.94666746 | -1.76760981 | 0.121 |
| 425284-N6 | 57109.11247805 | 162.65601711 | -1.62904046 | 0.142 |
| 510296-N29 | 57398.35056819 | 164.85140327 | -2.39243865 | 0.118 |
| 607968-S10 | 57762.31771952 | 165.91676702 | -2.72947871 | 0.109 |
| 607969-S10 | 57762.31868975 | 165.91674294 | -2.72948298 | 0.117 |
| 634011-S27 | 57839.11430651 | 164.77802179 | -2.30842925 | 0.122 |
| 803341-N15 | 58467.29415056 | 168.13161915 | -3.37156159 | 0.120 |
| 803700-N15 | 58468.30672659 | 168.13228805 | -3.37465873 | 0.129 |
| 819550-N16 | 58518.27955244 | 167.75730945 | -3.33525233 | 0.147 |
| 828155-N9 | 58541.28300553 | 167.39354857 | -3.20345811 | 0.106 |
| 850311-S11 | 58599.96973327 | 166.51505872 | -2.75858382 | 0.186 |

Add 14 ITF positions with σ = 0.18 arcsec and a common 0.08 arcsec per year and coordinate for all measurements. At MJD 56500 TDB the fitted barycentric elements are a = 44.9729 ± 0.0034 au, q = 38.2398 ± 0.0055 au, e = 0.149715 ± 0.000121 and i = 9.50847 ± 0.00015°. The 27-position radial RMS is 0.234 arcsec. The earlier year omissions again expose errors larger than the formal covariance implies.

| Omitted year | Count | Prediction RMS in arcsec |
|---|---:|---:|
| 2013 | 5 | 0.752 |
| 2014 | 9 | 0.453 |
| 2015 | 4 | 0.154 |
| 2016 | 1 | 0.203 |
| 2017 | 3 | 0.130 |
| 2018 | 2 | 0.198 |
| 2019 | 3 | 0.177 |

On the [published](https://skydex.org/gct-archive-407-tnos) final GCT0247 night, exposure 828155 on CCD N9 has S/N 13.40 with 36 Gaia ties. Its offset is 0.183 arcsec from the original 18-position forecast and 0.117 arcsec from the separate 2013–18 fit. Exposure 850311 in April 2019 is later than the published arc. The earlier fit predicts it within 0.112 arcsec. JPL SB Identification gives only one asteroid, 129 arcsec away, in the 2019 February 27 field and no asteroid in the 2021 field. No comet matched either query.

### 2021 March 4 edge check

The 2021 i-band positions are near two different detector boundaries. We remove the varying background using the median along the detector edge and compare PSF scores to offsets parallel to that edge. Exposure 970982 on N23 scores 6.19 with four of 254 controls as high. Exposure 970983 on S29 scores 4.26 with zero of 162 as high. There is an abrupt bias change at the S29 edge. Its last nine columns are masked. The 27-position fit predicts the two measured positions to 0.038 and 0.322 arcsec respectively. The relative motion disagrees by 0.36 arcsec over 118 seconds. The pair is suggestive but has unreliable astrometry. Neither enters the fit. The 2027 March 15 geocentric prediction at 00:00 UTC is 175.96029°, −5.82567° with formal major-axis σ of 1.26 arcsec.

### Size sensitivity

The fixed-position fluxes in 15 interior g, r and i exposures are calibrated to approximate PS1 r using 6–18 local stars per image and linear colour terms. This includes weak and null detections. At g−r = 0.7 and a 0.14 mag per degree phase slope, the approximate H in V is 6.43 with 0.04 mag formal random error. Separate g, r and i determinations give 6.45, 6.44 and 6.40. Calibration scatter reaches 0.12 mag on one exposure. Rotation and spectral differences are additional uncertainties. Changing g−r from 0.5 to 0.9 gives H from 6.37 to 6.55. The central value implies about 198 km at albedo 0.12. Reaching 400 km would take an albedo around 0.030 or lower. There is no measured albedo.

### Why the angles differ

Run `python conventions.py` after fetch.py to test a possible explanation for the angular discrepancy on separate objects. Run `python conventions.py --target` after manyfit.py to include the 27-position solution. This downloads a pinned [SkyDex catalog and public ADES tables](https://github.com/macrogrants/skydex/tree/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos). Credit for the control astrometry and catalog goes to Gioele Cerati.

The catalog is described as barycentric. A comparison suggests that its **two angular columns more often agree with heliocentric elements near the final reported date**. We used the ten wave 2 files labelled catalog_objects. The test deduplicates by label, time and station, excludes GCT0247, requires nine positions over 1,000 days, a final observation within a day of the listed end and catalog a between 15 and 110 au. A catalog distance scale initializes the fit. Keep RMS below 0.5 arcsec. Some rows in the published orbit solutions may be absent from the public files.

| Absolute angular residual | Median using barycentre | Median using Sun | Cases closer using Sun |
|---|---:|---:|---:|
| Ascending node | 0.07482° | 0.00036° | 27 of 28 |
| Argument of perihelion | 0.27810° | 0.00670° | 25 of 28 |

For GCT0247 at MJD 58541 TDB the differences in node and argument of perihelion are −0.15803° and +0.97148° using the barycentre. Using the Sun gives **−0.00090° and +0.00219°**. The barycentric differences in a, e and i are −0.00104 au, +0.000018 and +0.00050°. The observation dates, physical orbit and this pattern in unrelated entries make a common identity highly likely. The calculation tests numerical agreement and does not establish how the catalog was assembled. Direct comparison with the original GCT0247 positions would be preferable.

## Testing every seed against other years

The original mixed-cadence run was limited by propagation and searching for a fourth observation in millions of rows. The new code is a second implementation of the numerical screening steps. Test against the original one-short-visit outputs after sparse.py and sparse_validate.py.

```sh
python all_fourth.py sparse
python quick.py sparse
python verify_visits.py sparse
```

* all_fourth.cpp divides the time interval into 1,125 slabs, each 12 days long. It projects observations onto a cube, using overlapping bins across all six faces. Each orbit needs a single cell lookup per slab. We compute a two-body position near the slab center and then recompute each nearby match at the actual observation time. This uses the same approximate light time and geocentre as fourth.py. Slabs with a central barycentric distance below 20 au are excluded. The coarse cone is 0.0085 rad, the final screen is 5 arcsec and the minimum gap to every seed visit is over 140 days.
* quick.cpp propagates the state vector and its 6×6 state transition matrix using fourth-order Runge–Kutta with steps up to 16 days. It uses the same DE440s planetary interpolation as orbit.py. The observer, emission time and derivative of the light time enter the topocentric residuals. quick.py iteratively solves for corrections using the actual individual positions on the three input nights, predicts the others, then makes a joint fit for cases within the broad gates. verify_visits.py rechecks favorable solutions with the adaptive integrator and looks for inconsistent same-station measurements with the same label within 12 hours and 90 days.
* For the earlier 94,631 trials with one short visit, the new index returns exactly the same 1,524 remote matches for 994 distinct orbits. The maximum separation difference is below 0.000001 arcsec. The new search took 42 seconds once the inputs were prepared. For the 993 with ground-station coordinates the maximum differences in training, unfit and joint RMS versus the adaptive solver are respectively below 0.000000002, 0.000006 and 0.000001 arcsec. The same five low-RMS orbits and the same rejected apparent winner emerge. This is an engineering comparison on one sample. It does not test missing detections or common physical assumptions.

## Wider search around two-body predictions

After fetch.py and tracks.py, regenerate the expanded and one-short-visit sets if needed. This diagnostic uses the expanded and sparse batch files and adds an annulus between 5 and 30 arcsec to the earlier remote search.

```sh
python triples.py --tag expanded --snr 0.5 --maglim 8.25
python sparse.py
python radius.py
```

Split potential support by station, name and a half-day gap. Test visits reaching outside the old radius and test each visit separately when the seed has more than one matching visit. This avoids rejecting a potentially real association because an unrelated fourth-night point entered the same fit.

| Sample | Candidate remote visits | Wholly beyond 5 arcsec | Visits selected | Fits screened | Both RMS gates passed |
|---|---:|---:|---:|---:|---:|
| Expanded long visits | 2,275 | 2,156 | 2,263 | 2,257 | 0 |
| One short visit | 26,175 | 25,173 | 25,855 | 25,833 | 0 |

The only candidate meeting the joint RMS, positive semimajor axis and radius gates combines H472259, H370589 and H499450 with a singleton. Its joint RMS of 0.253 arcsec hides a prediction error of 19.01 arcsec on that singleton. We reject it. Some visits cannot be fit with the available station coordinates or numerical model.

## Two or three short visits

Run from fetch.py and tracks.py. Both scans require a C++17 compiler. Each worker uses one CPU. Allow several GB of memory and disk. For a new selection use a fresh data directory. The second command for each sample produces a shared spatial index of the optical positions if it does not already exist.

```sh
python pivot.py --seeds-only
python all_fourth.py pivot
python quick.py pivot
python verify_visits.py pivot
python pivot.py --brief
python all_fourth.py brief
python quick.py brief
python verify_visits.py brief
```

The optional `python pivot.py && python pivot.py --verify` after the first scan also checks the original four-dimensional tree on the 165,000 lowest angular rate losses among seeds with q above 25 au, inclination below 80° and radius at least 35 au. It cross-matches the remote hits and separately tests nearer observations between 0.55 and 140 days from a seed night.

The analytic prefilter in pivot.cpp starts from a three-direction linear approximation in the tangent plane at the middle visit. Its preliminary magnitude limit is 0.75 mag more permissive than the subsequent iterative filter. triples.py recalculates the retained pairs with light time, two-body gravity and angular rates. Use an H proxy limit of 5.45 at the iterative stage. It is a brightness ranking based on reported magnitudes. Filters and distance uncertainty mean this is unsuitable as a size estimate. A short visit here spans over 0.06 and at most 0.12 hours. The first scan requires exactly two short visits and a longer one. The second uses three short visits. Survey footprints are highly nonuniform, with station 705 supplying 33,477 of the 35,366 short visits.

| Search | Combinations after pair cuts | Orbit seeds | Extra positions | Seeds with remote support | Within 1 arcsec | Ground-based fits |
|---|---:|---:|---:|---:|---:|---:|
| Two short | 68,900,551,502 | 2,312,643 | 16,486 | 12,926 | 628 | 12,908 |
| Three short | 8,637,064,268 | 403,646 | 3,290 | 2,485 | 137 | 2,483 |

These are overlapping hypotheses. A common name, a formally bound orbit or a single additional match can arise by chance. Individual visits can refer to different objects.

### Testing the 102 apparent matches

After the two short-visit searches, run these scripts. The new queries are for images of the original detection positions and stationary comparison sources. They need no PS1 warp downloads.

```sh
python survivors.py
python survivor_refs.py
python stationary.py
```

| Search | Positive a, r > 28 au and joint RMS < 0.30″ | Also held-out RMS < 0.50″ | Additional positions disagree by > 2″ within 12 hours | Within 90 days, including the first 12 hours | Remaining |
|---|---:|---:|---:|---:|---:|
| Two short | 746 | 86 | 80 | 83 | 3 |
| Three short | 552 | 16 | 15 | 15 | 1 |

The adaptive integrator was rerun on all 1,298 low joint RMS cases. For each association, check all other positions with the same station and temporary label. A conflicting position is a veto for this search. Some labels can be reused.

Every remaining association depends on station 645 photometry and astrometry from 1998–2003. At **all four** of those locations the independent PS1 DR2 mean catalog contains a persistent source. The [Legacy Surveys](https://www.legacysurvey.org/acknowledgment/) deep images show strong light at all four locations. The scripts score a fixed filter across available g, r, i and z images relative to 284 offset placements. The ranks include stars and galaxies. The column headed “other positions” counts placements at least as bright.

| Run and seed | Earliest label | PS1 detections | PS1 separation | Other positions | Largest RMS when omitting a whole year |
|---|---|---:|---:|---:|---:|
| pivot 310744 | s1a3a0 | 45 | 0.422″ | 1 | 29.13″ |
| pivot 2012667 | s3dd12 | 63 | 0.368″ | 1 | 38.75″ |
| pivot 133728 | s12fc4 | 44 | 0.243″ | 0 | 120.86″ |
| brief 285957 | s3f751 | 46 | 0.121″ | 0 | 10.01″ |

For all four the initial additional visit was in 2005 or 2006. Errors grow when omitting the endpoints instead, sometimes with very large nominal uncertainties. No additional ITF rows match within 5 arcsec of the fitted paths. Some nearby rows outside that window appear in the diagnostics. The MPC distant catalog screen gives no close identification. One Gaia query failed. A background source can coincide with a real moving object. However, these links have no reliable evidence for motion at station 645, reported magnitude spreads of 2.13–4.15 mag, and poor validation across the endpoints. We reject all four as discovery evidence.

### Additional visits between 36 and 216 seconds

After fetch.py and tracks.py, the following runs use separate native-row indices. cadence_probe.py gives the initial visit counts. The first search adds nights where the apparent motion was very weak and the second checks further short visits in crowded fields.

```sh
python cadence_probe.py
python ultra.py
python fast_visits.py
python check_seconds.py
python survivor_refs.py --seconds
```

* ultra.py adds 2,397 longer visits with motion significance at most 0.5 and 121 shorter visits outside station 705 to the 14,027 longer visits. It requires at least one new member and an H proxy below 6.1. Of 146,168,333 combinations, 2,059 survive the iterative orbit filter. Seven have support more than 140 days from every seed night. None has a supporting position within 1 arcsec or a joint fit below 0.30 arcsec.
* fast_visits.py takes one extra short visit and two longer visits. It includes 18,761 station 705 visits with rates below 8 arcsec/hour and 374 from other stations with higher rates allowed by the measurement error model. The H proxy limit is 5.8. Of 8,257,930,294 combinations, 29,541 pass the iterative filter. The remote search finds 520 positions for 335 seeds, with 22 seeds within 1 arcsec. Nine pass the joint residual, bound and radius gates, four also pass the held-out test and two of those miss other same-visit measurements by over 77 arcsec.
* The other two solutions rely on H370766 or H488852 from station T09. Deep DR10 images give strong signals at both old locations. There is also strong background structure at 12a05d, with negative filtered flux. On omitting the most discrepant year, the two solutions miss by 2.52 and 19.70 arcsec respectively. The formal prediction uncertainties are large. H214665 is shared between two incompatible fits, the one using H370766 and pivot 2012667.

## Displaced-sky calibration with 99 trials

Run after fetch.py and tracks.py. Each trial rotates each selected night by two arcminutes along an independent random tangent direction, keeping the original cadence, rates, magnitudes and station distribution. The result counts below are numbers of seeds. The last row instead counts distinct unordered pairs of labels and stations. For a new label use the closest seed in time as its partner.

```sh
python experiment.py --n 99
python experiment.py --report
python nearby_null.py
```

| Quantity | Archive | Control mean | Rank fraction |
|---|---:|---:|---:|
| Three-visit seeds | 1,770 | 1,745.38 | 0.21 |
| q > 25 au and inclination < 60° | 170 | 172.94 | 0.64 |
| H proxy < 5.6 | 500 | 513.65 | 0.84 |
| Rate loss < 3 | 8 | 9.25 | 0.81 |
| Additional matched epoch > 140 days away | 15 | 10.39 | 0.10 |
| Remote match within 1 arcsec | 0 | 0.46 | 1.00 |
| Match 0.55–30 days away | 106 | 7.48 | 0.01 |
| Near match sharing label and station | 88 | 0.23 | 0.01 |
| Near matches only to other labels | 18 | 7.25 | 0.02 |
| Distinct near pairs with different labels | 10 | 5.68 | 0.06 |

Rank fraction is one plus the number of equally high or higher control counts, divided by 100. Nine controls produced at least as many remote matches. The conspicuous excess at short gaps mostly reflects repeated observations under the same name. All 106 have a matching seed observatory. Several seeds share one pair of names, including the H430117 and H495294 pair. The pair count includes every different-label match even if the same seed also has a same-label match. These are exploratory, correlated diagnostics. The perturbations preserve local crowding only approximately. They do not measure a global discovery significance.

## Real-data controls using the two motivating discoveries

After fetch.py, run `python real_test.py`. This retrieves the [MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) for [2017 HT119](https://skydex.org/2017-ht119) and [2022 TW58](https://skydex.org/2022-tw58). The files change as observations arrive. We obtained 22 public optical measurements for each. The program prints the hashes of the input records.

These tests use each object in isolation. A common placeholder replaces its designation and the normal grouping by site and time reconstructs the visits. The triplet search uses measured directions, dates, angular rates, errors and brightness. No orbital elements are supplied. For each accepted triplet we predict **every** reported measurement more than 140 days from the three visits. The first comparison uses the same 5 arcsec two-body window as the archive search. The second fits the training positions with full gravity and checks the remaining dates. All positions passing the window then enter a joint fit.

| Object | Visits at rate significance > 2.8 | Visits at > 0.5 | Seeds at > 0.5 | Remote positions per seed | Prediction RMS | Joint RMS |
|---|---:|---:|---:|---:|---:|---:|
| 2017 HT119 | 1 | 4 | 2 | 6 | 0.233–0.276″ | 0.114–0.115″ |
| 2022 TW58 | 3 | 7 | 8 | 2 | 0.046–0.154″ | 0.031–0.080″ |

The stricter cut produces zero seeds for both discoveries. In the second case two of the three remaining visits are only two days apart. With the looser motion cut and H proxy ceiling of 6.5, all ten combinations predict all of their remote positions within the initial window and pass both RMS thresholds. Several combinations share the same measurements. These tests use positions from after the discoveries, including targeted recoveries. They cannot establish completeness on a mixed archive or show that the necessary observations were in the isolated tracklet file before discovery.

The OBS80 SHA-256 values were `a5dd8a4de068636304b87529700652fc49190009544542e13e52ad1e9195fd7c` and `59d84aaac7fe5e071a7877616c24a1296d40d689eadf68b60eeddc3d6c8bf829` respectively.

### Recovery against the full background

Run `python fetch.py && python mixed_control.py`. This makes a separate archive in `data/mixed-control` with the same public measurements injected into 8,809,470 optical records. A seeded generator assigns unrelated names to 14 and 13 visits, grouping rows within half a day at the same observatory. No original position at the same station fell within 2 seconds and 1 arcsec of an injection. After rebuilding tracklets we search at motion significance > 0.5 and H proxy < 6.5. The fitter has no access to the answer key. The last step decodes source line numbers for the three input visits and every matched remote position.

Of 4,282 trial orbits, 4,271 came from the unmodified sky, one mixed sources and ten came entirely from the controls. Forty-five had remote matches. Ten passed the bound, radial distance, prediction, joint residual and extra visit checks. All ten were pure controls, two for 2017 HT119 and eight for 2022 TW58. These are two recoveries. They demonstrate association in a crowded list given adequate astrometry, with no estimate of how often that astrometry exists. The detailed table is `data/mixed-control/mixed/decoded.csv`.

### Missed visits

Run `python attrition.py` after mixed_control.py. For the ten verified pure links, keep each entire visit or drop it. Refit all nonempty subsets of the remote observations by visit. Require a bound orbit with radius above 28 au, joint RMS below 0.30 arcsec and held-out RMS below 0.50 arcsec. Each visit has a separate label and the matched remote visits contain all their positions. The program checks these assumptions and reproduces the full reference residuals before enumerating the masks. There are 16,384 possible subsets of visits for 2017 HT119 and 8,192 for 2022 TW58. All 62 and 24 distinct seed and remote-subset fits passed. Worst held-out RMS values were 0.455 and 0.156 arcsec.

Here are the exact probabilities that at least one of the original verified links remains usable if every visit is independently lost with the specified probability. The last two columns require at least two remote visits.

| Chance of losing each visit | HT119 | TW58 | HT119 with two | TW58 with two |
|---:|---:|---:|---:|---:|
| 10% | 80.19% | 88.20% | 80.15% | 72.16% |
| 25% | 52.68% | 65.66% | 51.91% | 39.40% |
| 50% | 18.16% | 26.37% | 15.23% | 8.79% |

Losing either CFHT visit on 2013 April 8 or 2017 April 21 eliminates all HT119 seeds. Removing the 2026 January 1 Rubin visit does the same to TW58. Losing all of 2025 also defeats verification of both objects. HT119 loses its final training season and TW58 loses both independent test visits. Weather, field selection and targeted follow-up make actual losses highly correlated. This is a conditional sensitivity test of these links and excludes alternative search strategies.

## RL00js0 across the complete DECam selection

After footprints.py, run `python decam.py && python decam_measure.py && python background.py && python decam_tests.py`. Allow hours for the 16 public InstCal mosaics, one at a time. The server may take several minutes to send the first byte. Once a file passes its archive MD5 check, only the detector at the prediction is retained. If an exposure fails twice, repeat decam.py. Six positions were off silicon and 2021 July 27 was at pixel x ≈ 2044 on S2, inside the 25-pixel edge cut. The remaining nine exposures on eight nights cover 2017–21. All use the initial 17-position orbit frozen before any of the archival DECam or 2023 CFHT searches.

Each exposure gets an empirical PSF and local linear background subtraction. Compare the signed flux to 720 fixed tangent-plane offsets on a 2.5 arcsec grid, excluding radii below 5 arcsec. Scale by local median absolute deviation with the Gaussian conversion. Cap each exposure at ±4, sum, and standardize again over the comparison paths. These scores are descriptive. The same sky contributes to multiple exposures.

| Sample | Exposures | Score | Offsets as high |
|---|---:|---:|---:|
| All usable | 9 | 6.058 | 0 / 720 |
| Omit one night | 7 or 8 | 4.657–6.220 | 0 / 720 for each |
| Omit May 14 and June 8, 2019 | 6 | 4.033 | 0 / 720 |
| Quiet PS1 references | 7 | 5.370 | 0 / 720 |
| Quiet references and omit both nights | 4 | 3.123 | 0 / 720 |

For the quiet subset require absolute PS1 stack scores below 2.5 in g, r and i at the fixed prediction. This drops 2019 August 22 and 2021 September 18. It is a sensitivity check with the same offsets, without applying a quiet-sky selection to each control. An additional 100,000 draws of random offsets independently by night, preserving the within-night pairing, never reached the original sum. These reused local grids cannot give a survey-wide probability.

On 2019 June 8 the two centroids differ by (−0.123, +0.302) arcsec in east and north, with approximate random errors (0.231, 0.220). Expected motion is (−0.348, +0.008). The stationary and moving χ² values are 2.17 and 2.74. This pair alone cannot establish motion. The aggregate supports the association, with some exposures already measured above using Legacy Surveys products. Count each underlying exposure once. No new points from this test were added to the 19-position orbit.

## Extra measurements within 140 days of a seed

Run after fetch.py and tracks.py. The first two commands can reuse earlier pivot seed files made from the same archive. The 4D tree and cube search use independent indexes with the same underlying trajectory approximation.

```sh
python pivot.py
python all_fourth.py pivot
python pivot.py --verify
python wide_refs.py
python wide_follow.py
```

The 165,000 selected low-loss solutions with q > 25 au, inclination < 80° and radius ≥ 35 au produced 1,256 position matches more than 140 days away, identical to the all-seed cube search. The largest separation difference was below 0.000000001 arcsec. A further test used measurements 0.55–140 days from the nearest of the three seed visits. These often fall in an existing season. Of 13,304 orbits with a match, 730 have a match within 1 arcsec. Full gravity fitting retains 388 bound with radius above 28 au and joint RMS below 0.30 arcsec. Of 91 also predicting the extra observations within 0.50 arcsec RMS, 70 contradict other same-visit positions by over 2 arcsec.

The 21 remaining hypotheses all use station T09. One label, H488841, occurs in eight solutions. At the 21 distinct T09 labels the Legacy Surveys fixed source scores range from 4.88 to 334.90, indicating substantial background light. We separately tested the two most interesting links at previously unused Pan-STARRS epochs. For each we requested 48 images, preferring distinct dates and r or i.

| Wide seed | Selection | Usable at prediction | Fixed score | Best score within ±3 formal standard deviations | Control paths as high after optimization |
|---|---|---:|---:|---:|---:|
| 160786 | Brightest H proxy, 2.63 | 29 | 1.05 | 1.77 | 140 / 428 |
| 102448 | Best held-out RMS, 0.143″ | 28 | −0.35 | 1.81 | 202 / 428 |

Neither test confirms the association. In particular the attractive brightness of 160786 depends on the large inferred distance and the assumption that the measured light belongs to a moving object. Its closest other-label Subaru detections disagree with the path by up to 1.42 arcsec.

## Colour and diameter of the leading object

Run `python photometry.py && python colors.py` after the complete DECam and background measurements. This fits an effective PS1 stellar colour to the fluxes. It does not assume that g−r is 0.7. For all nine DECam frames, force the PSF at the **18-position solution excluding all DECam astrometry**, with no per-frame recentering. Use the larger of pixel noise and robust scatter over local offsets. Derive a zero point and colour slope separately from 47–128 PS1 stars per exposure. At each trial colour, solve for a single positive flux scale after accounting for distance and phase. Include the seven CFHT fluxes as a second test. Use the approximate stellar V conversion cited above.

| Data at phase slope 0.14 mag/degree | Effective g−r | H in V | χ² / degrees of freedom | Maximum albedo for 400 km |
|---|---:|---:|---:|---:|
| DECam only | 0.602 | 5.661 | 7.79 / 7 | 0.0601 |
| DECam g and i only | 0.647 | 5.630 | 7.12 / 5 | 0.0618 |
| DECam and CFHT | 0.628 | 5.593 | 24.41 / 14 | 0.0639 |
| Quiet DECam and CFHT | 0.633 | 5.592 | 23.50 / 12 | 0.0640 |

The combined fit has more scatter than expected. Its formal Δχ² = 1 profile gives g−r from 0.507 to 0.757 and H in V from 5.534 to 5.657. Treating a 0.20 mag shift per night as a shared error, linearized at H in r of 5.30, moves the H in V profile to 5.535–5.770. Leaving each night out in turn gives best fits 5.547–5.644. These ranges omit unknown spectral deviations, rotation within nights and possible blends. A stellar colour proxy inferred from non-simultaneous observations cannot determine surface composition.

For the combined central estimate the reflected-light relation gives 452 km at geometric albedo 0.05, 413 km at 0.06, 358 km at 0.08, 292 km at 0.12 and 245 km at 0.17. [Lacerda et al. 2014](https://arxiv.org/abs/1406.1420) find a dark group near 0.05 among objects beyond Neptune, while their small detached sample has a much higher median of 0.17. We have no basis for assigning this particular body to the dark group. A thermal size or a stellar occultation would be more informative than selecting a favourable albedo.

## Direct tests of the six apparently viable remote links

After both short-visit searches and fast_visits.py, run these steps.

```sh
python survivor_ps1.py
python survivor_ps1.py --seconds
python survivor_ps1.py --holdout
python alternate.py
python check_seconds.py
```

We requested 48 Pan-STARRS warp cutouts per orbit. The motion search steps from −3 to +3 formal standard deviations along a single covariance direction, in 0.025 increments. A score is relative to 428 displaced trajectories, each optimized over the same range. Many visits have masks or insufficient pixels.

| Search and seed | Usable at prediction | Fixed score | Highest score | Controls at least as high after search |
|---|---:|---:|---:|---:|
| pivot 310744 | 31 | 1.00 | 1.78 | 131 |
| pivot 2012667 | 34 | −0.75 | 3.80 | 0 |
| pivot 133728 | 29 | 0.55 | 1.54 | 177 |
| brief 285957 | 30 | 0.40 | 2.05 | 81 |
| seconds 9558 | 26 | 0.33 | 1.31 | 149 |
| seconds 23494 | 25 | 0.66 | 1.30 | 158 |

Only 2012667 gave an interesting displaced maximum. The best path was +2.55 formal standard deviations. The first sample already spanned all available dates, so the next check uses 60 different exposures with overlapping nights. Among 33 usable exposures at that displaced position the score fell to 1.11 with 53 controls as high. Allowing an additional ±0.20 increased the score to 1.37 with 66 controls as high. The first maximum was selected from a search across multiple candidates and shifts. We find no confirmation.

For 9558, eight measurements under six labels fall within 0.55 arcsec of the H488852 location during 2.54 hours. Their scatter around a common position is 0.148 arcsec RMS. The candidate predicts motion of 2.70 arcsec. Even after fitting a constant displacement, its residual RMS is 0.997 arcsec. Finding those measurements by angular proximity favours a stationary interpretation, but the consistency across labels and brightness warrants rejecting the link. For 23494, 40 distinct DECam comparison frames at H370766 in 2013–20 have positive median scores in g, r, i and z of 2.42, 2.80, 2.80 and 2.31. The extra cutout requests at H488852 and H214665 returned server errors. Astrometric compatibility alone cannot establish that these detections belong to a single moving source.

Of eight additional JPL field queries, H488852 and H214665 returned no matching records. The other six timed out. There is no complete identification check for these links.

## A possible size measurement from a future stellar occultation

After `python prediction.py --download`, run `python appulses.py && python priority_star.py`. This writes appulses.csv and priority_star.csv. It does not require downloading the other 15 DECam mosaics. The program uses the 19-position fit with shared errors, including the 2019 and 2023 archival positions.

We queried [Gaia DR3](https://gea.esac.esa.int/archive/) in boxes around the March through September paths for 2027–29. Require G brighter than 19.5, RUWE below 1.4 and reported proper motions. Move each star from its reference epoch using proper motion and parallax. Sample the geocentric object direction every three hours, refine candidate minima and recheck with direct integrations. The 5,027, 8,153 and 8,090 field entries respectively include possible overlaps. We find 79 approaches within 1.5 arcsec, of which ten enter the nominal angular radius of Earth plus a hypothetical 200 km body radius. These counts depend on the chosen magnitude, quality and date limits.

The brightest of these ten stars is **Gaia DR3 4326202879457028352**, G = 15.87. On **2027 April 21 at approximately 08:49 UTC** the nominal geocentric separation reaches 0.0305 arcsec. The projected Earth radius is 0.1381 arcsec. The relative speed is 19.14 km/s, so a central crossing of a 400 km body would last about 21 seconds for a stationary observer in the projection plane. The Sun is about 139° away.

| Orbit assumption | Geocentric closest approach UTC | Signed cross-track offset | Formal cross-track error |
|---|---|---:|---:|
| 19 positions, 0.08″ common error per season | 08:49:12 | −0.0305″ | 0.1090″ |
| Independent errors | 08:49:27 | +0.0008″ | 0.0700″ |
| 0.15″ common error per season | 08:49:23 | −0.0428″ | 0.1622″ |
| Exclude DECam | 08:48:45 | −0.0411″ | 0.1269″ |
| Original 17 positions | 08:44:54 | −0.1216″ | 0.2062″ |
| Exclude 2026 | 08:53:39 | +0.0348″ | 0.1526″ |

The dense direct one-minute grid and a local line fit recover the nominal time within one second of the spline search. All nine tested fits, including each single-season omission, place the nominal line inside the projected Earth. Those fits share observations. The formal uncertainty is about **5,030 km** across the path and **9.5 minutes** along it. The star errors are approximated without their correlations. We neglect perspective acceleration and use the currently available leap-second table. ERFA flags 2029 dates as extrapolated. There is no guaranteed event or reliable ground track. Obtain new astrometry relative to Gaia, update the orbit, and calculate site-specific circumstances before planning a campaign. Multiple observed chords could constrain diameter without choosing an albedo.

## All 2,716,289 seeds at nearby dates

After fetch.py and tracks.py, run the following commands. The optional 4D tree comparison uses the files from pivot.py without the seeds-only option. These commands reuse completed seed batches, so keep every step on the same snapshot. The C++17 spatial search shares a read-only index across threads. The fit stage separates whole orbits into processes and retains their original indices. On a machine with less memory use fewer jobs. These commands use symbolic links inside the generated data directory.

```sh
python pivot.py
python pivot.py --brief
python near_epoch.py brief --stage scan --jobs 2
python parallel_fit.py near_brief --jobs 2
python near_epoch.py pivot --stage scan --jobs 4
python parallel_fit.py near_pivot --jobs 4
python season_veto.py
```

Look for extra positions within 5 arcsec of each trajectory and between 0.55 and 140 days from the nearest input visit. All matching positions enter together. There is no cut on the minimum separation before the rapid fit. We reran the best solutions with the adaptive integrator. These inputs include the earlier 165,000-orbit subset. The two independent spatial indexes agree on all 26,733 close-date matches in that subset to 0.000000002 arcsec. The serial and two-process fits for the three-short case give identical residuals on the 32 shortlisted hypotheses.

| Quantity | Two short visits | Three short visits |
|---|---:|---:|
| Seed orbits | 2,312,643 | 403,646 |
| Additional positions | 190,275 | 10,197 |
| Orbits with a match | 101,667 | 5,283 |
| At least one within 1 arcsec | 5,407 | 292 |
| Initial fits | 101,666 | 5,283 |
| Joint fits | 101,665 | 5,283 |
| Positive a, r > 28 au and joint RMS < 0.30″ | 1,749 | 88 |
| Held-out RMS also < 0.50″ | 527 | 32 |
| Contradictory same-label positions within 90 days | 371 | 2 |
| Remaining hypotheses | 156 | 30 |
| Distinct sets of positions | 154 | 29 |

These are proposed associations within a filtered sample. A short-gap prediction can look accurate even if an entire season of positions belongs to another source. For the last step, sort the measurements and split seasons at gaps greater than 140 days. Require three seasons and four remaining positions to attempt each omitted-season fit. Initialize from the original triplet, fit only the remaining observations and score all missing positions. Selection and initialization already used the observations, making this a consistency test.

All 186 cases have three seasons and all 558 refits completed. Just seven individual omissions gave RMS below 0.50 arcsec. **No hypothesis predicted every omitted season within 1 arcsec.** Even the best worst-season RMS was 77.17 arcsec for the two-short sample and 234.93 arcsec for the three-short sample. Formal major axes often run to thousands of arcseconds after discarding an endpoint. The reduced orbits are very poorly constrained. The test leaves these associations unverified. Some real objects could also fail it.

### How reliable is an omitted-season test?

Run `python control_seasons.py` after mixed_control.py. First use only each relabelled control triplet. Then add every remote observation matched to that triplet and repeat. The second run uses only the subset actually linked by the pipeline.

| Object | Three-visit fits, range of worst-season RMS | Seasons after extension | Extended fits, range of worst-season RMS |
|---|---:|---:|---:|
| 2017 HT119 | 555.4–892.6″ | 7 | 0.245–0.324″ |
| 2022 TW58 | 53.6–3476.5″ | 4 | 1.400–3.631″ |

All ten real control triplets fail the one-arcsecond test somewhere. Adding the matched observations greatly improves predictions, and all omitted-season fits then have positive semimajor axis and radius above 28 au. Yet even the extended TW58 solutions miss at least one season by over 1 arcsec. Two seasons left after an omission can be insufficient to constrain range and range rate. Never use a large absolute miss as the sole reason to reject a sparse candidate. Look for additional seasons and compare the miss with realistic uncertainty.

## Export the solution and check correlated residuals

Run `python export_solution.py` after prediction.py. For a fresh reduction of the main orbit, the short route is fetch.py, recover.py, validate.py, footprints.py, forced.py, prediction.py --download and export_solution.py. The script checks state and covariance against updated.npz. It generates these files in the data directory.

* rl00js0-positions.csv includes UTC MJD, observatory code, measured ICRS coordinates in degrees, their provenance, uncertainty assumptions and observed minus calculated tangent-plane components in arcseconds.
* rl00js0-orbit.json contains the barycentric Cartesian state, epoch, units and 6 × 6 covariance.
* rl00js0-omitted.csv and rl00js0-omitted-YEAR.npy contain the held-year scores and predictive covariance matrices in square arcseconds. Axes alternate east and north in the positions table order within each year.

For each year, refit all other positions. Add the full propagated covariance across omitted times to the measurement covariance with 0.08 arcsec common error. Solve against its Cholesky factor before summing squared residuals. The 2016, 2019, 2023, 2025 and 2026 quadratic scores are respectively 2.029, 0.053, 0.164, 18.076 and 1.320 on 8, 2, 2, 22 and 4 coordinates. The largest individual radial miss is 0.488 arcsec in 2025. Overlapping training sets make the five tests dependent. Treat the scores as conditional on the adopted astrometric error model and the original selection.

## Image follow-up of the close-date links

After the full near-date scans, run the commands below. Station 705 supplies most of the short visits. First check the other stations against deep Legacy Surveys images, using each group of measurements at its mean direction. For the 156 two-short solutions, prioritize q > 25 au and inclination < 80°, or H proxy < 3. The latter includes some very eccentric and retrograde solutions. Reused positions allow one cutout to test several links.

```sh
python near_sources.py near_brief
python near_sources.py near_pivot --priority
python near_follow.py
python near_follow.py --retro
python near_follow.py --retro --decam
python retro_background.py
python quiet_field.py
python quiet_field.py --second
```

* Of the 30 three-short solutions, 28 have at least one non-705 field with a positive score above four. The remaining Subaru fields are H478985 (−0.39) and H207624 (−45.43). The latter has severe background structure.
* The 42 distinct priority fields in the two-short sample cover 93 of 156 associations, including 42 with the perihelion and inclination cut. For 91 of 93 at least one field scored above four. The exceptions are H319125 and P21WAdl. At the other positions used by the H319125 solution the scores are −0.94, +0.51 and +6.64. This last value is for 13ffe1, the additional observation invoked to support the link. Deep images can include light from an input exposure. These are contamination checks.
* The two prograde three-short solutions tested first had the largest perihelion and the best short-gap prediction among prograde solutions with q > 30 au. The next two are the retrograde cases with weak or negative fixed reference flux. For each, as well as the H319125 solution, we requested 48 PS1 images. The smaller P21WAdl follow-up requests 14.

| Sample and seed | Usable PS1 exposures at prediction | Fixed score | Best score | Optimized controls as high out of 428 |
|---|---:|---:|---:|---:|
| Three short 304357 | 29 | 0.32 | 1.78 | 122 |
| Three short 64632 | 30 | −2.59 | 2.00 | 231 |
| Three short 257140 | 27 | 1.39 | 1.60 | 76 |
| Three short 290428 | 33 | 0.10 | 1.90 | 114 |
| Two short 1933576 | 31 | −0.25 | 0.87 | 374 |
| Two short 1747828 | 10 | −2.62 | 2.33 | 47 |

For retrograde seeds 257140 and 290428 we also tried 12 Legacy Surveys single-image requests each. Twelve of the 24 returned server errors. Usable measurements were available in six DECam exposures for the former and three for the latter. No measurement of 257140 exceeded 1.67 robust scatter units. One striking r-band score of 7.22 for 290428 in DECam exposure 369833 on S5 had only 3 of 747 nearby scores as high. Testing the same celestial position more than two days away reveals persistent light. Median fixed scores for 47 comparison exposures in g, r, i and z are 3.24, 5.56, 5.59 and 4.09. The other two moving-path scores were 0.79 and 1.32. This provides no reliable motion confirmation. All image searches have finite depth and selected coverage.

## Follow-up with single-position visits

The same contributor continued after the initial 36 reports. This is a new search using existing code, without an independent replication claim. Run `python fetch.py && python tracks.py && python lone.py`. The optional `python lone.py --short` searches a disjoint additional set.

Group the original optical rows by station, label and gaps over half a day. Of 3,533 groups containing one position, 2,413 have a supported station, magnitude between 0 and 30 and MJD between 48000 and 61500, excluding 333 and C51. Give them no velocity weight. Their directions can constrain distances in three-visit combinations. Pair them with each other and with measured longer visits including low-motion-significance cases. Require at least one singleton. Use an H proxy below 6.6. Search all other measured positions in the archive around the predicted fourth epoch.

The 16,419 longer visits plus these singletons generated 848,279,021 combinations after pair filtering. Of 60,920 resulting seeds, 50,088 have one singleton, 9,822 have two and 1,010 have three. There is very little independent information in a fit to just three directions.

| Support gap from closest seed visit | Orbits within 5″ | Within 1″ | Low joint RMS, bound and r > 28 au | Also prediction RMS < 0.5″ | Still consistent within 90 days |
|---|---:|---:|---:|---:|---:|
| Over 140 days | 201 | 5 | 2 | 0 | 0 |
| 0.55 to 140 days | 3,402 | 118 | 46 | 22 | 0 |

All 22 nearby apparent links conflict with other positions under the same station and label within 90 days. Twelve conflict within half a day. Even the smallest maximum discrepancy among those 22 is 41.9 arcsec. Label reuse limits the significance of this veto. No new orbit is established here.

## Blind two-night search in MegaCam images

The following search starts with the images and observing cadence. It needs no orbit or asteroid list as input. From the activated environment run

```sh
python field_download.py north21
python blind_catalog.py north21
python blind_tracks.py north21
```

The first command requests public processed MegaPrime cutouts from [CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/), logs a SHA-256 per file and downloads the station table and DE440s if absent. A transient archive failure can be retried by running it again. Allow about 1.2 GB for north21 including the peak lists. The selected fields in field_download.py have multiple nights with three exposures each and additional check nights in the earlier CADC footprint query. Each image uses the UTC exposure midpoint, a local quadratic adjustment to [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3) per usable detector, and an approximate Gaia G zero point. The sky boxes returned for a circle can include their corners. Partial detectors often have too few reference stars. The registered area varies by exposure.

For north21 at 241.345°, −5.465° we measured 225,725 peaks in 494,332,527 pixels on 112 usable detector regions of ten 320-second exposures from 21AC13. This includes 7,960 reference-star matches, counting repeats. The median of the larger of the two per-axis robust scatters on a detector was 0.032 arcsec. This measures internal calibration consistency. It excludes absolute systematics and errors on faint centroids.

Use only the two three-exposure visits to propose paths. Veto sources within 0.45 arcsec of any peak from the other visit, apply width and signal cuts and pair endpoints at 0.25–8 arcsec/hour. Test the apparent rate against the projected observatory motion and a loose escape-speed envelope. Require a middle peak within 0.42 arcsec and fit a weighted straight line to the three positions. Then use the independent nightly rates to propose two-night fits with the short-arc range profiler. The extra nights do not enter any of these cuts.

For the first six exposures, 136,520 peaks became 14,546 compact transients. We considered 12,444 endpoint pairs, of which 1,076 passed the projected velocity test. Thirteen had a middle peak. Two triples on the first night and five on the second passed the line and magnitude cuts. No pair linked across the five-day gap. In particular, passing a permissive rate cut does not establish a bound orbit. Faint sources, close star crossings, edge losses and poorly sampled motion can all fail this test.

## Digital tracking, reversed motion and injected sources

After field_download.py and blind_catalog.py, run

```sh
python shift_map.py north21
python shift_search.py north21
python shift_check.py north21
python shift_inject.py north21
```

No source position or orbit is supplied to the search. The last command is a separate sensitivity test. Repeat with west14 or east14 for the other two areas. The maps take about 65–72 MB per exposure. The C++ search library is built on demand. Keep maps for just one field at a time on a small disk. The score maps can always be regenerated from the cutouts.

* The image response is a difference of two Gaussians with widths equal to 1 and 3.8 times the fitted stellar width. Normalize by the robust scatter, mask defective regions and interpolate onto a 0.24 arcsec grid. The code checks inverse coordinate interpolation against direct evaluations.
* Seed endpoints are peaks above 3.5 scale units in any one exposure on each of two nights. A static template from the other visit is used to remove fixed objects. Search rate and direction relative to the projected velocity of the telescope. Include sub-night changes in observatory position. Sample all six images on a trial path. Require five available samples, four above two, a minimum sum on each visit and a clipped sum divided by the square root of the sample count of at least nine. These are ranking scores. They have **no Gaussian significance interpretation**.
* Group near-identical paths, screen distances via the minimum speed connecting the endpoint directions, then require a compact peak in the aligned samples on each night. Reverse the motion and observer curvature as an artifact control. This control can be asymmetric in real data.
* Only after these cuts, try 11 inverse ranges in the permitted interval and evaluate additional exposures. This is a search over correlated trials. The check criterion for north21 is a score above two on at least two of the four extra nights at the best combined score. The output also gives the median over range. For the two 2014 fields the extra exposures belong to just one additional night.

For north21, 618,912,055 endpoint combinations gave 42,110,447 inside the rate envelope, 6,198 over the score cut and 4,970 distinct trials. Of these 3,250 passed the distance check and 704 passed the shape, signal and flux tests. The corresponding reversed counts were 9,902 distinct, 6,490 with admissible distance and 1,502 after shape cuts. Many paths lie along narrow bands of declination. No forward trial had two check nights above two. One reversed track did. Detector artifacts and missing coverage dominate the raw counts. This is a negative result for this selection.

### Sensitivity on the same sky

In memory, plant 1,200 artificial movers in the detector images **before** spatial filtering and registration. Use the same astrometric calibration. Simulate circular prograde motion with inclination directions up to 50° from the local ecliptic tangent, including observer parallax and light time. Draw starting points uniformly conditional on all positions falling inside the square. No exclusions for chips, masks or stars. The sources are noise-free Gaussian additions with the measured width and an approximate G-like zero point for each detector. The experiment omits trailing, color terms, variability, additional photon noise and non-Gaussian wings. It measures sensitivity to these specific implants only. A recovery must agree within 0.60 arcsec at both endpoints.

| G proxy | Planted | Recovered after checks | Clear subset | Recovered in clear subset |
|---:|---:|---:|---:|---:|
| 22.5 | 200 | 101 | 99 | 74 |
| 23.5 | 200 | 105 | 98 | 82 |
| 24.0 | 200 | 89 | 101 | 77 |
| 24.5 | 200 | 105 | 109 | 92 |
| 25.0 | 200 | 98 | 115 | 87 |
| 25.5 | 200 | 9 | 100 | 8 |

Here clear means valid original samples within 2.5 scale units of zero on all six training images. Across the entire footprint 568 of 1,200 matched an initial trial, 512 passed shape tests and 507 passed the check. The final counts at 40, 65, 100, 160 and 260 au were 105, 93, 107, 102 and 100 respectively out of 240 each. Distances and apparent magnitudes were varied independently. These artificial objects are unrelated to any candidate discovery.

## Extending the orbit search to 140–2,000 au

After installing requirements run

```sh
python fetch.py
python tracks.py
python far_control.py
python far.py
```

The control can run independently after fetch.py. The archive search has resumable stages `--stage prepare`, `--stage seed`, `--stage follow`. Reuse batches only with identical inputs. It includes single positions and visits from 0.01 to 15 hours, including very uncertain rates above 8 arcsec/hour if they pass the endpoint and motion screens. The initial reflex envelope extends from 110 to 2,050 au. A total of 244,241 visits from 249 stations enter pair screening, including 2,413 singletons and 182,115 multi-position visits lasting at most 0.06 hours. Station 705 alone contributes 225,991. Unknown sites and codes 333 and C51 are excluded.

The adaptive pair screen allows intervals of 110–11,000 days on either side of a middle visit and limits magnitude differences to 1.75. The C++ prefilter uses the projected differences in angular displacements and observer positions per time. A weak radial-speed prior stabilizes poorly conditioned solutions in far.py. For every range update we eliminate the range algebraically, estimate radial velocity from the orthogonal residual and restore the range. We use a scale of circular speed divided by the square root of three and an approximate 0.22 arcsec position error. Six iterations update two-body motion and differential light time. Require negative energy, range 140–2,000 au, normalized rate residual below 3.3 for each measured rate and endpoint disagreement under 1.3 arcsec. Single positions carry zero velocity weight. Counts overlap earlier results below about 440 au. This selection includes physically implausibly bright cases to test the method at very small apparent rates.

### Synthetic orbit control for the distance search

Simulate 6,000 separate orbits with 160–4,200 days on each side of the middle visit, and one withheld direction 150–540 days beyond the last visit. Draw sky directions, seven observing sites and prograde tangents, transverse speeds 0.55–1.18 and radial speeds −0.65 to 0.65 in units of local circular speed. Add independent position and angular-rate noise corresponding to 0.06, 0.16 or 0.30 arcsec errors, assuming a one-hour baseline. Use the same selection algorithm on the true triples. Compare the fourth-visit extrapolation with noiseless synthetic truth. This is a local test of the seed generator under its own two-body model. It assumes visits already exist and does not measure confusion, detectability or completeness on real data.

| Radius (au) | Input | Pass seed tests | Predict within 5″ | Median error of seeds |
|---:|---:|---:|---:|---:|
| 150 | 1,000 | 981 | 909 | 0.490″ |
| 225 | 1,000 | 989 | 924 | 0.510″ |
| 350 | 1,000 | 982 | 947 | 0.470″ |
| 550 | 1,000 | 978 | 966 | 0.411″ |
| 900 | 1,000 | 983 | 975 | 0.308″ |
| 1,600 | 1,000 | 991 | 985 | 0.255″ |

All pairs passed. Of 5,904 retained triples, 5,706 predicted the fourth direction within 5 arcsec. The median errors among retained cases at increasing noise were 0.169, 0.383 and 0.710 arcsec.

## A real recovery and a stationary coincidence

After installing the dependencies run

```sh
python fetch.py
python field_download.py west14 east14
python blind_catalog.py west14 east14
python blind_tracks.py west14 east14
python blind_recovery.py --outside
```

The 2014 exposures are public CFHT MegaPrime images from program 14AP05. West14 has 107,051 peaks from 83 calibrated detector regions on seven images. East14 has 122,912 peaks from 96 regions on eight. The earlier search for three separate peaks yields two west14 tracks and four east14 tracks, with no link joining the two three-exposure nights in either original box.

The most significant east14 triple had a minimum signal-to-noise ratio of 87.1, a mean G proxy of 21.08 and motion of −3.126 and +0.945 arcsec per hour east and north. Its 3.43-hour span determines motion much better than distance. A single bound fit from the broad profile (approximately 34–53 au) predicts the two earlier check positions to 0.086 and 0.102 arcsec. The predicted path for the other triple is **outside** the original box. The optional `--outside` step downloads three additional cutouts at positions predicted from the single night. We had already checked the identity and seen the published observations when we obtained these cutouts. These are a follow-up test of the fixed algorithm.

| Exposure | Midpoint UTC MJD | RA (deg) | Dec (deg) | Error from one-night prediction |
|---:|---:|---:|---:|---:|
| 1705890 | 56783.407751 | 238.397005 | −11.980047 | training |
| 1705905 | 56783.474621 | 238.395579 | −11.979628 | training |
| 1705920 | 56783.550676 | 238.393960 | −11.979148 | training |
| 1705709 | 56782.466376 | 238.416608 | −11.985997 | 0.086″ |
| 1705710 | 56782.470960 | 238.416518 | −11.985961 | 0.102″ |
| 1704845 | 56777.413114 | 238.519945 | −12.018386 | 0.875″ |
| 1704858 | 56777.464433 | 238.518901 | −12.018053 | 0.885″ |
| 1704871 | 56777.516174 | 238.517840 | −12.017719 | 0.872″ |

The [Minor Planet Center](https://minorplanetcenter.net/db_search/show_object?object_id=444745) identifies this source as **(444745) 2007 JF43**. Propagating the catalog orbit with planetary perturbations gives offsets of 0.017–0.055 arcsec. All eight epochs match published station 568 observations to within half a second. The independent image centroids agree with those published positions at 0.071 arcsec radial RMS. This validates an actual recovery of a known object. It is excluded from discovery claims.

The west14 triple near 232.636°, −12.345° also admits a bound solution. Both endpoint locations 3.66 arcsec apart have peaks within 0.35 arcsec in every training exposure and again on the check night. This explains the apparent movement as a switch between stationary sources. Missing pixels at these positions in the other three-exposure visit disabled the original static veto.

## Testing actual movement within each visit

Run shift_map.py, shift_search.py and shift_check.py on each field, then run

```sh
python shift_motion.py north21 west14 east14
python shift_inject.py north21 west14 east14
```

For each night, compare the score at each endpoint with the opposite endpoint on the same image. Require a mean gain above 1.25 units per night, with neither difference below −0.25. On extra images require a peak with a declining profile at a 0.72 arcsec radius. Require at least two passing images if available. Both extra images in east14 are from a single night. These cuts were developed after viewing north21 and west14 and can suppress very slow motion. The simulation gives one indication of sensitivity.

| Field and direction | Distinct trials | Profile passes | Motion passes | Extra-image shape passes among profile passes | Pass both |
|---|---:|---:|---:|---:|---:|
| north21 forward | 4,970 | 704 | 26 | 0 | 0 |
| north21 reversed | 9,902 | 1,502 | 41 | 0 | 0 |
| west14 forward | 35,843 | 2,035 | 22 | 6 | 0 |
| west14 reversed | 26,477 | 2,226 | 27 | 5 | 0 |
| east14 forward | 43,889 | 711 | 11 | 0 | 0 |
| east14 reversed | 19,054 | 138 | 15 | 0 | 0 |

Across the three original fields, the stricter criteria recover 478, 274 and 303 distinct simulated sources respectively out of 1,200 in each field. In west14 and east14 there were no recoveries of the simulated sources at G proxy 25 or 25.5. The stricter test applies only within the common map. It cannot recover the known east14 object across the full six days because its first three positions lie outside the map.

## Linking single Rubin alerts to isolated archival visits

This test uses the [Fink Rubin cone service](https://doc.lsst.fink-broker.org/services/api/conesearch/). For a reproducible pilot, use the following commands in the activated environment. The live service and the daily MPC file can change.

```sh
python fetch.py
python tracks.py
python fink_archive.py --stop 1
python fink_search.py
python fink_orbits.py
python fink_pairs.py
python fink_follow.py
python fink_audit.py
```

The files use one directory per cone under data/fink. Field zero is a **positive control** at 248.9°, −14.63° selected because the earlier work identified two alerts there. The search receives no source identifiers. The code retains positive alerts with no assigned Solar System identifier, matching object and detection IDs, only the discovery epoch returned, S/N greater than 4.9 and 17–25.7 mag. We convert TAI to UTC, use the [Fink flux convention](https://doc.lsst.fink-broker.org/) and apply approximate band offsets to prioritize trials. This is a sparse subset of alerts. An empty response does not establish absence of objects or exposures.

One route projects each direction onto a common plane, constrains possible distance by escape speed, and looks for a third alert on the allowed intermediate locus with padding for radial motion. Fit the resulting triples without requiring a known identity. In the control, 8,062 returned entries yielded 3,294 selected reports on eleven UTC dates. The endpoint filter reduced 3,503,196 combinations to 32,224. Among 28 candidate triples just two passed the range, residual and brightness tests. Both had H proxies above seven. Neither predicted an additional report within 2.5 arcsec. The two RL00js0 alerts pass the selection but cannot form a triple by themselves.

The second route accepts pairs separated by 0.55–70 days. Require similar magnitudes, a displacement above 1.5 arcsec and a sufficient range to permit an H proxy below 7.25. Use the two alerts together with a visit at least 140 days earlier from the 54,198-visit isolated-file sample of lone.py. Use the first alert as the central sightline for the three-direction orbit solver. For the full-file search prioritize H below 6.15 or an older visit with three or more observations away from station 705. Also require rate loss below nine and endpoint residual below two arcsec. The fourth-epoch code now has a `both` mode that scans all gaps above 0.55 days in one pass.

The control yields 18,167 alert pairs, 22,316,067 combinations after pair gates, 124,295 tentative orbits and 44,244 selected for prediction. Of these 324 have an additional isolated-file position within five arcsec. Refit the input measurements and require an added row within 0.60 arcsec. Refit only the close additional measurements, require a bound solution and joint RMS below 0.30 arcsec, then restore all other records sharing station and label within 90 days. The restoration is essential because selecting a single detection from a fast moving track can create a convincing false match.

Twelve cases pass the initial joint fit, nine conflict with restored positions by over two arcsec. The other three all recover the **same** previously suggested RL00js0 association. The three seeds predict held measurements to 0.274–0.373 arcsec RMS. An adaptive gravitational refit on the restored thirteen positions gives 0.156 arcsec RMS and q = 59.24 au. The result identifies the two alerts 170507921720868918 and 170525486288470420 among thousands of reports. The three solutions share data and the control field was selected in advance. This tests the algorithm, with no claim of independent discovery.

## Including a single position and a short visit

After fetch.py and tracks.py, run the following. The first step includes the search for extra observations, rapid fit and adaptive integration. The last step samples Pan-STARRS paths for the two long-gap survivors. The indexed visits and seed numbers refer to the 2026-12-13 MPC file. A changed live archive can give different associations.

```sh
python lone.py --short
python lone_check.py lone_short near_lone_short --stage season
python lone_check.py lone_short near_lone_short --stage references
python lone_check.py lone_short --stage stack
```

The 54,198 eligible visits include 2,413 with one position and 35,366 lasting over 0.06 and at most 0.12 hours. Each trial must include both kinds. The H proxy limit is 5.95. There were 13,246,169,227 combinations after pair gates and 2,199,736 tentative orbits. The numbers below count seeds. The same underlying observations can contribute to multiple seeds.

| Extra observation gap | Seeds with a position within 5″ | Within 1″ | Passed prediction and joint fit | Conflict within 12 hours | Conflict within 90 days | Survive |
|---|---:|---:|---:|---:|---:|---:|
| More than 140 days | 14,595 | 758 | 100 | 90 | 98 | 2 |
| 0.55–140 days | 77,298 | 2,091 | 255 | 30 | 179 | 76 |

Require a bound fit beyond 28 au, prediction RMS below 0.50 arcsec, joint RMS below 0.30 arcsec and no conflicting same-label same-station observation above two arcsec. Reused labels can cause false vetoes. The largest discrepancy between the fast and adaptive solver's prediction RMS on the two shortlists was below 0.000002 arcsec. The 76 short-gap survivors represent 70 distinct observation sets. Removing one season at a time, 25 of the 76 yielded all three refits. None predicted all three within one arcsec. The best worst-case RMS among those 25 was 443.8 arcsec, with large uncertainties.

### Long-gap image checks

The long-gap survivors use seven positions in four seasons apiece. Both have a station 645 visit with a bright persistent source in the Legacy Surveys stack. Robust local scores are 105.5 and 141.1, both greater than all 284 comparison positions. The station V00 reference for 680163 was unavailable. The X05 reference for 1045875 had a score of −0.85. These checks suggest contamination and do not assign an identity to any one exposure.

| Seed | Nominal q (au) | Inclination | H proxy | Worst omitted season | Usable PS1 at fixed path | Fixed score | Controls at least as high, fixed | Best score | Controls at least as high, optimized |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 680163 | 45.90 | 46.70° | 5.55 | 16.77″ | 47 | 0.414 | 134/428 | 1.598 | 136/428 |
| 1045875 | 67.23 | 159.97° | 3.61 | 160.29″ | 38 | −0.571 | 305/428 | 1.387 | 273/428 |

The optimized statistic uses the largest covariance mode from −3 to +3 standard deviations including the same optimization on the controls. Of 60 requested frames per seed, 52 and 51 respectively contributed somewhere in the search. Neither path is supported. A missed signal alone cannot exclude a faint object or a biased prediction.

## Blind four-night tracks and a second season for 2025 MZ351

Start with the environment above. This subset uses the two fields containing
four-night tracks. No trajectory or object names are supplied to the triple
search. The last command selects the resulting associations by stable
Rubin source identifiers. The [Fink cone service](https://doc.lsst.fink-broker.org/services/api/conesearch/)
and [MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/)
are live. Later object associations can remove detections from the sample.
The fitter restricts the comparison observations to dates more than 120
days before the new alerts. The tool writes alert residuals, orbit state,
covariance and geocentric predictions to the corresponding cone directories.

```sh
python fetch.py
python -c "from fink_archive import fetch,cones; import time; fetch(*cones()[9]); time.sleep(30); fetch(*cones()[28])"
python fink_search.py
python fink_orbits.py
python fink_evidence.py
python fink_known.py
```

Each triple projects to the other epochs in its field. Require a fourth
detection within 2.5 arcsec, consistent brightness within 1.35 mag and gaps
of at least 0.43 days. One quartet in field 9 and two overlapping quartets
in field 28 met these cuts. Each quartet could be constructed four ways.
In field 9, the four directions lie about 52–54 arcsec from a fit to just
the 20 observations of 2025 MZ351 (2025 June 21 to July 20). The nominal
one-sigma major axes were 151–160 arcsec. We fit the old observations plus
the first alert and predicted the remaining three to 0.159, 0.264 and 0.315
arcsec. These are post-selection tests. All the alerts were used to select
the association. The full 356.06 day arc has radial RMS 0.098 arcsec. The
new measurements have the following leave-night-out errors.

| Rubin diaSourceId | MJD UTC | RA, degrees | Dec, degrees | Band | Error, arcsec |
|---|---:|---:|---:|---|---:|
|170450754789704092|61186.19585265|250.77956488|−15.01417962|z|0.133|
|170503521730298219|61198.23928773|250.50623460|−14.99473679|z|0.078|
|170507921761239504|61199.16098351|250.48534106|−14.99355479|i|0.067|
|170525486278508796|61203.24574479|250.39320187|−14.98898595|i|0.063|

At 2027 June 1 00 UTC the geocentric position from the two Rubin seasons is
252.159937°, −15.704558°. The formal major-axis sigma falls from 423 to
2.90 arcsec. This linear calculation assumes independent 0.15 arcsec X05
and 0.20 arcsec other observations per coordinate. The improvement is
conditional on the identification and these assumptions. A second field
gave five reports on four nights already within 0.18 arcsec of 2025 MV399
using its 52 earlier positions alone. Neither object is a new discovery.

## Searching older observations with orbital uncertainty from Rubin triples

Run from the environment above. Fields 0 and 2–32 form the first batch.
The initial request for field 1 timed out and is omitted here.

```sh
python fetch.py
python -c "from fink_archive import run; run(0,1); run(2,33)"
python fink_search.py
python fink_orbits.py
python fink_ranging.py
python fink_history.py
```

For each short arc, profile the four direction and transverse motion
parameters on a coarse grid of 920 distances from 27 to 420 au and 91 radial
velocities up to local escape speed. Refine the allowed distance region at
each radial speed, filter on bound energy and RMS below 0.34 arcsec and keep
up to 2,400 states per arc. A cube and time index projects these orbits
with two-body dynamics, asking for rows within 24 arcsec more than 140 days
away. The initial screen approximates the observer by Earth's centre.
For each arc and possible older observation retain the closest starting
state. Restore all positions under the corresponding temporary name at the
same station within 90 days and fit the gravitational orbit. Require RMS
at most 0.30 arcsec, a maximum error of 1 arcsec, a bound solution beyond
27 au and approximate H at most 8. Project each survivor again and look for
an additional season within 12 arcsec.

The first 753 triples generated 1,526,636 states. The search returned 77,129
matches at long gaps, with 55,261 distinct arc and row pairs. Of 30,548
pairs with usable stations and compatible or missing brightness, 15,968
represented distinct visits. The differential corrections succeeded on
13,301. Twenty-five fits passed, of which 24 include multiple older
positions. None predicted another isolated record in a third season.
These tracks can include chance alignments. Several share the same Rubin
triple or the same archival visit, and a sparse grid and finite prediction
tolerances limit completeness.

## Proposed recoveries of eight one-season objects and a control

These six fields reproduce the supported short arcs found in the first
part of the survey. Download, search, then group detections by designation.
The group finder takes the nearest catalog prediction within 180 arcsec
and requires a triple predicting an additional point within 0.6 arcsec.
Two reports on the same night are allowed. Merge sets with at least three
common detections. The old orbits are fitted only after this selection.

```sh
python fetch.py
python fink_recover.py --download
python fink_search.py
python fink_orbits.py
python fink_recover.py
```

The 2026 alerts had zero solar-system identifier in the Fink responses.
This does not establish that nobody else has connected them. The last row
is an already multi-season control. Each other designation had one season
in the MPC snapshot. Adding the first new alert to each old fit predicted
all remaining reports to within 0.316 arcsec. These tests use data selected
for consistency. They do not measure a survey false positive probability.

The first two time spans are in days. The maximum held error omits every
new report within 0.4 days of the test point. The predictions are geocentric
RA and Dec in degrees on 2027 June 1 at 00 UTC. The final column gives the
formal major-axis error before and after adding the alerts. All errors and
radial RMS are in arcsec. See the assumptions in the MZ351 section.

| Designation | Earlier span | Joint span | Added nights | RMS | Max held | RA | Dec | Earlier → joint sigma |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|2025 MZ351|28.9|356.1|4|0.098|0.133|252.159937|-15.704558|422.72 → 2.90|
|2025 MG352|67.1|388.0|3|0.149|0.155|335.777796|-14.809937|9.54 → 4.02|
|2025 OJ342|69.0|370.1|3|0.153|0.118|315.405786|-18.020213|88.61 → 3.33|
|2025 MA352|86.9|388.1|3|0.109|0.076|318.487603|-23.713414|26.63 → 2.23|
|2025 NW188|86.9|384.1|4|0.129|0.084|317.233557|-21.255378|29.93 → 2.91|
|2025 LM3|108.8|400.0|3|0.188|0.188|324.159617|-13.259282|7.33 → 1.62|
|2025 LU2|108.8|400.0|3|0.188|0.156|324.999920|-13.156153|5.91 → 1.36|
|2025 MM348|108.8|400.0|3|0.175|0.146|325.346569|-14.109226|5.13 → 1.61|
|2025 MV399|2232.9|2569.9|4|0.107|0.157|304.562142|-20.029842|0.19 → 0.13|

### Alert identifiers for independent verification

| Designation | Rubin diaSourceId in time order |
|---|---|
|2025 MZ351|170450754789704092, 170503521730298219, 170507921761239504, 170525486278508796|
|2025 MG352|170635519325634581, 170635527647133714, 170653054461280306, 170653062245908550, 170666286427144436|
|2025 OJ342|170591507860422878, 170591514839744618, 170635502443561249, 170666261125005342|
|2025 MA352|170635501334692028, 170635508314013862, 170648686300233996, 170666288473440626, 170666295452762377|
|2025 NW188|170591529345745039, 170635501712179279, 170635508691501120, 170644242547868130, 170648686353711508|
|2025 LM3|170591523291267247, 170591530270589177, 170644255254511801, 170648660841332800, 170648667820654687|
|2025 LU2|170591523311190188, 170591530290512162, 170644255278104735, 170648660848672891, 170648667827994827|
|2025 MM348|170591523305947294, 170591530285269206, 170644255269191762, 170648667862597647|
|2025 MV399|170591520819773959, 170631096139514115, 170644228571398750, 170644235550720585, 170666260527841867|

## Three archival associations extending designated arcs by years

For each of the nine recoveries, use **only the published and new Rubin
seasons** to predict positions in the earlier isolated file. This test is
separate from the search that required a single older visit to seed a fit.
From the environment above run

```sh
python fetch.py
python fink_recover.py --download
python fink_search.py
python fink_orbits.py
python fink_recover.py
python fink_precovery.py
python fink_three.py
```

The program projects a geocentric daily spline to 7,869,951 optical rows
in MJD 47900–60676 (upper limit excluded). For rows within 1.5 degrees with
known station coordinates it calculates topocentric positions, iterative
light time and the tangent-plane covariance from the variational equations.
Add 0.5 arcsec noise per coordinate in quadrature for the old measurement
and retain distances below five in the resulting uncertainty ellipse.
Twelve rows passed. Each group accounts for every observation at its
station with that tracklet label. The older nights were selected on
positional agreement. No independent submission or new designation is
implied.

| Proposed link | First night UTC | Station | Earlier positions | All | Years | Joint radial RMS | Max error |
|---|---|---|---:|---:|---:|---:|---:|
|2025 MA352 + H007109|2017-07-24|568 Maunakea|7|40|8.972|0.102″|0.249″|
|2025 MG352 + S044414|2015-09-05|W84 Cerro Tololo DECam|3|44|10.856|0.145″|0.386″|
|2025 MZ351 + LA7725|2023-05-17|G37 Lowell Discovery Telescope|2|26|3.072|0.098″|0.206″|

Independent fits to two seasons initialize from the published catalog
elements. They fit all six parameters using only the training positions.
The following entries are radial RMS on the omitted season and the median
formal **major-axis** sigma, both in arcsec. The latter is not a radial
standard deviation. These are diagnostic, post-selection checks. Some
two-season fits still have large absolute prediction errors.

| Object | Earliest omitted | 2025 omitted | 2026 omitted |
|---|---:|---:|---:|
|2025 MA352|1.564 / 70.155|3.455 / 13.539|0.297 / 1.393|
|2025 MG352|67.782 / 186.135|8.033 / 52.342|0.292 / 2.423|
|2025 MZ351|1.948 / 7.412|0.418 / 6.698|2.787 / 4.212|

For example the three S044414 observations share a large offset from the
short-arc prediction, yet the offset changes by only 0.065 arcsec over
3.63 hours. The orbit fitted without 2026 recovers those later Rubin
positions to within 0.368 arcsec. We calculated the following barycentric
osculating elements at MJD 61200 TDB and **formal** uncertainties from the
full fits. Errors assume independent positions and omit shared calibration
biases. The code exports the Cartesian states, covariances and ephemerides.

| Object | Semimajor axis, au | Eccentricity | Perihelion, au | Inclination, degrees | June 1 2027 major sigma |
|---|---:|---:|---:|---:|---:|
|2025 MA352|52.5435 ± 0.0062|0.215716 ± 0.000079|41.2090 ± 0.0008|28.7418 ± 0.0001|0.153″|
|2025 MG352|55.3101 ± 0.0080|0.340498 ± 0.000093|36.4771 ± 0.0023|14.5695 ± 0.0002|0.146″|
|2025 MZ351|40.3740 ± 0.0061|0.058603 ± 0.000070|38.0080 ± 0.0061|19.5150 ± 0.0005|0.301″|

### Estimating background coincidences and correlated errors

After fink_three.py run

```sh
python fink_displaced.py
python fink_robust.py
```

We repeat the search at 4,096 fixed east and north displacements sampled
uniformly in area between 300 and 2,400 arcsec. Each trial shifts all nine
paths by the same tangent-plane vector. Use MJD 55000–60676 and keep only
rows where the five-unit ellipse has radius below 2,900 arcsec, so the
preselection covers all directions. A group needs two positions with the
same station and label spanning over 0.01 days. All three original groups
and twelve rows remain within even **one** covariance unit. Across the
4,096 shifted trials we found 995 groups at five units and 12 at one unit.
Eleven trials had three groups at five units. None had more than one group
at the tighter cut. These are local controls. The objects, thresholds and
tests were chosen after inspecting the results. The counts do not establish
a survey-wide false alarm rate.

Next add a common 0.08 arcsec error per coordinate for all measurements in
a UTC year and repeat the nonlinear fits with Cholesky whitening. Score
the withheld measurements using the full covariance, including correlation
between orbit predictions at different times. All joint radial RMS values
change by less than 0.001 arcsec, and the 2026 withheld RMS values become
0.297, 0.292 and 2.787 arcsec in table order. The 2027 June 1 geocentric
major sigmas increase to 0.250, 0.242 and 0.425 arcsec. Small residuals
relative to the assumed errors may reflect conservative weighting and
selection. Each cone folder contains a generated -robust.json with the
orbit and ephemeris covariance and a -positions.csv with each raw position
and signed joint and withheld residuals.

## An independent DECam exposure for 2025 MZ351

After the three-season search, run the following. Downloading a DECam
detector can require the whole compressed mosaic. The three downloads here
total about one GB. Only the target detector is kept after MD5 verification.
The script includes the NOIRLab file identifiers and exposure midpoints.
Use the optional --search flag on mz_images.py to repeat the archive
footprint queries as well.

```sh
python mz_images.py
python mz_stack.py
python mz_confirm.py
```

In two January 2025 r exposures the three-season prediction gave weak
signals of 0.13 and 0.08. In the 90-second i exposure
**c4d_230414_081846_ooi_i_v1.fits.fz**, CCD N12, at MJD 60048.34689080 UTC
the Lowell and Rubin fit predicted 247.13804880°, −12.99424078° with a
formal major sigma of 0.195 arcsec. Using 519 Gaia ties and an empirical
stellar profile, the measured position was 247.13803274°, −12.99421637°,
a 0.104 arcsec separation. The east and north centroid errors from the fit
were 0.108 and 0.093 arcsec. At this fixed position the model signal was
6.65 times its nominal error. **14 of 620** nearby positions equaled or
exceeded it. Correlated background and field stars make the empirical check
important. The combined deep reference score was only 0.33. The request for
individual comparison visits at this coordinate failed.

Scanning instead from the two Rubin seasons alone, the 2023 frame peaked at
−0.28 along the major uncertainty direction. After applying the same scan
and clipping to comparison paths, 168 of 432 equaled or exceeded the peak.
This scan alone would be inconclusive. The Lowell positions supply the
independent constraint. The download and subsequent measurement took place
during the orbit search. No DECam position was used to choose the Lowell
association.

Treating the new centroid as tentative with 0.20 arcsec per axis gives
27 observations, RMS 0.097 arcsec and maximum 0.209 arcsec. Omitting each
of DECam, Lowell, 2025 Rubin and 2026 Rubin in turn gives RMS 0.104,
0.159, 0.158 and 0.420 arcsec respectively. DECam and Lowell both observed
in 2023, so the number of distinct seasons stays at three.

### Following the remaining short-visit associations in PS1

After the short-visit season tests run

```sh
python lone_check.py near_lone_short --stage references
python lone_images.py
```

The 76 solutions reduce to 70 distinct observation sets. At 58 distinct
non-705 sky positions, a reference-light score over four flagged at least
one location in 31 solutions. Of 43 distinct remaining sets, eight have
nominal perihelia above 24 au, seven of them retrograde. None of 20 extra
station 705 positions exceeded four for those eight. We requested 48
Pan-STARRS warps per path. Of 384 exposure requests, 292 frames were usable
in the scan and 243 contributed at the fixed positions. Image access varied
on repeat attempts. The table reports the final pass.

| Seed | Valid at prediction | Fixed score | Controls ≥ fixed | Controls ≥ scanned maximum |
|---|---:|---:|---:|---:|
|359134|31|0.393|149|279|
|1879070|27|−0.803|333|48|
|1293910|27|1.558|27|284|
|49264|30|−0.630|306|178|
|230482|30|0.496|133|23|
|1290364|28|0.103|194|33|
|291597|36|−1.224|381|403|
|1921835|34|1.562|22|33|

The denominator is 428 translated paths in each comparison. At least
22 controls were as high as even the strongest fixed prediction, and at
least 23 beat or tied each optimized peak. No corroborating detection.

## Full Rubin field sample and three-season tests

From the activated environment use the following to request the sample and
run all stages. The pipeline needs several GB of memory and disk, a C++17
compiler, and time for public archive requests. An interrupted download can
be resumed by repeating the first two field commands. Fink queries are
spaced out. Field 1 returned a gateway error at 4,320 arcsec. Use only
1,800 arcsec there. Two other queries required a second attempt.

```sh
python fetch.py
python tracks.py
python -c "from fink_archive import run; run(0,1); run(2,86)"
python fink_gaps.py
python fink_search.py
python fink_orbits.py
python fink_pairs.py
python fink_follow.py
python fink_audit.py
python fink_summary.py
python fink_tests.py
python fink_holdout.py
```

Across 86 responses, 46 were empty. Empty responses say nothing about
moving objects in those fields. From 411,018 records the screen retained
162,952 alerts. The search tested 312,874,222 endpoint pairs and generated
128,167 candidate triples. Field 1 alone contributed 115,707 triples. It
exceeded both ordinary limits of 20,000 triples and two million candidate
pairs. The summary flags this field as missing from those downstream steps.
See the separate four-night search below.

The other fields produced 1,386 profiled triples and 1,540,764 pairs of
alerts. Combining the pairs with isolated older visits tested 2,781,129,270
combinations and generated 8,185,758 trial orbits. Of 3,424,601 selected
orbits, 22,298 intersected an additional isolated row and 509 passed the
initial fits. Restoring all same-station, same-label positions within 90 days
eliminated 402 with direct conflicts. Another 12 failed numerical accuracy
or orbital cuts. Of 95 surviving fits, 89 had extra data near a training
visit. Only six had a third separated season.

| Field and seed | Earlier labels | RMS when 2026 omitted, arcsec | PS1 fixed score | Of 428 controls at least as high |
|---|---|---:|---:|---:|
|2 / 86070|H368864, H488844|1664.62|−0.377|281|
|16 / 9323|0bf151, 0efc04|1256.18|0.827|80|
|50 / 9629|0e208f, 0bff5b|946.24|−0.684|317|
|67 / 5096|0b87e3, 0f263f|298.85|0.162|185|
|67 / 9614|12fc2f, 0bd24d|283.22|−0.108|233|
|85 / 16439|0bf597, 0efe7a|1074.76|1.222|45|

The enormous extrapolation errors reflect poor constraints from the old
visits. They do not by themselves falsify an association. We also checked
stationary templates and genuinely separate PS1 pixels. The first case
is unbound without 2026, and H368864 lies near a persistent source. The
second Rubin report in field 16 sits on a bright template source.
Scanning the uncertainty direction for that path gave a peak at −2.825,
with 11 of 428 translated scans at least as high. Freezing that displacement
and re-centering on it in 52 different exposures from already sampled
nights gave 28 useful positions, a score of 0.31 and 170 of 428 controls
as high. No independently supported new association emerged.

### Dense field and a ninth proposed second season

A shorter replay for fields 1 and 65 uses the following commands from the
standard environment. The ordinary triple profiler will explicitly skip
the dense field. Its separate search uses the full list of kinematic
triples. Use a fresh data directory for this subset if you want to keep
the previous nine-object summary unchanged.

```sh
python fetch.py
python -c "from fink_archive import fetch,cones,time; fetch(*cones()[1],1800); time.sleep(30); fetch(*cones()[65])"
python fink_search.py
python fink_dense.py
python fink_dense_test.py
python fink_orbits.py
python fink_recover.py --all-fields
python fink_precovery.py
```

The 0.5 degree radius field centered on 150.1°, +2.1° had 16,889 selected
detections over 27 nights. Require that all four subsets of three appear
among 115,707 kinematic triples. Of 593 such quartets only three had a bound
grid fit with RMS below 0.21 arcsec and H proxy at most eight. One lies
within 0.16 arcsec of 2025 YC23 over four nights. At least one of those
observations already appears in the catalog record. In the other two cases,
free fits including extra supporting alerts go hyperbolic. Joining them
to the nearest short-arc designations, 2014 WZ625 and 2026 DK64, gives
unacceptable residuals. A four-point fit alone cannot exclude bound
solutions, but neither reaches three seasons or has a plausible size here.

In field 65, four additional alerts spanning three nights plausibly extend
2025 MF350 from 67.85 to 385.97 days. Rubin identifiers in time order are
170604724945944982, 170653051772731471, 170653059557359773 and
170657489843388452. The 19 earlier observations predict the first new point
with a 16.61 arcsec offset. Adding it predicts the other three to at most
0.143 arcsec. The joint RMS is 0.101 arcsec. The June 1 2027 geocentric
prediction is 329.341718°, −6.893580° with a formal major sigma of 4.46
arcsec, down from 17.75. No pre-2025 isolated position passed the same
five-unit test. This brings the proposed single-season extensions to nine,
with 41 alerts and an additional five-alert multi-season control.

## Ranging all profiled triples and testing surviving visits

The complete sequence below includes the original batch and its image tests.
All fields apart from the dense field are covered. The batch suffix uses
Python's exclusive upper end.

```sh
python fetch.py
python -c "from fink_archive import run; run(0,1); run(2,86)"
python fink_search.py
python fink_orbits.py
python fink_ranging.py
python fink_history.py
python fink_history_test.py
python fink_history_test.py --mode stamps
python fink_history_test.py --mode images
python fink_ranging.py --first 33 --last 59
python fink_history.py range33_59
python fink_history_test.py range33_59
python fink_ranging.py --first 59 --last 86
python fink_history.py range59_86
```

| Field range | Short arcs | Trial states | Older visits | Accepted fits |
|---|---:|---:|---:|---:|
|0–32 excluding 1|753|1,526,636|15,968|25|
|33–58|620|821,441|5,864|6|
|59–85|13|29,298|341|0|

Across 1,386 triples, 31 plausible two-season combinations had no extra
isolated-file season within the second-pass tolerance. Twelve reference
positions score above four for persistent light. One reference was missing.
Only H271151, H314558 and H465053 passed the requirement to predict every
omitted Rubin night to within one arcsec with a bound fit. H271151 and
H465053 link to the same three alerts in different proposed orbits, showing
the ambiguity.

Their PS1 stacks at the predicted positions scored −0.12, 1.51 and −0.45
respectively. Of 428 comparison paths, 234, 44 and 284 scored as high.
Even after optimizing the orbit displacement, the corresponding counts were
375, 309 and 82. The very large absolute scores at some scanned locations
can arise when few frames contribute. Use the empirical comparison counts.

## Results at 140–2,000 au in real isolated observations

The following sequence includes the long run. As in the other broad
searches, row and trial numbers refer to the 2026-12-13 input snapshot.

```sh
python fetch.py
python tracks.py
python far.py
python lone_check.py far near_far --stage season
python lone_check.py far near_far --stage references
python far_check.py
python far_check.py --mode stack
python far_check.py --mode holdout
python far_check.py --tag near_far --seed 428496
python far_check.py --tag near_far --seed 428496 --mode stack
```

We used 244,241 visits, considering 7,242,378,998 combinations after the
pair cuts. The filter retained 891,631 trial orbits. A new measurement
had to be within five arcsec in the two-body screen. The final checks
used the numerical gravitational model and individual observations.

| Distance in time from a training visit | Extra rows | Trials with extra rows | Initial shortlist | Conflict within 90 days | Surviving fits |
|---|---:|---:|---:|---:|---:|
|More than 140 days from all|8,611|6,571|24|22|2|
|0.55 to 140 days from nearest|69,285|37,967|197|178|19|

The first two survivors are the same nine measurements and four seasons.
The joint fit has radial RMS 0.297 arcsec, perihelion 129 au and inclination
96°. Omitting 2000 and 2019 gives RMS 3.46 and 21.68 arcsec, respectively.
At the s14e08 and H317015 positions the deep reference light scores are
91.6 and 8.0. The PS1 prediction scored 1.49 with 21 of 428 controls as
high. Scanning gave 3.03 at +2.475 along the main uncertainty direction
with only four controls as high. The peak failed a separate test in the
remaining 38 exposures, taken on the same nights. Only 16 gave valid
pixels at the displaced prediction. Its score was −0.32 with 264 controls
at least as high.

The other 19 fits represent 17 distinct observation sets. Every fit misses
at least one held season by 188 arcsec RMS or more. Eighteen have a deep
reference score above four at a non-705 position. The remaining seed,
428496, places 08d6b1 on a bright stationary source at station 705 and
misses the 2024 season by about 1,310 arcsec. In 41 useful PS1 images at
the fixed position its combined score was 1.15 with 60 of 428 controls as
high. None of these extremely distant links is convincing.

## A possible fourth season for 2025 MG352

After fink_three.py, run `python fink_four.py --pair`. This replays the first
two successful target cutouts from the Legacy Surveys single-exposure search.
Use `python fink_decams.py --images` for the archive queries and
`python fink_cutouts.py --download` for a replay using public exposure
identifiers and times from those queries. Availability varies by visit.
The fits and optical measurements here use only already designated objects.

* At MJD 58757.11620822, DECam i exposure **899744**, CCD S11, gave a forced
  score of 4.71 at the predicted position from 2015, 2025 and 2026. Sixteen
  of 1,186 nearby sites scored as high. The strongest of five other visits
  at the identical sky position scored 1.71. A local fit of the supplied
  stellar profile and a planar background gives a centroid at
  325.85915306°, −20.64774104°, offset −0.129″ east, −0.067″ north, or
  0.145″ in total. The model errors are about 0.16″ per coordinate.
* DECam g exposure **867377** on 2019 June 27 has a weaker score of 2.98
  with 10 of 1,188 sites as high. Its fit lies 0.48″ from the prediction.
  We exclude it from the astrometric fit. The 48 other visits at that
  position reached at most 2.60. Combining these two target exposures at
  the original predictions, none of 804 common pixel translations equaled
  the central score. This local comparison is exploratory. The pair was
  identified during a wider image search.

Adding only the tentative 899744 position with 0.20″ error per coordinate
yields 45 positions spanning 2015–2026, RMS 0.144″. The barycentric
semimajor axis at MJD 61200 TDB is 55.3112 ± 0.0077 au formally.
The radial RMS when successively withholding 2015, 2019, 2025 and 2026
is 0.353″, 0.145″, 0.181″ and 0.124″. Neither that fit nor the many
nearby positions used as controls establishes the faint centroid on its
own. The fourth-season interpretation depends on this image identification.

## Pan-STARRS predictions before the earliest linked observations

The 2017 and 2015 links give specific predictions for earlier images of
2025 MA352 and 2025 MG352, respectively. Neither orbit uses Pan-STARRS
pixels. After [fitting the three seasons](#three-archival-associations-extending-designated-arcs-by-years), run

```sh
python designated_ps1.py
python ps1_repeat.py
python ps1_repeat.py 2025_MG352
python ps1_nights.py
python ps1_alignment.py
```

The first pass requests 64 warps per object in order of night coverage,
band and orbit uncertainty. The second uses every remaining eligible
exposure at a different epoch. The two lists share many nights and can
share background sources. The comparison below uses the **original**
orbit for both lists, even though the first program also prints the peak
on a grid along an uncertainty direction. The only grid point in the
second pass is the original prediction.

| Object | Pass | Requested | Passed frame tests | Valid at prediction | Weighted score | Controls at least as high |
|---|---|---:|---:|---:|---:|---:|
|2025 MA352|First|64|41|35|7.44|0/428|
|2025 MA352|Remaining|70|46|35|5.55|0/428|
|2025 MG352|First|64|54|44|3.91|0/428|
|2025 MG352|Remaining|51|35|26|2.02|12/428|

For an equal-night check, clip each filtered response to ±4, average by
UTC day and give each day one vote. Compare with translated predictions
on a 2.5″ grid extending to ±25″ on each axis, excluding the central
5″ radius. Each control must cover at least 80% of the days. Scores are
relative to the median and scaled median absolute deviation of the
controls. These are descriptive ranks in a correlated field. They have
no assumed Gaussian tail probabilities.

| Object | Years | Positive days | Score | Controls at least as high | Lowest score omitting a year |
|---|---|---:|---:|---:|---:|
|2025 MA352|2010–2014|27/29|6.13|0/379|4.45|
|2025 MG352|2009–2014|30/34|4.50|0/411|3.55|

Both combined predictions still outrank every eligible control when any
one year is removed. The single years vary widely in strength. For example
MA352 in 2010 has 8/423 controls as high, and in 2013 has 0/285.

As a separate centering diagnostic, interpolate the same filtered responses
at common east and north shifts of ±1″ in 0.1″ steps. Keep patches valid
across the entire grid and compare **maxima to maxima**. For MA352 the
two peaks are (+0.1″, −0.1″) and (+0.2″, −0.1″). The combined peak in
67 frames over 28 days is 0.224″ from the prediction, ahead of 355/355
controls. For MG352 the two peaks disagree more, (−0.2″, +0.3″) and
(+0.2″, +0.8″). The combined peak in 67 frames over 33 days is 0.316″
from the prediction, ahead of 372/372 controls. No individual Pan-STARRS
centroids enter the orbital solutions. A stacked response alone cannot
establish detections on every contributing night or extend the formal arc.

## Remaining DECam checks for MG352 and MZ351

For a replay of all 17 requested visits, after the three-season solution run

```sh
python mz_images.py
python mz_stack.py
python mz_confirm.py
python fink_cutouts.py --download
python fink_four.py --additional
```

Three of nine MG352 visits and four of eight MZ351 visits supplied usable
target measurements in the returned cutouts. The others gave retrieval
errors or no usable matching exposure. A separate MA352 archive metadata
request timed out. Missing measurements stay missing.

* At the three-season prediction for **MG352**, the additional 2019 June 4
  g image, 861884, gave 2.62, with 24 of 1,187 local positions as high.
  At this sky location, 68 other visits reached at most 2.05. The fitted
  offset was (+0.51″, −0.24″). The two g images alone beat 800 of 804
  control translations. With the i image, all 804 scored lower than
  the predicted path (score 5.20). We keep both weak g points out of
  the fit. The two g centroids share a roughly half-arcsecond shift
  eastward that deserves an independent calibration check.
* For **MZ351**, images 993219, 987931, 860910 and 863500 gave 3.25,
  1.17, −2.14 and 1.24. The combined score of 1.43 was equaled or
  exceeded by 64 of 804 controls. Including the tentative 2023 DECam
  point changes none of the four scores by more than 0.14. The 2019
  predictions have large uncertainties of about 2.3″. These images
  provide little evidence either way.

The combined scores use every matched target exposure once. The program
clips the individual responses to [−4, 5], sums with equal weight and
standardizes relative to translated sums using the median and scaled
median absolute deviation. Translations are in detector pixels. Exposure
availability and the local comparison sample limit interpretation.

## Does the source move within each night?

Two views of the sky on a single night can test motion even when the
object is too faint for a reliable single-exposure centroid. Use the
first and last valid exposures, evaluate **both** sky positions in
**both** frames, and subtract the mean response with positions swapped
from the mean response in the predicted order. With this subtraction,
a stationary scene under identical observing conditions cancels. Differences
in filters, noise and seeing can still affect the test.

| Object | Nights favoring predicted order | Controls as high | Same filter only | Motion ≥0.5″ | Motion ≥1″ |
|---|---:|---:|---:|---:|---:|
|2025 MA352|21/24|0/225|18/21|16/16|7/7|
|2025 MG352|12/23|17/240|12/21|8/13|3/5|

Each night contributes once, including nights with very little motion.
The displacement cuts are descriptive subsets. The full set is the primary
comparison. Applying the same test to translated predictions requires
at least 80% of these nights. For the same-filter subset the counts are
0/315 and 4/267. The two objects differ substantially in strength.

**Speed check.** Keep each pair's predicted midpoint fixed and multiply
the displacement by a common factor from −2.5 to +2.5 in steps of 0.05.
Compare only samples valid on the entire grid. Give each night equal
weight and resample whole nights 20,000 times using seed 352.

| Object | Pairs | Reversed | Stationary | Predicted | Peak factor | Middle 95% of resampled peaks | Controls with as much gain over stationary |
|---|---:|---:|---:|---:|---:|---:|---:|
|2025 MA352|24|0.599|0.814|1.399|1.10|0.95 to 1.20|0/181|
|2025 MG352|21|0.465|0.541|0.678|1.00|−1.65 to 2.50|24/323|

The three responses are mean clipped filter outputs. Two MG352 pairs
cross masks during the speed scan. The resampling intervals measure
variation among these particular nights conditional on the prior orbit,
the selected images and the sampled grid. MG352 reaches the grid boundary.
Its within-night motion is inconclusive. MA352 shows strong evidence of
motion consistent with the proposed link to a **known** object. Neither
test establishes object size.

### Inspect the published measurements

* Run `python3 verify_ps1.py` in this folder with just the standard
  library. It recomputes the nightly ranks, motion ranks and best speeds
  from [the small measurement tables](measurements/). No downloads are needed.
* With the dependencies installed, `python replay_ps1.py --fetch` requests
  just the 140 contributing public PS1 cutouts and remeasures fixed and
  swapped positions. This uses the saved orbital predictions and checks
  the observation midpoints. The cached replay matched all 140 file hashes
  and reproduced the measurements to better than 0.000001. The public
  archive can regenerate FITS headers, so a byte hash may change.
* For a complete rebuild, follow [the PS1 procedure](#pan-starrs-predictions-before-the-earliest-linked-observations),
  then run `python ps1_motion.py`, `python ps1_speed.py` and
  `python ps1_export.py`. Export updates the local tables. Compare them
  with the pinned commit if live inputs have changed.

Each frames table lists public file names, SHA-256 of the retrieved
320-pixel cutout, requested and midpoint sky positions in degrees,
UTC MJD, the model's major-axis uncertainty in arcseconds, filter,
exposure set and clipped response. The fixed and motion tables have
one column per integer UTC MJD and one row per offset in arcseconds.
The first row is the target. Blanks denote masked or missing values.
Pairs give the endpoints, displacement and both orders. The static
column is restricted to pairs that survive the entire speed test.
Speed tables give the mean response versus factor for all pairs,
same-filter pairs and separations of at least 0.5″ and 1″.

## Sensitivity to orbital uncertainty

After the 140 cutouts are available, use `python ps1_uncertainty.py`.
The two projection tables store the 2 × 6 sky derivative in arcseconds
multiplied by the Cholesky factor of the fitted state covariance. Each
row lists the six east coefficients followed by the six north coefficients.
To regenerate them from the three-season solutions, add `--export`.
For 16 test states per object the largest difference between the linear
prediction and a new gravitational integration was under 0.00009″.

Draw 2,048 standard normal six-vectors using seed 4242. For a given draw,
use **the same vector for every epoch** to preserve the correlations.
Repeat both endpoint orders and each translated control. Report each
draw's mean forward minus reversed response with at least 80% of nights
valid. For the averaged control test, require 80% of draws per night and
80% of nights per path. The zero-perturbation check is separate.

| Object | Positive draws | Middle 95% of differences | Mean across draws and nights | Controls at least as high |
|---|---:|---:|---:|---:|
|2025 MA352|1,984/2,048|−0.025 to 0.802|0.565|0/188|
|2025 MG352|2,046/2,048|0.067 to 0.245|0.184|11/212|

These draws reuse the same pixels. The fraction with a positive difference
measures sensitivity to orbit perturbations only. It cannot be interpreted
as the probability that a source is real. MG352 illustrates this limitation.
A small positive difference is stable under its narrower orbit errors, but
eleven nearby paths show at least as much improvement. For MA352 some
plausible orbits lose the motion signal, yet the averaged response remains
stronger than all eligible comparison paths.

## Searching single detections in the NOIRLab Source Catalog

This search starts over with the [NOIRLab Source Catalog, second release](https://datalab.noirlab.edu/data/nsc).
There are no required MPC tracklets, Rubin alerts, within-night pairs or
known orbits. The [recent northern search](https://www.preprints.org/manuscript/202611.2314/v1)
motivated the choice of source catalog. Here the sky centers are south
of +3° and the search solves a four-night geometry directly.

From the activated environment above, run

```sh
python survey_api.py
python survey_fields.py
python survey_download.py --stop 2
python survey_match.py
python survey_inject.py
```

Only the station list, JPL DE440s and the MPC distant catalog are needed
from the earlier downloads. The distant catalog is for checking survivors.
The SQL calls use the public guest mode documented in the
[Data Lab client](https://datalab.noirlab.edu/docs/api/_modules/dl/authClient.html).
The server sometimes takes several minutes to respond. Successful files
are cached. Repeating the command skips these and retries missing ones.
The code stops after repeated errors. It also stops on rate limits.

**Field selection.** From 141,544 DECam exposure records with a restricted
declination, ecliptic latitude, duration and filter range, rank fields on
a half-degree grid using distinct deep nights, the concentration of those
nights in 92–105 day windows, limiting depth and proximity to the ecliptic.
The code keeps up to 300 separated centers. Estimated coverage uses a
circle around each pointing. Chip gaps are not modeled in that estimate.
Tiles 0 through 4 are separate pilot fields. The two development fields
are centered at (38.7°, −4.7°) and (12°, −4°), radii 0.28° and 0.5°.

Query objects with exactly one detection and one photometric measurement.
This specifically targets isolated appearances at different sky positions.
The selection loses any moving body that shares an association with other
detections. Reject flagged, extremely elongated, imprecise or poorly
measured sources. Match times to the DECam exposure list within 0.432 s,
check the field radius, apply a seeing cut and add half the integration
time. Filter offsets provide an approximate visual magnitude for broad
consistency cuts only.

**Four-night geometry.** In the tangent plane let h be the measured
two-coordinate position, o the observer and b = o_xy − h o_z. For an
object at line-of-sight coordinate Z the transverse barycentric position
is h Z + b. For each pair of endpoints 3–130 days apart, bound g = 1/Z
by the maximum speed of a bound orbit and an initial depth range of
26–1,800 au. Use the resulting sky interval to search intermediate visits
in order of projected x. At fractional time f, an intermediate position
gives the two-coordinate residual

```text
A = h_mid − (1−f) h_first − f h_last
B = b_mid − (1−f) b_first − f b_last
C = (t_mid − t_first) (h_mid − h_last)
residual = A + g B + w C
```

Here w is the fractional line-of-sight speed. Fit both intermediate
positions together with a penalty on w, an escape-speed screen and a
0.75″ RMS ceiling. Each of the four visits must be separated by at least
0.55 days. The approximation serves to find seeds for orbital tests.
Distances are poorly constrained when the parallactic curvature is small.

| Pilot tile | Retrieved | Used | UTC nights | Endpoint pairs | Passed speed bound | Intermediate hits | Four-night seeds |
|---|---:|---:|---:|---:|---:|---:|---:|
|0|6,474|1,452|49|135,499|5,697|7|0|
|1|17,900|4,839|57|1,385,463|64,782|102|0|

**Geometric injection test.** Sample 5,000 bound two-body trajectories on
quartets drawn from the two actual schedules. Use topocentric observers,
iterated light time, random velocity directions and log-uniform ranges in
five bins. Reuse each trajectory with three levels of position error.
All 5,000 exact cases passed. With 0.12″ noise per coordinate 4,826 passed,
and with 0.25″ noise 4,388 passed. Only 3,377 had all four true positions
inside the query circle, including just 97 of the 1,000 at 30–50 au. Among
those 3,377, the noisy recoveries were 3,207 and 2,799. This is conditional
on being given all four measurements. It does not test catalog merging,
magnitude limits, blends, masks, contamination or spatial completeness.

## A recovered trans-Neptunian object and a false bright orbit

To reproduce the two four-night paths below, first
run survey_api.py and survey_fields.py, then

```sh
python survey_download.py --start 3 --stop 4
python survey_download.py --start 6 --stop 7
python survey_match.py
python survey_fit.py
python survey_refs.py 3
python survey_refs.py 6
python survey_veto.py 6 --skybot
```

The fit starts at the first light-time-corrected position and estimates
a velocity from the last position and a solar acceleration term. Then it
integrates the full gravitational model with a free six-component state
and adopted 0.20″ errors per coordinate. For catalog comparison, first
find the nearest osculating MPC distant orbit at an intermediate epoch,
then integrate that orbit to the four actual exposure midpoints.
The sky positions determine the fit. Photometry only provides an
order-of-magnitude size screen.

**Blind recovery in tile 3.** Four NSC sources 103161_7430, 103160_9321,
103671_7915 and 103671_8031 fall on a path spanning 51.83 days, starting
at MJD 58324.295231. Of 41,865 singletons, 10,783 passed. Only one quartet
survived. Its gravitational fit has 0.054″ radial RMS and a first-epoch
barycentric distance of 39.71 ± 1.42 au (formal local error). The integrated
orbit of **(861890) 2014 OF394** predicts the four positions to 0.097″ RMS
and 0.140″ maximum. The abbreviated arc alone does not constrain the
semimajor axis securely. This is a positive control for the entire blind
search.

**False bright orbit in tile 6.** The sole surviving quartet among 16,323
selected sources looks interesting on a brightness screen. Over 80.81
days a formal fit gives 46.17 au, 103° inclination, a visual absolute
magnitude proxy of 4.09 and a nominal 583 km at albedo 0.12. That
interpretation fails. The gravitational residual is 0.473″ RMS with a
maximum of 0.726″. All four deep reference scores are small (−0.65 to
+0.81), so stationary light alone would not have rejected the association.

| NSC detection | Exposure | [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/) at W84 | Offset |
|---|---:|---|---:|
|99573_9036|229675|(372968) 2011 BP152|0.248″|
|100085_8615|238919|No usable reply|—|
|100596_9642|243474|(142017) 2002 PB173|0.079″|
|100595_10475|257216|(144249) 2004 CV82|0.188″|

The third position also has a direct motion check. A similarly bright
NSC source, 100596_9725, appears in exposure 243487 just 0.45659 hours
later, 10.671″ away. The observed motion (−20.64, −10.97) arcsec/hour
agrees with SkyBoT's (−20.60, −10.98). Three separate main-belt
asteroids are sufficient to reject this association.

### Measuring which known objects enter the sample

After the survey fields and search have run, use `python survey_expected.py`
and `python survey_control.py`. A separate all-sky screen matches approximate
known-body directions to DECam pointings and estimates whether an object
could be bright enough. The check then integrates the candidate catalog
orbits to each actual exposure and looks for a returned NSC singleton
within 1″ at the matching epoch. It reports counts before and after
quality cuts. A predicted field crossing can land in a chip gap or a
blend, have the wrong predicted magnitude, or have an uncertain orbit.
The coverage model by itself establishes no detection.

## Three nights with one close pair

Run the following after survey_api.py and survey_fields.py to reproduce
a real control that the four-night approach cannot recover.

```sh
python survey_download.py --start 5 --stop 6
python survey_match.py --paired
python survey_fit.py --sub paired
python survey_bound.py
python survey_report.py
```

Allow exactly one gap from 18 minutes to 0.4 days and require the other
two gaps to be at least 0.55 days. Use the same sky and speed tests.
In tile 5, 21,011 of 88,757 single detections passed the photometric,
time, location and image quality tests. Of 52,760 trial quartets, four
passed. They overlap. All four predict one extra sighting and produce
the same set of five positions over 56.71 days.

| Seed | Bound distance (au) | Approximate supported range (au) | Fitted RMS | Error on extra sighting |
|---|---:|---:|---:|---:|
|0|41.04|39.27–45.29|0.075″|0.352″|
|1|41.06|39.35–45.29|0.075″|0.352″|
|2|43.03|39.20–45.73|0.130″|0.129″|
|3|43.10|39.20–45.81|0.118″|0.186″|

The independent integrated catalog orbit for **(612213) 2001 FK185**
predicts all five positions to within 0.192″. The extra observation for
each fit is a nearby visit selected for agreement and belongs to another
seed. These tests do not constitute a withheld independent season.
Free fits to these short arcs favor hyperbolic states. One would
incorrectly suggest 86.8 au and a diameter above 500 km. The bound
screen uses the Arc profile from anchors.py with 1,400 depths between
28 and 400 au, 35 radial speeds and a local refinement. Reported ranges
are the approximate coarse support at Δχ² below 9, with the best point
included. Do not extrapolate these single-season best fits without
propagating the large distance uncertainty.

For an empirical comparison, `python survey_scramble.py --count 24 --stop 30`
translates all sources from one local night together by a random vector
of length 30–180″, uniform in area. Directions and lengths differ by night
and by trial. The within-night motion, order, brightness and pointing
density are preserved locally. This estimates accidental matches at fixed
search settings. No new detections are inferred from shifted trials.

## Two pairs in separate observing windows

This search permits a large gap even when there are only two usable
detections per season. It is independent of the earlier four-night seeds.
Reuse the survey setup and the first two fields above. Run

```sh
python season_recovery.py
python survey_seasons.py
python season_fifth.py
python season_identify.py --skybot
```

The first command is a geometric control. The other three use real fields
already downloaded and processed by survey_match.py. For a longer campaign
the field, matching and validation programs accept a `--minutes` option.
The default is a single pass except for the downloader. Live query replies
and exact catalog identities can change.

**Projection.** Begin with two pairs of single detections 2–105 days apart
within each pair. Require at least 140 days from the end of one pair to the
start of the other and a total span of at most 1,200 days. Require a visual
magnitude proxy below 23.8 and a spread within 1.15 mag. Bound the possible
depth of each pair separately. Reject a third sighting only after allowing
for the radial component of velocity and approximate solar curvature.
Over the remaining combinations, eliminate the transverse velocity using
the first and last positions and the two-body Lagrange coefficients f and
g, expanded to low order. Iterate the depth and radial fit four times.
The final screen covers about 54–1,800 au with a 0.85″ residual threshold
in the intermediate-position test. The code is a search heuristic with
finite speed, magnitude, footprint and sampling cuts.

**Control.** Generate 10,000 trajectories as in survey_inject.py using the
actual pilot dates with this new spacing. Select the 7,485 starting at
60–1,200 au. The geometric screen retained all 7,485 exact cases, 7,084
with 0.12″ independent positional errors per coordinate and 6,210 with
0.25″ errors. Of 7,058 wholly within a nominal 0.86° circle, the
corresponding counts are 7,058, 6,657 and 5,783. These are conditional
geometry tests using four supplied positions. They do not measure how
often four usable catalog entries exist.

**Fifth sighting.** Reconstruct the starting state, propagate the orbit
with elliptic two-body motion, update the six Cartesian parameters using
approximate derivatives and retain the best bound iterate. For trials
under 0.30″ RMS beyond 50 au, return to the full set of raw singletons
in the tile, allowing flagged sources. Check predicted positions on
exposures over half a day from the four input sightings. Require separation
under 2.5″ and rough visual magnitudes within 1.35. Refit all five with the
full gravitational integrator. Save bound fits under 0.25″ RMS for further
checks. Five positions selected in this way can still be coincidences.
The fifth was selected for agreement and is included in the fit.

The SkyBoT audit queries one position at a time, caching the observations
by public detection ID. A known object under 1.25″ away, faster than
6″ per hour and consistent to within two magnitudes is a competing
identification. A missing response has no evidentiary weight. Use
`python season_identify.py` to summarize just the returned matches.

## Removing persistent background sources from the earlier image controls

The [Pan-STARRS mean table](https://catalogs.mast.stsci.edu/docs/panstarrs.html)
shows a likely blend on one of the brightest MA352 nights. A source with
82 detections and r = 19.69 lies just 0.744″ from the predicted position on
MJD 56143. Its presence can inflate the earlier stacked signal. For MG352,
a source with 53 detections at r = 20.82 lies 0.694″ from a prediction on
MJD 56559.

Run `python survey_mask.py --frozen` with the installed dependencies.
For a live query use `python survey_mask.py --fetch`, and add `--export`
to rebuild the small mask tables. They store the number of radii cleared
at each offset and epoch, from 0 to 3. This avoids republishing the
catalog and allows an offline cross-check.

Query a circle of radius 45″ for each of 63 nights and retain objects
with at least five detections. Drop a night if **any** exposure on that
path lies within the veto radius. First require clean target nights, then
apply the same veto at each shifted control on those nights. Controls
must still have data on 80% of the remaining nights. At a 2″ exclusion
radius the results are

| Object | Positive nights | Fixed controls as high | Nights favoring forward motion | Motion controls as high |
|---|---:|---:|---:|---:|
|2025 MA352|25/27|0/197|19/22|0/70|
|2025 MG352|27/31|0/401|11/21|22/241|

The direction result for MA352 also survives 1.5″ and 3″ exclusions,
although the 3″ cut leaves only 12 motion controls. The MG352 motion
test remains inconclusive. This correction reduces reliance on bright
blends. It cannot exclude persistent sources below the catalog threshold.

## A rejected five-position association at a nominal 93 au

**This is a false lead.** The small replay files preserve the original
five positions and two unused test exposures even if the catalog order
changes. From the activated environment run

```sh
python survey_api.py
python season_case.py --astrometry-only
python season_case.py
```

The final command requests two public Legacy Surveys cutouts. A full
search replay uses tile 2, survey_seasons.py, season_fifth.py and
season_support.py. Use `python season_images.py 0002-2215-38197 legacy`
to check all requested visits on the original input ordering. If the
ordering changes, match the [five source IDs](measurements/rejected-five.csv)
before reusing a numerical index. The short replay avoids this dependency.

* From 277,404 singletons, 25,443 passed the single-season quality tests
  and 25,166 entered the two-window search. It produced 5,331 preliminary
  fits, 2,257 surviving the two-body screen. One link included a fifth
  detection with extraction flag 2. The five positions from 2013, 2016
  and 2017 span 1,508.88 days. The formal trajectory is bound and fits
  to 0.139″ RMS at 92.80 au with apparent inclination 68.3°. Refit after
  leaving out each detection in turn and each prediction misses by
  0.133–0.388″. The isolated 2017 point has an uncertainty ellipse with
  a major axis of 1.81″ when excluded. These detections had already been
  selected for agreement.
* No sixth night passed the 3″ and 1.35 mag check in the same tile.
  Thirty unused exposure centers were within 0.9°, predicted positional
  error below 1″ and catalog depth at least one magnitude fainter. Gaps
  and merging could account for missing catalog entries. The image test
  avoids that ambiguity. For the two images below, the five-position
  orbit predicts the positions with formal uncertainties near 0.13″.

| Held DECam exposure | Band | Approx. predicted mag | Local 5σ limit | Measured score | Median injected score | One mag dimmer |
|---|---|---:|---:|---:|---:|---:|
|581222|z|20.46|22.77|1.54|39.05|16.50|
|575752|g|21.57|23.83|−0.15|36.29|14.35|

The last two columns use 256 draws per exposure from the projected
orbital covariance plus 0.15″ calibration uncertainty in quadrature.
Inject the normalized supplied stellar profile at the drawn coordinates
and measure at the original prediction. Both brightness levels gave a
score above five in every trial on each real background. These are tests
of sensitivity at two fixed patches, with no additional source shot
noise. Neither actual image contains the predicted bright source.
A third usable r-band check in exposure 589707 gave a score of 0.34.
Other requested images were unavailable or had no matching detector.

## Four likely extensions of known orbits in the independent controls

The known-object audit turned up [twelve measurements](measurements/arc_positions.csv)
on two nights each, outside four objects' published arcs. These are proposed
associations in the public NOIRLab Source Catalog DR2. They require image
checks before submission. There is no claim of priority. The anonymous
observation file is incomplete, and previously analyzed positions may
exist under other designations.

| Object | NSC tile | Additional observations | Old → joint years | Predicted RMS | Max when one night held out | Joint RMS | Motion measured / predicted |
|---|---:|---:|---:|---:|---:|---:|---:|
|2025 TW77|19|5 in 2019|4.02 → 6.13|0.208|0.350|0.193|66.823 / 66.909|
|2015 GU56|9|3 in 2018|2.35 → 3.33|0.190|0.335|0.093|29.315 / 29.237|
|2015 GA58|9|2 in 2018|2.35 → 3.33|0.174|0.140|0.097|32.481 / 32.411|
|2015 HG199|23|2 in 2013|11.13 → 13.13|0.183|0.138|0.132|72.476 / 72.512|

Angular quantities are arcseconds. The prediction column uses only
the previously reported positions from the Minor Planet Center. Motion
compares total displacement between the first and last NSC positions
with the same orbit prediction. The [fit summaries](measurements/arc_changes.csv)
include geocentric formal one-sigma major axes on 2028 June 1 UTC.
For TW77 this falls from 0.407 to 0.184 arcsec, or to 0.214 if each
added night has only the weight of one observation. Assumed errors are
0.15 arcsec for Rubin and 0.20 elsewhere. The small errors omit possible
systematics. In particular, inspect exposure 891487 for a compact artifact
(width 0.44 arcsec in 1.59 arcsec seeing) and 891540 for a blend
(about a magnitude brighter than the median). The NSC seeing, magnitude,
error, exposure start identifier and midpoint in UTC MJD are in the table.
RA and Dec are in degrees. East and north give observed minus predicted.

Reproduce with the standard dependencies. The full anonymous file is
optional and large. To skip it, replace the first line by
`python survey_api.py` and omit `--itf`.

```sh
python fetch.py
python survey_fields.py
for i in 9 19 23; do python survey_download.py --start "$i" --stop "$((i+1))"; done
python survey_match.py
python survey_expected.py
python survey_control.py
python survey_extend.py
python survey_extension_checks.py --itf
```

The first pass looks for matches within 1″ in years outside the
Distant.txt range. Check the actual observation history and require
more than 90 additional days. No W84 observation in the frozen anonymous
file matches within two seconds and 1.25″. The position check counts
unique exposures within 0.4″ of the prior orbit, excluding predictions
within 62″ of a tile edge. We tested 16,384 nearby paths per object by
adding a common displacement sampled uniformly by area over 3–60″ to
all predicted positions. At most one exposure matched any translated
path, compared with two to five on the actual paths. This is a local
check after selection. It gives no survey-wide false-alarm probability.
Single-night coincidences are excluded from the table. Catalogs evolve,
so later runs may see revised arcs or additional observations.

## Wider search and a five-night trail in the DEEP B1 field

The original image quality cuts removed some real point sources near
the detection threshold. `survey_match.py --wide` admits flags 0–3,
magnitude 16–24.3, reported magnitude error 0.001–0.20, width 0.35–2.8″
and 0.43–1.95 times seeing, axis ratio above 0.46 and coordinate
errors below 0.45″. It keeps exact exposure matching and the original
four-night geometry. The flag and shape limits still affect completeness.

In 27 patches (0–3 and 5–27, reserving the much denser field 4 for
separate analysis), 1,794,303 singleton rows include overlaps. The
original filter kept 364,551. The wider filter kept 821,166, examined
2,468,342,831 endpoint pairs and produced 187 quartets. Among 183 with
a bound profile and completed fit, 109 match an orbit in Distant.txt to
within one arcsecond at all four positions. Many quartets share the
same detections. The number of distinct known objects recovered rose
from four to nine. This is a count of positive controls, with no
correction for depth, incomplete coverage or the multiple trials.

On a clean checkout, install the requirements and run

```sh
python survey_api.py
python survey_fields.py
python survey_download.py --stop 4
python survey_download.py --start 5 --stop 28
python survey_match.py
python survey_match.py --wide
python survey_fit.py
python survey_fit.py --sub wide
python survey_bound.py --sub pairs wide
python survey_report.py --stop 28 --sub pairs wide
```

For the strongest unmatched five-night set alone, run the first two
commands, download just `--start 19 --stop 20`, run the wide branch
and then `python survey_b1.py`. Add `--itf` with inputs from
`python fetch.py`. Optional `--jpl` checks the JPL Small-Body
Identification service. A missing response carries no weight.
`--objects` and `--meas` request all short groups or individual
measurements around these coordinates. Those queries may time out.

The five detections span 31.71 days across August and September 2019
in the [DEEP B1 footprint](https://iopscience.iop.org/article/10.3847/PSJ/ad1528).
The individual discovery exposures are 891153, 891449, 891944, 898284
and 899044. None had a duplicate in the frozen W84 anonymous file within
two seconds and 1.25″. The five-position fit gives a radial RMS of
0.102″ and maximum omitted-point error of 0.507″. Admissible solutions
span roughly 38–48 au on the coarse grid. A short arc leaves substantial
uncertainty about the orbit. The previously studied survey field and
a missing identification in our search do not establish novelty.

## A three-season orbit in B1

**Provisional linkage, likely too small for the challenge.** The five
points in the previous section line up with four separate groups of
anonymous observations. [The 26-position table](measurements/b1.csv)
and [a fitted state and covariance](measurements/b1_state.json) allow
a small replay without downloading the full anonymous file.

```sh
python survey_api.py
python b1_full.py --frozen
```

The data span 767.92 days on seven nights. The DECam observing code
is W84. In the table `line` is the input line in the archived anonymous
file, or zero for NSC. UTC MJD and position in degrees are followed by
the fit residual, the error predicting the omitted group and the
propagated one-sigma major axis in arcseconds. The four omitted groups
are NSC 2019, anonymous 2019, 2020 and 2021. The two sources for 2019
sample different exposures from the same DEEP sequence. Neighboring
measurements may share calibration errors.

| Omitted data | Rows | Prediction RMS | Largest error | Median formal major axis |
|---|---:|---:|---:|---:|
|2019 HvxF1et and Hy1e2Ao|13|0.161″|0.376″|0.141″|
|2019 NSC single detections|5|0.142″|0.244″|0.093″|
|2020 IALN1Km|4|3.970″|4.089″|2.736″|
|2021 IYfp1LY|4|14.204″|14.355″|10.155″|

The residual RMS of the full gravitational fit is 0.142″.
At MJD 58736.203438 TDB, the barycentric distance is 40.708 au,
semimajor axis 42.632 au, eccentricity 0.09355, inclination 13.724°
and perihelion 38.644 au. Assuming independent errors of 0.20″ per
coordinate, 10,000 covariance draws give 95% ranges 42.615–42.649 au
for the semimajor axis and 38.589–38.699 au for perihelion.
[Geocentric predictions](measurements/b1_forecast.csv) show the
effect of capping each night at the weight of a single position.
This roughly doubles the formal major axis in September 2026 to 8.64″.
The 2019 series provides most of the short-term curvature information.
With only the two later single nights, an unconstrained optimizer finds
an unbound solution that misses the 2019 points by up to 400″.

### From isolated detections to a testable linkage

The following reruns the larger search on a clean checkout.

```sh
python fetch.py
python survey_fields.py
python survey_download.py --start 19 --stop 20
python survey_match.py --wide
python survey_b1.py --itf
python b1_link.py nsc itf
python b1_conflicts.py
python b1_orbit.py --lookup
python b1_full.py
```

* Search the five-night fit's family of 13,224 bound states in a broad
  sky window. The prefilter retained 6,670 of 973,826 anonymous rows.
  Fitting one extra point was easy, with 2,020 provisional six-point
  fits. Use each to predict a seventh point. Ordered pairs overlap.
* Five pairs of distinct names survived the seven-point screen.
  Refit all observations of each group within half a day. Only
  IALN1Km and IYfp1LY fit together at 0.136″ RMS across 13 points.
  The four other alternatives have RMS values of 15.95–34.30″.
  The initial 13-point orbit predicts each of the other two groups
  in 2019 within 0.38″. These were located after fitting the trajectory.
  The tests measure consistency after selection.
* There were no seventh points in the earlier NSC singleton sample in
  tile 19. Of the 20 nearest approximate Distant.txt orbits screened
  by full integration in each year, the closest predicted position
  remained more than 199″ away. This comparison can miss inaccurate
  or unpublished orbits. These data were observed by DEEP. A prior
  internal linkage or publication under another identifier is possible.
* The seven nightly medians give a rough absolute visual magnitude of
  7.81 using VR + 0.10 and the reported V magnitudes. We used the
  observer distance and barycentric distance as a proxy for heliocentric
  distance, with no phase correction. At geometric albedo 0.12 the
  implied diameter is about 105 km, or 182 km at 0.04. Reaching 400 km
  would require about 0.0083. No direct size measurement exists here.

## Earlier images extend the B1 association to four seasons

The [extended measurements](measurements/b1_extended.csv) combine 54
positions on nine nights during 2017, 2019, 2020 and 2021. They span
1,505.94 days. The [projected positions](measurements/b1_extended_forecast.csv)
include two ways to weight repeated observations. B1 refers to the
survey field and is not a designation. The body still looks much too
faint to meet the challenge's size threshold.

### Two images from 2017 August 20

The earlier 26-position orbit predicted the location in two independent
DECam exposures on the same night. I queried the
[Legacy Surveys viewer](https://www.legacysurvey.org/viewer/)
for 21 prospective earlier exposures in descending order of estimated
visual depth. Seven target images returned measurable pixels. The four
from 2016 gave extreme signed scores from −3,456 to +351 and are unusable.
The one 2018 z image scored 2.90 and is excluded. The only retrieved
2017 pair gave the following [measurements](measurements/b1_pair.csv).

| Exposure | Band | Fixed-position score | Approximate magnitude | Fitted position minus prediction, east and north |
|---|---|---:|---:|---|
|669465|r|5.85|23.16|−0.017″, +0.108″|
|669466|g|3.52|24.39|−0.164″, +0.101″|

The score is the fitted flux above median divided by a robust local
noise estimate. Use the supplied point spread function with a local
background plane. First test fixed predictions. Only then fit the
centroids. The two signed scores sum to 6.62 after division by √2,
versus at most 3.96 on 568 common translated positions at radii 4–14″.
The controls overlap and these images were selected from a larger set.
This rank is a local check, with no survey significance assigned.
At the target coordinates the 15 comparison exposures outside that
night all score below 1.59. The weaker g position is supporting evidence.
Keeping just r with the previous 26 positions gives 0.140″ RMS and
predicts the g centroid to 0.191″. The two observations are only about
136 seconds apart. Their own motion is inconclusive.

### Reopening the catalog groups

Fifteen catalog objects near the five-point path contain 31 individual
measurements across six nights in 2019. Five were in the original fit.
The other 26 lie within 0.48″ of the 26-position orbit with RMS 0.199″.
The expanded orbit assumes 0.20″ per coordinate. Its residual RMS is
0.164″. It gives a distance of 40.708 au, semimajor axis 42.629 au,
perihelion 38.646 au and inclination 13.724°. Refitting after omitting
each entire season gives the following errors, in arcseconds.

| Omitted season | Positions | Prediction RMS | Maximum | RMS with night weights capped |
|---|---:|---:|---:|---:|
|2017|2|0.249|0.298|0.184|
|2019|44|0.369|0.807|0.369|
|2020|4|0.176|0.297|0.164|
|2021|4|0.140|0.250|0.141|

The observations were selected using predictions, so cross-validation
does not independently establish the identity. For 2020 the omitted
RMS exceeds the formal prediction error, which omits measurement noise.
Capping each night's total weight at that of a single observation
changes the 2027 September formal major axis from 1.63″ to 3.09″.

After installing the requirements, reproduce the fit using
`python survey_api.py && python b1_extended.py --frozen`.
To remeasure just the two image cutouts use
`python survey_api.py && python b1_pair.py`.
For the original larger workflow, after the B1 search run

```sh
python survey_b1.py --objects
python b1_members.py
python b1_early.py
python b1_pair.py
python b1_extended.py
```

Additional public-data checks are separate. `python b1_alerts.py`,
`python b1_link.py alerts` and `python b1_late.py` test the Rubin
sample. None of 21,326 distinct source rows in the nine cones fell
within even ten formal standard deviations of the 26-position orbit.
Time and sky coverage are incomplete and some detections are excluded
by the broker. `python b1_archive.py` queries the NOIRLab archive.
`python b1_chips.py` requests four large individual mosaics, checks the
archive digest and keeps the predicted chip. These downloads are optional.

## Recovering bodies hidden among repeated source detections

Two complementary searches address detections collapsed into catalog
groups. Neighboring exposures can share an NSC object identifier even
though a faint source is moving across the sky.

**Blind six-night search.** After `python survey_api.py` run
`python survey_groups.py && python group_search.py`. Seven overlapping
cones cover the 2019 August and September DEEP B1 pointings. Include
both individual detections and groups spanning under 0.27 day. Use
centroids spanning under 0.075 day to generate four-night paths, rounding
to the nearest two minutes for the first screen only. Add 60 seconds for
the exposure midpoint and re-evaluate at the actual catalog mean times.
The merged centroids can be biased, so interpret them as leads and use
individual observations to make orbital measurements.

* The seven cones yielded 314,377 rows including overlaps, with 136,302
  selected and 23,480 of those merged. The geometry test screened
  737,261,717 endpoint pairs, admitting 713 quartets. Require another
  group along the path and refit. Sets of the same groups are counted
  only once within a cone, but partial overlaps still occur.
* Of 18 surviving sets, 13 recovered 12 distinct known bodies with
  maximum catalog discrepancy 0.504″ or less. The five unmatched sets
  overlap the same B1 trail. The most complete set had all 15 groups
  across all six nights. This independently generates the trail from a
  broader selection of the same data. It adds no separate new body.

**Testing a previously known orbit.** Reproduce the initial W84
control sample for tile 19 as above, then run
`python survey_merged.py --name '2025 TW77'`. The published-only orbit
selects candidate groups within 0.75″ during the six nights. Query the
individual NSC measurements by group identifier, recover exact
midpoints and retain at most one per exposure. Require a residual below
0.60″, flags 0–3, magnitude error under 0.27 and width 0.55–2.5″.
The cuts supersede the original TW77 singleton selection. Four of
60 measurements were excluded, including the implausibly narrow
detection previously flagged. This count concerns all recovered
measurements, including the five original singleton rows.

The [56 selected positions](measurements/tw77_merged.csv) cover all
six nights, extending TW77 from 4.02 to 6.13 years. The prediction from
the 42 published positions has 0.230″ RMS and 0.475″ maximum error on
this sample. Holding out each new night in turn gives a maximum error
of 0.389″. All 98 positions fit with 0.177″ RMS. The 2028 June formal
one-sigma major axis falls from 0.407″ to 0.157″, or 0.178″ with each
night's total weight capped. Selection used the original orbit, so the
agreement is conditional on the stated search radius. These are
proposed earlier observations of a known object.

## A second deceptive fit at 105 au

Another five-night association, `0007-348-12861`, covers 1,497 days in
2013, 2016 and 2017. Its apparent distance is 105.37 au and its
gravitational fit has 0.157 arcsec radial RMS. The last point is a
single-season observation. Leaving it out moves the prediction by
2.20 arcsec with an 8.83 arcsec formal major-axis uncertainty. The fit
has little predictive power for that last season.

The three available independent 2014 DECam images give a stronger test.
The formal uncertainty at each prediction is 0.13–0.14 arcsec. The
replay uses exactly the five positions and the three tested images.
For each image it adds 256 artificial point sources one at a time at
random offsets from the fixed prediction, using the orbital covariance
plus 0.15 arcsec per axis. It tests the same coordinate every time.

| DECam exposure | Band | Predicted magnitude | Observed signal / noise | Recovered above five times noise | One magnitude fainter |
|---|---|---:|---:|---:|---:|
| 367539 | z | 20.83 | −0.61 | 256/256 | 0/256 |
| 369833 | r | 21.21 | 1.52 | 256/256 | 256/256 |
| 370628 | r | 21.21 | −0.73 | 256/256 | 256/256 |

Reject this association under the usual point-source and brightness
assumptions. The draws use the same three noise realizations. They
measure sensitivity conditional on those pixels. The two red images
supply the decisive check. Failed requests and missing detectors
contribute no negative evidence.

The earlier 93 au case also fails a Pan-STARRS check. Of 64 requested
images, 35 on 26 nights give usable measurements at the fixed prediction.
The combined score is −1.14 with 373/428 controls at least that high.
Even scanning the main uncertainty direction gives 1.21 with 280/428
controls as high after the same scan.

```sh
python survey_api.py
python season_case.py --second --astrometry-only
python season_case.py --second
python season_case.py --ps1
```

The final command needs both image services and can take over an hour.
Live services can return different subsets. CSV inputs in
`measurements/rejected105-*.csv` preserve the detections and the target
exposures used in the table.

## Five seasons and a prior report for the B1 object

**Identification update.** The B1 trail matches **GCT0280**, already
reported by Gioele Cerati. The earlier sections record how the link
was found before this check. The identification supersedes their
provisional status. No discovery, submission or extension beyond
Cerati’s published 2017–2023 time span is claimed.

1. The 26-position solution from 2019–21 predicted a location on
   DECam detector S23 in exposure 770035 on 2018 September 7. The
   40-second r image gives signal/noise 8.27 at that fixed position.
   Four of 620 displaced controls were as strong. A local fit using 84
   Gaia stars and 83 stellar profiles puts the centroid 0.194″ east
   and 0.047″ south, within the 0.306″ formal major axis. NSC DR2
   object 107253_955 has r = 23.17 in the same exposure and agrees
   with the new centroid. Count that image once. The nearest NSC
   object spanning more than 30 days is 8.51″ away.
2. Fitting 55 positions on ten nights from 2017 through 2021 gives
   0.164″ radial RMS, a = 42.629 au, e = 0.09345, q = 38.645 au and
   i = 13.724°. Removing one year at a time gives maximum errors of
   0.374, 0.173, 0.710, 0.293 and 0.214 arcsec in year order. Giving
   each night a total weight equivalent to one 0.2″ position gives a
   95% formal interval of 42.612–42.649 au for a under a linearized
   Gaussian model. See the [ephemeris](measurements/b1_five_forecast.csv).
3. The closest pole among 110 solutions from [Smotherman et al.,
   Table 2](https://doi.org/10.26093/cds/vizier.51670136) differs by
   0.487°. Among 438 records of [Cerati's public catalog](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv)
   the closest is GCT0280 at 0.0044°. The catalog gives a = 42.633 au,
   e = 0.0937 and the same first date, 2017 August 20. Pole differences
   alone cannot establish a match. Orbital conventions can differ.
4. A stronger check uses [the public position file](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/mpc_all_20261210_wave2_part7_part1_catalog_objects.psv).
   **Remove all 2019 data** and fit 2017, 2018, 2020 and 2021. Predict
   the 12 public 2019 positions of GCT0280. The RMS is 0.346″ and the
   largest offset is 0.563″. All 12 timestamps coincide with our
   2019 exposures to within 0.54 seconds. No public position is added
   to the fit. These are duplicate exposures even though the measurements
   were obtained independently. This checks identity after selection.
   See also [Cerati's catalog paper](https://arxiv.org/abs/2611.14330).

Short replay with archived inputs, a planetary ephemeris, the public
position file and the two orbit tables

```sh
python survey_api.py
python b1_five.py
python b1_identity.py
```

After the ephemeris download, `python b1_five.py --offline` reproduces
the orbit without fetching the comparison file. For the pixel check use
the following commands. The archive can take tens of minutes to return
a full mosaic. The time limit is checked between requests. The first
archive image is sufficient for the 55-position fit.

```sh
python survey_fields.py
python b1_archive.py
python b1_chips.py --count 1
python b1_confirm.py
python b1_full.py --frozen
python b1_neighbors.py
```

The image result is in [the measurement file](measurements/b1_2018_image.csv).
The independent four-season solution and catalog match make this a
positive control for the blind search. Cerati gives 107–185 km under
the catalog albedo assumptions, consistent with our approximate size
and far below the challenge threshold.

## Six additional observations inside the arc of 2015 DR370

Three overlapping four-point searches in field 63 led to six different
2015 DECam exposures on four nights. A short trial orbit linked each
subset to H281714 at Subaru on 2017 April 2. Those trials reuse data.
The independently fitted public orbit of **2015 DR370** instead predicts
all six DECam positions within 0.178″ (RMS 0.121″) and misses H281714
by more than 4,254″. Reject the Subaru link. The rough orbit file alone
gave maximum discrepancies over 1″ even for the correct association.

The December snapshot has 101 public optical positions from 2015
February 17 to 2026 May 13. The nearest public time to any of the six
is 5,941 seconds away. The joint 107-position fit has 0.066″ RMS.
Removing each whole observing date in turn, including any public
measurement on the same date, gives 0.103″ RMS and a maximum error
of 0.152″ at the six added positions. These are proposed measurements
inside the existing time span. Independent checks of the images remain
desirable.

| Geocentric 1σ major axis | 2027 March 1 | 2028 March 1 |
|---|---:|---:|
| Archive only | 1.76″ | 3.81″ |
| Add six | 0.80″ | 1.72″ |
| Archive only, one total weight per night | 4.70″ | 10.17″ |
| Add six, one total weight per night | 1.31″ | 2.80″ |

These formal uncertainties assume 0.20″ per coordinate (0.15″ at
Rubin). A correlated-error sensitivity check multiplies each uncertainty
by the square root of that date's observation count. Neither model
accounts for all catalog and timing errors. The
[measurement table](measurements/dr370.csv) includes the exposure
identifiers, midpoints, measured positions and residuals.

```sh
python fetch.py
python survey_dr370.py --frozen
```

This command fixes the six DECam measurements and retrieves the current
public optical observations and anonymous tracks. The reference data can
change. The broader search below describes how to find the input groups.

## Motion between two 2018 visits to GCT0280

DECam exposure 772278 on September 12 gives a second image of the
object, on detector S15 with 71 Gaia ties and 68 stellar profiles.
The fixed signal is 5.37 times the noise. No entry in the local NSC
object search was within 5″ of this position. This supplies a test of
motion even where the catalog missed a source.

| Quantity | East | North |
|---|---:|---:|
| Displacement predicted by the 2019–21 orbit | −345.034″ | −130.512″ |
| Measured displacement over 4.9401 days | −345.185″ | −130.466″ |

The vector difference is **0.158″** over 369.018″ of measured motion.
For a local check, translate both predicted positions by the same
offset and fit the profile at the exact fractional pixel coordinates
without optimizing the center. Of 16,384 translations from 3 to 60
arcsec, 58 were as strong on the first exposure and 150 on the second.
None were as strong on both. These nearby offsets share pixels. The
counts are a diagnostic of background contamination and are unsuitable
for assigning a global discovery probability.

The 2017 plus 2019–2021 fit predicts the two new centroids to 0.173″
and 0.021″. Including both images gives [56 positions](measurements/b1_motion.csv)
on eleven nights with 0.163″ RMS. Leave out each full year in turn
and the largest individual error is 0.653″. The two September images
are held out of the prediction used to test motion. GCT0280 remains
the prior identification.

```sh
python survey_api.py
python b1_motion.py
# Full pixel replay
python b1_archive.py
python b1_chips.py --count 2 --minutes 240
python b1_confirm.py
python b1_motion.py --pixels
```

## Blind recovery of Gonggong

The search for pairs of observations in separate years was applied
to 107 fields, including field 103. That field
recovered **(225088) Gonggong**. Its identity was looked up after
the five-position fits. This is a direct check of the search in the
size and distance regime of interest.

* 42 passing fits, including seven spanning three seasons, describe
  30 different sets of five detections. Their union contains **ten
  positions on ten nights**, one object. The brightest solution
  should never be counted as a separate body.
* The 739-day independent fit gives r = 87.817 au, a = 67.242 au,
  e = 0.5055 and i = 30.801° at the fitted epoch. Radial RMS is 0.067″.
  Excluding 2017, 2018 and 2019 in turn gives held-season RMS errors
  of 1.202″, 0.726″ and 0.361″. The 2017 exclusion leaves a weak
  extrapolation with a formal major-axis uncertainty of about 12″.
* The public record returned 559 entries. The optical parser retained
  551. **None of the ten exposure times coincides** with a retained
  position within five seconds. The closest is over nine hours away.
  Fitting the 551 positions alone predicts all ten measurements to
  0.090″ RMS, with the largest error 0.211″. This supports the identity
  even though a single season can be difficult to predict from the
  short discovery arc. It does not establish priority for the images
  or their measurements.

Inspect the [inputs](measurements/gonggong.csv) and
[residuals against the independent orbit](measurements/gonggong-results.csv).
The six state coordinates and epoch in the input only initialize the
nonlinear fit. The first two commands rerun the independent ten-point
solution. The next two build the optical parser and compare to the
live public archive.

```sh
python survey_api.py
python season_gonggong.py --frozen
python fetch.py
python season_gonggong.py --frozen --reference
```

To rediscover the object in an empty data directory after the full
fetch, run

```sh
python survey_fields.py
python survey_download.py --start 103 --stop 104
python survey_match.py
python survey_seasons.py
python season_fifth.py
python season_identify.py
python season_gonggong.py --reference
```

## Fast motion spoils the remaining 71 au candidate

Five positions in 2017 and 2019 suggested a very bright path at
71.15 au (rough H = 4.32, RMS 0.176″, perihelion 27.45 au). The
independent night check was already poor, with a worst error of 3.51″.
The August 2019 source 106741_20688 is 3.86 times the reported seeing
width and has an axis ratio of 3.72. Treat it with caution.

The decisive evidence concerns a different point. On 2019 September
28, NSC object **107253_22640** belongs to a 3.43-hour fast trail.
Excluding it, 19 other detections, five before and fourteen after,
fit a constant angular velocity of **34.25 arcsec/hour** with 0.168″
RMS. They predict its position within 0.125″. The distant orbit predicts
only **1.94 arcsec/hour**. The point was used to locate the trail, then
excluded from the velocity fit. It cannot support the distant orbit
without independently resolving a superposed source.

The short replay uses [the five-point hypothesis](measurements/slow69.csv)
and [same-night detections](measurements/fast69.csv). Mid-exposure
times are used for the orbit. The fast-motion calculation uses catalog
times within one sequence of equal-duration visits. The measured rate
does not rely on an asteroid identification service.

```sh
python survey_api.py
python season_motion.py --frozen
```

For the complete field search, after `python fetch.py` use

```sh
python survey_fields.py
python survey_download.py --start 69 --stop 70
python survey_match.py
python survey_seasons.py
python season_fifth.py
python season_deep.py
python season_motion.py
```

The original field query covers two three-day intervals. The search
considers single detections within 2.4 hours of a path position. It
tries each point more than nine minutes away at a projected speed
between 6 and 100 arcsec/hour. Successive linear fits use radii of
0.75″, 0.55″ and 0.45″. The reported fit uses the largest group with
one position per timestamp. Network failures carry no evidentiary weight.

## Expanded search for extensions of known orbits

Across 107 fields the search found 52 proposed positions outside the
published time spans of 28 objects by at least 90 days. The [full
table](measurements/extension107.csv) includes weak one-night associations.
The [summary](measurements/extension107-summary.csv) records their
uncertainties. No position matches a W84 entry in the anonymous file to
within both two seconds and 1.25″.

**Eight objects have the strongest evidence.** The original orbit alone
has a match within 0.4″ on at least two nights in the common footprint.
For each object, none of 16,384 translated paths yielded as many matches
on as many nights. The translations use the same exposures and angular
tolerance, with offsets of 3–60″. These are local comparisons after
selection. They are not a global estimate of false discoveries.

| Object | Proposed positions | New nights | Time span in years, before → after | Worst held error |
|---|---:|---:|---:|---:|
| 2015 GA58 | 2 | 2 | 2.35 → 3.33 | 0.140″ |
| 2015 GS50 | 5 | 2 | 2.99 → 3.95 | 0.376″ |
| 2015 GU56 | 3 | 2 | 2.35 → 3.33 | 0.335″ |
| 2015 HC195 | 4 | 3 | 12.26 → 13.20 | 0.235″ |
| 2015 HG199 | 2 | 2 | 11.13 → 13.13 | 0.138″ |
| 2015 KF176 | 2 | 2 | 11.09 → 11.98 | 0.258″ |
| 2019 JP152 | 5 | 4 | 7.11 → 13.19 | 0.188″ |
| 2025 TW77 | 5 | 2 | 4.02 → 6.13 | 0.350″ |

The table includes the earlier four results and uses singleton detections
only. For 2025 TW77 the separate analysis of grouped detections includes
the same five positions. Across these eight objects the original
predictions miss by at most 0.432″. For 2015 GS50, four of the five
measurements meet the 0.4″ comparison cutoff. Removing a full added
night at a time, the largest error across the 28 is 0.376″. The sum of
19 nights counts different objects separately.

```sh
python survey_api.py
python survey_extension_replay.py
python survey_extension_replay.py --all
```

The replay retrieves the latest public astrometry, compiles the optical
record parser, and uses the saved NSC input rows. A later archive may
already contain some of these dates. To redo the spatial comparisons
after the 107-field survey, run `python survey_control.py`, then
`python survey_extend.py` and `python survey_extension_checks.py --itf`.

## High-density regions and a two-season false lead

Handle the two fields that were too dense for the regular pipeline
separately. Split field 4 into a gri sample of 110,440 positions and
a z sample of 114,988. Among the 2,676 and 8,065 passing quartets,
respectively, 559 and 1,407 survived the brightness, time span and
elliptic profile tests. Look for additional nights using all bands.
This yielded 26 leads.

Field 28 has 275,412 selected gri positions. For a bounded comparison
we took only quartets whose earliest visit precedes the visit containing
the 100,001st position in time order. Other points can be later. This
reproducible prefix has 10,404 quartets. Restrict to initial RMS below
0.16″, span over 15 days and rough H below 6.1. Of 224 trials, 206
pass the elliptic profile and 14 have possible additional nights.
The full second field was not completed in this run.

* Restore each possible extra night and fit all positions with the
  gravitational model. Across the [40 trials](measurements/dense-extra.csv),
  31 are bound and 13 of those give RMS below 0.35″. None of the 13
  predicts every omitted night within 1″. The best worst error is 1.057″.
  Searching additional years of anonymous observations for these 13
  yields no compatible full groups.
* A separate test uses 95 short arcs from field 4, 50 from the field
  28 prefix and 38 from the wider search. It samples distance and
  radial velocity, searches for additional positions at least 150
  days away, and restores complete same-night groups. All three
  passing regular-field combinations involve the same rejected
  [2015 DR370 link](#six-additional-observations-inside-the-arc-of-2015-dr370).
* Field 4 produced one different match. Two visits from 2006 and
  four detections from 2016 can be fit at 46.10 au with 0.330″ RMS
  and rough H near 5.0. A whole-group omission misses by up to 2.20″.
  In 107 [additional exposures](measurements/dense-coverage.csv)
  over 32 dates, the nearest time-matched single-visit catalog source
  is 5.39″ away. Missing catalog detections alone are inconclusive.
* DECam exposure 704787 gives a signal of −0.53 times noise at the
  prediction with an estimated five-sigma limit of r = 23.67.
  We obtained usable [Pan-STARRS measurements](measurements/dense-ps1.csv)
  on 25 images. The fixed stack scores 0.11, with 199/428 controls
  at least as strong. Scanning the main direction of uncertainty
  gives 1.75, with 271/428 controls at least as strong after their
  own scans. There is no independent support for this orbit.

Quick replay of the [eight measurements](measurements/dense-case.csv)
and optional image and catalog tests

```sh
python survey_api.py
python dense_case.py --frozen
python dense_case.py --frozen --images
python dense_test.py
python dense_follow.py nsc
python dense_follow.py ps1
```

For the original high-density search use a fresh data directory with
the ephemeris and anonymous observations. The large region queries
can take over an hour. A full field 28 gri run is sufficient to
recreate the prefix. Larger live catalogs can alter source ordering.

```sh
python fetch.py
python survey_fields.py
python survey_dense.py
python survey_long.py
python dense_case.py
python survey_dense.py --tile 28 --bands gri
python survey_prefix.py
python dense_extra.py
python dense_long.py
```

The wider search uses the regular fields described below. After they
are processed, run `python survey_long.py --stop 110` and
`python survey_dr370.py` to reconstruct the proposed Subaru link.

## Accounting for the full 107-field search

A cadence-selected sample of 107 sky patches contains 6,654,109 rows
of isolated detections, counting overlaps. Three searches of the same
patches give different tradeoffs. Totals across methods would double
count much of the sky.

| Selection | Retained positions | Four-point paths passing the geometric screen | Bound profiles | Distinct known bodies matched |
|---|---:|---:|---:|---:|
| Standard | 1,405,605 | 120 | 120 | 12 |
| Paired | 1,405,605 | 194 | 157 | 9 |
| Wider selection | 3,229,107 | 820 | 809 | 28 |

For the multi-year search, 1,294,666 of the standard positions met
the brightness cut. Two pairs of nights generated 54,684 possible
paths. We tested 23,673 of them at 4,361,071 additional epochs in
total. There were 451 potential extra detections, **87** bound
five-point fits with RMS below 0.25″, and **75** different sets of
positions. The [path table](measurements/multiyear107.csv) gives
the individual decisions and matching evidence.

| Disposition | Fits | Distinct sets |
|---|---:|---:|
| Known Gonggong | 42 | 30 |
| At least one detection matches a fast known object | 39 | 39 |
| A fast trail is directly measurable in the same night | 2 | 2 |
| Missing at predicted brightness in unused images | 2 | 2 |
| Weak prediction and no additional support | 2 | 2 |

The 39 catalog vetoes involve 31 distinct detections within 0.962″ of
their matched objects. All move at least 11.30″ per hour. We included
the small-perihelion group in this follow-up. Absence of a service
reply never counts as a clean field.

The second directly measured trail crosses position 107253_20193 in
the putative 54.64 au orbit. Twelve measurements over 2.04 hours
predict the omitted position within 0.026″ at a speed of 29.39″ per
hour. This is different from the [other fast trail](#fast-motion-spoils-the-remaining-71-au-candidate)
on the same date. Two unresolved fits have inferred perihelia of 0.66
and 1.00 au, no additional catalog detections and worst single-point
omission errors of 3.72″ and 4.20″. [Independent images](#direct-image-tests-on-the-last-two-weak-fits)
also fail to support either path. The actual sources of their
individual detections remain uncertain.

Short checks using the saved tables

```sh
python season_recap.py --frozen
python season_more_motion.py --frozen
```

For a complete rerun of the regular fields, use a fresh data directory.
Field 56 was skipped. The two crowded fields 4 and 28 have separate
procedures above. Each range excludes its upper endpoint. The
downloads are sequential, resumable and can take hours. Some services
occasionally return fewer frames or temporarily reject a query.
Rerun incomplete ranges before comparing totals. Keep the same catalog
snapshots wherever possible.

```sh
python survey_api.py
python survey_fields.py
python survey_download.py --start 0 --stop 4 --minutes 300
python survey_download.py --start 5 --stop 28 --minutes 300
python survey_download.py --start 29 --stop 56 --minutes 300
python survey_download.py --start 57 --stop 110 --minutes 300
python survey_match.py
python survey_match.py --paired
python survey_match.py --wide
python survey_fit.py
python survey_fit.py --sub paired
python survey_fit.py --sub wide
python survey_bound.py --sub pairs paired wide
python survey_report.py --sub pairs paired wide --stop 110
python survey_seasons.py
python season_fifth.py
python season_support.py
python season_identify.py --skybot --cap 130
python season_lowq.py
python season_identify.py
python season_recap.py
python season_more_motion.py
```

The optional `python season_lowq.py --images` tests available images
of the small-perihelion paths that lack a cached fast-object match.
Its output depends on which responses have already been cached.

## Predicting independent survey positions from earlier orbits

This search goes in the opposite direction. Start with the
**5,963,207 three-visit hypotheses** from six earlier searches of
anonymous observations. Predict the positions in a separate survey
without using those positions to set the orbits. The sample contains
6,672,571 rows including overlaps. The following batches reuse the
same seed bank. Report counts per batch because the final region uses
a tighter screening radius.

| Field indices | Patches | Rows | Initial radius | Pairs inside radius | Full audit | Every omitted night below 1″ RMS |
|---|---:|---:|---:|---:|---:|---:|
| 0–48 excluding 28 | 48 | 3,310,921 | 4″ | 57,696 | 374 | 151 |
| 49–77 excluding 56 | 28 | 1,725,433 | 4″ | 14,186 | 67 | 31 |
| 78–109 | 32 | 1,636,217 | 1.5″ | 2,268 | 50 | 21 |

The spatial index groups observations at identical W84 timestamps,
then sorts on a direction component. This shares each direction
calculation across simultaneous sources. Compiling without
`SURVEY_WINDOW` retains the general multi-observatory implementation.
In the first field block both implementations returned the identical
2,383 sparse matches after sorting.

* Refit each three-visit seed to its original astrometry, excluding the
  DECam match. Test the proposed positions under that solution. The
  initial refits retain 5,308 possibilities. The compact
  [per-search report](measurements/reverse-report.csv) records 73
  failed numerical fits separately.
* Require a held DECam error below 0.6″, joint RMS below 0.30″,
  a bound orbit, distance above 28 au, perihelion above 15 au and
  errors below 2″ for other rows of the old groups. Restore those rows,
  omit each observing night, and check for additional measurements
  in all three field batches and the anonymous archive. The
  [491 audits](measurements/reverse-audit.csv) include 203 solutions
  that stayed bound with every omitted night's RMS under 1″. Multiple
  trials can reuse the same data. No additional position in a different
  batch came within 3″. Only one solution has an extra night within 1″.
* That solution connects 1998, 2005 and 2006 to 2017. An extra 2017
  point lies 0.814″ away. The [eight positions](measurements/reverse162.csv)
  then give a seemingly attractive 162.37 au fit with 0.284″ RMS.
  **Omitting 1998 moves the prediction by up to 3.94″**. The midpoint
  of that 1998 pair is only 0.237″ from [NSC 97036_1962](measurements/reverse-static.csv),
  seen 29 times over 1,872 days. Strong fixed light in all four
  Legacy Surveys bands supports contamination. Of 284 nearby control
  positions, only two have a higher combined score. No clean long arc
  survives these checks. The evidence does not identify every individual
  detection.
* As an additional diagnostic, 10 of 88 successful reference queries
  for selected groups returned a persistent source inside 0.45″. Six
  fixed-position image checks on a further subset were usable, with
  a largest signal of 0.29 times the estimated noise. These small
  samples are selected and are unsuitable for estimating completeness.

Compact replay of the counts and the 162 au case

```sh
python survey_api.py
python survey_totals.py snapshot
python survey_farcase.py --frozen
python survey_farcase.py --frozen --stack
```

For the full calculation, first acquire the regular fields as above,
then add the dense field 4. Start in a fresh directory or reuse the
existing ephemeris, survey and seed files. Each stage can take hours.
Use the saved audit tables if the source catalogs have changed.

```sh
python fetch.py
python tracks.py
python sparse.py
python pivot.py --seeds-only
python pivot.py --brief
python far.py
python lone.py
python lone.py --short
python survey_download.py --start 4 --stop 5 --minutes 300
for group in first second third
do
    export SURVEY_BLOCK="$group"
    python survey_back.py && python survey_backfit.py && python survey_backmore.py || break
done
unset SURVEY_BLOCK
python survey_cross.py
python survey_totals.py reverse
```

Optional first-block contamination checks use `python survey_conflicts.py`,
`python reverse_veto.py` and `python survey_validate.py`. The original
checks ran while batches were arriving. Service availability, selection
order and sample sizes can vary. For the particular 162 au candidate,
use `SURVEY_BLOCK=third python survey_farcase.py --identify --images`.
Failed downloads and gaps between detectors supply no evidence.

## Direct image tests on the last two weak fits

The two remaining weak five-point associations also fail independent
photometry. Each position was fixed before measuring the corresponding
archival image.

| Apparent distance | Exposure | Expected magnitude | Measured signal / noise | Recovered at nominal brightness | One magnitude fainter |
|---|---:|---:|---:|---:|---:|
| 73.01 au | 376957 | 20.64 | −1.05 | cutout too small | cutout too small |
| 73.01 au | 377414 | 20.50 | 0.66 | 256/256 | 256/256 |
| 67.91 au | 239655 | 21.88 | −1.00 | 256/256 | 253/256 |

Each artificial source is displaced according to the formal prediction
covariance plus 0.15″ of uncertainty on each axis. The measurement
stays at the predicted coordinate. Repeated injections use the same
noise field. This tests sensitivity to an ordinary point source at
the inferred brightness. No image gave a positive signal as large as
one noise unit. Use only the latter two frames for the quantitative
sensitivity comparison. The first stamp has insufficient room for
the full injection grid. See the [measured fluxes](measurements/final-legacy.csv)
and [injection results](measurements/final-injections.csv).

```sh
python survey_api.py
python season_recheck.py 0060-1108-31341 --frozen
python season_recheck.py 0099-387-51007 --frozen
```

Each command refits the archived positions, requests the recorded
Legacy Surveys cutouts, and checks the predicted position before
the injection test. Missing or changed images will affect the live
replay. This completes the review of the two paths labeled
`weak prediction` in the published 107-field table.

## Recovering interrupted searches and accelerating orbit profiles

To run the [small regression sample](measurements/quad-sample.csv) use
a C++17 compiler and the Python environment above.

```sh
python survey_api.py
python verify_quartets.py
```

The sample contains four DECam measurements for each of 120 randomly
selected candidate paths from each filter group of field 4, using seed
19 in each group. Rows can occur in more than one path. To rebuild it
after running the field 4 search use `python verify_quartets.py --freeze`.

* The test feeds the 932 distinct detections through the original full
  time span and through separate blocks with step sizes 1, 13 and 49.
  Each block owns every visit whose first row falls inside it. Other
  visits can still contribute the second, third or last point. All
  three sizes reproduce the identical ordered file of 242 trial
  paths and all five counters, including when a cut splits a visit.
* For the same 240 four-position inputs, the C++ and Python grids
  agree on which 237 have an elliptic solution. Among those, the
  largest RMS difference is below 0.000000001 arcsec. The C++ code
  took about 1.1 seconds for the grid comparisons here, against
  21.6 seconds in Python. This measures the grid computation only.
  The implementation assumes four observations with the same
  astrometric weight, at observatory W84. The full gravitational fit
  and independent checks still follow the screen.
* The search records results and counts after each block, keyed on
  the input coordinates, source identifiers and matching code. Restart
  with the same block size to reuse completed blocks. Use a fresh
  directory when changing profile cuts or the independent search pool.

The full field search takes much longer. For the second dense field
use the commands below. To profile completed blocks while searching,
start the last command in another shell with `--minutes 180`. The
two processes should share the data directory. Use one writer of
each kind per field.

```sh
python survey_api.py
python survey_fields.py
python survey_chunks.py --tile 28 --jobs 3
python quartet_profile.py --tile 28
```

## Linking three seasons through a middle pair

The previous two-window method needed a pair of nights in each of
two seasons. Here one early position and one late position can suffice
around a pair of nights in a middle season. The pair is separated by
1.45 to 120 days. Each other position has a gap of 180 to 1,250 days
from the nearer member of the pair. Total span is at most 1,950 days.
The four dates must occupy three different year bins with the two
middle dates in the same bin. For these winter fields we split at
MJD 51544 plus integer multiples of 365.25 days.

For a middle pair we bound inverse distance using an escape-speed
margin. For each outside position eliminate transverse velocity,
bound perspective and acceleration terms, and solve the resulting
quadratic inequality in inverse distance. Intersect the intervals on
both sides before the four-position orbit screen. The approximations
can reject true associations. We refine candidates with elliptic drift
and iterated light time. Those with RMS below 0.30 arcsec and radius
above 50 au can predict a separate night among the wider sample.
Each match within 2.5 arcsec and 1.35 magnitudes goes through the
full gravitational fit. A passing five-position fit needs negative
energy and RMS below 0.25 arcsec. Multiple paths may share positions.

### Controls for the three-season search

```sh
python survey_api.py
python bridge_inject.py
python bridge_control.py
python survey_fields.py
python bridge_control.py --full
```

* The [cadence sample](measurements/plane-times.csv) consists of the
  first selected time on each of 57 nights near (269°, −28.5°).
  The geometric test samples from 53,975 eligible combinations.
  Simulate 20,000 elliptic orbits at 55 to 350 au, using the same
  noiseless positions and random deviates at each noise level.
  Of the 11,292 trajectories entirely inside a 0.74° circle, the
  initial matcher recovered 11,292 with no added position error,
  11,236 with 0.12 arcsec per coordinate and 10,973 with 0.25 arcsec.
  This measures conditional linkage when all four detections exist.
  It omits chip gaps, catalog losses, stellar confusion and subsequent
  cuts. Only 341 of 5,000 simulations in the nearest bin (55 to 80 au)
  stayed inside that circle. Field boundaries are a serious limitation.
* Using ten measured positions of Gonggong, all 26 eligible paths
  survived the first two orbit screens. The blind control uses field
  103, outside the plane sample. Its 18,157 wide detections included
  3,769 meeting the stricter selection, eight of them Gonggong.
  Of 35 paths, 19 reached the extra-night search. There were 80
  passing five-position fits, all using Gonggong positions. These
  represent nine distinct detections of one previously known object.
  Their fitted radii ranged from 87.788 to 87.851 au.

The Galactic plane search ranks fields by cadence, depth and
ecliptic latitude. It uses a 23.5 magnitude limit in the NSC query.
Select stars or unresolved objects with zero flags, axis ratio above
0.65, width between 0.68 and 1.42 times seeing, error below 0.13 mag
and estimated V below 22.5. No prior positions of known bodies enter
the matching. Root directory for these runs is `data/epoch/galactic`.

```sh
python galactic_fields.py --stop 4
python middle_pair.py --stop 4
python bridge_inject.py --freeze
```

## Two known objects account for the extra nights in field 56

At (150.5°, +2°), the 361,138 catalog rows yielded 151,197 detections
on 130 nights using the wider cuts. Combining all passbands, the
four-night test considered 2,036,213,958 endpoint pairs and produced
468 candidate paths. We profiled all 468, including very short arcs.
Of the 453 with elliptic solutions, 213 had RMS below 0.28 arcsec.
Another night within 1.6 arcsec and 1.3 estimated V magnitudes
supported 118 paths. Grouping by shared source identifiers reduced
them to two sets of [measurements](measurements/field56.csv).

| Known body | Paths | Positions | Nights | Span in days | Independent prediction RMS | Maximum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2015 DX249 | 111 | 12 | 5 | 3.99 | 0.264″ | 0.422″ |
| 2015 DV249 | 7 | 6 | 5 | 48.98 | 0.168″ | 0.245″ |

For each comparison we excluded all published optical records within
half a day of any tested measurement, then fit a gravitational orbit to
the remaining 47 of 50 and 262 of 262 records respectively.
The [individual predictions](measurements/field56-predictions.csv)
include the time to the nearest available public observation in seconds.
One DX249 exposure coincides within five seconds. The other 17 proposed
measurements fall inside the existing time spans. Neither object is new.
The short DX249 arc alone permits radii from roughly 35 to 52 au under
the profile model. Its unusually small residuals cannot fix its size.

Replay the two clusters and the independent archive test. Compile the
optical parser directly to avoid downloading the full anonymous file.

```sh
python survey_api.py
python field56_check.py --frozen
c++ -std=c++17 -O3 parse.cpp -o data/parse
python field56_reference.py
```

To repeat the full single-season search, after `python survey_api.py` use

```sh
python survey_fields.py
python field56.py --short
python field56_check.py
```

## The 209 au false positive and a three-season audit

The middle-pair search in field 56 used 27,717 selected positions on
124 nights and the wider 151,197-position sample for the extra night.
Among 239,783 preliminary paths, 239,765 met the three-season
condition and 62,692 passed elliptic refinement. Searching 64,734,409
path and exposure combinations gave 2,606 potential extra positions
and 162 passing gravitational fits. Here is the [audit of all
162](measurements/bridge56-audit.csv).

* There are 147 distinct sets of five measurements. Of these,
  89 give perihelia under 10 au and were set aside. Of the remaining
  58, only five predict every withheld night within an arcsecond.
  Three of those five include at least one position on a fast track
  supported by three or more other measurements on the same night.
* The [two remaining paths](measurements/bridge56.csv) give nominal
  radii of 209.42 and 130.88 au. We searched the original 354,991
  time-matched catalog detections, without repeating the shape cuts,
  for observations on other nights. Across 1,514 qualifying predictions
  there were no matches within 1.5 arcsec and 1.3 magnitudes. This
  negative catalog test alone does not exclude a real object.
* The first fit spans 2013 to 2018 and gives an RMS of 0.220 arcsec.
  Its worst omitted night misses by only 0.705 arcsec. But its
  2013 position 93654_25919 coincides with asteroid (496641) 2015 XU179.
  SkyBoT returned a separation of 0.52 arcsec. Independently, the
  [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)
  [DECam prediction](measurements/horizons496641.csv) is 0.021 arcsec
  from the measurement, with V = 21.217. The predicted angular rate
  is 25.32 arcsec per hour versus 0.60 for the distant fit.
  The 209 au association is rejected.
* A scan of 8,809,284 anonymous optical records near the nominal path
  yielded three points within 15 arcsec, all from H454919. Restoring
  its five measurements gives 12.46 arcsec per hour and no convincing
  link. The second five-position orbit remains unconfirmed. It gives a
  perihelion near 18.65 au and a retrograde inclination of about 113°.
  We have no independent image detection supporting it.

Short replay with the saved measurements, followed by optional live
ephemeris and anonymous archive tests

```sh
python survey_api.py
python bridge_images.py --frozen --frames 0
python bridge_horizons.py
python bridge_horizons.py --live
python fetch.py
python bridge_horizons.py --itf
```

To rerun the complete field 56 search and checks

```sh
python survey_api.py
python survey_fields.py
python field56.py
python bridge_audit.py
python crowded_confirmation.py --field 56
```

The survey uses a higher path limit than the small plane fields.
For field 56, the annual bins start half a year after the January
boundary. The `hold` field uses a fresh gravitational fit that omits
all measurements in each night in turn, initialized at the full solution.
This is an internal test. It does not supply new observations.

## Independent recovery of 2013 TV158 in the dense field

Twelve five- or six-position solutions in the gri block beginning
at row 30,000 trace the same object. Those paths share
[eight measurements](measurements/tv158.csv) on six nights. The
eight-position gravitational fit has a 41.69-day span, 37.05 au
radius and RMS 0.082 arcsec. The entire set agrees with the catalog
orbit of (437360) 2013 TV158 to within 0.21 arcsec.

When predicting unused nights from each separate fit, 20 matches
were found. They are just three distinct positions. Two were used
in other fits. The third, 106292_130495, is a z observation with
catalog flag 2 which failed our original zero-flag requirement.
A direct search within 1 arcsec of the known orbit through 5,333,360
time-matched catalog rows confirms that one additional night.

The [nine observations](measurements/tv158-all.csv) occupy seven
nights. Removing public optical observations within half a day of
any of the nine left 397 of 428 records. Fitting just those 397
predicts the nine to 0.201 arcsec RMS, worst 0.274 arcsec. Five
coincide with a public observation within five seconds. Four on
three nights appear to be additional measurements, including the
flagged point. They have not been submitted.

Replay the blind fit and the independent catalog comparison

```sh
python survey_api.py
python crowded_known.py --frozen
c++ -std=c++17 -O3 parse.cpp -o data/parse
python tv_follow.py --frozen
```

To rederive the associations use the field 28 search above. After
`survey_chunks.py` and `quartet_profile.py` the commands below test
each additional position by itself and all the extra positions
together. The first pass uses two-body refits with RMS below 0.28
arcsec and individual omission errors below 1.15 arcsec. The second
requires negative energy, perihelion at least 10 au, RMS at most
0.25 arcsec, and worst gravitational prediction error under one
arcsecond when dropping each night in turn. The later checks require
the original raw query and exposure table. Exact path indices can
change as public data change.

```sh
python dense_validation.py
python crowded_motion.py
python crowded_confirmation.py
python crowded_known.py
python tv_follow.py
```

## Full gri search in field 28 and nearby control positions

Recomputing all 275,412 selected detections gave an exact match to
every one of the 3,436,544 bytes in the unfinished earlier file,
including its last incomplete line. The earlier cutoff reproduces
10,404 quartets. The full file has SHA-256
`7b1d1b376104c0ba7781acf7574306d0364a3a9a562181f0012593f4790cc9dc`.
The catalog and compiler can affect ordering or low digits.

| Test | Count |
| --- | ---: |
| Endpoint combinations | 8,416,568,007 |
| Quartets passing the initial motion test | 255,728 |
| Orbit grids evaluated after initial quality cuts | 47,588 |
| Elliptic fits with RMS at most 0.28 arcsec | 39,771 |
| Fits with a possible extra night | 4,031 |
| Refit trials including individual and combined extra positions | 4,401 |
| Trials advanced to full gravitational fit | 357 |
| Passing all whole-night omissions | 133 |
| Distinct sets of measurements | 130 |

The [complete summary](measurements/crowded-gri.csv) has one row per
distinct set. One includes a point on a fast-moving track. Of the 129
others, 12 trace 2013 TV158. We propagated the fitted orbits to unused
visits, requiring a gap of more than 0.55 days from every fitted
position, a field radius under 0.85°, separation from the image center
under 1.07° and formal major-axis uncertainty below 1.5 arcsec.
We compared each prediction with eight nearby locations on the same
image, using all combinations of 0 and ±15 arcsec in the two tangent
coordinates. A hit required a measured position within 1.5 arcsec
and estimated V within 1.3 magnitudes.

| Group | Predictions | Central hits | Mean per offset | Range of offset counts |
| --- | ---: | ---: | ---: | ---: |
| 2013 TV158 | 1,872 | 20 | 0 | 0 |
| 117 unidentified sets | 43,275 | 27 | 26.375 | 20–31 |

The counts share many exposures and some fitted positions. The
known body gives an excess. The unidentified group as a whole
looks consistent with accidental matches. The strongest internal
five-night solution, at 66.8 au with a worst withheld error of
0.103 arcsec, has no further match.

Restoring the [27 central hits](measurements/gri-six.csv) from
22 unidentified paths produced [32 refits](measurements/gri-refit.csv),
including both separate and joint trials when more than one position
matched. Five passed the fit and omitted-night tests. They represent
three underlying paths at about 68, 133 and 167 au. All observations
of each path remain in a single season. Two of seven measurements
in the 167 au combination are flagged, and the i magnitudes span
about 1.5 magnitudes. None of the five solutions has a nominal
intersection within 15 arcsec among 8,809,284 anonymous optical
records. Varying distance and radial velocity did not recover
any full supporting groups either. These are unconfirmed associations.

Replay the stored counts and refits. The last two commands are
optional and require the large anonymous file.

```sh
python survey_api.py
python crowded_report.py
python crowded_six.py
python fetch.py
python crowded_history.py --frozen
```

After the field 28 processing described above, regenerate the
tables with `python crowded_report.py --live` and
`python crowded_six.py --live`. The optional
`python survey_speed.py` compares the ordered output and counters
with and without an index of sky-coordinate bins on six complete
z visits. Running with `--jobs 2` before the gri stage ends can
also prepare separate z blocks for the main job.

## A three-season search in the Galactic plane

I tested 13 of the 64 ranked fields. These were the completed
downloads among fields 0–15. Three timed out or disconnected even
on retry. The two selections use the same 914,871 catalog rows.
The search starts from two observations in the middle season and
one on each side. The fifth position can come from the wider sample.

| Selection | Starting rows | Three-season combinations | Refined paths | Other visits tested | Nearby matches | Bound fits below 0.25 arcsec RMS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 34,900 | 194 | 42 | 16,179 | 1 | 0 |
| Relaxed | 159,672 | 18,216 | 4,259 | 999,810 | 22 | 1 |

The second pass admits unflagged sources with minor to major axis
ratio above 0.56, width between 0.56 and 1.64 times the seeing,
magnitude error below 0.17 and estimated V brighter than 23.1.
[Field counts](measurements/plane-summary.csv) include repeated
tests of the same visit for different paths.

[Five positions](measurements/plane70.csv) in field 2 fit a path
at 70.76 au with 0.107 arcsec RMS over 1,185.84 days. The inferred
perihelion is 17.66 au. The estimated absolute magnitude of 2.66
depends on treating the measurements as one body. The added fifth
detection has quality flags. Omitting the first point produces a
2.351 arcsec error. That lies within the 3.659 arcsec formal major
axis under the assumed 0.20 arcsec errors, but exceeds the 1 arcsec
test used here. The covariance describes a fit conditional on the
association being real. It cannot tell us whether it is real.

I shifted each fifth-position prediction to 24 nearby locations
on a 22 arcsec grid. For each match I moved the measured offset back
to the original prediction and repeated the fit with the same cuts.
The [control table](measurements/plane-null.csv) records all 900
matches, including the 22 at zero offset. The shifted searches
averaged 1.875 passing fits apiece. Nineteen of 24 had at least one
passing fit and three gave an even smaller RMS than the unshifted
fit. The trials share data and positions in this crowded field.
These counts show how easily a match arises by chance.

There was no corroborating night. The [nearest matches](measurements/plane70-checks.csv)
among 42,093 time-matched catalog entries were all more than 3 arcsec
away. A [separate query](measurements/plane70-others.csv) allowing
multiple detections within half a day tested 118 predictions on 34
dates. None matched within 1.5 arcsec. The [persistent-source check](measurements/plane70-nearby.csv)
found no catalog object with at least three detections over more
than a year within 1.89 arcsec. The nominal orbit also missed all
8,809,284 anonymous observations in the 15 arcsec search. Some
SkyBoT requests returned no data. Coverage gaps and source blending
limit these checks. I do not classify the path as a discovery.

Replay the saved measurements and offset comparison.

```sh
python survey_api.py
python galactic_report.py
python galactic_case.py --frozen
python galactic_null.py --frozen
```

To repeat the catalog search with a C++ compiler and live services,
run the following after preparing the survey metadata. The last two
commands need the full anonymous archive. A changed catalog may give
different source indices.

```sh
python survey_fields.py
python galactic_report.py --fetch
python middle_pair.py --stop 16
python galactic_wider.py
python galactic_report.py --live
python galactic_null.py
python galactic_case.py --search
python galactic_follow.py
python galactic_ref.py
python fetch.py
python galactic_case.py --frozen --itf
```

## A separate search starting in the z band

I used z-band detections to construct initial paths, then allowed all
available filters when testing other nights. Of 455,390 selected rows
on 177 nights in field 28, the [first 18 completed blocks](measurements/z-blocks.csv)
own [300 starting visits](measurements/z-visits.csv) containing
108,692 detections. Each entire visit belongs to the block containing
its first row. The blocks were scheduled by
estimated workload. They are a nonrandom subset of 76 blocks.
The search used the rest of the field for later positions.

* There were 321,600 starting quartets. Of 8,429 proposed extensions,
  707 reached the full gravitational fit and 257 passed the night
  omission test. There were [247 distinct sets](measurements/crowded-z.csv).
  Four contained members of fast tracks.
* For the 243 remaining paths, 95,983 additional exposure predictions
  gave 64 matches at the predicted locations. Eight nearby offsets
  gave 50 to 65 matches each, averaging 57.25.
* I [restored those matches](measurements/z-six.csv) to 56 paths in
  [71 trials](measurements/z-refit.csv). Nine passed the orbit and
  omitted-night criteria. Two trials used exactly the same six
  positions, leaving eight distinct sets. All eight cover one season.
  The tightest fit, 0.062 arcsec RMS at about 180 au, has two flagged
  detections. Its z magnitudes differ by up to 0.84.
* None of the eight has a nominal match within one arcsecond in the
  8,809,284 anonymous observations. The two looser coincidences for
  the 82 au fit belong to H395046 at T09. Its twelve same-night
  observations show motion of 31.19 arcsec per hour. The wider orbit
  searches did not recover a supporting group for any of the paths.

I looked for [nearby persistent objects](measurements/crowded-neighbors.csv)
with three or more detections spanning over a year. Two of 43 unique
z-search positions and one of 19 gri-search positions lie within one
arcsecond of such an object. At eight comparison positions displaced
by 10 arcsec along one or both axes, the averages were 2.75 and 2.00.
One of nine known 2013 TV158 positions also has a neighbor this close.
The closest approach was 0.497 arcsec for the flagged gri detection
105268_784522 on the 167 au path. Blending merits inspection there.
A nearby catalog entry alone does not establish contamination.

Replay the block totals, refits and neighbor counts from saved tables.
The last two commands repeat the optional anonymous-observation search.

```sh
python survey_api.py
python red_blocks.py
python crowded_six.py --band z
python crowded_neighbors.py
python fetch.py
python crowded_history.py --frozen --band z
```

To repeat on raw data, run the field 28 pipeline through
`crowded_confirmation.py` as above. Run `python red_blocks.py --live`
to select the saved blocks, followed by
`python crowded_six.py --band z --live`. The option
`python red_blocks.py --freeze` writes a new snapshot under the work
directory once all completed blocks have been audited.
`python crowded_neighbors.py --fetch` repeats the live catalog query.

## Do accidental matches survive gravitational fitting?

I kept the same seeds, exposure times and filter limits from the
completed gri search and first 18 z blocks. I excluded known and
fast paths before making [the comparison](measurements/comparison-hits.csv).
For each of eight displacements on the 15 arcsec grid I subtracted
the displacement in the same tangent plane from each matching
[observation](measurements/comparison-six.csv). I then repeated
the full fit and omitted-night checks on those synthetic positions.
With multiple matches I tested each separately and the group together.

| Search | Fit attempts across all offsets including zero | Distinct passing sets at zero | Counts at eight displaced locations |
| --- | ---: | ---: | --- |
| gri | 265 | 5 | 4, 2, 3, 1, 4, 6, 3, 1 |
| z | 568 | 8 | 12, 5, 5, 6, 8, 11, 8, 8 |

All 103 zero-offset trials reproduce the original fit RMS and
decisions. The [833 fit results](measurements/comparison-refit.csv)
count several combinations on the same path. The z controls average
7.875 distinct passing sets. Five controls produced at least as many
as the real data. The best z fit at 0.062 arcsec is tighter than the
best in any of the eight comparisons. The small number of overlapping
controls limits any significance estimate.

To check that fit for further support I also searched the public
catalog without requiring a single detection or the original quality
cuts. I allowed objects spanning less than half a day and corrected
the start times of matched singletons to mid-exposure. Of
[498 predictions on 57 other dates](measurements/red-180-dates.csv)
and [3,581 nearby objects](measurements/red-180-objects.csv), 695
entries had compatible dates. Only one was within 1.5 arcsec. That
was the already tested flagged source 106804_309525 at 0.558 arcsec.
Combining it with the other six puts three flagged measurements in
the seven-point fit and misses one withheld night by 1.096 arcsec.
The 57 dates are in or near the original season. This provides no
new independent confirmation or reliable size estimate.

Replay the two comparisons. The optional refit repeats all 833
solutions from the stored measurements. The fetch option repeats
the live query with local survey metadata.

```sh
python survey_api.py
python crowded_offsets.py
python red_follow.py
python crowded_offsets.py --refit
python red_follow.py --fetch
```

After running the raw search, `python crowded_offsets.py --collect`
regenerates the comparison data. The compact checks use the stored
tables and do not need either of the last two commands.

## Six more z blocks

The [next six blocks](measurements/z-next-blocks.csv) yielded 124,639
quartets and [85 more distinct sets](measurements/z-next-audit.csv).
Three include fast movers. The other 82 gave 13 central matches in
28,092 tests versus 13–19 at each offset. Only one of the
[14 more refits](measurements/z-next-refit.csv) passed. Its
[six z positions](measurements/z-next-positions.csv) span 127.85
days, with 0.222 arcsec RMS and a worst withheld error of 0.898
arcsec. Its distance near the fit epoch is 69.91 au. Two positions
are flagged and the magnitudes span 1.73. The nominal trajectory
has no matches in the anonymous archive. A [wider search](measurements/z-next-history.json)
tested 146 nearby orbital states, with 21 observations in the search
region and no supporting group. These positions cover only one season.

Across all 24 of 76 completed z blocks, 405 starting visits contain
143,749 detections. From 446,239 quartets I retained 332 distinct
sets, seven with fast tracks. The remaining 325 yielded 77 matches
in 124,075 predictions, compared with 68–84 at displaced positions.
Of 85 total extension trials, ten passed and nine used distinct sets
of observations. None has support from another season. The earlier
18-block comparison is kept separately so that its trial selection
and control counts stay reproducible.

Run `python survey_api.py` and `python red_extension.py` for the
additional refits or `python verify_extension.py` for all 19 checks.
To repeat the full live history search at the same checkpoint,
run the field 28 pipeline through the same 24 blocks and then

```sh
python red_blocks.py --freeze
python crowded_six.py --live --band z
python fetch.py
python crowded_history.py --band z
python red_extension.py --live
```

The input rows for each visit are assigned as a unit. To resume,
retain completed files under `epoch/blocks28`. The remaining 52 z
blocks and the other 51 ranked Galactic fields are open. None of the
associations reported here has been submitted to the Minor Planet Center.

## Eris as a control in the Zwicky Transient Facility archive

I chose a circular field of radius 1.5° around (26.4°, −1.25°) because
Eris crosses it. The search received no orbital elements, source IDs
or predicted positions. The choice of field makes this a positive
control. It cannot measure the discovery rate in unselected sky.

The [ALeRCE TAP service](https://science.alerce.online/services/accessing-data-tap/)
returned 38,333 positive [ZTF](https://www.ztf.caltech.edu/ztf-alert-stream.html)
rows from objects spanning less than 0.6 day, with PSF magnitude
between 14 and 22. I removed duplicate alert IDs, required magnitude
above 15, error below 0.25 and a real/bogus score above 0.48 or deep
score above 0.68. I excluded sources within 1.4 arcsec of a detection
more than a day away. The 32,554 remaining positions cover 1,774
exposure times. Positions use the broker's MJD and observatory I41.

For four-night combinations within 55 days I applied the same
projective geometry as for DECam with the observer changed to Palomar.
A small C++ collector keeps a count and the best quartet per point,
ranking by residual plus 2 divided by span in days. It groups sets
that share a measurement. This avoids writing millions of repeated
combinations to disk. It reproduces the original counts, support and
group membership on 23,663 combinations from nine smaller tests.

There were 3,478,405 accepted combinations but just nine groups with
[661 distinct positions](measurements/ztf-control.csv) on 386 nights.
Starting with the group covering most nights and adding one predicted
group at a time gave a bound gravitational fit spanning 3,025.73 days
with 0.1425 arcsec RMS. The fitted barycentric distance was 95.948 au
at MJD 59130.517 TDB. After withholding each season and initializing
the fit from a different season, the [omitted positions](measurements/ztf-omissions.csv)
had 0.147 arcsec RMS and a maximum miss of 0.622 arcsec. These errors
test repeat prediction conditional on group membership. Grouping and
field selection used the whole survey. The tests do not demonstrate
completeness at lower brightness or independence from selection.

Only after linkage did the orbit check use the MPC catalog. Propagating
(136199) Eris from its catalog orbit gives a 0.157 arcsec RMS difference
from these positions. The formal uncertainties assume independent
0.20 arcsec errors and can underestimate shared systematics.

Run the saved checks with a C++17 compiler. The final two commands are
optional for a live TAP search. Live rows and catalog orbits can change.

```sh
python survey_api.py
python ztf_check.py
python ztf_fit.py
python ztf_tracks.py
python ztf_fit.py --live
```

Data credit goes to the Zwicky Transient Facility and the ALeRCE
broker. The saved rows are measurements used for this control, with
their original alert and object identifiers. Sources with the same
object ID can come from different exposures.

## A lighter single-alert search and its limits

The wider ZTF pass uses only the [broker's object table](https://science.alerce.online/services/accessing-data-tap/).
For a single detection the mean position and first epoch give a
position and time without a join on the detection table. Only
`ndet=1` and a positive difference flag enter this initial screen.
The search removes repetitions within 1.4 arcsec across more than a
day. A constant placeholder in the shared geometry array disables
magnitude differences. It must never be used as real photometry.

To test this cheaper search I selected six fields of radius 1.5°
around known bodies. The [field ledger](measurements/ztf-stages.csv)
counts 226,900 singletons before cuts and 201,554 after. The search
joined four-night paths within 75 days. To limit accidental bridges
I fit the most frequently linked half of each group with five or
more nights, starting with at least six positions if available.
I re-admitted measurements near the fit and joined agreeing groups
as in the earlier test. Only after fitting did I compare the result
with the target orbit. A match here means within 1.25 arcsec of
the numerical propagation. Eight offset paths displaced by 12 arcsec
along one or both axes gave zero matches across the six fields.

| Target | Nearby singletons before cuts | In groups | Recovered in one orbit | Groups joined | Orbit RMS in arcsec |
| --- | ---: | ---: | ---: | ---: | ---: |
| Eris | 337 | 311 | 311 | 8 | 0.151 |
| Sedna | 4 | 0 | 0 | 0 | — |
| Gonggong | 0 | 0 | 0 | 0 | — |
| Makemake | 237 | 237 | 237 | 5 | 0.081 |
| Orcus | 76 | 76 | 76 | 4 | 0.211 |
| Varuna | 42 | 37 | 31 | 2 | 0.174 |

All 655 positions retained in these four orbits match the relevant
control. This tests performance in the chosen fields. The 696 matches
are a conditional denominator, heavily weighted toward the brightest
objects. Missing alerts and the other loss mechanisms make it
inappropriate to extrapolate a detection efficiency for the outer
Solar System. Sedna had two nearby detections four days apart and
two others in different years. One of the four has an unspecified
positivity flag. The four-night window cannot recover that pattern.

The [saved subset](measurements/ztf-members.csv) contains the union
of grouped rows and catalog matches, sufficient to refit and check
the associations. It excludes the rest of the background. Repeat
the six live queries to regenerate the field counts and background
comparison. Default calls are sequential and paced. Use a fresh
data directory for a new catalog snapshot.

```sh
python survey_api.py
python ztf_controls.py
# Optional live search
python ztf_sweep.py --stop 6
python ztf_review.py --stop 6
python ztf_controls.py --live
```

## Two nearby nights at either end of a sparse arc

I used the Sedna control to design a search for a pair of nights
1.4–9 days apart, plus two other nights at one end of the timeline.
The two remaining gaps must each exceed 175 days, with total span at
most 1,200 days. Seasons are year bins centered approximately on
opposition. A bound on orbital speed gives the range of inverse
distances allowed by the pair. I intersected that interval with
those allowed by both additional dates, then applied a perspective
and gravity correction. Unlike the previous test, this search
keeps objects whose positivity flag is missing until the original
detections can be checked.

Of 38,189 eligible positions, 14,423 short pairs survived motion
cuts. The search found 12,496 three-season quartets, including 6,622
with bound two-body solutions beyond 53 au and RMS below 0.34 arcsec.
One of these joined the four positions previously identified as near
Sedna. A full gravitational fit places them near 84.11 au with
0.167 arcsec RMS over 771 days. All four are positive detections.
Three are associated with 90377 in the broker's Solar System table.
This is a retrospective test designed around a known missed object.
The individual orbit elements are poorly constrained by four points.

For all 6,622 hypotheses I searched 8,573,147 additional exposure
predictions inside the field, excluding a margin of 20 arcsec.
The [measured offsets](measurements/sparse-nearby.csv) give 28
matches within 2.5 arcsec. Eight controls displaced by 11 arcsec on one
or both axes gave 23–40 each. The [28 refits and one control](measurements/sparse-trials.csv)
use [113 positive detections](measurements/sparse-photometry.csv).
The [full-fit results](measurements/sparse-refit.csv) include three
trials below 0.30 arcsec RMS for bound paths with perihelion above
8 au. Two use the very same points. The other predicts every omitted
point within 0.862 arcsec despite a 2.13 magnitude range in the
approximate V proxy.

The [broker's cross-matches](measurements/sparse-solar.csv) explain
why the low errors alone do not suffice. All 24 distinct five-point
sets contain at least two different designations within the 1.5
arcsec threshold in [ALeRCE's ZTF Solar System table](https://tap.alerce.online/tableinfo/ztf.ss_ztf).
The last example has five different matches. These associations
are useful evidence of contamination and are not independent orbit
determinations. A missing cross-match provides no evidence of novelty.

Replay the short list from the saved points, including both C++
stages, the offset comparison and the full gravitational refits.
The small subset cannot recreate the full survey denominator.

```sh
python survey_api.py
python ztf_case.py
```

Rebuild the field with the live ALeRCE service.

```sh
python ztf_sparse.py
python ztf_extra.py
python ztf_follow.py --control
python ztf_identify.py --live
```

## Testing outside the field with night-long alert groups

I split the public [ALeRCE ZTF archive](https://science.alerce.online/services/accessing-data-tap/)
by detection count. The first sample requires at least two detections
within a span of 0.012 to 0.4 day. I used the reported mean position
and the midpoint of that time interval as a proxy for one measurement.
These coordinates need checking against the individual alerts. The
other sample has exactly one detection per object ID. Here an object
ID describes an alert association. A moving body can produce many IDs.

In six control cones of radius 5.5 degrees I rejected negative and
recurrent sources, retained indeterminate signs for later checks and
searched for four dates within 105 days. I linked the best supported
groups in each field without using the known orbit. I then predicted
the single alerts in the original 1.5 degree cones. The position gate
was 1.25 arcsec. A new date here means a different integer UTC MJD.

| Control | Training positions | Matching single alerts | Alerts on new dates | New dates | RMS of matches |
|---|---:|---:|---:|---:|---:|
| Eris | 123 | 337 | 332 | 253 | 0.159″ |
| Makemake | 50 | 237 | 232 | 149 | 0.091″ |
| Orcus | 11 | 72 | 72 | 60 | 0.446″ |

Eight shifted paths per orbit yielded zero matches. These are selected
controls and the RMS is conditional on passing the gate. Sedna,
Gonggong and Varuna had only 1, 0 and 7 eligible positions respectively
near the expected track, with no recovered group for any of the three.
See the [counts](measurements/nightly-tests.csv), [training positions](measurements/nightly-train.csv)
and [matched alerts](measurements/nightly-test.csv). The column V in
the training table is a constant used in the geometric search.

### Sedna across the cone boundary

The reverse experiment started with the 6,622 four-date paths from the
smaller Sedna field. I tested 489 independent alert groups between 1.5
and 5.5 degrees. There were 1,371,252 in-field predictions after the
time and footprint cuts. A fixed 20″ radius missed Sedna. After
inspecting this failure on the control I widened the preliminary
radius to 210″ and recomputed the [156 close approaches](measurements/ellipse-tests.csv)
using gravitational integration and propagated covariance.

The screen requires a bound orbit, perihelion above 8 au, RMS below
0.34″, minor and major prediction errors below 2″ and 40″ and a
two-dimensional normalized offset below 3. I add 0.20″ per coordinate
in quadrature for the new observation. I also tested shifts of ±15,
±30, ±45 and ±60 arcsec along the minor axis. Both the tuning and the
finite outer radius limit statistical interpretation.

* The sole unshifted match lay 33.653″ away. The two prediction
  uncertainties were 31.812″ and 0.544″, giving a normalized offset
  of 1.059. The later group contains two positive detections. Fitting
  the six individual positions on five nights over 1,810.09 days gives
  0.267″ RMS at 84.12 au. The independent catalog orbit of Sedna
  predicts all six to 0.310″ RMS.
* One shifted test also passed. The corresponding pair contains
  one negative difference detection. Its ID cannot serve as a pair
  of confirmed positive measurements.

See the [shortlist](measurements/ellipse-short.csv), [input](measurements/ellipse-inside.csv),
[external groups](measurements/ellipse-targets.csv) and
[original detections](measurements/ellipse-photometry.csv). These
calibration runs do not establish a new object.

Replay the fitted paths and qualifying predictions with the saved data.

```sh
python survey_api.py
python ztf_transfer.py
python ztf_external_check.py
```

For a live rebuild, after the basic orbit inputs, run the commands
below. The archive can change. A full search also needs a C++17 compiler.

```sh
python ztf_sweep.py --stop 6
python ztf_nightly.py --stop 6
python ztf_transfer.py --live
python ztf_sparse.py
python ztf_outside.py
python ztf_ellipse.py
python ztf_external_check.py --live
```

## Three false positives with five nights apiece

I adapted the Sedna search to the NOIRLab Source Catalog at W84. The
initial pair can be 1.4 to 65 days apart at either end of a four-date
arc of up to 1,800 days. The other two nights must have gaps of at
least 175 days. I require three observing seasons, a range above
53 au after elliptic refinement, RMS under 0.30″ and a spread below
or equal to 1.35 mag after approximate color adjustments. The search
then predicts a fifth night within 2.5″ and 1.35 mag of the seed
median. The fifth night can extend the arc. I refit each distinct set
with gravity and omit each night in turn.

These are [four selected fields](measurements/edge-examples.json)
from a continuing search. They illustrate two ways to reject apparently
bright objects. None of the three new associations holds up. All
12 passing five-position sets in the control field use only nine
previously recovered observations of Gonggong.

| Field | Arc in days | Nominal distance | RMS | Worst omitted night | Evidence against association |
|---|---:|---:|---:|---:|---|
| 32 | 2,189 | 155.77 au | 0.198″ | 0.761″ | 2012 SQ47 and 2007 ET133, two independent nondetections |
| 42 | 1,124 | 104.19 au | 0.179″ | 0.528″ | 2009 TM15 and 2009 ST44, motion on the final night |
| 104 | 1,475 | 106.78 au | 0.196″ | 0.502″ | Fast pair, three independent nondetections, one blended point |

For field 32 the [SkyBoT matches](measurements/edge-asteroids.csv)
have offsets of 0.086″ and 0.237″. Both predicted visual magnitudes
are within 0.03 of the approximate V estimates. For field 42, the
exposures immediately before and after 578976 independently predict
the middle position to 0.065″. They give 39.37″ per hour versus 1.43″
for the purported distant body. In field 104 two consecutive images
give 15.82″ per hour versus 1.13″. The possible 2008 ST345 match has
a large reported positional error of 12.18″. Treat that identification
as tentative. None of the three paths has a nominal counterpart
within the 15″ preliminary window in the 8,809,284-row anonymous archive.

I requested other nights from the [Legacy Surveys viewer](https://www.legacysurvey.org/viewer/).
The positions were fixed before measuring the flux. Each injection
adds a point source displaced using the formal orbit covariance and
0.15″ extra uncertainty per axis. Each column counts recoveries
above five noise units in 256 trials on the same background.

| Field | Exposure | Expected mag | Actual signal / noise | Nominal | One mag fainter |
|---|---:|---:|---:|---:|---:|
| 32 | 239349 | 21.00 | −0.27 | 256 | 256 |
| 32 | 696268 | 20.76 | −0.03 | 256 | 256 |
| 104 | 251817 | 21.55 | −1.38 | 249 | 230 |
| 104 | 499397 | 21.55 | 1.31 | 256 | 256 |
| 104 | 372567 | 21.55 | 0.46 | 256 | 256 |

Three prior attempts in field 32 lacked the target frame in the
returned data. The first request in field 104 failed. Only the five
usable frames enter the comparison. See the [field 32](measurements/edge-32-8-injections.csv)
and [field 104](measurements/edge-104-16-injections.csv) measurements,
[orbit inputs](measurements/edge-positions.csv), [paths](measurements/edge-paths.csv)
and [adjacent images](measurements/edge-support.csv).

Run the first two commands to check the fits, motion, predicted
coordinates and recorded recovery counts. The last two repeat the
image requests and injections.

```sh
python survey_api.py
python south_examples.py
python south_images.py 32 8 --replay
python south_images.py 104 16 --replay
```

To rerun the matching from the live catalog, use
`python survey_fields.py` followed by the commands below. The
optional audit requires the anonymous archive from `python fetch.py`.
The live SkyBoT response can change. Exposure and trial IDs refer to
the saved run.

```sh
for i in 32 42 103 104
do
    python survey_download.py --start "$i" --stop "$((i+1))"
    python south_edge.py --start "$i" --stop "$((i+1))"
done
for i in 32 42 104
do
    python south_audit.py "$i" --remote
done
```

## A third season for the ZTF recovery of Rumina

I examined the first 18 non-control ZTF cones, indices 6 through 23.
These [fields](measurements/rumina-fields.csv) have 1,392,691
single-detection entries. Sign and recurrence cuts retained 1,198,198.
The four-date search found 345 sets in 239 groups and tried 243
whole or reduced group fits.

Two groups were first identified with (145451) Rumina from the
distant-object catalog. I tested whether a comparison without names
could also find this pair. This is a retrospective check on the same
fields. The saved [92 orbit estimates](measurements/rumina-training.csv)
and [376 measurements](measurements/rumina-members.csv) used in the
comparison omit the identifications.

* Of 1,461 unordered pairs with gaps between 135 and 1,590 days, only
  one passed. Each group predicts the other with its orbit covariance
  plus 0.35″ per coordinate. I tested both directions. I required a
  median miss under 1,200″ and a median normalized offset below 8 before
  joint fitting. The joint orbit must be bound with perihelion above
  8 au, RMS below 0.35″ and maximum error below 1″.
* Both directions recovered the 13-position association. Those 11
  nights spanned 396 days. The orbit predicted another eight alerts on
  eight different dates, including two more than 180 days before the
  training data. The gate was 1.5″. Eight tracks shifted by 12″ on
  either or both axes yielded no additional matches.
* All [21 detections](measurements/rumina-positions.csv) have positive
  difference flux. They span 19 nights and 771.88 days in three
  seasons, with joint RMS 0.261″. Of 507 lines for Rumina returned by
  the MPC observation service, 501 were usable optical positions. The
  [eight I41 times](measurements/rumina-dates.csv) ended in 2019. None
  coincides with the ZTF exposures measured here.
* I fitted 455 archived optical records before 2023 independently of
  the ZTF positions. That orbit [predicts all 21](measurements/rumina-prior.csv)
  at 0.291″ RMS, worst 0.783″. These are possible additional
  measurements of a known object. Other data releases could already
  include them. No discovery or submission is claimed.

Replay the pairing, external-date measurements and prior prediction
using the archived fits. The pair comparison takes longer than the
other checks.

```sh
python survey_api.py
python ztf_compare.py
python ztf_rumina.py
python rumina_prior.py
```

For the full live run first use `python fetch.py` to prepare the
archive parser and `python survey_api.py` for orbit inputs. Then run
the following. The live measurement audit uses the recorded
identification to isolate Rumina for follow-up. The separate pair
comparison does not read names in its scoring step. The broker and
MPC data can change.

```sh
python ztf_sweep.py --start 6 --stop 24
python ztf_review.py --stop 24
python ztf_compare.py --live
python ztf_rumina.py --live
python rumina_prior.py --live
```

## A moon of Neptune in two independent searches

A blind search in the [SkyMapper Southern Survey DR4](https://skymapper.anu.edu.au/how-to-access/)
returned a track with 18 positions over 130 days. Its fitted orbit
as a minor planet looked plausible at 29.94 au with 0.287″ RMS.
In ZTF, the first 18 wider non-control fields gave four groups of
four to 22 positions each, also near 30 au. No catalogued distant
minor planet explained them.

All five groups trace **Nereid**, a moon of Neptune. I checked the
[SkyMapper centroids](measurements/skymapper-nereid.csv) and
[ZTF groups](measurements/ztf-nereid.csv) against
[JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)
target 802 at stations Q55 and I41. In ZTF the offset from Neptune's
barycenter ranged from 87″ to 442″. A narrow veto around the planet
would miss the moon.

I then requested the original detections. Each catalog group has at
least one measurement within 1.5″ of the satellite prediction.

| Survey | Retrieved rows | Within 1.5″ | Distinct accepted exposure times | RMS of accepted rows |
|---|---:|---:|---:|---:|
| [SkyMapper](measurements/nereid-sky.csv) | 44 | 43 | 43 | 0.167″ |
| [ZTF](measurements/nereid-ztf.csv) | 93 | 93 | 91 | 0.222″ |

SkyMapper timestamps use the image date plus half the exposure
time. One g detection with magnitude error 0.378 was 1.760″ away.
Including it raises the SkyMapper RMS to 0.313″. The ZTF detections
all have positive difference flux. Two exposure times occur twice.
No new distant minor planet is established here.

### Search coverage and controls

I ranked fields using 116,641 exposure records before inspecting
source detections. The [first 18 SkyMapper fields](measurements/skymapper-fields.csv)
include three control fields and 15 ranked cones. I selected compact
time ranges from the [DR4 master table](https://skymapper.anu.edu.au/table-browser-standalone/dr4/)
and excluded close counterparts in Gaia, PS1, Legacy Surveys and
NSC. The initial counts include rows before this last cut in the
three control fields, where the cuts were applied locally. There
were 214,210 eligible positions from 248,523 returned rows. The
nightly ZTF sample from [18 non-control fields](measurements/nightly-survey.csv)
retained 45,761 out of 49,539 alert groups.

The four-date SkyMapper pass within 140 days also recovered Eris
on five dates. A second search beginning with two dates in each
of two seasons started from 132,192 higher quality positions. Its
1,245 preliminary associations gave 641 refined orbits including
Orcus. There was no fifth position passing the cuts in 455,918
in-field predictions. Eight shifted tracks per orbit gave three
matches in total. The independent catalog predictions agree with
the [Eris and Orcus positions](measurements/skymapper-controls.csv)
to within 0.36″. The bright controls do not measure sensitivity
to faint objects.

Replay counts, control fits and satellite comparisons.

```sh
python survey_api.py
python sky_validation.py
python sky_moon.py
python ztf_moon.py
python satellite_check.py
```

For the live selection and the separate satellite queries use the
following after preparing the ephemeris. The service results and
ranked centers may change. The two satellite scripts use the saved
field indices. The SkyMapper script also uses a group ID specific
to this run.

```sh
python skyfields.py --stop 18
python skyfit.py
python skypairs.py
python ztf_nightly.py --start 6 --stop 24
python sky_moon.py --live
python ztf_moon.py --live
python satellite_check.py --live
```

## Complete field 28 search with z-band starting positions

The final [52 blocks](measurements/z-last-blocks.csv) extend the
previous 18 and six. Together they cover 455,390 detections in
1,492 visits. The enumeration tested 18,732,085,929 combinations
of four positions. It retained 1,126,401 quartets for the next stage.
These counts include correlated trials.

Of 17,241 proposed extensions, 1,443 reached gravitational fitting.
507 passed the omitted-night test, giving 488 distinct sets of
positions. Seven overlap fast tracks. For the remaining 481,
170,575 predictions gave 114 matches. The eight offset tests produced
93 to 113 each, averaging 101.5. After 127 refits of 99 paths,
18 trials passed and 15 distinct sets remained. They cover just
75 to 146 days each. None of the eight additional passing trials
gained support in the search of anonymous observations.

The least variable of the 15 sets had six unflagged positions
over 126.7 days. Its nominal orbit at 109.6 au fit to 0.246 arcsec
RMS. I checked [346 other exposures](measurements/red-109-dates.csv)
on 41 nights with predicted uncertainty below 1.5 arcsec.
On 36 of those nights at least one nominal depth exceeded the
expected brightness by over half a magnitude. Among [2,669 objects](measurements/red-109-objects.csv)
from small cones, 366 were compatible in date and none lay within
three arcseconds. This check includes sources merged within half a
day. It cannot exclude losses in chip gaps, persistent blends or
catalog cuts. No convincing multi-season candidate emerged.

Replay all 127 gravitational fits, the prediction counts, and the
additional cone check from the archived measurements with

```sh
python survey_api.py
python red_complete.py
python red109.py
```

For a full run, use the field 28 pipeline above through
`crowded_confirmation.py`, including all z blocks. Then run

```sh
python red_blocks.py --freeze
python crowded_six.py --live --band z
python crowded_history.py --band z
python red_complete.py --live
python red109.py --live
```

## An eleven-year fit built from persistent light sources

I paired two public [Rubin alerts from Fink](https://api.lsst.fink-portal.org/)
0.8 to 125 days apart with two older [NSC DR2](https://datalab.noirlab.edu/data/nsc)
positions separated by 175 days or more. I searched in both directions
on the sky, without constraining orbital inclination. The recent pair
constrains the distance. The older two observations must be consistent
with that range and a common radial velocity. The first screen uses
approximate gravitational acceleration and a bound on escape speed.
A two-body fit then precedes numerical integration with the Sun and planets.

The [23 completed fields outside COSMOS](measurements/exchange-counts.csv)
include 28,682 recent rows and 565,975 older rows counted with reuse
across searches. Rubin selection uses approximate V brighter than 23.25,
or 22.5 for tile 24. DECam starts brighter than 22.5. Among 313,705
eligible Rubin pairs, the code evaluated 9,386,578,433 combinations with
two older positions. 2,430 passed the initial profile. 1,333 passed
the two-body step. An extra visit within 2.5 arcsec and 1.35 mag of
the seed median gave [nine matches](measurements/exchange-tests.csv).
The eight comparison directions gave 7 to 20 matches each.
In an isolated circular-orbit test, 3,067 of 3,072 simulated sets of
four measurements passed both initial cuts. This is conditional on
those measurements already existing at the right times and brightness.
It does not measure survey completeness.

One fit in field 23 passed every night omission. Its 4,041.8-day arc
has four seasons, a nominal distance of 65.8 au and 0.215 arcsec RMS.
The first four positions predicted the 2015 position within 0.468 arcsec
with a gravitational fit. This fifth position was selected in the search
and needs further verification. The five approximate V magnitudes span 1.89.

* Four of the five positions lie within 0.38 arcsec of
  [persistent sources](measurements/exchange-persistent.csv) with
  10 to 38 detections over more than six years. They also coincide
  with strong light in [Legacy Surveys images](measurements/exchange-references.csv).
  The centers of the two Rubin difference detections lie 0.88 and
  0.20 pixels from the corresponding template sources.
* For the other DECam visits, I checked short-lived catalog objects
  along 28 predicted positions on ten nights. None matched within
  1.5 arcsec. Individual Legacy Surveys downloads did not yield the
  requested DECam frames. SkyBoT gave no table for any of the five
  directions. This provides no identification evidence.
* Of 32 earlier [Pan-STARRS image requests](measurements/exchange-requested.csv),
  24 passed the image checks and 17 had usable pixels on the predicted
  track. Among 428 displaced controls, [69 scored at least as high](measurements/exchange-stack.csv)
  as the nominal orbit. Allowing a shift along the main uncertainty
  axis gave 149 of 428 controls at least as high.

I reject this association. Its apparent orbital precision is compatible
with picking unrelated detections. It lacks independent image support.

Replay the nine geometric screens, gravitational fits and held predictions
from the saved measurements. The optional second run retrieves the six
Rubin stamps and 32 Pan-STARRS images, repeating the image analysis.

```sh
python survey_api.py
python exchange_report.py
python exchange_report.py --pixels
python exchange_recovery.py
```

To repeat the full search, prepare the Fink cone tables with
`fink_archive.py` and `fink_search.py` and the southern and Galactic
field tables as above. The file lists reflect surveys available at run
time. Live results may change. The dense script also starts COSMOS,
which is excluded in this report.

```sh
python exchange.py
python exchange_dense.py
python exchange_follow.py
python exchange_id.py 23 74 --remote
python exchange_extra.py 23 74 --remote
python exchange_background.py 23 74 --remote
python exchange_images.py 23 74 Rubin
python exchange_images.py 23 74 PS1
```

## Looking for a fifth night in independent ZTF samples

I searched [43 fields](measurements/ztf-few-counts.csv) using positive
single detections with reported magnitudes of 16 to 21.5, filtering
on photometric errors and real/bogus scores. I excluded any row with
an association at 0 to 2 arcsec in the ALeRCE solar-system table.
I then removed close reference blends and recurrent positions from
the initial search.

From 598,201 rows, 523,142 positions entered the pairing stage.
The 3,141 four-night fits surviving the brightness check gave
2,504,400 additional in-field predictions. Three matched within
2.5 arcsec. Eight displaced controls gave 5 to 16 each.
None of the [three five-night trials](measurements/ztf-few-trials.csv)
passed the orbit, brightness and omitted-night checks together.

The best RMS was 0.134 arcsec over 804 days. Its approximate V
magnitudes span 1.66 and its worst omitted-night miss was 1.27 arcsec.
[SkyBoT at Palomar](measurements/ztf-few-foreground.csv) places
(397117) 2005 VE102 and (52161) 4302 T-1 within 0.309 and 0.220
arcsec of its first two measurements. Both were moving over 33 arcsec
per hour. A missing broker association is weak evidence of novelty.

A second sample used 30 wider fields of repeated alerts spanning
part of a single night. Across [62 overlapping field pairs](measurements/ztf-few-links.csv),
4,029,321 predictions gave 1,028 coarse matches. I propagated
positional uncertainty using finite differences. Ten matches warranted
full gravitational prediction. One passed in a displaced control,
none at the nominal position.

A separate blind four-night search within the wider fields gave nine
groups. Four were Nereid, as described above. The other five, in
field 35, initially caused the gravitational integrator to fail.
All [67 grouped positions](measurements/ztf-pluto.csv) agree with
the DE440s Pluto-system barycenter within 0.85 arcsec after accounting
for light time and observatory location. Their times span 1,605 days.
I now compare against Pluto before fitting a test particle subject to
Pluto's gravity. The comparison uses approximate nightly means and
does not resolve individual components of the system.

Replay the three gravitational refits and Pluto comparison with

```sh
python survey_api.py
python ztf_screen.py
```

For the live queries and uncertainty checks, use

```sh
python ztf_blind.py --stop 49
python ztf_nightly.py --start 6 --stop 36
python ztf_cross.py
python ztf_veto.py 24 1 --remote
python ztf_pluto.py --live
```

## The COSMOS extension and a decisive test in a DECam image

In this denser direction I limited the two recent Rubin detections to
approximate V brighter than 21.25. I combined 567 recent positions with
50,013 DECam positions. The 7,139 recent pairs led to 8,512,604,981
four-position tests and 22,395 refined preliminary trajectories.
Of 22,591,672 predictions inside the comparison regions, 813 matched
within the adopted position and brightness cuts. Eight comparison
shifts gave 712 to 1,029 matches each.

Only [one of the 813 trials](measurements/cosmos-trials.csv) passed
the orbit and night omission tests. Its nominal distance was 83.45 au
and inclination 162.5 degrees. Five positions spanning 3,963 days
in four seasons gave 0.209 arcsec RMS with no omission worse than
0.564 arcsec. A [sixth position](measurements/cosmos-six.csv), from
a Rubin z exposure outside the initial brightness selection, lay
0.483 arcsec from the prediction. Including that point gives
0.253 arcsec RMS and a spread of 2.36 mag in approximate V. Cross-band
conversion, especially from u, is uncertain.

Three different checks argue against a common distant body.

* Two of the 68 positions of the unlinked group RL00UJn come
  within one arcsecond. The [whole night's motion](measurements/cosmos-itf-test.csv)
  measures 38.50 arcsec per hour. The trial predicts 2.05.
* The NSC search of 150 exposures over 37 additional nights returned
  no short-lived catalog object within 1.5 arcsec. In 24 usable
  Pan-STARRS images, 252 of 428 [comparison tracks](measurements/cosmos-stack.csv)
  scored at least as high as the prediction.
* I measured the predicted position in [DECam exposure 637212, chip S26](measurements/cosmos-check-legacy.csv).
  The nominal r magnitude from the five initial positions is 20.47.
  The measured signal is −0.77 times the empirical noise. I drew
  256 positions from the propagated covariance with an added
  0.15 arcsec per coordinate, and inserted a normalized model
  of the stellar profile. The fixed-position filter recovered
  [all 256 above five times the local noise](measurements/cosmos-check-injections.csv)
  at the nominal flux and again one magnitude fainter. This tests
  the adopted orbit and brightness model in this exposure.

I reject the association. A close prediction in a crowded field
requires corroboration in independent images. The measurements
allow the following replay. The default checks the six fits eligible
for omissions. The other two options rerun the independent image
experiment and the complete set of gravitational fits.

```sh
python survey_api.py
python cosmos_check.py
python cosmos_check.py --pixels
python cosmos_check.py --all
```

For the original search, use the same inputs and scripts as the
previous Rubin–DECam run. Run `exchange_dense.py` followed by
`exchange_follow.py`. Use tile 1, trial 5768 for the identification,
background and imaging scripts. `python exchange_motion.py` checks
the observed motion and the additional Rubin position.

## Searching the short groups in Pan-STARRS1

A singleton cut discarded an entire set of observations in a test near
Eris. The [MAST DR2 catalog](https://catalogs.mast.stsci.edu/docs/panstarrs.html)
had grouped twelve detections from four nights into six entries.
I therefore looked for small groups. I used their mean positions and
epochs only for initial discovery. I then fetched their
[individual exposure times and positions](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812397/PS1%2BDetection%2Btable%2Bfields).

The [six pointings](measurements/pan-control-fields.csv) were chosen
using known bodies to test sensitivity. The linkage uses no object
name or catalog orbit. The query selects two to six detections, up
to two stack detections and up to 0.09 arcsec reported RA uncertainty.
Of 59,771 rows, 57,668 had usable positions and photometry.
Initial quartets used 19,033 groups from one filter with no stack
detections and additional photometric cuts. I searched three seasons
using one pair separated by 1.4 to 60 days at either end of an arc.
748 preliminary fits beyond 52 au predicted other positions. I expanded
the matches into groups and refit the actual individual detections.

| Body | Exposures | Nights | Seasons | RMS in arcsec | Worst error leaving a season out |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Eris](measurements/pan-0-0-dates.csv) | 39 | 17 | 4 | 0.045 | 0.162″ |
| [Sedna](measurements/pan-1-0-dates.csv) | 18 | 9 | 4 | 0.078 | 0.157″ |
| [Gonggong](measurements/pan-2-0-dates.csv) | 20 | 7 | 4 | 0.099 | 0.330″ |

The table incorporates the [MAST time scale](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391) correction described below.

All 36 short groups show motion in the direction predicted from
other nights. In every case the measured displacement agrees better
with the prediction than with zero motion. One of 40 detections
attached to Eris groups occurred 430 days outside its group epoch.
A time cut of 0.20 days excluded it before orbit fitting.

These leave-one-season-out errors measure consistency on already linked
data. They do not represent a blind discovery rate. The three shorter
distance controls did not pass the same multi-season search. The
separate four-night search produced one short group in the Haumea
pointing. Makemake had no matching position in the selected mean
catalog rows. I am treating these results as positive and negative
controls.

Recompute the 77-position validation from the saved inputs with

```sh
python survey_api.py
python pan_report.py
```

The following commands repeat the live pilot. The first two demonstrate
the effect of using the singleton table and the individual detections
in the small Eris cone. The larger fields use the mean catalog with
groups selected by multiplicity. The last steps retrieve individual
detections for the recovered groups, then redo the fits.

```sh
python pan_single.py
python pan_positions.py
python pan_fields.py --stop 6
python pan_search.py
python pan_exact.py
python pan_refit.py 0 --live
python pan_refit.py 1 --live
python pan_refit.py 2 --live
```

### Five apparently precise dates in the Galactic plane, field 30

This is a rejection. The relaxed search of field 30 linked five NSC
singletons over four seasons across 2,172 days. It tested 87,115 predicted
locations from 1,008 refined seeds. The sole five-point fit has 0.076
arcsec RMS and predicts each omitted date within 0.371 arcsec. But all
five positions participated in selection. Its distance of 113.66 AU,
inclination 147.8 degrees and nominal perihelion 2.04 AU are conditional
on the identification. The brightness also varies
by 1.52 magnitudes after approximate color corrections.

One of 24 displaced prediction grids had a better fit at 0.053 arcsec
RMS and 14 produced a passing fit. Away from the training dates, 31,418
local positions gave no additional match within 3 arcsec. The survey
singleton checks on eleven dates gave a minimum of 6.28 arcsec. The
individual measurement query recovered 454 rows from 25 exposures on
ten dates. Its request for MJD 56835 failed and is excluded. All five
measurements within 1.5 arcsec were 1.5 to 2.6 magnitudes brighter than
predicted. They belong to three sources with 28, 34 and 53 detections
over at least 1,782 days each. Crowding or blending could hide a faint
object. There is no independent confirmation here. No anonymous track
matched the fit in the local archive.

Replay the fit, omissions, displaced grid statistics, individual
separations and source history joins from the saved tables with

```sh
python survey_api.py
python plane114.py
```

To repeat the field search and remote tests, use the following after
building the anonymous track archive as above. The live tests require
the public services to respond. The internal name plane70 in the
case-specific temporary directory refers to the original pilot's table
format. The saved tables for this test use plane114.

```sh
python galactic_fields.py --start 30 --stop 31
python plane_extension.py
python plane_check.py --remote
python plane_identity.py
python plane_visit.py
python plane_neighbors.py
```

### Simultaneous detections expose a false Pan-STARRS path

The first six untargeted fields (6 through 11) contained 72,101 catalog
groups, of which 69,824 had usable epochs and photometry. The original
search retained 548 preliminary orbits and tested 3,921,918 predictions.
A closer-distance pass allowed mixed filters, limited V to 15.5–21.9,
and required mean RA errors below 0.065 arcsec. With a four-point
distance estimate between 34 and 53 AU it retained 3,056 orbits and
tested 12,853,779 predictions. These totals count correlated tests.
The two passes had two and three on-target matches respectively, versus
1–5 and 4–10 per displaced control. See pan-initial.json.

The sole five-group survivor was in field 8 in the original pass. It
had a nominal distance of 61.5 AU and 0.34 arcsec RMS over 1,126 days.
The last group has **no exposure** within 5.25 days of its average
date. Two of its measurements are simultaneous with the fourth group,
274.8 arcsec away, in images 64251445 and 64252945. All three actual
positions miss the orbit by at least 274 arcsec. The apparent fifth
night does not exist. A comparison against actual times is part of
the test even if the mean positions look plausible.

In control field 5 the new pass found Haumea. These revised values
come from `python pan_time.py`. The original `pan_review.py`
replays the initial search using catalog time as supplied. The 14 detections on
seven nights give 0.028 arcsec RMS with the UTC correction. The displacement in each of the
seven pairs agrees better with the omitted-night prediction than with
stationarity. The maximum night error is 0.117 arcsec rounded up.
Removing the entire middle season opens a gap and increases the error
to 12.72 arcsec, with a modeled major-axis uncertainty of roughly
60 arcsec. The controls show the limits of short arcs and of using
mean positions. Orcus had only five dates and the closer search missed
it. Makemake contributed no qualifying groups in its cone.

Replay both examples without querying MAST with

```sh
python survey_api.py
python pan_review.py
```

Repeat the live search and check exact exposure times with

```sh
python pan_fields.py --stop 12
python pan_search.py
python pan_closer.py
python pan_review.py --live
python -c "from pan_refit import run; from pan_closer import where; run(5,live=True,base=where)"
```

### Complete five-night search across 108 DECam fields

The shorter pair can be at either end of the three-season arc. In
107 fields, this search started with 6,654,109 NSC rows, refined 78,786
seeds and tested 10,261,145 predictions. There were 638 centered matches
and 572–658 per offset grid. Of 584 distinct five-point associations,
15 passed the omitted-night test. These are exactly the 12 Gonggong
subsets and three rejected cases from the four-field report above.

Field 56 required a separate pass in 24 blocks, partitioning the
endpoint loop in both time directions. From 361,138 rows, 151,197
survived the broad cuts and 27,717 were usable as initial positions.
I moved the pairwise brightness filters earlier in the computation.
173,446 refined seeds produced 125,284,298 predictions. There were
7,536 centered matches versus 6,865–7,404 per displaced grid, with
strong dependence among seeds. Of 7,311 trials, 7,244 have unique
sets of positions. All 29 passing sets are distinct.

* Ten contain an observation on a fast track. Fitting only the other
  points of that track predicts the disputed position within 0.281
  arcsec at a speed of at least 14.68 arcsec per hour.
* Thirteen others have [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)
  coincidences within 0.283 arcsec with faster objects. The 17 matches
  have predicted speeds above 6.3 arcsec per hour.
* The remaining six have no additional selected detection on a separate
  night within 3 arcsec. In 109 PS1 image measurements, 91 have a
  finite value at the predicted location. None of the fixed trajectory
  stacks stands out against the 428 local controls. This test by itself
  does not exclude faint objects.

| Nominal AU | Nearest unused night, arcsec | Usable PS1 values | Fixed score | Controls at least as high | Controls matching the best peak |
|---:|---:|---:|---:|---:|---:|
| 307.91 | 4.08 | 15 | 0.63 | 122 | 59 |
| 54.30 | 5.27 | 10 | 1.35 | 45 | 263 |
| 76.08 | 5.96 | 16 | −0.13 | 225 | 13 |
| 114.73 | 3.15 | 16 | −0.94 | 347 | 362 |
| 59.53 | 13.70 | 19 | 0.35 | 155 | 231 |
| 97.79 | 3.01 | 15 | −0.50 | 294 | 163 |

The final column compares each control's own maximum over the same
241 trial offsets to the target maximum. The 76 AU peak occurs away
from the predicted track and 13 controls reach it. The astrometric
selections and these multiple trials do not justify a discovery.

Replay the 44 gravitational fits, fast tracks and image statistics
from the retained measurements with

```sh
python survey_api.py
python south_report.py
```

After preparing the original NSC fields and anonymous MPC archive,
repeat the larger live analysis with

```sh
python south_edge.py
python south_chunks.py
python south_batch.py --remote
python south_stack.py 0 328 --count 22
python south_remaining.py
python south_report.py --snapshot
```

### Linking ZTF detections across the northern survey

This completes the cross-field comparison over 103 untargeted fields
(6 through 108). I tested 233 starting groups containing 1,040 unique
single-detection positions. Of 9,821 possible time-separated pairs,
33 directed proposals reached the joint integration step. The 32 that
passed reduced to 16 distinct sets of positions and four components
after joining sets that shared an observation. I used the positions
and preliminary states for the comparisons. The catalog identities
are assigned after linking.

The four fitted trajectories predicted 116 more alert positions in
the same survey, outside the starting groups, within 1.0 arcsec. None
of the eight displaced trajectories per object had a match within
the original 1.5 arcsec window. These positions are excluded from
the initial fit but come from the same underlying survey. They do
not constitute an independent survey or a count of new discoveries.

| Identification | Initial positions | Additional positions | New dates | Total nights | Seasons | Full RMS, arcsec |
|---|---:|---:|---:|---:|---:|---:|
| (145453) 2005 RR43 | 55 | 42 | 38 | 84 | 6 | 0.192 |
| (84922) 2003 VS2 | 66 | 54 | 48 | 104 | 6 | 0.196 |
| (145451) Rumina | 13 | 8 | 8 | 19 | 3 | 0.261 |
| (445473) 2010 VZ98 | 24 | 12 | 12 | 36 | 4 | 0.184 |

All 274 positions agree with their respective known orbits within
0.80 arcsec. The Rumina subset overlaps the earlier report. The
saved data allow replay of both the selection and the additional
astrometric tests. Newer catalog elements may change the final
identification residuals.

```sh
python survey_api.py
python ztf_joins.py
```

Repeat the archive retrieval and the complete test, including the
displaced controls, with

```sh
python ztf_sweep.py --start 6 --stop 109
python ztf_review.py --stop 109
python ztf_joins.py --live
```

### An independent recovery of GCT0072 in a database of slow tracks

I started with the [DECam Asteroid Database DR2](https://datalab.noirlab.edu/data/decam-asteroid-database).
The archive returned 6,666 individual measurements on 2,094 short
tracks with reported rates under 6 arcsec per hour. I reconstructed
the midpoints from the exposure starts and durations, then fitted a
line on each local tangent plane. The median absolute difference from
the reported speed is 0.026 arcsec per hour. The group magnitude is
only a proxy for ranking. It is not independent photometry of every
exposure. An empty identification field is insufficient to establish
novelty.

I searched the NOIRLab Source Catalog around the paths allowed by
the three measurements of **G5sJ2Bj**, on 2015 June 21 and 22.
A grid in distance and radial velocity retained 4,165 bound states
with sky-plane RMS below 0.32 arcsec. The camera pointings and depths
gave five [possible dates](measurements/dad-0072-options.csv) at
other times that season. I queried the four highest ranked by number
of usable exposures then by patch radius. Several distinct sources
can land in the same predicted patch. No detection in the small
June 24 patch passed the proximity cut.

**This is a previously reported object.** Four positions coincide
in time to 0.54 seconds and on the sky to 0.064 arcsec with
[Gioele Cerati's GCT0072 measurements](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/mpc_all_20261210_wave2_part11_part1_catalog_objects.psv).
His [catalog](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv)
lists a diameter range of 189–327 km.

I reserved all five nights in the recovered sample. Fitting just the
five other published positions on four nights from March 2015 to
August 2019 gave 0.065 arcsec RMS. The resulting orbit predicts 14
of the [20 measured positions](measurements/dad-0072-search.csv)
within 0.328 arcsec. Six nearby points fall more than 22 arcsec
away. Of the 14 matches, ten do not appear in the linked ten-row
GCT0072 subset. This comparison makes no claim about their availability
elsewhere. The first to last measured displacement on May 24 was 1.003
arcsec versus 0.919 predicted, and on June 22 it was 4.603 versus
4.596. The shorter May 21 pair has a larger motion discrepancy of
0.369 arcsec. I make no size inference from the recovery.

Recompute the identification, withheld positions and motion with

```sh
python survey_api.py
python dad_0072.py
```

To reconstruct the database query and search patches, run

```sh
python dad_inventory.py
python dad_tracks.py
python dad_patch.py --stop 1 --limit 4
python dad_0072.py --live
```

Use the optional scripts dad_screen.py and dad_profile.py in that
order after constructing the anonymous MPC archive to repeat the
broader selection. The first tests optical coincidences within 1.5
arcsec and 130 seconds at W84, then integrates nearby Distant.txt
orbits. The second profiles a grid of distances and radial velocities
for unmatched groups. The DAD rate and brightness limits are screening
choices. The 28 to 400 AU profile grid, 0.15 arcsec error model and
bounds on residuals do not yield precise distances for short tracks.

### How many apparent three-season links survive the foreground check?

I took 339 DAD groups with no assigned MPC ID, no close ITF match and
no Distant.txt prediction within the five arcsec median cut. I required
an admissible distance above 29 AU under the approximate rate screen,
RMS below 0.48 arcsec and a bright-end magnitude proxy below 7.4.
I allowed DAD at any of three dates and included 54,198 anonymous MPC
visits, including single measurements. With a 70-day gap parameter the
pivot search tried 337,347,404 triples. Its 73 preliminary fits all
span three opposition seasons. The [seed states](measurements/dad-focus-seeds.csv)
and [350 measured positions](measurements/dad-focus-obs.csv) allow
the gravitational fits to be repeated without the large archive.

Both the rapid integration and DOP853 differential correction retained
47 fits (RMS < 0.50 arcsec, worst < 1.40, positive a, q > 8 AU, r > 29
AU and median visit magnitude minus 10 log10 r at most 6.85). This
magnitude is for screening only. The 47 fits reused just ten different
DAD groups. For eight groups, used by 45 fits, the [IMCCE SkyBoT
matches](measurements/dad-focus-skybot.csv) are within 0.296 arcsec
and agree in vector motion to 0.187 arcsec/hour or better. Two groups
are the same asteroid, 2015 FV107. The approximate search of the MPC
isolated file, using an eight arcsec radius and requiring more than
140 days from each of the three dates, gave one extra position 3.79
arcsec away. Its seed uses a DAD group matching 2016 FK86.

| Remaining seed | DAD group | Fitted distance (AU) | RMS (arcsec) | Chi squared / degrees of freedom | Error on withheld DAD (arcsec) |
|---|---|---:|---:|---:|---:|
| 29 | G3Ih1Iq | 45.68 | 0.260 | 18.8 / 12 | 908–909 |
| 61 | GAlX1J8 | 60.75 | 0.457 | 31.5 / 8 | 1233–1235 |

Fitting just two visits is underconstrained. The table reports local
solutions initialized from the full fit, with major-axis uncertainties
exceeding 14,000 arcsec for those DAD predictions. No held visit gives
a precise confirmation. The two blank SkyBoT cones are inconclusive.
There is no supported new dwarf planet in this test.

Replay all fits and leave-one-visit-out checks with

```sh
python survey_api.py
python dad_result.py
```

To rerun the live screening from public inputs, the longer sequence is

```sh
python fetch.py
python tracks.py
python dad_tracks.py
python dad_screen.py
python dad_links.py --gap 70 --focus
python dad_validate.py --gap 70 --focus
python dad_ids.py
python dad_result.py --freeze
```

The last command rebuilds the local evidence files. Archive updates
can change the selection and row indices. The optional dad_foreground.py
checks a separate list ranked by apparent motion and brightness.

### A six-night 2014 recovery connects FUJ51Xp, GCT0063 and C674

After the GCT0072 search I followed a four-position DAD group with
DECam astrometry on April 30 and May 1, 2014. A grid of bound orbits put the
object in four 15 arcsec search circles on April 23–26. The NSC DR2
measurement table yielded 12 positions compatible with the track.
This [six-night sample](measurements/dad-0063-search.csv) spans 7.86
days. A fit of only a few days cannot give a reliable diameter.

I compared the group with two public reports.

* Gioele Cerati's [GCT0063 observations](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/mpc_all_20261210_wave2_part11_part1_catalog_objects.psv)
  include 20 positions from 2015, 2016 and 2023. Fitting only these later
  data gives 0.110 arcsec RMS, a = 45.385 AU, q = 36.364 AU and
  i = 23.10 degrees. Predicting backward gives a median error of
  0.096 arcsec and maximum of 0.215 arcsec on the 16 withheld positions.
* Zesen Huang and the OpenRSI Astronomy team's [DECam candidate
  C674](https://huggingface.co/datasets/huangzs/decam-tno-candidates/tree/8a4843a7ce89b6bf69aca327899eda2b490d9e92/bodies/C674)
  ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) has ten
  positions. The same orbit predicts them within 0.458 arcsec. Some
  2015 exposures overlap the training set, so this is an identity check.

Four of the 16 recovered positions coincide with the GCT table and
two with C674, including one shared by both. Eleven are absent from
both linked tables under a ten second and two arcsec coincidence rule.
The object has an earlier public claim. The two reported size ranges
are 186–322 km and 160–226 km. Neither supports 400 km.

To replay with the later-season orbit and the pinned prior data, run

```sh
python survey_api.py
python dad_0063.py
```

For the underlying search and an approximate prior check against the
broader OpenRSI sample, run these after survey_api.py

```sh
python dad_tracks.py
python dad_patch.py --start 1 --stop 2 --limit 4
python dad_0063.py --live
python dad_cards.py
```

The last script uses the published rounded heliocentric elements for
coarse selection and then checks actual W84 measurements separately.
It finds 53 group–card pairs inside 150 arcsec, with 12 direct
coincidences in six groups within 15 seconds and 1.5 arcsec. Different
exposure lists often prevent direct comparisons. FUJ51Xp itself has
no direct DAD measurement in C674, even though its other nights match.

### A 16-billion-triple search and the Sloan repeat check

The inclusive DAD search allows previously matched and reported
tracklets as inputs. It combines 1,774 DAD groups with 54,198 archived
visits, using a 140-day gap parameter. Of 16,086,623,920 triples,
255,763 reached orbit correction and 205,631 passed the gravitational
fit cuts described above. These counts include alternative associations
of the same visits. Of the 84,673 surviving fits without an assigned MPC ID
or nearby Distant.txt match, 84,626 include DAD detections already in
the isolated file and 47 are from the earlier focused search.

In the full sample the eight arcsec search for another date found 3,099
orbit–position pairs. Of these, 56 were within one arcsec. I retrieved
the other exposures with the same temporary name and telescope within
0.52 days of each match. Refitting whole visits gave 16 four-season
solutions from 2,044 trials. Twelve contain assigned or catalog-matched
DAD observations. In the remaining four, pairs of DAD reductions share
the exact same exposure times, leaving two distinct paths.

| DAD reductions | RMS (arcsec) | Distance (AU) | Withheld DAD miss (arcsec) | Sloan anchor | Other Sloan nights | Median offset (arcsec) |
|---|---:|---:|---:|---|---:|---:|
| FFPm1J4 / AVX11Qf | 0.490 | 58.21 | 25.49 | s42c14 | 19 | 0.115 |
| AVU11Ih / FFMs1If | 0.472 | 47.67 | 55.59 | s38345 | 17 | 0.213 |

The first path's rough H of 5.35 made it worth checking. Both paths
depend on a position in the Sloan Digital Sky Survey at which light
recurs over more than nine years. I searched
[SDSS DR18 SkyServer](https://skyserver.sdss.org/dr18/) within
7.8 arcsec of the first optical point in each of six early visits.
The table counts distinct nights at least 30 days away, with one
detection per run inside 0.5 arcsec and r-band error below 0.25 mag.
The recurrent sources have median r of 20.83 and 21.19. This undermines
both identifications, particularly given the large errors predicting
the omitted DECam visits. A blend cannot be excluded. The other four
cones show no equivalent repeat. Eight SkyBoT queries returned no table.

The [16 fits](measurements/dad-four-orbits.csv),
[97 positions](measurements/dad-four-obs.csv) and
[159 Sloan rows](measurements/dad-four-sloan.csv) are included.
Check with a second integrator, omit each visit and test repeat light

```sh
python survey_api.py
python dad_audit.py
python stripe_stars.py
```

To reconstruct from the public inputs prepared for the previous search

```sh
python dad_links.py
python dad_validate.py
python dad_wide.py
python dad_four.py
python dad_audit.py --freeze --live
python stripe_stars.py --live
```

The last two commands refresh the evidence tables. The optional
`python dad_survey.py --limit 3` checks additional NOIRLab camera fields.
A field pointing alone does not establish coverage by a working CCD.

### Searching unmatched drift scans in Stripe 82

I used the [SDSS DR18 public SQL service](https://skyserver.sdss.org/dr18/)
to select individual Sloan scans with [SURVEY_BEST](https://www.sdss4.org/dr14/algorithms/resolve/)
set. Bit 9 identifies detections absent from the survey's primary
observation of that position. An unmatched detection may still appear
in multiple scans. The
[SDSS moving object notes](https://faculty.washington.edu/ivezic/sdssmoc/sdssmoc2.html)
give the row-dependent timing correction. I used TAI in the r filter,
added 3.0471 × 10⁻⁷ day per row, then converted to UTC. The fitted
row and column rates in degrees per day give approximate eastward and
northward rates in these equatorial fields.

The first six fields deliberately include regions crossed by known
bright bodies. Of 10,639 rows, 9,955 survived quality and repeat
checks. Two complementary searches used the same input.

* The four-date search found no groups in 126-day windows. A separate
  search across three observing seasons found 13 initial orbits that
  passed the two-body refinement. None gained a supporting fifth
  position that passed gravitational fitting.
* For the rate search 634 point sources have usable colours and measured
  rates between 0.35 and 6.8 arcsec/hour. I tested 1,775 pairs with
  compatible brightness and colour, 0.75 to 117 days apart. At each
  trial distance the motion connecting the two positions must be
  physically possible and reproduce both measured rates within 1.6
  arcsec/hour. Four pairs pass this approximate screen.

| Pair | Interval (days) | Outcome |
|---|---:|---|
| Field 1 | 58.83 | A PS1 stack detection is 0.234 arcsec from the first position at similar brightness. No secure link. |
| Field 2 | 17.88 | Both positions match 2004 UX10 within 0.118 arcsec. |
| Field 5 | 19.88 | Both positions match 1998 SN165 within 0.107 arcsec. |
| Field 5 | 2.00 | Both positions match main-belt asteroid (150188) 1998 MT16 within 0.392 arcsec. |

The last pair admits apparent bound solutions between 44 and 72 AU
on a finer two-date grid. There is no PS1 stack source within five
arcsec of either position. Yet the SkyBoT predictions for the same
asteroid on both nights are only 0.294 and 0.391 arcsec away at
heliocentric distances of about 2.53 AU. This is a reason to test even
a bright two-date pair against foreground objects. Separately, the
catalog check recovers seven measurements of five named distant bodies
including Ritona, 2003 UZ413 and 2010 RE188. All seven agree with
propagated Distant.txt positions to 0.15 arcsec on the search snapshot.
This comparison measures positional agreement, not survey completeness.

Repeat the pair selection, bound grids and control propagation using
the [rate sample](measurements/sloan-motion.csv), [controls](measurements/sloan-controls.csv),
[foreground check](measurements/sloan-foreground.csv) and
[stack comparison](measurements/sloan-stack.csv)

```sh
python survey_api.py
python stripe_report.py
```

The optional live procedure starts with six queries separated by
pauses. Catalog revisions, missing tables and service limits may affect
fresh downloads.

```sh
python stripe_controls.py
python stripe_scan.py --end 6
python stripe_search.py
python stripe_pairs.py
python stripe_check.py 1 5
python stripe_recover.py 1 2 5
python stripe_report.py --freeze
```

The optional --itf flag of stripe_recover.py uses the MPC archive
prepared by fetch.py. Its grid intersections are leads for testing,
not detections. The optional stripe_follow.py searches other runs,
including primary detections. The rate thresholds and coarse grid
can miss real objects.

### Three COSMOS orbits tested on independent DECam images

I fit the five discovery positions for each of three proposed orbits. I used
the resulting positions and uncertainties to test images from other dates
in the [Legacy Surveys DR10 viewer](https://www.legacysurvey.org/viewer/).
The two DECam-only orbits were among the six remaining cases in field 56.
The mixed Rubin and DECam orbit is trial 5768. Its first test in exposure
637212 is included here once. The other six position tests are additional.

| Solution | Barycentric distance in au | Exposure numbers | Signal at prediction in units of local noise |
|---|---:|---|---|
| 56-0-328 | 307.91 | 177345, 177732 | −0.54, +0.27 |
| 56-8400-546 | 97.79 | 177345, 615556 | +0.45, +0.72 |
| 5768 | 83.45 | 637212, 730388, 637197 | −0.77, −0.34, +0.59 |

In six cutouts I added a stellar profile at 256 random offsets per
position drawn from the fitted prediction covariance plus a 0.15 arcsecond
floor per axis. I measured at the original fixed coordinate each time.
All 1,536 trials exceeded five local noise units at the assumed brightness,
and all did so again one magnitude fainter. One of the two cutouts for
177345 was too small for this test. These trials reuse the same backgrounds.
They test sensitivity at the stated flux and with the assumed orbital
errors. They cannot measure survey completeness. I reject these three
bright interpretations. Four other field 56 cases lack usable new images
in this pass.

Run `python survey_api.py && python cosmos_repeat.py` to refit the orbits,
check the predicted positions and read the recorded measurements. Add
`--images` to the last command to fetch the cutouts, remeasure the signals
and repeat all injections. The wider exposure search in
`south_extra_images.py` uses the local survey metadata from the earlier
field 56 search. The compact replay needs only the files in this repository,
the three public reference inputs and, for the image step, the viewer.

### Five nights before the published arc of C733

I propagated the astrometry in the
[OpenRSI Astronomy DECam candidate release](https://huggingface.co/datasets/huangzs/decam-tno-candidates/tree/8a4843a7ce89b6bf69aca327899eda2b490d9e92)
(CC BY 4.0, Huang et al.) to candidate associations from the
[NOIRLab DECam Asteroid Database](https://datalab.noirlab.edu/data/decam-asteroid-database).
The matching statistics and orbit fits here are my calculations. Of 53
proposed associations with 47 reported objects, 40 short tracks with 138
positions agree to within one arcsecond at every exposure for public fits
below 0.35 arcseconds RMS. These cover 39 objects. Just 12 of the 138
positions also match a public time to within 15 seconds. Only two tracks,
C674 and C733, have all exposures more than 0.6 days from the public data.

For [C733](https://huggingface.co/datasets/huangzs/decam-tno-candidates/tree/8a4843a7ce89b6bf69aca327899eda2b490d9e92/bodies/C733)
I fit the ten 2015–2019 positions alone. The four 2014 measurements of
FUJ01ca agree to within 0.744 arcseconds. I used the short 2014 track to
choose five nearby nights in the NOIRLab Source Catalog DR2. Three yielded
ten additional detections with comparable photometry. On MJD 56772 bright
sources occupy the prediction area. The original ten-point orbit predicts
all fourteen earlier detections to within 0.872 arcseconds. The residuals
share a systematic offset, as expected for an uncertain extrapolation.
After including the four FUJ01ca positions, the maximum error at the ten
omitted catalog positions drops to 0.254 arcseconds. This tests the orbit
on measurements excluded from that fit. The sky search itself was guided
by FUJ01ca. The four nights with repeated measurements show displacements
consistent with the predicted vectors to within 0.156 arcseconds.

The 24-position fit has RMS 0.141 arcseconds and extends the published arc
by 279.24 days to 1,937.94 days. Its barycentric semimajor axis is 43.52 au,
eccentricity 0.1503 and inclination 4.94 degrees. I identify the 2014
positions with this previously reported object. Its published H of 7.52 and
diameter estimate of 132–186 km do not support a dwarf planet claim.

Run `python survey_api.py && python dad_card_fit.py && python dad_733.py`.
The last step fetches the ten public positions at the pinned revision.
Use `python dad_card_fit.py --refit` to repeat the propagation of all 47
candidate cards with the archived DAD inputs. With the earlier DAD tracks
and exposure metadata in place, `python dad_733.py --search 5 --freeze`
rebuilds the nearby-night search and its input file from the live archive.

### New Subaru arc ab1034 and 15 public Rubin detections

The [MPC isolated tracklet file](https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz)
changed between my downloads. The snapshots used here have SHA-256 digests
`c1f6125647b4f93141f37917bb6ff4695f7caacb2682f6001b86bf8dbbd78094`
and `f6c7abe5f8179fa62066d0b744417be51cecfb9d19bdab6ea7eb51482c24ac37`.
I compared parsed optical measurements, retaining multiplicities and ignoring
line numbers. Of 8,801,052 measurements in the second snapshot, 8,796,915
were unchanged and 4,137 entered. Another 12,555 left the file. A change
can reflect reprocessing or reidentification. The measurements themselves
can be many years old.

Of 1,183 new groups, 38 tracks comprising 144 positions passed the slow
motion and observer velocity screens. All 38 come from Subaru (T09).
I checked the 33 from MJD 61150 against 33,438 public Virgo-region rows
from the Fink broker, ALeRCE and the earlier MPC archive. The brokers
can carry the same Rubin exposures. The test keeps one of each alert ID.
The velocity and orbit filters left 92 potential associations to four
Subaru tracks. I tested all 2,606 pairs of potential partners separated
by at least 86.4 seconds within each set. Two solutions passed, both
involving ab1034, two overlapping sets of Rubin dates and a common alert.

I fit the union of three Rubin measurements with all four Subaru positions
under solar-system gravity. The RMS was 0.049 arcseconds. I queried the
[ALeRCE TAP service](https://science.alerce.online/services/accessing-data-tap/)
for a 0.16 degree radius around the predicted February path. Of 9,483
returned measurements after selection, the fit predicts twelve additional
distinct visits within 0.439 arcseconds, including six on MJD 61095, a
date absent from the initial solution. This is a positional search in
the same underlying Rubin survey. Repeated visits can share calibration
errors. These detections span only a single observing season.

| Joint solution | Value |
|---|---:|
| Positions, nights, span | 19, 4, 59.17 days |
| RMS and largest residual | 0.133 and 0.260 arcseconds |
| Barycentric distance at fit epoch | 47.93 au |
| Approximate median V-band absolute magnitude | 7.43 |
| Diameter for geometric albedo 0.04 to 0.25 | 87 to 217 km |

The nominal orbital elements can change substantially as the radial
velocity varies. The size calculation uses representative filter offsets
and a phase coefficient of 0.14 magnitude per degree. A 400 km diameter
would require an albedo near 0.012 under these assumptions. I see no basis
for adopting that value. The object is a plausible extension of a public
short track and does not qualify as a dwarf planet candidate. The nearest
nominal MPC distant-body position is over 430 arcseconds away at each of
the four daily checks. This preliminary screen cannot establish novelty.

I inspected three Fink difference cutouts. The source in
170032927115575305 has an ambiguous free centroid. Removing that position
leaves an RMS of 0.133 arcseconds and a distance of 48.01 au. The other two
free centroids lie within 0.6 pixel of their stamp centers. The Rubin
catalog reliability values are low, so the agreement of repeated visits
and the independent telescope is important.

Run `python survey_api.py && python daily_regression.py && python daily_test.py && python daily_support.py --images`.
This tests the file comparator, refits the 2,606 combinations using retained
inputs, predicts the other positions and measures the discovery stamps.
Use `python daily_1034.py --live` for the expanded query. For the full search
supply the first snapshot to `fetch.py` as described above and put a second
snapshot under `epoch/update/itf.txt.gz` in the same data directory. Run
`python daily_change.py` and `python daily_rubin.py` with Fink cone 2 and
`python rubin_groups.py --start 1 --stop 2` prepared first. Input archives
change. The saved subset preserves the association tests independently of
the current contents of the isolated file.

### Four-season test of short Rubin groups

I selected individual positive measurements from public Rubin DIA groups
with 2–8 detections spanning 0.006 to 0.4 day. I used the ALeRCE band
lookup and converted Rubin midpoint times from TAI to UTC. The first 30
cones left 7,173 measurements in 3,133 groups after photometry and timing
cuts. Of these, 72 groups with 189 detections met the astrometric, motion
and brightness filters for time-separated links. The rate filter includes
observer velocity and permits a range of bound distances.

For each group I tried to find two more epochs in the isolated MPC visits
and the earlier DECam Asteroid Database sample, in either time order.
I fit the individual positions of each promising combination and then
searched for a fourth observation in the isolated archive. Each nearby
observation triggered a check of the full visit at its observatory.

| Fields | Triple trials | Seeds | Fitted paths | Fourth positions within 8″ | Distinct visit tests | Passes |
|---|---:|---:|---:|---:|---:|---:|
| 0–17 | 825,306,704 | 2,572 | 1,791 | 49 | 28 | 0 |
| 18–29 | 1,386,080,889 | 18,672 | 16,768 | 962 | 405 | 1 |

The one pass links the Rubin group 171141194250190876 to s18f70,
0db8b2 and 133f81. Eight positions over 9,089.86 days give a retrograde
fit near 80.6 au with RMS 0.353 arcseconds. I reject this association.

* The maximum errors on omitting each whole visit in time order are
  22.87, 2.89, 16.55 and 330.90 arcseconds.
* A persistent source in the Legacy Surveys DR10 stack is within
  0.19 arcseconds of the first Sloan position. Its central filtered light
  is over 52 times the local noise scale in all four bands.
* The other three dates in the local ALeRCE cone have no measurement
  closer than 288 arcseconds to the fitted predictions. Detection limits
  and exposure coverage are unknown, so this alone is inconclusive.

Run `python survey_api.py && python rubin_80.py` for the archived
eight-position fit, visit omissions, recorded stack measurements and
checks of the nearest returned alert per visit. For live queries first
reconstruct the wider search. Use `python rubin_groups.py --stop 30`,
then run `python rubin_cross.py` and
`python rubin_cross.py --start 18 --first 30` with the DAD ranges,
Fink visit index and MPC inputs from above. Run
`python rubin_four.py cross-0-18-90 cross-18-30-90` and
`python rubin_80.py --live --rubin` if the same association is recovered.
The file and broker contents change over time.

## R125. Search individual Rubin exposures in the February 2026 fields

I used public [ALeRCE TAP](https://science.alerce.online/services/accessing-data-tap/) Rubin difference detections. The 14 overlapping cones include a calibration pointing near the R123 ab1034 trajectory. No orbit, proposed measurement IDs or designation entered the seed selection. The times are converted from TAI to UTC. Start with positive unassigned detections above the flux cuts, remove close repeats on different dates, and try three dates with compatible brightness, bound transverse motion and a parallax-dependent bend. Some fields have hundreds of measurements of one object. For tiles 2 and 4–13 the seeding step uses each ID's first and last detection each night. Support then uses all selected measurements.

Across fields including overlap I counted 408,713 input rows, 141,451 after filtering, 178,047,184 endpoint combinations, 13,300 triplets and 940 sets with six or more supporting exposures across at least three dates. The short-arc gravitational range and range-rate grid retained 73 hypotheses after overlap suppression within fields, perihelion and RMS cuts. Some hypotheses reuse observations. The grid distances are provisional. Individual field and orbit tables are in measurements/virgo-*.

* 58 hypotheses use an ID showing fast motion that night. One more includes a source that recurs at the same location. Seven remaining fits have a reference observation within 0.47 arcsec of a catalogued object. Together they contain 578 distinct measurements across five known-object associations. An eighth catalog neighbor overlaps the fast group.
* Five others combine fragments of fast trails spanning multiple IDs. I require at least eight distinct visits, a fitted speed above 8 arcsec/hour, travel above 2 arcsec, RMS below 0.23 arcsec and two shared detections. Each failed on two dates. Tile 2 case 1 looked like seven detections at 59.49 au with 0.248 arcsec RMS. Its first and last dates actually share four and two positions with 46 and 52 position trails moving 19.60 and 19.87 arcsec/hour. A four-point accidental alignment at ab1034 shares only one position. Such alignments are insufficient for rejection.
* The last two fits recover the identical 15 distinct Rubin measurements of ab1034 in overlapping fields. The short February arc alone prefers 49.51 au and permits a wide interval. The more informative joint solution with Subaru from R123 implies a much smaller body. No new candidate passes.

Replay the count, trail slopes and two range fits with `python survey_api.py && python rubin_blind.py`. Recollect and regenerate with the commands below in a clean data directory. This requires the live public service and a C++17 compiler. New alerts and revised catalogs can change the counts.

```sh
python survey_api.py
python rubin_stream.py --stop 14
python rubin_triplets.py
python rubin_consensus.py
python rubin_audit.py
python rubin_trails.py
python rubin_blind.py --freeze 0 14
```

## R126. January observations of 2026 DK64 and two tests of brighter COSMOS paths

Nine overlapping Rubin pointings around COSMOS (tiles 14–22) provided 242,292 unassigned rows. We kept 121,268 after brightness, morphology and stationary-repeat filtering. The R125 search tried 248,647,269 endpoint pairs and found 31,485 triplets, 4,165 supported sets and 322 short-arc fits. These counts include field overlaps and many variants of the same path. The first checks flagged 250 for speed and eight more for repeated locations. Four of the remainder had close catalog neighbors, including two matches near 2025 YC23. A further 48 had at least two detections belonging to a fast trail of eight or more visits. This leaves 12 fits and ten distinct detection lists.

The catalog screen put tile 16 case 16 about 7.3 arcsec from 2026 DK64. I checked that association using its 142 published February positions from the [MPC observations API](https://data.minorplanetcenter.net/). These nine previously unlinked January detections are a different set from the four-position experiment reported earlier. A February-only gravity fit predicts the January measurements to 4.31–4.94 arcsec, inside the formal major-axis uncertainty. Adding January 17 alone predicts all four remaining detections on January 18–19 within 0.256 arcsec. Dropping any one of the three January dates gives at most 0.276 arcsec error. The 151-point fit has RMS 0.166 arcsec and increases the observed interval from 7.08 to 38.97 days, all in one season. These checks condition on a path already selected using the three January dates. They support a proposed precovery of a catalogued object.

I then propagated the ten other distinct detection lists into a deduplicated pool of 206,114 alerts from 1,562 visits. I profiled distance and radial velocity including bound grid points within nine chi-square units of each seed solution, sampling up to 400 of those states plus the nominal state. The search uses a coarse positional envelope and exact visit times for nearby alerts. Four dates across three paths have a match within 1.5 arcsec of a sampled orbit. All three paths include fragments of shorter fast trails. The 95.95 au fit in tile 21 case 10 has a nominal miss of only 0.826 arcsec on a new date. The extra alert lies on a 77-visit trail moving 32.67 arcsec/hour with RMS 0.047 arcsec.

The 116 au path in tile 15 case 8 has no other-date alert within 22 arcsec of its nominal position. On 26 other dates there are at least five alerts within 220 arcsec. This only measures activity nearby, without establishing depth or coverage at that exact pixel. Four of seven input measurements have median reliability 0.134 and median template-to-alert flux ratio 42.95. A [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/) stack shows a strong persistent source 0.67 arcsec away in all four bands. The 31.78 au case in tile 18 lacks another date of support and is too faint to prioritize here. None of these paths meets the three-season requirement.

Replay with `python survey_api.py && python rubin_blind.py cosmos && python rubin_cosmos.py && python rubin_residual.py && python rubin_dk64.py`. The frozen files include the three-date fit inputs, short trails, closest detections, coverage counts, central stack measurements, published February astrometry and January search hits. To rebuild from the service, run the R125 pipeline with `python rubin_stream.py --start 14 --stop 23` and `python rubin_blind.py cosmos --freeze 14 23` replacing its first field and last analysis commands. Follow with `python rubin_cosmos.py --freeze`, `python rubin_residual.py --live` and `python rubin_dk64.py --live`. The live MPC query needs the local parse executable built as in fetch.py. Later catalog updates can alter the results.

## R127. Two more false four-season fits and a possible second season for 2025 NO190

I extended the R124 search to grouped Rubin fields 30–99. The batches starting at 30, 50, 70 and 86 supplied 43, 16, 6 and 0 candidate groups respectively. The 65 groups have 151 detections. The search evaluated 2,759,107,455 triples, producing 51,068 starting solutions. Refitting the constituent measurements retained 45,844. A search of the isolated tracklet file produced 1,595 extra positions within eight arcsec, reducing to 897 distinct tests of complete extra visits. Only two passed the joint cuts.

* A 42.08 au fit links s3e8cb, 0b7e04, 105be5 and six late Rubin detections. It spans 8,422 days with 0.252 arcsec RMS but misses the withheld Rubin visit by up to 245 arcsec. The Sloan endpoint has a bright source in all four Legacy DR10 stack bands.
* A 45.83 au fit links s3f829, 0bf980, 108e14 and a Rubin pair. The 8,413 day fit misses the omitted Rubin visit by up to 1,368 arcsec. Its Sloan position also coincides with a persistent source. The measured rate of 108e14 differs sharply from the orbit's prediction. Both paths are rejected.

The Rubin pair in the second case is worth retaining separately. A fit to the 18 published 2025 positions of 2025 NO190 predicts it to about 6.5 arcsec within a major-axis uncertainty of 33 arcsec. Including only the first October 30, 2026 alert predicts the second to 0.059 arcsec. The joint 20-point fit has RMS 0.147 arcsec and would extend the span from 57 to 485 days. This is a tentative association. Both new measurements come from one night less than 18 minutes apart. The other night sampled by the local Rubin query supplies no confirmation. No observation has been submitted.

To replay the frozen cases after `python survey_api.py`, run

```sh
python rubin_case.py cross-30-50-90
python rubin_case.py cross-50-70-90
python rubin_no190.py
```

To regenerate the full search, use the R124 data and DAD preparation with `python rubin_groups.py --stop 100`. Run `python rubin_cross.py --start 30 --first 50` followed by `python rubin_expand.py cross-30-50-90` for the larger set. Repeat rubin_cross with boundaries 50 to 70, 70 to 86 and 86 to 100, then run `python rubin_four.py cross-50-70-90 cross-70-86-90`. Use `--rubin --live` then `--freeze` with each rubin_case command to retrieve the external checks and save the replay files. The nominal nearest detection per visit is kept. The NO190 script separately selects the nearest per visit to its 2025 fit when run with `--live`. Within-night angular rates now use least squares across all visits, retaining the two-point result when only two exposures are available.

## R128. A direct image search along 20,580 trial orbits in Stripe 82

Two r-band Sloan detections on runs 4933 and 5052, separated by 37.91 days, lacked a clear catalog or stationary-source explanation in the first checks. The discovery r magnitudes were 21.99 and 22.14. I tested earlier nights directly in [DR17 corrected frames](https://www.sdss4.org/dr17/imaging/images/) using the public Science Archive Server. The two source positions have measured r-band signals of 7.74 and 5.92 local noise units. The other available discovery frames gave weaker signals. I could retrieve five of six discovery frames and all 12 independent gri frames from runs 4868, 4874, 4895 and 4927. Frame hashes and run, field and camera column are in measurements/sloan25-photometry.csv.

The test profiles bound positions and velocities against the two discovery dates, allowing 1.8 arcsec/hour of velocity error on each date. I propagate every retained state with topocentric parallax to the band exposure time estimated from header TAI and the central scan row. The full grid spans 32.88–98.56 au. I built a local-background-subtracted point-source filter from aligned bright stars on each frame and measured flux at each predicted position. For a nightly score, sum the available band signals clipped to ±5 and divide by the square root of their count. For the combined score, repeat with the nightly scores. These are ranking statistics. I tested 128 common sky translations through the same search to measure how often strong peaks arise by chance.

* Of 20,580 states, 20,514 have usable pixels on at least two independent dates and 10,411 on all four. None has two dates scoring above three. The maximum combined score of 4.787 at 67.39 au is equaled or exceeded in 34 of 128 translated searches.
* In a separate sensitivity test I drew 256 trial states with random pixel displacements and added the measured stellar profile in each frame at the mean discovery magnitude in that band. The same estimator on the original pixels gives zero trials with two positive dates. Adding the source gives 251 with at least two and 220 with at least three. The r band alone has 831 recoveries in 862 available frame tests and nine positives without the added source. This test measures sensitivity at the specified brightness and sampled positions. Effects of color variation and orbital solutions outside the grid remain untested.

The original pair lacks convincing additional support. Replay the dynamical grid, control statistics and source tests with `python survey_api.py && python stripe_verdict.py`. Run `python stripe_verdict.py --images` to fetch the 17 frames directly and redo the image measurements. Add `--freeze` to update the replay tables. This does not require fresh Sloan SQL queries.

## R129. Two-apparition recovery of three short-arc Rubin objects

I tested a new four-night search across two 2026 observing windows separated by about four months. The first six cones used public ALeRCE detections with positive flux and no associated solar system ID. A modified endpoint search uses 84–160 day separations. For each triple the program solves approximate depth as a function of radial velocity from the change in topocentric parallax. It samples that velocity, predicts positions in the other visits, and searches for a fourth distinct date within 1.7 arcsec. Each surviving set receives a gravitational range fit. The code adds supporting exposures within 0.77 arcsec and fits a numerical gravitational orbit after merging overlapping solutions.

The six cones have 86,991 input rows and 45,270 filtered detections including overlaps. Of 59,310,359 endpoint pairs, 116,592 trial triples led to 76 distinct four-date sets and 66 accepted fits. Merging repeated detections gives three proposed tracks containing 20 distinct Rubin detections on 15 object-nights. I checked each against the prior positions of the closest object in the MPC distant-object file. All three are consistent with objects already catalogued in 2025.

| Object | Previously published positions | Later positions | Arc before and after in days | Joint RMS in arcsec | Maximum error in the late 2026 window in arcsec |
|---|---:|---:|---:|---:|---:|
| 2025 NY190 | 26 | 9 | 74 to 496 | 0.163 | 0.192 |
| 2025 ND497 | 31 | 5 | 64 to 502 | 0.156 | 1.091 |
| 2025 NF191 | 17 | 6 | 43 to 494 | 0.101 | 0.194 |

The last column uses the 2025 data plus the early 2026 visits, leaving out the entire late window. These are retrospective tests of selected linkages. For ND497 the less precise final prediction still falls within the estimated major-axis uncertainty of 2.62 arcsec. The 2025 NF191 arc alone gives nominal errors of 53–68 arcsec at the six measurements. A fixed small proximity veto could have made this look like a new body. The same-season fits also illustrate the risk of extrapolation. Leaving out the last date using 2026 alone gives errors of 132–409 arcsec. All three associations remain proposals. No observations have been submitted.

Replay the gravitational fits and omissions with `python survey_api.py && python rubin_opreport.py`. The measurements directory stores the earlier positions, new alert rows, starting states and search counts. To repeat the initial search from the live service and rebuild the examples, use the following commands with a C++17 compiler, the observation parser from fetch.py and an empty survey cache. Live observation IDs and MPC arcs can change.

```sh
python rubin_stream.py --start 27 --stop 33
python rubin_oplinks.py --start 27
python rubin_opfit.py
python rubin_opjoin.py 27 0 '2025 NY190' --live
python rubin_opjoin.py 29 0 '2025 ND497' --live
python rubin_opjoin.py 32 0 '2025 NF191' --live
python rubin_opreport.py --freeze
```

## R130. Are the slowest unidentified Sloan movers actually moving?

I queried the [Sergeyev and Carry Sloan Solar System Objects catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/652/A59) for unidentified sources with r from 15 to 22.75 and reported speed at most 8.5 arcsec/hour. Of 22,009 rows, 22,007 are faster than 7.5 arcsec/hour. The median formal speed error is 3.72 arcsec/hour. Selection at this boundary can promote very noisy static detections. Eight positions agree with isolated MPC observations from Sloan within 1.5 arcsec and 400 seconds.

I used r-band TAI times converted to UTC, three-band color cuts and a loose speed consistency check with a floor on the uncertainty. On 21,586 detections, the search tested 2,688,561,759 triples. The 224,232 survivors gave nine predictions within 2.5 arcsec of another detection more than 0.55 day from every input date. These correspond to seven distinct four-position sets. Three pass the gravitational fit and orbit cuts. For comparison, 2,005 detections selected separately using known distances led to same-name triples for 49 objects and fourth detections for 31. Multiple overlapping triples of heavily sampled bodies dominate the control counts. This does not measure completeness for faint unidentified objects.

| Seed | Seasons | Span in days | Distance in au | Joint RMS in arcsec | Predicted speeds in arcsec/hour |
|---|---:|---:|---:|---:|---:|
| 60615 | 3 | 1,101 | 58.18 | 0.126 | 1.41–2.77 |
| 124803 | 4 | 1,860 | 53.56 | 0.213 | 2.31–3.12 |
| 209042 | 4 | 1,839 | 53.54 | 0.363 | 1.89–2.53 |

All 12 inputs have a visible source in the independent Legacy Surveys DR10 stacks. All 45 available band images give a central signal above five local noise units with a nearby peak within 0.75 arcsec. These band measurements are correlated. Together with the speed discrepancy, the repeated alignments with deeper sources disfavor all three paths. I reject them as discovery evidence.

Replay the numerical fits and image statistics with `python survey_api.py && python movers_replay.py`. To rebuild the archive search from the public services, run the following from a clean data directory. The ITF and catalogue versions may change. The last step copies the compact case tables to measurements.

```sh
python fetch.py
python movers_sdss.py
python movers_audit.py
python movers_links.py --controls
python movers_four.py --controls
python movers_confirm.py --controls
python movers_links.py
python movers_four.py
python movers_confirm.py
python movers_stack.py local
python movers_replay.py --freeze
```

## R131. Four more two-apparition Rubin recoveries and two unresolved paths

In the next 16 fields (33–48), I searched 174,514 rows including overlaps. Filtering yielded 83,190 detections. The search tested 98,939,993 endpoint pairs, retained 259,041 trial triples and found 7,551 distinct quadruples. Of the 6,418 accepted initial sets, 6,405 belong to the two heavily sampled solutions in field 33. After merging overlaps there are just six paths. Four appear to be known bodies.

| Designation | Earlier + later positions | Arc in days before and after | Joint RMS in arcsec | Worst omitted 2026 night in arcsec | Largest late-window error in arcsec |
|---|---:|---:|---:|---:|---:|
| 2025 NB192 | 25 + 29 | 143 to 499 | 0.161 | 0.262 | 1.406 |
| 2025 ON343 | 21 + 11 | 135 to 493 | 0.171 | 0.275 | 1.123 |
| 2025 LP3 | 34 + 6 | 103 to 520 | 0.174 | 0.631 | 0.631 |
| 2025 NJ561 | 14 + 4 | 23 to 486 | 0.156 | 1.034 | 1.034 |

The last column withholds all later visits after MJD 61300. It initializes the numerical solve with a fit using the prior observations plus the first new night. For NB192 and ON343 the largest errors exceed the formal major-axis uncertainties of 0.61 and 0.66 arcsec. This deserves caution, especially where many exposures from one night share calibration errors. The earlier arc alone misses NJ561 by 49–65 arcsec. All four are proposed identifications. No observations have been submitted.

Two additional four-date paths each have only one season. The field 37 solution has a 1.62 mag range and a high reference flux at one position. In field 38, case zero has just 0.021 arcsec RMS and 0.33 mag range but misses the omitted last measurement by 75.8 arcsec. The one-season absolute magnitude estimates are about 7.6 and 7.8. They do not support large sizes.

I searched 7,869,951 pre-2025 isolated positions for each of the seven R129 and R131 proposed recoveries and both single-season paths. I used a 1.5 degree preliminary radius and a five-standard-deviation ellipse with a 0.5 arcsec noise floor. None passed for the seven two-season solutions. With the larger uncertainties for fields 37 and 38, 335 and 20 positions passed respectively. Restoring the full visits gave 108 distinct groups. Of these, 104 moved faster than eight arcsec/hour. No full visit passed the combined orbit cuts. These results are conditional on the initial radius, linear covariance approximation and local nonlinear fits.

To replay the orbit fits and rejection tests, run `python survey_api.py && python rubin_twoyear.py && python rubin_old.py`. To regenerate the cases, first follow R129, run the same three survey steps with stream start 33 and stop 49 and oplinks start 33, then use the following commands.

```sh
python rubin_opjoin.py 33 0 '2025 NB192' --live
python rubin_opjoin.py 33 1 '2025 ON343' --live
python rubin_opjoin.py 35 0 '2025 LP3' --live
python rubin_opjoin.py 38 1 '2025 NJ561' --live
python rubin_twoyear.py --freeze --search
python rubin_old.py --live
```

## R132. Scanning a month of space telescope images for faint moving sources

This search works directly on a TESS time series. The [TESS search by Han et al.](https://arxiv.org/abs/2611.18452) motivates using curved paths, checks over separate time segments and an opposite-motion control. I implemented a small-field search with a local background model and temporal components estimated from bright pixels. The input here is a 78 by 38 pixel cutout in [TESS sector 5](https://heasarc.gsfc.nasa.gov/docs/tess/sector.html), selected to include Sedna. The field center is targeted. The scan chooses its path from the image data without supplying Sedna's velocity or exact positions. This is a recovery test and a separate search for other bodies in the same patch.

* I requested the calibrated full-frame data through [TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html). The archive contains 1,196 frames. I used 1,168 with a zero quality flag and retained 1,138 after clipping unusually noisy frames. A separate trial on Eris in sector 3 fell outside the sensitive imaging area, as checked against the physical coordinates in the [TESS instrument handbook](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/TESS_Instrument_Handbook_v0.1.pdf). It supplies no upper limit.
* After subtracting the temporal median, fit a smooth quadratic background per frame from 36 spatial regions. Estimate 12 common temporal components from the brighter 35 percent of pixels. Clip extreme samples and apply a Gaussian point-source filter weighted by inverse variance. Accumulate 87 time bins no wider than 0.28 day each.
* The scan uses geocentric TESS vectors from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) plus DE440s Earth positions. For each trial endpoint displacement, estimate a range in 30–360 au by minimizing the transverse speed required and check against escape speed with a grid allowance. Follow the resulting curved parallax path at every time bin. This approximation is for detection. The grid's range is not an orbital distance measurement.
* I tried 1,060 displacements at integer pixel centers, keeping paths with at least 80 percent temporal support inside the cutout. Each direction has 1,215,156 evaluations. Scores are standardized by the median and median absolute deviation across positions for each displacement. Trials are correlated and the scores do not give Gaussian false-alarm probabilities.

The strongest forward path scores 31.13 and follows the predicted Sedna path to 0.073 pixel RMS. The largest opposite-motion score is 4.87. Measuring directly on the ephemeris gives 30.18 with none of 1,027 displaced positions as strong. All five time sections are positive, with the weakest scoring 10.31. Traversing the track backwards scores −0.13. Masking a 3.5 pixel radius along Sedna's path and repeating the scan gives maxima of 3.95 forward and 4.57 in reverse. I find no other persuasive source in this small area.

I also added one artificial point source at a time to the original images in 24 displaced locations for each input level. Each realization repeats the full reduction. Requiring a score above seven and positive flux in at least four of five sections gives 0, 0, 0, 3 and 18 successes for input rates of 0, 0.12, 0.20, 0.30 and 0.40 electrons per second. The last rate gives a median score of 7.51. Adding all 24 simultaneously with a common background calibration reduced the count at 0.40 to five. The one-at-a-time test better represents a sparse population. Both tests evaluate supplied tracks and a model profile. They do not establish blind-search completeness.

Replay the recorded measurements with `python tess_report.py Sedna`. To rerun from pixels with the published spacecraft vectors and a C++17 compiler, use the following commands. The final single-source experiment performs 120 reductions. The spacecraft table can be regenerated with `python tess_site.py Sedna`.

```sh
python survey_api.py
python tess_footprint.py Sedna
python tess_stack.py Sedna
python tess_blind.py Sedna
python tess_sensitivity.py Sedna
python tess_one.py Sedna
python tess_report.py Sedna --freeze
```

## Adding a fourth visit from the isolated observations file to Sloan triples

I propagated the same 224,232 three-date solutions against 8,809,470 archived observations. A seven arcsecond search with same-date exclusions gave 7,130 proximity matches on 4,075 distinct input solutions. Restoring all positions on each matched visit and removing duplicate combinations left 4,187 sets. Gravitational fits converged on 4,186. Requiring RMS under 0.50 arcsecond, worst error below 1.4 arcseconds, positive semimajor axis, perihelion above 8 au and distance above 29 au left 186. Of these 180 span at least three seasons. The apparent fourth visit is usually only a short pair. The 178 pairs from station 705 have a median interval of 72 seconds. An accurate joint fit alone gives little evidence of real motion.

I compared the 500 distinct Sloan positions in both searches against NOIRLab Source Catalog DR2 objects observed at least three times over more than 90 days. At a radius of 0.6 arcsecond, 433 have a counterpart. Shifting the declination by −12, −6, +6 or +12 arcseconds gives 5, 3, 0 or 3. The central matches have median separation 0.238 arcsecond and a median 37 observations over 1,870 days. Of the 180 fits, 118 have a counterpart at all three Sloan points, 54 at two, and eight at one. Both Subaru fourth visits fall in the first two groups. All 80 fits with approximate absolute magnitude below 5.65 are affected.

For the eight least affected orbits, I measured the other 16 sky positions in Legacy Surveys DR10 images. Seven positions on six orbits give a central signal above five times the local scatter in at least one band. The other measurements are inconclusive. A genuine moving object can cross a star. At 0.5 arcsecond three fits lack any counterpart, so the count depends on radius. I find no clean orbit with independently demonstrated motion here.

Replay with `python movers_report.py && python movers_tail.py`. For live data first run the Sloan triple and local fourth-visit search above, plus `python fetch.py` for the isolated observation file. Then run the following commands. Catalog updates can change row numbers.

```sh
python movers_four.py --itf
python movers_confirm.py --itf
python movers_repeat.py
python movers_report.py --freeze
python movers_tail.py --live
```

## R134. TESS checks on both objects that motivated this challenge

I repeated the scan in sector 7 for [2022 TW58](https://skydex.org/2022-tw58) and sector 12 for [2017 HT119](https://skydex.org/2017-ht119). The field centers were chosen using the published objects. I did not give the scan their path or direction. These are recovery tests of known objects. I make no claim to the first observation at these epochs.

* For 2022 TW58, 1,086 images contribute. The predicted path scores 6.96. None of 2,815 displaced paths does as well, and reversing the traversal scores 0.30. All five sections are positive. Of 5,652,802 forward trials, the fourth distinct peak follows the prediction to 0.568 pixel RMS. The best reversed peak elsewhere scores 9.76. Masking the predicted path leaves peaks of 6.97 forward and 9.68 in reverse.
* For 2017 HT119, 852 images contribute. At the predicted path, 427 of 1,266 displaced controls equal or exceed the score of 0.42. No retained peak is closer than 11 pixels. Across 1,556,408 trials in each direction, peak scores are 5.75 forward and 5.89 in reverse. The observations give no convincing recovery in this test.

I tested consistency by dividing each sector into five contiguous parts. For every retained peak, shift each endpoint independently by up to one pixel per axis at half-pixel spacing. Interpolate the offset along the original curved path. Use four parts to choose among the 625 variations, then measure the remaining part. Repeat for all five. The initial peak selection used all images, so these scores diagnose dependence on individual intervals. They are not an independent significance measurement. I also refined the position using all five parts to measure RMS against the known trajectory. Peaks with insufficient translated controls were dropped.

The weakest of five section scores ranks the 2022 TW58 peak first among 60 peaks from both directions. Its weakest score is 2.14. The best reverse path on this metric gives 0.38. Refining the trajectory reduces the RMS to 0.223 pixel. Sedna also ranks first among 51 testable peaks of 52, at 0.073 pixel. For 2017 HT119, the best of 56 testable peaks of 58 is 24.8 pixels away. Single-source injections in the two new fields at 0.40 electrons per second give median scores of 4.93 for sector 7 and 1.76 for sector 12. Neither reaches the seven-point threshold in any of 24 placements. The lack of recovery of 2017 HT119 cannot exclude a faint object.

```sh
python tess_report.py '2022 TW58'
python tess_report.py '2017 HT119'
python tess_refine.py '2022 TW58' Sedna '2017 HT119'
```

For a full reduction, follow the sector 5 commands above, substituting each quoted name for Sedna. Then add `--pixels` to the refinement command. The spacecraft vectors used for these reductions are included.

## R135. Rebuilding short pairs from unidentified Gaia DR4 transits

I used [Gaia DR4 solar system sources](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9val/sec_cu9val_sso/ssec_cu9val_sso_src.html) with type 5. Unidentified in Gaia processing does not establish novelty. From the [observation table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_solar_system/ssec_dm_sso_observation.html) I averaged the unit directions of 20,909 CCD measurements into 3,670 transits in 1,957 groups. This avoids treating several strips within one crossing as separate visits. Observation times use epoch_utc plus 55197 to obtain MJD. I used the spacecraft's tabulated barycentric position. The screening test uses conservative tolerances in place of a full fit of correlated scan errors.

Among 1,237 groups with multiple transits the slowest first-to-last displacement is 6.93 arcseconds per hour. I discarded the group boundaries and tested all nearby pairs between 0.01 and 10 days apart. After a broad speed cut, 499 remained. I searched a grid from 28 to 410 au for enough transverse motion to explain the change in direction after accounting for spacecraft displacement. The speed limit includes a 3 percent allowance above escape speed at the near edge. At three arcseconds tolerance, 34 pairs pass, all between different groups. At a 40 au lower limit, 27 pass. As a control, all 1,581 short pairs in 641 transits of 12 known distant bodies pass the 28 au test at 0.6 arcsecond.

Of the 42 distinct transit positions in the 34 pairs, 35 lie within 0.6 arcsecond of a Gaia DR3 source with at least four visibility periods. I propagated the published proper motion when available. Four declination offsets give one to four matches each. Both endpoints overlap stars for 27 pairs and one endpoint for six. The remaining pair has two separate [NOIRLab Source Catalog](https://datalab.noirlab.edu/data/nsc) DR2 counterparts.

| Transit | NSC ID | Separation in arcseconds | Detections | Span in days |
|---|---|---:|---:|---:|
| 66064930488512952 | 161413_22191 | 0.145 | 33 | 1821 |
| 66272423103489463 | 161413_43517 | 0.250 | 36 | 1821 |

These two transits would require 5.15 arcseconds per hour. Even allowing three arcseconds of total displacement error, a straight-line escape-speed check places the largest compatible starting barycentric radius near 28.6 au. The DECaPS2 stack also has a bright peak at the first position in all four bands. The second stack has inadequate coverage. The repeated survey detections are the decisive evidence against this pair. Chance superpositions remain possible, especially in crowded fields.

Replay the included transit summaries and position checks with the following commands. Add `--freeze` to the first three to regenerate the measurements via ESA TAP. For live images and the NSC query, add `--images --nsc` to the fourth. This work uses data from the European Space Agency mission Gaia processed by the Gaia Data Processing and Analysis Consortium (DPAC).

```sh
python gaia_transit.py
python gaia_transit.py --control
python gaia_repeat.py
python gaia_pair.py
```

## R136. Independent TESS images for two apparent four-season Pan-STARRS paths

In field 89, the search started with 24,868 PS1 DR2 groups and retained 24,090. After testing 3,190 preliminary orbits against other dates it produced nine apparent solutions. The two below fit five grouped positions over four seasons. None of their ten positions has a PS1 stack counterpart within one arcsecond. This does not establish motion.

| Measurement | Case 0 | Case 6 |
|---|---:|---:|
| Span in days | 1,520 | 1,830 |
| Trial distance in au | 86.73 | 93.75 |
| RMS of group positions in arcseconds | 0.168 | 0.185 |
| Individual detections | 12 | 10 |
| RMS of individual positions in arcseconds | 0.437 | 0.373 |
| Largest error omitting one season in arcseconds | 2.33 | 2.89 |
| Same-night pairs favoring motion over a fixed source | 0/5 | 3/5 |
| Range in approximate V magnitude | 1.77 | 2.24 |
| TESS sector and contributing frames | 44, 3,050 | 18, 911 |
| Score on predicted trajectory | 0.84 | 1.76 |
| Displaced paths scoring at least as high | 133/691 | 34/1,059 |
| Forward and opposite blind maxima | 7.45, 8.17 | 4.88, 4.67 |

I used a nominal 0.25 arcsecond positional error for forward prediction and included spacecraft parallax. The largest formal one-sigma uncertainty over each sector was 8.85 and 1.79 arcseconds respectively. Both are smaller than one TESS pixel. Poor input fits could still invalidate these predictions. I measured the specified path before testing half-pixel shifts on either axis. Neither path has convincing support.

Single-source injections at nine positions including the nominal location gave 9/9 and 1/9 recoveries at 0.60 electrons per second, then 9/9 and 7/9 at 1.00. At 0 and 0.30 both fields gave 0/9. These experiments use a Gaussian profile with width 0.76 pixel and the seven-point threshold from R132. I did not assume a unique conversion between PS1 magnitude and TESS count rate. The weak within-night motion evidence and failure of independent confirmation leave both paths unverified.

Replay with `python survey_api.py && python pan_space_report.py`. To regenerate the individual fits and TESS results using the frozen PS1 timestamps, run `python pan_tess.py 0 6 --pixels --scan --inject`. The following commands also regenerate the grouped search and obtain the individual measurements from MAST. Updated services may return different rows or rankings.

```sh
python pan_lats.py --extra 24
python pan_search.py
python -c 'from pan_review import review,out; [review(89,k,out,True) for k in (0,6)]'
python pan_anchor.py 89 0 6
python pan_tess.py 0 6 --freeze --pixels --scan --inject
python pan_space_report.py --freeze
```

## R137. Nine proposed second seasons in the next thirty Rubin fields

Using the R129 method, I checked fields 52–81. Three returned no unassigned detections. The others contain 393,666 input rows across partly overlapping cones, with 215,009 retained. Testing 175,206,374 endpoint combinations gave 434,906 three-date proposals, 408 four-date sets and 339 initial fits. Grouping overlapping fits leaves ten paths. One four-observation path in field 73 has only one season, an estimated absolute magnitude of 7.86 and an omitted-night error of 110 arcseconds. It is a poor discovery lead.

For nine possible matches I refit only the 2025 observations first. I then added the earlier 2026 dates, predicted the window after MJD 61300, and tested the full fit by omitting each 2026 date in turn. The following table records maximum errors, in arcseconds. The 2026 observations were selected together during the blind search, so the prediction tests measure consistency conditional on that selection.

| Designation | Proposed additional positions | Days before and after | Prior alone | Later window | Omit a night | Joint RMS |
|---|---:|---:|---:|---:|---:|---:|
| 2025 OR737 | 4 | 27 to 484 | 306.24 | 0.84 | 0.84 | 0.131 |
| 2025 OK344 | 7 | 47 to 485 | 58.93 | 0.29 | 0.29 | 0.153 |
| 2025 NK190 | 8 | 74 to 501 | 30.11 | 1.06 | 0.12 | 0.135 |
| 2025 NZ190 | 8 | 47 to 497 | 45.11 | 0.33 | 0.33 | 0.145 |
| 2025 NR189 | 12 | 74 to 498 | 28.33 | 1.28 | 0.15 | 0.100 |
| 2025 NT190 | 7 | 59 to 499 | 23.73 | 3.96 | 0.27 | 0.164 |
| 2025 NL192 | 9 | 56 to 501 | 10.43 | 0.72 | 0.72 | 0.150 |
| 2025 NW191 | 7 | 69 to 480 | 15.58 | 2.74 | 2.74 | 0.123 |
| 2025 OH343 | 7 | 136 to 493 | 2.34 | 0.16 | 0.11 | 0.152 |

These are tentative associations for designated bodies. In total, 69 measurements on 46 object-nights join 241 earlier positions. The separate late window contains 24 measurements. The 306 arcsecond miss for 2025 OR737 falls within the large uncertainty of its short prior arc. Adding just one 2026 night still leaves an error up to 43.7 arcseconds. The weaker late predictions for 2025 NT190 and NW191 warrant caution. Even at assumed albedo 0.04, approximate photometric sizes for the nine nominal orbits range from 232 to 369 km.

Run `python rubin_band.py` for the saved summary and `python survey_api.py && python rubin_band.py --refit` to repeat the gravitational predictions and omissions. To regenerate from alerts run `python rubin_stream.py --start 52 --stop 82`, `python rubin_oplinks.py --start 52`, and `python rubin_opfit.py`. Prior observations and state vectors are frozen in the op files. Live catalog updates can change them. Use `python rubin_opjoin.py 64 0 '2025 OR737' --live` for an example, then `python rubin_band.py --freeze` once all fields are ready.

## R138. Testing both predictions in independent ZTF images

I queried the [IRSA ZTF image archive](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) over MJD 58390–58555 and selected public science images in g and r. I used the exposure footprint and the predicted I41 position at mid-exposure, required a 70 arcsecond edge margin and kept one image per night. The two PS1 paths had 35 and 24 available nights after quality cuts. The Sedna control had 30. I chose 18 per target by limiting magnitude with penalties for poor seeing, blue filter and positional uncertainty. Neither the cutout flux nor the measured detection significance entered selection.

I evaluated a seeing-dependent matched filter after local sky subtraction on 54 cutouts. I clipped individual scores to ±4.5 before weighting by expected sensitivity. For each PS1 path I varied all six components of the initial state using the linearized orbital covariance, with two different scales to allow for the poor fits. I rejected perturbations leaving the inner 17 arcseconds. I repeated the same optimization on 372 displaced sky positions. In a separate test, I selected the best trial on alternating nights, measured the remaining nights, and averaged the results after swapping the samples. The comparison below uses the median and median absolute deviation of the corresponding controls. Search trials are correlated.

| Path | Positive nights | Orbit trials | Fixed score | Controls as high | Best score after search calibration | Alternating-night score | Controls as high on alternating nights |
|---|---:|---:|---:|---:|---:|---:|---:|
| Sedna | 17 | 1 | 14.12 | 0 | 14.12 | 14.33 | 0 |
| PS1 89 case 0 | 9 | 1,777 | −0.05 | 195 | 1.19 | 1.51 | 37 |
| PS1 89 case 6 | 10 | 1,801 | 0.89 | 55 | 0.58 | 0.90 | 89 |

For a pixel-level check I injected Moffat profiles with the recorded seeing and photometric zero point at 36 random displaced positions, repeating the local background measurement on each image. I assumed g minus r of 0.78 and required a combined score above five on the supplied track. Across the two candidate fields, all 72 artificial paths at r = 20.5 and 71 of 72 at r = 21.5 passed. At r = 22 the count fell to 40. None of 72 zero-flux controls passed. The offsets CSV also includes a simpler linear-response estimate without seeing wings, which gives more optimistic results. The model omits additional source shot noise and is conditional on the trial path.

The brighter interpretations of the PS1 fits are difficult to reconcile with both the individual PS1 observations and the ZTF non-recoveries. This test cannot exclude an object outside the sampled orbits or substantially fainter than inferred. No candidate is claimed.

Run `python ztf_verify.py` to recalculate the scores and count the artificial source recoveries from the saved measurements. The plan tables include the individual public product IDs and coordinates. For a full pixel rerun use these commands.

```sh
python survey_api.py
python ztf_target.py 6 0 5 --limit 18
python ztf_pixels.py 6 0 5 --pixels --freeze
python ztf_add.py 6 0 5 --pixels
python ztf_verify.py
```

### R139 · Finding slow motion in ESO VST-ATLAS source lists

I selected four fields using the approximate sky position of Gonggong. Once the files were chosen, the search used every eligible source in those files without passing a target position or orbit into the linker. The [ESO archive](https://archive.eso.org/) contains 31,231 VST-ATLAS source lists in this inventory. I used the 25,399 short griz lists for planning. Positions come from the source table in radians. I used the exposure midpoint, Paranal station X11, aperture 3 and the [VST-ATLAS release notes](https://www.eso.org/rm/api/v1/public/releaseDescriptions/240). Older tables without PHOTZP use the nightly APASS estimate where available. The approximate color corrections are only for filtering.

The 75,351 measurements yielded 2,443 isolated, higher quality detections. Across 1,377,032 endpoint trials there were 343 triples and one distinct four-date solution. The gravitational fit spans 93.69 days with 0.023 arcsec RMS and distance 86.74 au. Independent catalog predictions for Gonggong land 0.137 to 0.210 arcsec from the four positions. A separate Orcus prediction misses by 0.059 arcsec. The three-date fits initialized at the joint solution can miss by up to 5.18 arcsec when extrapolating. These targeted controls test recovery, with no estimate of sky completeness or evidence of a new object.

Replay the saved detections, recompute catalog positions and repeat the fits with `python survey_api.py && python vst_report.py`. To repeat the full search from the archive, use the commands below. Source lists are identified by ESO product ID and SHA256 in the measurement tables. Verify these names if the live inventory changes.

```sh
python survey_api.py
python vst_measure.py --live --freeze
python vst_blind.py 0 --force
python vst_report.py --freeze
```

### R140 · Testing five-night fits at northern declinations and high ecliptic latitudes

I selected new DECam pointings using NSC DR2 exposure metadata, including short same-day pairs if both exposure starts could be reconstructed. The 47 completed cones in `outer-search.csv` contain 3,002,132 catalog rows. The search retained 236,858 positions for initial orbit linking, including 9,125 pairs. Four-date linking and prediction onto a fifth night produced eight distinct bound proposals that predict every omitted night within 1 arcsec. Their nominal distances are 84–282 au. None predicted another selected source on an unused night within the larger of 1 arcsec and four times the model's major-axis uncertainty. The 142 au solution had 26,484 comparisons and 95 other nights with predicted sky positions inside the cone. Its closest match was 2.95 arcsec away. Coverage of a cone does not guarantee an active detector or sufficient depth.

For each of five deep fields and the two wide fields with passes, I reran the complete last-stage correction after moving the extra detection by one of eight offsets on an 11 arcsec grid. There were 15 shifted passes versus one unshifted in the deep set and 31 versus seven in the two wide fields. These controls are correlated, and the wide sample was selected on success. SkyBoT associates one of the five positions of the 103.75 au solution with (290434) 2005 TP110 within 0.149 arcsec. There is no credible discovery in these fits.

Run `python survey_api.py && python north_report.py` to reproduce the orbit fits, omission tests and control counts from saved tables. To rebuild the measurement tables from the public services, use the following. Different availability of individual cones can change the sample. Select the 47 recorded field IDs for an exact comparison.

```sh
python survey_api.py
python north_rank.py --start 0 --stop 51 --cap 400
python north_search.py
python north_search.py --dense
python north_check.py --live
python north_null.py
python north_null.py --wide
python north_all.py
python north_all.py --reference
python north_all.py --skybot
python north_report.py --freeze
```

### R141 · Proposed five-season extension for 2025 NB192

This is an orbit extension of a known object. I started from the 25 reported 2025 positions and 29 likely 2026 Rubin detections used in R131. A search of NSC DR2 exposure footprints and then 362 DECam measurements in nine nightly queries yielded nine possible seeds after positional, brightness and flag cuts. Adding the 2018 September 5 position to Rubin predicts five other DECam measurements in 2018 and 2019 within 0.313 arcsec. Two consecutive 2019 exposures share one NSC object ID and one has flag 3.

The resulting 60-position fit predicts a source 0.318 arcsec away in a 2014 September 20 VST-ATLAS r exposure. The other two lists tested have no source within 20 arcsec. The match is near a chip edge, x = 28.8 pixels with confidence 49.6 and r = 22.19 ± 0.14. Legacy DR10 g, i and z stacks have no significant central peak. Treat that single early detection as provisional. Starting with only VST and Rubin predicts all six DECam measurements within 0.236 arcsec. This reverse check uses previously selected data.

The joint fit spans 4,436.85 days with 0.160 arcsec RMS. Omitting each calendar year in turn gives worst errors of 0.318, 0.247, 0.152, 0.641 and 0.261 arcsec in 2014, 2018, 2019, 2025 and 2026 respectively. The orbit at MJD 61200 TDB is barycentric and equatorial in au and au/day. The formal covariance assumes independent errors of 0.15 arcsec per coordinate for Rubin and 0.20 for DECam and VST. Catalog biases and within-night correlations can inflate uncertainties. No observation was submitted for designation.

Run `python survey_api.py && python rubin_span.py` to refit, repeat the search among the saved candidates and check the year omissions. For a fresh archive search using the saved Rubin inputs, run the following. The source list IDs and digests are in `measurements/NB192-atlas.csv`.

```sh
python survey_api.py
python vst_earlier.py
python rubin_legacy.py
python rubin_dig.py "2025 NB192"
python -c 'from vst_source import collect; collect([19113,18523,18657])'
python rubin_span.py --freeze
```

### R142 · Linking detached Gaia crossings to three ground visits

I tried every single unidentified Gaia DR4 transit as a possible anchor, even if other crossings in the same bundle indicated fast motion. The initial search used 3,670 transits and 49,393 ITF visits. There were 39,593,949,186 distinct eligible combinations before date cuts and 387,617 preliminary orbit seeds. Testing another night and restoring the full ground observations gave 224 apparent three-season solutions involving 48 distinct Gaia crossings. The fit uses the supplied spacecraft coordinates. The coarse velocity screen initially uses a broad tolerance and Earth's velocity.

A recurring Gaia DR3 source is within 0.6 arcsec for 25 crossings accounting for 108 fits. I measured the motion along the Gaia scan direction over each short CCD sequence, including the supplied coordinate correlations. Of the remaining 116 fits, 103 exceed an approximate 28 au speed bound by over three formal errors and 94 exceed it by over five. One Pluto crossing in 638 control sequences exceeds even the higher threshold. The speed screen is diagnostic and subject to outliers.

For the 22 solutions remaining under the more permissive test, I performed 66 full gravitational refits omitting one season at a time. Each solution misses at least one omitted season by 235 arcsec or more, rounded to the nearest arcsec. The uncertainties are huge and preclude predictive validation. All five corresponding spacecraft crossings lack measured G and fall on strongly structured Legacy Surveys DR10 backgrounds. The provisional brightness for missing G was 20.65 and cannot establish any size. No new candidate.

Run `python survey_api.py && python gaia_report.py && python gaia_hold.py --freeze` to check the counts and recompute the omissions using saved inputs. To rebuild from public catalogs, the following requires the complete ITF file. This changes as observations are reassigned, and exact indices depend on the snapshot.

```sh
python fetch.py
python tracks.py
python gaia_transit.py --freeze
python gaia_transit.py --control --freeze
python gaia_pivot.py
python gaia_fourth.py
python gaia_screen.py --freeze
python gaia_rate.py --freeze
python gaia_ground.py --live
python gaia_images.py --live
python gaia_hold.py --freeze
python gaia_report.py --freeze
```

### R143 · Independent ZTF dates for four more Pan-STARRS paths

I fit all the individual Pan-STARRS positions in four previously selected sets. Their initial group fits spanned three or four seasons at nominal distances of 90–272 au. On each path I used the 15 highest-ranked separate ZTF nights, selected using depth, seeing, filter and prediction uncertainty. The fixed trajectories scored 0.85 to 1.26 in units of robust scatter across 372 displacements. The same processing recovered 144 of 144 injected sources at r = 20.5, 131 of 144 at 21.5 and zero of 144 blank controls above a score of five.

The 142 au group in field 70 scored 3.05 when choosing offsets on alternating nights and testing on the others. For 32 further unused nights I fixed the path selected on the first 15. It scored 2.20 and eight translated tests equaled or exceeded it. Individual images show strong local contamination. On 24 independent nights the next season, the selected path scored 0.35 and the original prediction −0.08. All 36 injected sources at r = 22 were recovered on the latter set. This argues against a bright body following either prediction. The injection tests measure recovery on fixed paths and do not test the selection of initial orbits.

Run `python survey_api.py && python ztf_more_report.py` for saved-data checks. For the 116 nightly IRSA image measurements and pixel injections, use the following sequence.

```sh
python survey_api.py
python ztf_paths.py 46 70 22 892
python -c 'from ztf_paths import *; prepare(70,False); zt.collect(70,47)'
python ztf_hold.py --pixels
python ztf_later.py --live
python ztf_add.py 46 70 22 892 701 --pixels
python ztf_more_report.py
```

### R144 · COSMOS motion across five nights for 2026 EW138 and a separate faint trail

I searched 90,631 unique positive unassigned Rubin detections from seven nights around COSMOS via the public ALeRCE TAP service. After masking repeated sky positions, 17,482 remained. Motion hypotheses from pairs at least six minutes apart yielded 35 trails. Of 25 with plausible projected speeds and significant motion, four had little flux in the template compared with the alert. I searched small cones again below the original 1,250 nJy cut.

Two trails appear to belong to 2026 EW138. The published 13-point arc misses the first selected December 6 UTC detection by 17.13 arcsec. Adding that one observation predicts 69 detections on four other nights within 0.342 arcsec, including November 13 and December 14 UTC. A total of 86 alerts plus the 13 earlier measurements span 283.20 days at 0.136 arcsec RMS. Omitting each recovered night gives a worst error of 0.414 arcsec. A matching alert is selected within 1 arcsec of this prediction. This is a proposed recovery of a known object.

A separate motion connects 31 distinct visits on December 6, 8 and 9 UTC. The original two nights permit a very wide range. The third night's two points approach the allowed family within 0.17 arcsec. The three-night distance profile is roughly 32–40 au for a change of nine in chi-square using 0.12 arcsec per coordinate. A bound example with zero line-of-sight velocity at 35.64 au gives 0.124 arcsec RMS under full gravitational propagation. At this distance estimated H is 8.45. Even at 40 au and 4 percent albedo the diameter estimate is only about 172 km. The profile depends on assumed astrometric errors and near-simultaneous visits can share biases. The three-night arc is inadequate for a discovery claim. A fourth trail has no secure additional night.

Use `python survey_api.py && python rubin_dec_report.py && python rubin_ew.py && python rubin_december.py` to replay the measurements. The acquisition below selects only the nine November and December cones. The live ITF comparison uses a finite orbit grid over a restricted time and sky region. It cannot establish an object's novelty.

```sh
python fetch.py
python rubin_return.py --recent
python rubin_overnight.py
python rubin_focus.py
python rubin_followdec.py 5
python rubin_followdec.py 3
python rubin_ew.py --freeze
python rubin_december.py --freeze --itf
python rubin_dec_report.py --freeze
```

### R145. Crowded fields and independent images

Run `python survey_api.py && python plane_later.py`. The saved measurements
include the two five-night solutions in Galactic field 52, the direct
SkyBoT matches, two longer fits in field 45, their predicted DECam visits,
shifted controls and photometry on four independent DECam images.
`plane_repeat.py --live` queries the moving-object catalogue. The 78.67 s
pair moves 0.752 arcsec while the purported 107 au orbits predict only
0.030. Asteroid 2006 QT69 accounts for both centroids within 0.11 arcsec.

In field 45 the sparse fits give RMS 0.199 and 0.131 arcsec at 67.7 and
63.9 au. Eighteen of 24 displaced searches produce at least as many
passing fits, and five shifted fits beat the best RMS. No extra source
in the wider selection falls within 9 arcsec. The positive point-source
fit on exposure 854489 has 70 of 620 higher comparison apertures and
does not repeat on 853799. Exposure 742737 has strong structured residuals.
For the 142 au high-latitude path in R140, exposure 381504 has 558 of
620 higher comparisons. These are failures of corroboration. The formal
flux errors underestimate structure in crowded fields, so these tests
do not establish limiting magnitudes. See `plane_chips.py`, `plane_pixel.py`
and `north_independent.py` for image selection and measurement. The
replay checks the fitted projections and flux ratios against the saved
photometry, which includes archive filenames and checksums.

### R146. A 76 au false association in the December COSMOS search

`python survey_api.py && python rubin_faint_report.py` replays the joint
fits from the 26 December positions and 158 earlier observations that
each gave a plausible orbit individually. The 25 positions on the first
night span 1.210 h and move 1.074 arcsec. The second night contributes a
single tentative position. A bound range and range-rate grid with 0.14
arcsec errors admits distances from 27 to 78.6 au within 13 units of
the best chi-square. The lower bound is imposed by the search.

Of 11,208 pairs of earlier detections at least 12 h apart, ten distinct
sets survive fitting and restoration of nearby exposures. These overlap
heavily. Four yield H estimates below 5.8 and all four use the same
February trail. Twelve visits, spanning multiple Rubin identifiers,
measure 39.060 arcsec/h with RMS 0.101 arcsec around a straight path.
Each proposed distant orbit predicts under 1.88 arcsec/h and misses
the last visit by over 23 arcsec. None of the ten predicts another
night to 1.2 arcsec in the 406,972-row check. Neither the December
association nor a large size is established. The magnitude proxy uses
median approximate V and assumes equal geocentric and solar distances.

The ALeRCE TAP extraction is in `rubin_return.py`, `rubin_faint.py --gather`
and `rubin_followdec.py`. Start with all nine cones for each interval
61020–61047 and 61047–61089, adding cone zero at 61089–61141 for the
wider check. `rubin_recover.py` tests each potential match from 116,116
isolated low-template detections. `rubin_quartet.py --local` tests pairs
and `rubin_drift.py` checks additional exposures and saves the neighborhood.
The frozen replay uses the shortlisted observations and neighboring
measurements. Live queries can change. The orbit search is incomplete
for dim detections, crowded positions and objects outside those footprints.

### R147. Check the 2025 recoveries against published work

Run `python survey_api.py && python rubin_prior.py`. The script downloads
the [Cerati 2026 ancillary tables](https://arxiv.org/abs/2611.38833),
checks SHA-256 digests and compares Rubin detection IDs and DECam
exposures. This matters for R129, R131, R137 and R141. Of 139 proposed
Rubin recoveries across sixteen bodies, 101 are already in the author's
Rubin alert table, including all 29 for 2025 NB192. The other 38 are
absent from that table. A table difference alone does not imply novelty.
The table of DECam positions includes 2025 NK190 as a secure identification.
The NB192 early DECam and VST observations are separate from its Rubin alerts.

For 2025 NK190 the replay starts with 28 published Rubin measurements and
eight later detections, fits each plausible NOIRLab Source Catalog position
individually and checks its predictions on other nights. The frozen search
covers 14 of 19 planned queries. The preferred fit adds 17 DECam positions
on eight nights, including two exposures also measured by Cerati. Compared
with the four DECam measurements in that paper, our selection includes
15 different exposures and five additional UTC dates. We do not infer
priority over other work or other measurements made on the same exposures.

A separate orbit fitted from the 28 discovery measurements and the four
previously reported DECam positions predicts the 15 different exposures
to 0.306 arcsec or better. It also predicts the four additional Rubin
detections outside the paper's alert table within 0.167 arcsec.
Our 53-position fit uses just our 17 DECam measurements and 36 Rubin
positions, with no duplicated exposures. It spans 4960.64 days, has RMS
0.131 arcsec, and predicts every withheld calendar year within 0.465 arcsec.
The elements are barycentric estimates at the stored TDB epoch. The
covariance is formal and ignores correlations within a night. This result
tests the linking method on a known object.

### R148. Independent validation on seven bodies and two later archive queries

Run `python survey_api.py && python rubin_external.py`. Use only the
original discovery measurements and the [published DECam positions
from Cerati](https://arxiv.org/abs/2611.38833) to fit each of the seven
objects with overlapping archive coverage. Test every one of our
second-season Rubin observations, including those absent from that study.
The 53 measurements across 35 object-night pairs give a prediction RMS
of 0.155 arcsec, maximum 0.377 arcsec. All 19 absent from that alert table
are within 0.278 arcsec. These were selected by our previous searches.
This independent orbit check measures agreement on the selected matches.
Completeness and false alarm rates elsewhere remain uncertain.

Four more NSC queries for 2025 NK190 returned 128 rows after the R147
snapshot. Keep the R147 state and selection fixed. Within 0.6 arcsec we
find positions on 2018-09-17 and 2019-08-11, respectively 0.117 and
0.015 arcsec from prediction. The latter has NSC flag 1 and another
source 2.54 arcsec away, so its photometry may be contaminated. The
combined 55 positions span seven calendar years with observations and
give 0.129 arcsec RMS. Each omitted year is predicted within 0.466
arcsec. The supplementary data include all 128 rows, the two proposed
matches and the updated Cartesian solution with covariance. One of
19 planned NSC queries failed and contributes no evidence.

### R149. Three-night search using resolved motion and a fourth-night test

Run `python survey_api.py && python rubin_conflicts.py && python rubin_dh64.py`.
The replay refits the four overlapping bright alternatives and the
control orbit from frozen positions. It also reads the earlier
[Cerati 2026 Rubin alert table](https://arxiv.org/abs/2611.38833).
The counts and input motions are in `measurements/cosmos-trail-*.csv`.

Starting from 26 measured overnight trails in COSMOS, I combined each
with pairs of other nights. In a tangent frame the projected displacement
has a term proportional to depth and another proportional to radial
speed. Solving for those terms screens 302,716,962 combinations before
integration. There are 2,806 overlapping accepted sets after gravitational
fitting and recovery of other detections near each path, most with only
three nights. For search details see `rubin_kernel.py` and the R146
extraction. Add cone 1 from 61089 to 61141 to the earlier sample,
giving 475,727 rows, of which 261,981 survived screening. Use the trail
numbers in the counts file with `python rubin_kernel.py --tag optimized1`.
The next stage in `rubin_forecast.py` searches a wider set including
December, 567,056 rows from 1,950 visits. The archive queries and case
numbers can change. The published replay uses the exact measurements.

Two of the extra nights appear convincing only with a subset of visits.
For the 57.8 au fit, two measurements belong to a sequence of nine at
41.44 arcsec/h against 2.66 predicted. Two approximately 92 au solutions
share a twelve-visit sequence at 27.46 against 1.52 predicted. One
solution becomes unbound on refitting. The 61 au path uses a position
that repeats within 0.4 arcsec in all 25 observations over 33 days.
None provides evidence for a distant body at the fitted brightness.

The 123-visit control covers 17 nights and matches **2026 DH64**.
Its fit predicts all 283 MPC positions within 0.435 arcsec, including
40 observations shared with our sample. Of the 83 other detections,
14 match the earlier Cerati list in both ID and time. An orbit using
the MPC positions and those 14 predicts the other 69 on twelve nights
with 0.128 arcsec RMS and a 0.482 arcsec maximum. These comparisons
are against specific snapshots. They do not establish priority. The
366 unique measurements give a 114.83-day arc with 0.147 arcsec RMS.
The body was at about 28 au and is far too faint to meet the size goal.

### R150. A multi-year search of seven VST-ATLAS fields

Run `python survey_api.py && python vst_multiyear.py --all` to refit
all 225 retained four-position paths from their individual observations,
count displaced matches and test the four nearest fifth visits. Omitting
`--all` limits the orbit refits to the four closest cases. The frozen
files include the 73 ESO source-list identifiers and hashes. The trials
table preserves the nearest magnitude-compatible visit for each fit and
shift, plus every such hit within 2 arcsec. The single-season VST
Gonggong control in R139 is separate from this search.

The seven fields have 1,202,030 measurements. Starting from 29,122
selected rows, the search tests 5,557,648,226 combinations, retains
4,960,794 provisional triples and proposes 13,332 fourth-visit sets.
Of 225 accepted fits, 153 span at least three observing seasons.
Nineteen have one or more positions that recur near the same sky point
elsewhere in the source lists. The search includes them in the counts.
For the full extraction see `vst_tiles.py`, `vst_source.collect` and
`vst_blind.py`. Run `vst_years.py` on 6381, 6382, 6383, 15454, 532,
533 and 534. Use `vst_later.py` separately on the first three, the
isolated field 15454 and the last three so the neighboring pointings
are searched at the same time.

Four fits have an additional visit within 0.8 arcsec and 1.25 mag.
Eight predictions shifted by 11 arcsec along either or both axes
yield 3, 1, 0, 6, 2, 3, 0 and 2 fits passing the same test. At 2
arcsec there are 14 at the predicted positions and a shifted average
of 12.5. The fifth-visit search is a selection step. It cannot serve
as an independent confirmation once those measurements enter the fit.

The distances after refitting five positions are approximately 91,
140, 139 and 141 au. The last three paths share their first two
measurements and two share four of the five. Two positions of the
141 au path also show bright coincident peaks in Legacy Surveys DR10.
Omitting the 2017 visit from the 140 and 139 au paths gives misses
of 398 and 480 arcsec with large uncertainties. The evidence leaves
these as unconfirmed alignments. Independent image tests are needed.

### R151. Independent image tests of all four VST paths

Run `python survey_api.py && python vst_archive_check.py` for a replay from
the stored flux arrays. Add `--images` to retrieve and reduce the same
196-pixel cutouts from the STScI Pan-STARRS1 warp archive. Each plan
includes the sky coordinates, file paths and SHA-256 digests. For a new
selection from the archive use `python vst_program.py --max 12` followed
by `python vst_archive_check.py --freeze 12` in a separate copy.

I fit the five VST measurements alone, then chose one PS1 exposure per
night in order of predicted position uncertainty plus a filter penalty.
Of the first 12 nights per path, 33 of the 48 cutouts gave usable target
pixels on 20 distinct warp files. Some paths share exposures. All valid
tests are more than ten days from the corresponding VST observations.
The control uses a separate fit to four VST and ten DECam positions of
Gonggong. No PS1 photometry enters any fit.

The statistic is a weighted sum of clipped, locally filtered fluxes
normalized by the scatter of 160 translated tracks. I tested the nominal
trajectory plus 64 draws propagated from the linearized orbit covariance,
repeating that search at every translation. The following counts compare
the highest score at each translated location with the target maximum.

| Path | Valid nights | Nominal | Maximum | Translations at least as high | Planted above 5 |
|---|---:|---:|---:|---:|---:|
| Gonggong | 6 | 11.03 | 11.03 | 0/160 | 24/24 |
| 666 | 10 | −1.65 | −0.52 | 155/160 | 24/24 |
| 613 | 8 | 0.12 | 1.49 | 63/160 | 24/24 |
| 619 | 9 | 1.21 | 1.58 | 53/160 | 24/24 |
| 635 | 6 | 1.32 | 1.87 | 21/160 | 23/24 |

I added one Gaussian source at a time at 24 translated positions per
path and repeated the pixel processing. The assumed V magnitudes were
21.85 for Gonggong, 22.10 for case 666, and 22.60 for the other three.
For all four test cases the artificial sources are 0.42–0.87 mag fainter
than the median V inferred from the VST detections. At the fixed planted
positions 95/96 passed, versus 0/96 at the same positions before addition.
These are empirical sensitivity checks conditional on assumed color,
profile and position. The trials share sky structure. The counts do not
give a formal false alarm probability. None of the four proposed orbits
has support from these images at the expected brightness.

### R152. Three more observing nights in 2018 for 2025 NR189

Run `python survey_api.py && python rubin_prior.py --name '2025 NR189' && python rubin_seasons.py`.
The measurement files include 234 candidate rows returned in 13 local
NOIRLab Source Catalog searches, the four matches, a six-component
state and its formal covariance for the 53-position fit.

I began with 49 Rubin positions from the two-season search. Four earlier
DECam detections span 124 days in 2018 and lie 5.09–6.12 arcsec from
the Rubin predictions, each within the formal error ellipse. One of
the four also appears in [Cerati's archive table](https://arxiv.org/abs/2611.38833).
Combining that publication's four earlier positions with just the 37
MPC discovery positions predicts the three other DECam detections at
0.087, 0.091 and 0.230 arcsec. The first is 109.68 days earlier than
the earliest record in those inputs.

Using the published position for the shared exposure and counting each
of the remaining exposures once gives 56 positions over 3,101.68 days
in six calendar years. The gravitational fit has 0.103 arcsec RMS.
Omitting each calendar year in turn and refitting gives a largest
prediction error of 0.310 arcsec. The largest error for the omitted
2018 group is 0.219 arcsec. This supports identification with an
existing object. The comparison concerns specific frozen records and
does not establish priority for the observations.

### R153. An independent 32-night recovery of 2025 YC23

Run `python survey_api.py && python rubin_yc_check.py`. This reruns
the gravitational fit, time and position joins, comparison to the
published identifiers, alternate-night tests and combined solution.
The 913 alert rows include the ALeRCE measurement and visit identifiers.
The previous orbit, 697 optical positions and selected initial state
are also stored. The earlier comparison table comes from
[Cerati 2026](https://arxiv.org/abs/2611.38833) with a content digest
checked by `rubin_prior.py`.

As a positive control I ran `rubin_kernel.py --tag optimized1 1` using
the first trail in the R149 input list. I chose the fit with the most
distinct nights, then the most visits and lowest RMS. Of 17,788 highly
overlapping fits this selects case 1125. The 913 distinct visits span
115.83 days. Their gravitational fit has 0.071 arcsec RMS. Alternating
the 32 nights in time order and fitting only one half predicts the 492
and 421 held visits with maximum errors of 0.297 and 0.210 arcsec.
The same short arc misses the 2016 Subaru positions by up to 15.61
arcsec with a predicted major-axis uncertainty of 45.23 arcsec.

There are 487 Rubin observations matched to the MPC snapshot within
three seconds, 71 alerts matched to Cerati by identifier, and 23 shared
between those sets. The other 378 visits span 18 nights. An orbit fit to
just the 697 prior MPC positions predicts those 378 to 0.067 arcsec RMS,
maximum 0.249 arcsec. Combining unique exposures gives 1,123 positions
across 3,723.80 days with 0.089 arcsec RMS. The astrometry does not
extend this time span. The 378 count refers only to the two snapshots.

`rubin_prediction.py` separately queries near the old orbit without
excluding alerts that already have a Solar System object ID. In the
December window MJD 61355–61390 the query returned 158 alerts and
none within six arcsec. The search has no independent new season for
this known body. Absence from the alert stream need not imply absence
from images.

### R154. Recovering motion from Palomar Transient Factory point sources

I used [IRSA's Palomar Transient Factory archive](https://irsa.ipac.caltech.edu/Missions/ptf.html)
to locate exposures overlapping Eris in 2012. The search uses single
exposure measurements in `ptf_sources`. The first region includes Eris
as a control. Eight neighboring cones were searched with identical cuts.
No predicted object positions enter the linkage.

Run `python survey_api.py && python ptf_control.py`. This rebuilds all
nine searches from the selected measurements and checks membership,
counts and omitted nights. To retrieve the underlying point sources
from IRSA, run `python ptf_fields.py && python ptf_arc.py && python ptf_control.py --freeze`
in a separate copy. The supplementary pointing search is
`python ptf_select.py Eris --years 3`.

The nine queries returned 110,462 rows before overlap removal. After
rejecting fixed sources and applying brightness and shape cuts I kept
2,849 field entries, 2,843 distinct measurement IDs. Six appear twice
in the overlapping margins. Each cone was linked separately. For each
pair of nights at least eleven days apart I estimated a range of inverse
distances consistent with bound motion. A third night must lie close
to the interpolated barycentric position for some value in this range.
Of 5,335 possible middle positions, 634 passed the consistency test.
Searching for a fourth night left four overlapping groups. Only one
distinct orbit survived. It is Eris, recovered in 18 exposures on ten
nights across 35.95 days. The largest separation from its propagated
catalog orbit is 0.453 arcsec.

This short baseline illustrates a problem with eliminating every
apparently unbound solution. A free six-parameter fit gives eccentricity
1.41 at 0.096 arcsec RMS. Using a zero-centered line-of-sight velocity
prior of 0.0009 au/day gives eccentricity 0.45 at 0.109 arcsec RMS.
Varying the prior width from 0.0003 to 0.002 au/day moves the fitted
distance from 96.53 to 96.62 au but changes the semimajor axis from
67 to 80 au. The nominal prior gives 0.130 arcsec RMS and a 0.317
arcsec maximum when predicting one withheld night at a time. These
data recover the motion well and leave the orbital energy uncertain.

### R155. Motion across six high-cadence COSMOS nights

This search starts with different nights. It needs no measurable
within-visit trail. From nine overlapping ALeRCE cones on MJD 61090,
61091, 61094, 61095, 61096 and 61097 I reduced stationary repeats and
near-simultaneous alerts to 321,711 entries. Counts below include overlaps
until paths are compared by exact sets of measurement identifiers.

Using the same parallax geometry as R154, I tested 409,184,277 endpoint
pairs and retained 17,726,791. I examined 350,549,172 possible middle
positions and retained 278,089 triples. I grouped similar predictions in
half-arcsecond cells and restored alerts from all six nights. At least
five exposures on three nights had to agree. There were 4,233 distinct
support sets within the fields. A straight-line fit in barycentric
coordinates followed by overlap checks left 128 gravitational fits.

Twelve fits passed the short-arc checks, with ten distinct sets of
alerts. Six sets belong to known objects. Their full propagated catalog
orbits predict all 2,506 positions within 0.394 arcsec.

| Object | Visits | Nights | Largest error in arcsec |
|---|---:|---:|---:|
| 2026 DH64 | 68 | 5 | 0.231 |
| 2026 DS78 | 849 | 6 | 0.307 |
| 2025 YC23 | 788 | 5 | 0.299 |
| 2026 DZ64 | 592 | 6 | 0.354 |
| 2015 BO641 | 204 | 6 | 0.393 |
| 2026 BA15 | 5 | 3 | 0.217 |

The four unmatched fits have five positions each. For each I restored
other measurements associated with the same Rubin alert identifiers.
These show fast sources at 33.82, 32.33, 36.73 and 40.96 arcsec/hour
over five or six exposures. Each motion is incompatible with the slow
fit even allowing 7.5 arcsec/hour and a 0.12 arcsec error floor. All
four are rejected. The search is incomplete for objects missing from
the alert stream or affected by the cadence and brightness cuts.

Run `python survey_api.py && python rubin_nodecheck.py` for the saved
observations, independent ephemerides and restored groups. To obtain
the nine input samples and rerun the entire selection in a separate
copy use `python rubin_six.py && python rubin_between.py && python rubin_nodefit.py && python rubin_nearby.py && python rubin_nodecheck.py --freeze`
after setup. Use `python rubin_nodefit.py --full` for a slower comparison
without the linear prefilter.

### R156. One season of Eris can support an unrelated five-night track

Run `python survey_api.py && python ptf_mixed.py --search` with a C++17
compiler. Omitting `--search` checks the saved orbits, positions and
season predictions without compiling. To refresh the inputs separately
use `python ptf_sky.py --stop 1 && python ptf_link.py --stop 1 && python ptf_repeat.py --stop 1 && python ptf_mixed.py --freeze`.
The [IRSA PTF light curve table](https://www.ptf.caltech.edu/page/lcgui)
includes transient singletons. I selected transient entries with at most
six observations, using the measured source coordinates at each visit.
I approximated exposure midpoints by adding 30 seconds to the start
times. These measurements require individual image checks for precision
astrometry.

Near RA 25.35°, Dec −3.63° the 1.24° cone returned 28,200 rows. After
filtering, 11,251 detections cover 24 nights in three seasons.
Searching for two nearby nights at one end of the arc and two more
seasons gave 2,759 refined four-position paths. Of 1,815 bound paths
with a magnitude spread below 1.35, 1,545 predicted an additional night
within 1.08 arcsec and 1.08 mag. None did at the eight displaced controls.
The 28,704 successful predictions all correspond to just 26 measurements
of Eris. After removing overlapping solutions, four fits remained.

| Fit | Positions | Nights | Distance in au | RMS in arcsec | Largest 2009 error | Largest 2010 error |
|---|---:|---:|---:|---:|---:|---:|
| Eris | 26 | 17 | 96.70 | 0.108 | 0.22″ | 0.18″ |
| 1 | 8 | 6 | 109.33 | 0.372 | 80.22″ | 31.35″ |
| 2 | 8 | 6 | 109.13 | 0.379 | 72.42″ | 28.69″ |
| 3 | 5 | 5 | 108.42 | 0.383 | 289.45″ | 101.87″ |

Each prediction excludes the indicated season. The full Eris fit
covers 1,224.81 days. It predicts the omitted 2012 season to 0.537
arcsec or better. Each weaker fit uses one unrelated point from each
earlier season and three to six detections of Eris in 2012. Omitting
2012 leaves only two positions for those fits. The linkage fails as
a discovery even though all eight translated tests returned zero.
This is a reason to check every observation against prior orbits and
seek confirmation in seasons independent of strong known tracks.

For R155 I also completed the comparison without the initial linear
prefilter across all nine fields. The two searches selected identical
lists of measurement IDs in every field, including repetitions.

### R157. Additional DECam positions for 2025 ND497 and nightly weighting

Run `python survey_api.py && python rubin_prior.py --name '2025 ND497' && python rubin_nightweight.py`.
The comparison fits use 31 discovery positions and four earlier
[Cerati positions](https://arxiv.org/abs/2611.38833) to predict the
additional measurements. I checked exposure names and times to avoid
duplicating measurements.

Of 1,202 NSC rows screened against a two-season orbit, 42 passed the
initial cuts and 15 are consistent with a single gravitational solution.
Two are shared with the published set. Of the other 13, twelve are from
April 2013 and one is from 2019. Four nights have no observation in
that comparison table. The 35 prior positions predict the 13 additional
positions within 0.224 arcsec. The sequence in April moves from
RA 315.02850°, Dec −17.85320° to RA 315.05733°, Dec −17.84621°
in just over three days.

Combining unique exposures including the five later Rubin positions
gives 53 positions over 4,960.65 days in six calendar years at RMS
0.167 arcsec. This does not extend the earliest published observation.
The entire 2013 season is harder to predict. With all 2013 observations
removed, its worst error is 1.74 arcsec. Giving each night total weight
comparable to one position lowers this to 1.29 arcsec. Adding just the
first 2013 night yields a maximum error of 0.224 arcsec on the ten later
positions in that sequence, or 0.201 with equal nightly weights. Treat
the formal covariance as conditional on the astrometric weights.

### R158. Two unresolved single-season Rubin tracks near XMM-LSS

Run `python survey_api.py && python xmm_verify.py`. This fits the
individual astrometric measurements, predicts unseen nights, checks
the closest frozen catalog comparisons and attempts joint fits with
earlier groups. Files named `xmm-*` contain the selected visits, earlier
candidates, initial states, final barycentric solutions and formal
covariance matrices. These are internal search labels. Neither track
qualifies as a dwarf planet candidate.

The first wide cone is centered at RA 35.65°, Dec −4.75°, radius 1.40°,
near one of [Rubin's deep fields](https://rubinobservatory.org/explore/how-rubin-works/lsst/survey-strategies).
I searched individual ALeRCE alerts on MJD 61340–61390. Of 12,449
positive unassigned detections, 3,721 survived the repeat and template
cuts. A search requiring four distinct nights gave two high-support
sets. From the first 26 visits of track 0, the gravitational orbit
predicted two further observations in a wider search. Both are 1.508°
from the original center, outside the search area and 13.04 days after
the end of the training arc. The errors are 0.104 and 0.163 arcsec.
The later Rubin visit IDs are 2026121400117 and 2026121400118. Both
measurements come from one additional night.

| Quantity | Track 0 | Track 1 |
|---|---:|---:|
| Visits on distinct nights | 28 on 15 | 18 on 10 |
| Fit RMS in arcsec | 0.094 | 0.092 |
| Distance in au | 37.70 | 34.96 |
| Largest later error from first half of nights | 0.64″ | 5.15″ |
| Largest earlier error from second half | 0.25″ | 0.26″ |
| Approximate V absolute magnitude | 7.42 | 8.02 |
| Diameter at geometric albedo 0.04 | 218 km | 165 km |
| Albedo needed for 400 km | 0.0118 | 0.0068 |

The photometry uses assumed band conversions and no phase correction.
There is no independent evidence for such low albedos. The first
and second halves were split by date. The quoted distance and the
orbit use all visits with a radial velocity prior of 0.0011 au/day.
The unregularized and regularized fits to the original visits agree
closely in distance. Their short baselines leave considerable freedom
in predicting other years.

I searched the MPC Distant file with SHA-256
`ade5996bb778f848f5c0ef3c3f7533943f8cb67240b27209cba607a7702707b3`
at the beginning, middle and end of each training arc. Propagating
the closest comparisons to all measurements leaves minimum separations
above 1,379 arcsec. Among 8,809,470 older isolated observations the
linearized covariance search retained 12 and 92 possible positions.
No repeated faint or unmeasured group tested yielded a consistent
joint orbit. The earlier alert queries contain coverage gaps. Prior
identification remains unresolved, and the evidence covers one season.

To repeat the initial extraction separately, use `python rubin_dec_sky.py --stop 1 && python rubin_dec_link.py && python xmm_paths.py` after setup.
The last command optionally uses the local X05 isolated-observation table
from the earlier update search. The optional `xmm_epochs.py` checks
wider windows and `xmm_prior.py` searches the full parsed isolated file
from `fetch.py`. Public catalogs may have changed since extraction.

### Fainter XMM-LSS paths and a test against the Sloan archive

I repeated the Rubin search at a 460 nJy floor in a 1.92 degree cone
around (35.65, −4.75), keeping the same dates, positive sign, signal to
noise, template flux and repeat cuts. This produced 24,647 unassigned
detections and 7,376 search inputs. The four-night and close-pair scans
produced 16,660 and 1,796 preliminary quartets. Fourteen accepted fits
reduce to six sets of observations when larger fits take precedence and
sets overlapping previously selected measurements by more than 40% are
discarded. The six share no observation IDs. Two repeat the previous
search. This is a sensitivity check on overlapping data.

| Local track | Visits | Nights | Barycentric distance (au) | Diameter at 4% reflectivity (km) |
|---|---:|---:|---:|---:|
| 000-0-0 | 28 | 15 | 37.70 | 218 |
| 000-0-1 | 7 | 6 | 37.87 | 146 |
| 000-0-2 | 18 | 10 | 34.96 | 165 |
| 000-0-3 | 10 | 7 | 41.84 | 212 |
| 000-0-4 | 7 | 6 | 40.64 | 178 |
| 000-1-2 | 8 | 3 | 36.09 | 185 |

These estimates use the same provisional V conversion and radial
velocity prior as above. The scan assumes 0.16 arcseconds per axis and
the subsequent fits use 0.15. Short arcs can give poorly determined distances.
The last track has six of its eight positions on one night. None
supports a new dwarf planet claim.

**2015 TQ454** accounts for track 000-0-1. The seven DECam positions
in the MPC snapshot cover 795.86 days and alone miss the Rubin positions
by 24–26 arcseconds. Including the first Rubin visit brings all six
other predictions within 0.088 arcseconds. Six Rubin measurements
already appear in the [Cerati association table](https://arxiv.org/abs/2611.38833).
The orbit using those six and the seven MPC rows predicts Rubin
171281944062460095, 17.95 days beyond that sample, to 0.064 arcseconds
(formal major axis 0.078). All 14 measurements span 4,072.91 days with
0.127 arcseconds RMS. This is an independent recovery with one additional
visit relative to the two snapshots. The remaining five tracks have no
ID match in this association table. Their identities remain unresolved.

**The long link to Sloan s14c7e is rejected.** On 000-0-3, the five
bright detections predict four fainter positions within 0.221 arcseconds.
A later point is 5.71 arcseconds away with a 4.19 arcsecond formal major
axis. A separate low-flux selection includes that same point. Treat this
as a provisional single-season fit. The ten-position orbit gives 64
possible old observations in the propagated screening ellipses. Of 19
repeated names passing the magnitude cut, only s14c7e gives a bound joint
fit within tolerance. That fit spans 9,562 days and has 0.224 arcseconds
RMS. Predicting one Sloan point from the other misses by 0.63 arcseconds.
More decisively, [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/)
shows a persistent source within 0.19 arcseconds of the pair midpoint in
all four bands, with central filtered scores from 26 to 146 in units of
local scatter. The two positions five minutes apart do not establish an
earlier season.

Run `python survey_api.py && python xmm_check.py` for a compact replay.
Add `--images --prior` to check the DR10 cutout and the Cerati tables.
To search again, first run the brighter central field described above,
then `python xmm_survey.py && python xmm_survey.py --link`. With the large
ITF archive and parser from `fetch.py` available, run
`python xmm_candidates.py --stop 1 --old`, then `python xmm_twenty.py`.
The archive scan for the least certain orbit can take a long time. Only
the 000-0-3 isolated observations enter the compact Sloan test. The
separate bright-to-faint prediction is available in `xmm_faint.py`.

### Four seasons in the Galactic plane with no close pair

I tried one detection per season in four separate years. This lets an
object enter the search even if every visit lacks a usable second date
in the same observing window. The data come from the 64 earlier NSC DR2
Galactic fields. The discovery pass selects 2,200 positions per field.
It rejects repeats on different nights, cuts on shape and uncertainty,
and takes the best-ranked positions across the available years. Only
140,800 positions from a much larger pool enter this first pass.

For a first and last position, the observer displacement and escape
speed constrain the inverse distance. Each possible middle observation
gives an interval with allowances for perspective, solar acceleration
and measurement error. I intersect intervals from different years,
then profile inverse distance and radial speed with the existing
Lagrange coefficient model. This is an approximate filter, with a
distance window of 83 to 1,200 au. Gravitational integration including
the planets is used to assess the control predictions and for any
candidate with an additional position.

* 57,726,195 outer pairs led to 11,717,841,500 middle-position tests.
  These reuse detections. They yielded 186 preliminary quartets and
  131 refined orbits.
* I looked for a fifth date among 4,452,822 positions, including the
  less restrictive set. At 23,529 in-field prediction times, zero
  matches fell within 1.3 arcseconds. Eight offset tracks gave seven
  matches in total. The fields can overlap. There is no candidate in
  this pass and no exclusion of a population.
* To measure the loss after detection, I planted 16 trajectories at
  each of six nominal distances. Their times follow DECam visits in
  outer field 0, with only one position in each of five seasons,
  0.105 arcsecond coordinate noise and 0.14 magnitude scatter. I held
  the middle season out of all seeds. With 480 real background rows,
  92 of 96 trajectories passed refinement. The prediction search found
  91 withheld points, respectively 16, 15, 15, 16, 16 and 13 at 95,
  135, 200, 310, 480 and 750 au. Full gravitational refits of the 92
  four-position tracks had median withheld error 0.197 arcseconds and
  maximum 1.407 arcseconds. This assumes five measured positions inside
  the field and bypasses source selection. It does not measure image
  detection efficiency or sky coverage.

Run `python survey_api.py && python four_check.py` for the complete
injection test, the first real field's quartet search and the recorded
per-field totals. A C++17 compiler is needed. To repeat the survey from
the source, run `python north_fields.py`, `python galactic_fields.py --stop 64 --cap 850`
and `python four_years.py galactic --stop 64`. Repeat the field retrieval
if the archive times out. Use `python four_rank.py` to review totals.
The independent time sample for `four_controls.py` comes from
`python north_rank.py --stop 1`.

### Held-out Pan-STARRS visits and DECam pixels on the VST paths

I used visits 13 through 30 in each of the five R151 plans. Within each
plan these use different nights from the first test. The 72 new cutouts
for the four proposed orbits gave 49 usable measurements from 30 distinct
warp files. Exposure overlap between paths means these are correlated.
The comparison orbit for Gonggong has ten usable measurements in the
new sample. The statistic, covariance draws and offsets remain unchanged.

| Orbit | Usable nights | Nominal score | Highest of 65 | Translated peaks at least as high out of 160 |
|---|---:|---:|---:|---:|
| Gonggong | 10 | 10.44 | 10.46 | 0 |
| 666 | 13 | −1.08 | 0.75 | 135 |
| 613 | 14 | 2.02 | 2.34 | 39 |
| 619 | 12 | 0.81 | 1.09 | 82 |
| 635 | 10 | 0.42 | 1.03 | 91 |

With the earlier brightness assumptions, 90 of 96 artificial sources
exceeded a score of 5. None of the same locations did so before planting.
These injections assume Gaussian profiles at known positions. They test
the specified brightnesses and paths only.

The DECam images give a separate check. At the fixed position for 666,
the 2012 r exposure 138062 gives a score of 3.23, with five of 620
control locations at least as high. The 2013 r exposure 255039 gives
only 0.84. For 613, the 2019 i exposure 861463 gives −1.16. The single
positive fluctuation is insufficient evidence of a real track.

Run `python survey_api.py && python vst_hold.py` to check the predictions,
DECam measurement summaries and stacks. Add `--images` to repeat the
PS1 pixel reductions. For fresh DECam retrieval, after the earlier VST
five-point search, run `python vst_coincidence.py 6383 --image 666 0`,
`python vst_coincidence.py 6383 --image 666 1` and
`python vst_coincidence.py 532 --image 613 0`. Each downloads a large
mosaic and retains only the target detector.

### Using single Pan-STARRS detections to check dates and motion

I kept the six previously chosen control fields and collected the DR2
mean entries with one detection, zero stack detections and reported
RA uncertainty at most 0.054 arcseconds. I tested whether trajectories
estimated only from the older multiple-detection entries could predict
these singletons. I then expanded each apparent match back into its
individual exposure times. The loose fit uses the catalog means. The
exposure fit requires at least one measurement within 0.20 days of the
mean date for every participating group.

The six fields contain 236,979 selected singletons and 57,668 earlier
groups. The 2,906 distinct input quartets within fields generated
281,373 in-field predictions. The 992 apparent matches within 1.25
arcseconds are highly redundant. Eris alone contributes 969. Five
extended orbits passed the preliminary fit.

* Eris has 42 retained positions on 18 nights after removing a
  different-day detection from one group. Its RMS is 0.044 arcseconds.
  Withholding a full season at a time gives a maximum error of 0.154
  arcseconds. All 19 measurable internal displacements are closer to
  the predictions from other nights than to zero.
* Haumea has 17 positions on eight nights, 0.032 arcseconds RMS,
  0.145 arcseconds maximum error when withholding a season, and seven
  of seven internal motions in better agreement with the orbit.
* In the three other apparent paths, one, two and two catalog groups
  have no observation near the mean date. The largest minimum gaps
  are 282, 497 and 29 days respectively. None of those paths survives.

An empirical calendar provides an inexpensive preliminary check. For
each field, I used all distinct times in its singleton sample. Across
the 47 entries in these five fits, the nearest calendar time was at
most 0.012 days away for all 42 entries with timestamp support. All
five failures were at least 4.63 days away. A 0.022 day cut separates
these examples. Singletons supply their own times, and I developed
the check after seeing the failures. A field with missing visits could
lose a real track. This is a diagnostic and requires further testing.

For an exposure-level replay use `python survey_api.py && python pan_clock.py`.
For live tables after the earlier Pan-STARRS grouped searches, first
run `python pan_closer.py` for the shorter-distance trajectories, then
`python pan_isolated.py && python pan_blend.py && python pan_solo_check.py`.
The three paths in the Gonggong pointing have no demonstrated link
to Gonggong. Neither recovered control constitutes a discovery.

### Four nights of short-duration DECam groups

I searched ten overlapping NSC DR2 pointings around the 2013 April 16–19
W84 visits, including the known 2025 ND497 field. I allowed catalog
groups lasting up to 0.23 days, with an r measurement from 15.5 to
23.8 mag. I used the group time plus 30 seconds for these 60 second
exposures. The first pass looks for three-night parallax and a fourth
distinct time with consistent brightness. The gravity fit uses a radial
speed prior. Its distance over three days is weakly determined.

The ten queries returned 12,751 rows for 7,043 distinct catalog IDs.
The shape cuts retained 5,936 distinct IDs. The only sequence to pass
appeared twice in the overlapping pointings. Its seven catalog positions
fit to 0.057 arcsec RMS. I then ran a separate search over the 1,147
individual measurements from the much smaller 2025 ND497 prediction
cones. One sequence passed with 13 measurements at 0.094 arcsec RMS.
Every measurement ID matches the earlier 2025 ND497 recovery, with
1, 2, 2, 1, 2, 2 and 3 visits per catalog group. Fitting the group
positions again while leaving out each night predicts all individual
positions on the omitted night within 0.311 arcsec, median 0.152.
These are cross-validation errors on a selected track.

This is a positive control for merged groups. A nearest-catalog test
would have been misleading here, with roughly 480 arcsec separation
from the nominal orbit in our starting snapshot. No second object passed.
The measurement cones cover a much smaller area than the group queries.

Run `python survey_api.py && python quad_check.py` for the stored
input replay. Use `python quad_object.py && python quad_fit.py` for
live group searches. `quad_2013.py` also provides a slower optional
direct measurement query that may time out on large cones.

### Four-season search in 154 more DECam pointings

I ran the four-season search at 83–1,200 au on 107 earlier fields
(cap 2,150) and 47 outer fields (cap 2,400). These are counts with
overlap. Of 341,722 seed positions across 4,672,374 searchable rows,
26,600,078,186 interpolation checks produced 877 preliminary solutions.
613 survived refinement. There were 29 extra matches within 1.3 arcsec
from 469,495 tests, versus 38–51 at each of eight shifted locations.

Nine five-night fits survived the initial cuts. They use 44 distinct
source IDs. Each misses one or more nights when held out by at least
0.65 arcsec. No track passes a nominal 5% goodness-of-fit test with
0.15 arcsec added in quadrature to each position uncertainty. Four
would pass at 0.20 arcsec. These are sensitivity checks after selection,
with four degrees of freedom and independent Gaussian coordinates.
Three of those four vary by more than 1.97 mag in a single filter.
One position of 000-0 coincides with a source visible in all four
Legacy Surveys DR10 bands. The stacks may include survey exposures.

The consistent-brightness exception, 005-0, has five nights over
1,340 days, r = 20.47–20.92 mag, a nominal distance of 115.87 au and
a worst omitted-night error of 3.24 arcsec. An additional DECam
r exposure, 591490, seven days from the nearest fit input, covered
its prediction on N20. Its survey 10-sigma depth was 22.62 mag.
I calibrated 70 Gaia ties, with 0.007 and 0.009 arcsec scatter per
axis. The signal at the prediction was −0.68 times the estimated
noise, and the maximum within 1.2 arcsec was 1.28. The nominal
major-axis prediction uncertainty is 0.093 arcsec. For 80 nearby
background stamps, three exceeded 5 before injection and all 80
did after adding a model signal of 12 noise units. In 77 the
strongest peak was within 0.4 arcsec of the injection. This checks
the filter on real backgrounds with the same fitted star shape,
without converting a particular magnitude to a calibrated count rate.

For the nine paths, no further nominal match appeared in the modern
isolated-observation search (8,809,284 rows scanned, 15 arcsec initial
geocentric cut). The three extra survey matches within 2 arcsec
all missed by over 5.5 formal standard deviations with the 0.24 arcsec
floor. All 44 requests to SkyBoT returned HTTP 204, so I leave
foreground identifications open. No track has convincing support.

Use `python survey_api.py && python four_assess.py && python four_chip.py`
for the stored fits, error tests and full local image grid including
the 80 noise stamps. To retrieve the image, after preparing the earlier
W84 exposure table run `python four_pixels.py 005-0 --index 0` followed
by `python four_chip.py --freeze`. For full searches with the earlier
field caches use `python four_years.py fields --cap 2150 --stop 110`
and `python four_years.py outer --cap 2400 --stop 60`, then
`python four_external.py` with the isolated-observation archive.

### Twenty-two proposed Rubin recoveries from short windows

I searched the 64 available Rubin fields with three or more nights
from the wider sample starting at field 23. The search uses short
intervals up to 52 days to make seeds, then looks across the available
window. Two modes allow either four nights or a close pair. I collapsed
solutions sharing over 40% of their detections with retained tracks
and checked 506 distinct alert IDs in 77 paths.

Of the 506 IDs, 428 occur in the published
[Cerati 2026](https://arxiv.org/abs/2611.38833) associations.
Section 4.5 links 2000 QK252 to 2025 NJ194, which explains the
two designations on one path. The table covers all detections on
53 paths and some on 14 others. The latter 14 have 29 additional
measurements. Fitting earlier MPC positions plus the overlapping
alerts predicts these 29 with maximum separation 0.352 arcsec.

I tested the remaining ten paths against catalog positions. Eight
have plausible links to 2025 discoveries with 39 detections covering
three nights each. For this set I fitted the MPC data and the first
2026 night, withholding the other two nights. The median error of
the 25 withheld visits is 0.162 arcsec. The largest error is 1.068
arcsec for 2025 LF6. These are retrospective prediction tests after
selection. They remain subject to the accuracy of the earlier short
arcs and to any competing identifications.

| Object | 2026 visits | Initial and joint arc in days | Joint RMS in arcsec | Worst later prediction in arcsec |
|---|---:|---:|---:|---:|
| 2025 NN549 | 8 | 44 to 370 | 0.147 | 0.179 |
| 2025 NF497 | 6 | 64 to 378 | 0.141 | 0.124 |
| 2025 NJ548 | 5 | 45 to 371 | 0.148 | 0.257 |
| 2025 PV291 | 4 | 30 to 454 | 0.122 | 0.148 |
| 2025 LK2 | 4 | 109 to 400 | 0.183 | 0.162 |
| 2025 NK548 | 4 | 47 to 374 | 0.168 | 0.236 |
| 2025 MK349 | 4 | 57 to 388 | 0.143 | 0.497 |
| 2025 LF6 | 4 | 33 to 404 | 0.142 | 1.068 |

The 68 detections absent from those comparison tables and MPC
snapshots include six already used here for NY190 and OK344. This
is a cross-check against specific inputs, with no claim of priority.
The JPL-based orbit integrator uses equal 0.16 arcsec coordinate
errors. A multi-visit night can dominate its formal uncertainty.
The 2025 PV291 sequence has no measurement IDs in common with the
earlier four-date path in the same field.

The other two paths, 039-1-0 and 084-0-0, have six and four
positions over 18 and 17 days. Their approximate absolute magnitudes
of 8.39 and 7.84 fall far short of supporting a large diameter in
the tested albedo range. Their identities remain open.

Replay with `python survey_api.py && python rubin_within_list.py && python rubin_within_check.py`.
The initial states, MPC rows, per-visit forecasts and inventory are
under `measurements/within-*`. To regenerate after the R129–137
stream downloads and building the MPC parser, run
`python rubin_within.py && python rubin_within_prior.py`. This uses
the live archive for missing comparison arcs. Later additions can
change what counts as a withheld visit.

### DELVE DR2 as a source of individually dated measurements

I tested [DELVE DR2](https://arxiv.org/abs/2203.16565) using the
[NOIRLab Astro Data Lab](https://datalab.noirlab.edu/data/delve)
object table. Table 4 in the release paper gives the median observation
time and per-band visit counts. Requiring exactly one visit summed
over the four bands gives an individual epoch. I added half of the
recorded duration. On four shared exposures the resulting times agree
with NSC midpoints to within 0.00025 seconds.

I tested the April 2013 sequence in two fields, radii 0.21 and
0.60 degrees, containing 247 and 2,683 selected single detections
respectively. Each had eight exposures across three nights.
A parallax search requiring four measurements on at least three
nights returned one sequence in the smaller field and none in
the larger one. The fitted sequence has 0.046 arcsec RMS. Matching
by exposure number to the 2025 ND497 recovery gives separations
of 0.030–0.061 arcsec. These four positions come from the same
images processed by different teams, so they must not be counted
twice in a joint orbit.

With a 45 au starting distance and the same radial speed prior
as the earlier four-night test, this three-night fit predicts nine
other NSC measurements within 0.341 arcsec. The three on the
unseen fourth night miss by 0.222, 0.183 and 0.340 arcsec.
This targeted check establishes that real distant objects can be
recovered from the DELVE singleton selection. It provides no
estimate of completeness, and 2025 ND497 is a known object.

Run `python survey_api.py && python delve_quad.py` for the stored
replay or `python delve_single.py --stop 2 && python delve_quad.py --freeze`
to refresh both cones. The live query selects 16–23.6 PSF magnitude,
reported error 0.001–0.22 and flags through 3 in the observed band.
The data come from the DECam Local Volume Exploration Survey, which
uses Dark Energy Camera observations at Cerro Tololo Inter-American
Observatory. Astro Data Lab is part of NSF NOIRLab.

### Ten five-night fits in a deeper search down to 60 au

I repeated the four-season test with larger seed samples and a
lower distance threshold. The search used 107 earlier fields,
64 Galactic pointings and 41 outer fields (indices 6 onward).
The caps were 4,470, 4,600 and 4,120 respectively. The 907,528
seed entries and 8,622,737 prediction entries include field overlaps.
Of 229,513,530,911 interpolation checks, 12,225 preliminary orbits
yielded 8,671 refined solutions. The 1,713,363 additional tests
found 41 matches against 29–64 in eight offset trials. Ten paths
survived the initial screening. Only one survived a nominal
5% fit test with 0.15 arcsec added in quadrature per coordinate.

That one, fields-073-1 at 91.64 au with 0.112 arcsec RMS, has two
points with independent indications of much faster motion.

* In exposures 303551, 303555 and 303559 a straight line fits to
  0.010 arcsec RMS with speed 34.63 arcsec per hour.
* In exposures 304234, 304238 and 304242 the speed is 32.70
  arcsec per hour at 0.039 arcsec RMS.

The distant orbit predicts about 1.54 arcsec per hour. Each triple
uses one fit position and two neighboring detections in the same
night. The alternative solution in this field selects different
members of both of those triples. In field 53 a separate sequence
moves at 35.16 arcsec per hour. These tracks are consistent with
foreground contamination, without assigning an asteroid identity.
A single neighbor in a dense field is much weaker evidence.

I also tested the earlier 115.87 au path on a second DECam
exposure, 588651, 14 days from its nearest input. With 51 Gaia ties,
the fixed position gave −1.69 noise units and the maximum over
317 surrounding grid positions was 1.82. Of 80 nearby stamps,
two crossed five before injection and 79 after adding the model
signal. Neither independent visit supports that orbit.

Run `python survey_api.py && python four_close.py && python four_chip.py 588651`.
For the live image use `python four_pixels.py 005-0 --index 1` and
`python four_chip.py 588651 --freeze`. To repeat the search on the
earlier caches, run the following commands.

```sh
python four_years.py fields --stop 110 --cap 4470 --lower 60
python four_years.py galactic --stop 64 --cap 4600 --lower 60
python four_years.py outer --start 6 --stop 60 --cap 4120 --lower 60
python four_close.py --freeze
```

### Two five-night Palomar solutions checked in Pan-STARRS images

In Palomar Transient Factory cone 107, centered at 170.0, +4.30537
degrees with radius 0.53 deg, the public light-curve query returned
30,397 rows. The 11,513 retained detections covered 61 nights in
six seasons. The edge-pair search yielded 26,750 trial quartets,
14,096 after refinement, and 2,968 for additional-date predictions
after binding energy and brightness cuts. Three had an extra match
compared with 1–9 for eight displaced searches. Two orbits survived
the five-night screen.

I selected 21 different Pan-STARRS nights per path before measuring
flux. In the usable images I tested the fixed prediction and 64
draws propagated from the orbit covariance, repeated at translated
positions. For the injection test I used the faintest V estimate in
each Palomar set, with the same simple filter conversions as for the
VST checks. Scores are empirical relative to the displaced controls.

| Nominal distance | Palomar days spanned | Palomar RMS | Valid nights | Fixed score | Best score | Offset peaks as high | Planted above 5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 284.27 au | 1,845 | 0.284 arcsec | 8 | −1.00 | 0.57 | 126/155 | 23/23 |
| 78.28 au | 1,152 | 0.262 arcsec | 12 | −0.13 | 2.08 | 41/160 | 24/24 |

There were 20 usable files. Of 48 planned injections, 47 had
enough valid pixels. None of the 47 control positions exceeded five
before injection. The second path's fixed score alternates between
positive and negative when splitting the nights by rank. Neither
path has independent support. The very large distance on the first
orbit would also imply an implausibly bright absolute magnitude.

Use `python survey_api.py && python ptf_forecast.py --search` to
repeat the Palomar search from the filtered input and the image
statistics from the saved scores. To retrieve the data again use
the commands below. The live search requires the C++ compiler used
elsewhere here and can take several minutes.

```sh
python ptf_sky.py --start 107 --stop 108
python ptf_link.py --start 107 --stop 108
python ptf_repeat.py --stop 108
python ptf_independent.py 107000 107001 --limit 21
python ptf_independent.py 107000 107001 --limit 21 --measure
python ptf_forecast.py --freeze
```

### Pan-STARRS visit dates in eight additional fields

I held the 0.022 day calendar cut fixed and tested 112 multiple-visit
catalog entries from candidate tracks in fields 8, 18, 27, 46, 84,
87, 107 and 113. I took up to 40 per field in order of object ID,
independent of the individual exposure results. The selection is
specific to the search, so these rates need not apply to all PS1 objects.

MAST returned 276 individual detections for 111 entries. I used
the same definition as in the pilot, requiring a detection within
0.20 days of the catalog time. The cut rejected 35 of the 36
unsupported dates and kept 74 of 75 supported dates. It kept all 74
with a detection within half an hour. One rejected entry had a visit
0.1645 days away. The other discrepancy was an accepted entry whose
nearest returned detection was 0.9414 days away.

Only 107 entries had all expected detections. In this subset the
filter rejected all 33 unsupported dates and one of 74 supported dates.
For the five incomplete entries I queried 5.4 arcsec cones around the
mean positions. Among 196 returned rows there was no additional
measurement within 1.5 arcsec and 0.20 days to resolve a missing
visit. The discrepancy at 0.9414 days belongs to this incomplete
set, so I cannot rule out a missing observation. One object had no
measurements with its own ID in either query.

Use the calendar only as a first pass. Individual exposures are still
necessary to test simultaneity, direction and speed. This test adds
no new body. To replay the comparisons use `python pan_clock_near.py`.
For fresh measurements after the grouped and single PS1 runs, use
`python pan_clock_field.py --freeze && python pan_clock_near.py --live`.
The ongoing exposure sampler is in `pan_clock_hold.py`.

### Searching beyond the boundaries of the original DECam fields

I projected two sets of existing four-point seeds into neighboring NSC
fields within 13 degrees. I required the additional detection to be
at least 0.012 degrees beyond the source cone, within 1.27 arcsec of
the forecast and within 0.95 mag of the median proxy V. The 108,368
bound seeds from the northern and high latitude search yielded 14 hits
in 62 target fields, compared with 11–23 at each of eight displaced
positions. The 8,671 seeds from the four-season search gave no hits in
213 fields, with seven hits across the offsets. The searches differ
in selection and overlap. The counts include repeated opportunities.

Widening the magnitude tolerance to 1.12 gave 20 associations in
the first set. One five-night gravitational fit met the loose cuts
of 0.46 arcsec RMS, a bound solution and perihelion above 5 au.
It joined outer-001 and outer-003 across four seasons. The fifth
position lay 1.243 degrees outside the original cone and 1.140 arcsec
from its prediction with a 4.969 arcsec major-axis formal error.
The 51.54 au solution has 0.384 arcsec RMS. Taking the larger
coordinate error and adding 0.15 arcsec in quadrature yields chi
square 25.47 for four degrees of freedom. It would take a much larger
allowance to make that fit plausible.

A separate 400 s r image on MJD 57365.20737 (DECam 500514, N3)
covers the prediction 316 days from the closest input. I measured
0.07 at the predicted position and a maximum of 2.25 in local noise
units across 317 positions within 1.2 arcsec. At 80 nearby blank or
occupied sky positions, 11 exceeded 5 before injection and 79 after
adding a model source of amplitude 12. The peak was within 0.4 arcsec
of the planted position in 75 trials. This tests detection on these
backgrounds, without asserting an exact magnitude calibration.
The astrometry, chance rate and separate exposure all argue against
promoting this path.

Run `python survey_api.py && python four_outside.py` for the frozen
counts, fits, image filters and injections. From the NSC searches
above, run `four_cross.py` then `four_border.py` separately with
`--which edge` and `--which full`. Run `python four_reach.py --image 0`
and `python four_outside.py --freeze` to refresh the image test.

### Independent images for two Pan-STARRS calendar fits

The calendar screen combining single measurements with dated mean
objects yielded apparent five-night orbits in fields 102 and 46 at
132 and 272 au respectively. Both covered four seasons. The initial
fits had 0.175 and 0.200 arcsec RMS. I retrieved every expected
detection. Using the established 0.20 day date cut retained eight of
eight and nine of ten, with 0.314 and 0.281 arcsec RMS when refitted.
The fits predicted omitted seasons with worst errors of 1.98 and
1.65 arcsec. Only one of two and two of four intranight motions
were predicted better than by a stationary source.

I propagated the individual fits to 2018 ZTF images on 19 different
nights per path. I ranked nights on coverage, seeing, filter,
depth and uncertainty before measuring any flux. Scores are in
robust scatter units relative to 372 translated controls. Each
control performs its own search over orbit perturbations.

| PS1 field | Fixed | Best of nearby trajectories | Alternating dates | Controls beating alternating |
| --- | ---: | ---: | ---: | ---: |
| 102 | 1.63 | 0.12 | 0.67 | 98 |
| 46 | 0.92 | 0.68 | 1.49 | 48 |

The median V proxies were 20.15 and 20.35. Adding individual
Moffat sources along translated trajectories at r = 20.5 yielded
36 of 36 stacks above five in each field. None cleared five before
injection. At r = 21.5 the counts were 26 and 28. These estimates
assume g minus r = 0.78, Gaussian seeing filters and a fixed path
for the injected object. Neither orbit receives independent support.

Use `python survey_api.py && python pan_calendar_test.py` for a
replay including the ephemerides and measured stack statistics.
Following the PS1 calendar run and individual detection checks,
`python pan_calendar_images.py 1021 463` and
`python ztf_add.py 1021 463 --pixels` regenerate the image tests.

### Eight 2026 Rubin detections consistent with 2025 NM547

In the first 46 larger bright-alert cones, 14 returned usable positive
alerts after basic exclusions. There were 72,496 entries before the
second filter and 17,055 after. I required flux above 2,450 nJy,
a short catalog association and no assigned Solar System ID. The
10 distinct fitted tracks contained 55 measurements. Nine tracks
shared 43 alert IDs with [Cerati 2026](https://arxiv.org/abs/2611.38833).
The remaining track in cone 30 contained eight positions from three
nights, with none of those IDs in that table.

The nearest catalog object was 2025 NM547. The gravitational fit
to its 13 published positions spans only 19 days and misses the new
positions by up to 485.5 arcsec. Adding just the first 2026 position
brings all seven others within 0.611 arcsec. Adding the first night
instead predicts five measurements 10 to 12 days later with errors
of 0.342–0.517 arcsec. Removing each 2026 night separately gives a
maximum error of 0.119 arcsec. All 21 positions together span
372.92 days and give 0.099 arcsec RMS. The alert search used all
three nights. The withheld tests measure predictions from subset fits made
after finding the track.

I also checked one additional alert each for 2015 KY162, 2025 MW394,
2025 MF400 and 2025 MM396. With the earlier alert associations the
prediction errors were below 0.085 arcsec on all four same-night
additions.
These comparisons use the downloaded MPC records and the specific
alert table. They establish no discovery priority. NM547 is a known
object, and its returning arc has just two observing seasons.

Run `python survey_api.py && python rubin_nm.py` for the saved
associations and fit tests. To search fresh alerts use
`python rubin_brighter.py --stop 46` and `python rubin_brighter.py --link 0`.
The optional archive refresh uses the compiled OBS80 parser from
`fetch.py`, `python rubin_brightcheck.py` and `python rubin_nm.py --freeze`.

### How one real TNO generated 1,206 cross-catalog associations

I joined DELVE DR2 one-visit detections after MJD 58804 to NSC DR2
measurements before that boundary, using up to four adjacent fields
within 4.8 degrees. This prevents two reductions of the same exposure
from creating a link. Nine of the first sixteen pointings had both
kinds of data. I used 89,488 seed entries, including 11,455 from
DELVE, and required both catalogs among the first four observations
in three observing seasons. The 8,091 refined orbits yielded 1,214
additional matches within 1.2 arcsec and 0.97 mag compared with
4–21 per offset. All were in field 9 at RA 174, Dec 0 degrees.
These are counts of associations, with repeated use of the same
detections and overlapping sky.

A gravitational prediction for **2016 EE367** identifies five 2014
positions within 0.328 arcsec. Of the 1,214 associations, 1,206
already contained two of these five in the initial quartet, and
1,202 matched another as the additional observation. All 43 surviving
six-position fits used four of the five. The best RMS was 0.230
arcsec, but even the smallest worst omitted-night error exceeded
7,893 arcsec. The nearest of the 344 DELVE points in this subset
was over 23,000 arcsec from the catalog orbit. The remaining eight
associations all have fitted perihelia below 1 au. The brightest,
with approximate H = 4.98, misses an omitted night by 37 arcsec.
There is no credible new orbit in this excess.

I separately withheld all 2014 observations and fit the 18 later MPC
measurements of 2016 EE367. This predicts all five 2014 positions
within 0.565 arcsec. For these exposures, each MPC timestamp agrees
with the NSC start time to within 0.030 s, while its difference from
the derived midpoint is 60–87 s. Coordinates agree within 0.020
arcsec. These five are repeat measurements of published visits.
Checking only the midpoint could falsely identify them as new data.

Run `python survey_api.py && python delve_overlap.py && python delve_known.py`.
The frozen inputs include the field 9 matches, all 43 fits, the MPC
snapshot and exposure times. For fresh searches after the earlier NSC
fields, use `python delve_wide.py --stop 16` and
`python delve_across.py`. The pointings in `measurements/delve-sky.csv`
come from the visit ranking in `delve_recent.py` and `delve_cadence.py`.
I retained the first twelve from the initial partial calendar and
appended nonoverlapping pointings after collecting the remaining
visit metadata. Archive coverage varies by field.

### Predictions on five detectors in the same DECam image

I grouped neighboring NSC fields **before** testing any orbits, allowing
the four initial detections to come from several fields. Across 52
groups of 197 distinct fields the pilot used 462,267 seed entries
with a cap of 8,950 per group. Counts include overlapping groups.
The 20,951 refined paths gave 70 additional matches against 59–82
at eight displaced positions. Twenty-six had five-night gravitational
fits, seven passed a nominal chi-square probability of 0.05 after
adding 0.15 arcsec in quadrature to each larger coordinate error.
None had a further unused night within 1.5 arcsec in the grouped
data. The cut is a screen after selection, without a false discovery
probability interpretation.

Five of the seven were in group 45. I ranked unused exposures by
the number of strong and total predictions covered, then by the
estimated depth, orbit uncertainty, seeing and distance from the
center of the field. The top exposure was **601765**, a 150 s r
image at MJD 57740.04679. It covered every one of these five.
After checking the image checksum I located each detector and
fit its own astrometric correction and point spread function.
These are the signed scores at the predictions and the largest
scores on a 317-point grid within 1.2 arcsec.

| Trial | Distance (au) | Days to nearest input | Chip | Center | Maximum |
| --- | ---: | ---: | --- | ---: | ---: |
| 2505 | 49.53 | 19.02 | N9 | −1.13 | 0.84 |
| 4327 | 81.15 | 39.02 | N12 | −1.55 | 0.99 |
| 4830 | 94.29 | 19.02 | N3 | 0.30 | 2.37 |
| 5232 | 52.12 | 16.93 | S9 | −1.09 | 1.11 |
| 1498 | 68.62 | 377.00 | N4 | 0.32 | 0.87 |

For a local brightness scale I used 108 compact, unflagged NSC
detections on these same detectors in this exposure. Their catalog
r magnitudes and cutouts predict a median response of 40–56 local
noise units at r = 22 depending on detector. At 80 nearby sky
locations per detector I added a shifted stellar profile in the
linear filter space, using the measured local noise. I required a
peak above five within 0.4 arcsec of the planted location.
One of 400 passed without injection, 387 at r = 22, 378 at r = 23
and 345 at r = 24. The latter two levels extrapolate the flux
scaling. These are local sensitivity estimates for stellar
profiles. They do not account for rotation, color uncertainty,
photon noise of an injected source or errors in the orbits outside
the searched region. None of the five predictions is supported.

Replay `python survey_api.py && python four_collect.py && python four_photometry.py`.
The inputs include the 26 fits, 130 positions, predicted chip locations,
local sky arrays, filter kernels and calibration stars. From the original
NSC downloads, run `four_mosaic.py`, `four_mixed.py`, then
`python four_common.py --exp 601765`, `python four_collect.py --freeze`
and `python four_photometry.py --freeze`. The Galactic plane fits in
group 16 need separate checks.

### Ten persistent sources behind two four-season fits

Increasing the mixed-field cap to 15,850 gave two five-night
solutions in group 5. Trial 2296 has r = 67.67 au and RMS 0.115
arcsec. Trial 1556 has r = 60.07 au and RMS 0.198 arcsec. Both
span 1,818 days with worst omitted-night errors of 0.356 and
0.458 arcsec. Both would merit follow-up from the orbit alone.

I checked for persistent sources in the
[DECaPS DR2 object catalog](https://datalab.noirlab.edu/data/decaps).
I required at least three detections spanning over 90 days and
angular separation below 0.20 arcsec. **All ten positions** match.
The stars have 6–33 detections spanning 730–983 days. All offsets
are below 0.13 arcsec. These catalogs can include reductions of the
same exposures. The repeated detections at fixed positions over
multiple years are the important evidence.

I translated each complete track by 1,024 random offsets uniform
in area between 1 and 6 arcsec. Individual matches numbered 151
and 163 out of 5,120 shifted positions for each track. No common
offset matched more than three of five. This is a local comparison
of crowding. The positions were selected from a source catalog so
a random sky location is not an equivalent draw.

The separate Pan-STARRS warp tests used 14 and 12 usable dates,
respectively. Trial 2296 had a fixed score of 0.87, and 18 of
160 valid offsets matched or exceeded its best perturbed orbit.
Trial 1556 scored −2.42, with 130 of 135 valid offsets matching
or exceeding its best perturbed orbit. I planted stars at each
track's faintest V proxy using assumed band colors. Recovery above
five was 19/24 and 0/16, respectively. The second image test
has little sensitivity. The repeated stellar matches are sufficient
to set both paths aside.

Run `python survey_api.py && python four_crowding.py`. For a new
search use `python four_mosaic.py --cap 15850 --stop 6` followed by
`python four_mixed.py --cap 15850`. The two keys are
`15850-005-2296` and `15850-005-1556`. Run `four_warps.py` for each
key with limits 26 and 20, respectively, repeating with `--measure`.
Run `four_crowding.py --freeze` with both keys to collect
the corresponding DECaPS fields and repeat the analysis.

### Persistent sources in the two remaining five-night paths

Of the initial seven mixed-field orbits passing the fit cut,
five were tested on DECam exposure 601765. I checked the other
two against individual Pan-STARRS visits within 0.35 arcsec
of each input with positive PSF flux and psfQfPerfect above 0.83.

* For 016-152 (61.58 au), exposure 777457 at r ≈ 20.71 coincides
  with object 77382726162050108. Ten images on nine nights over
  1,173 days include r = 20.72 and 21.05. The orbit was at least
  12,157 arcsec away on those dates.
* For 016-74 (50.40 au), exposure 328677 at r ≈ 21.52 coincides
  with object 79022762441569749. Four visits over 663 days
  include r = 22.00, 21.48 and 21.56. The predicted track stays
  at least 1,947 arcsec away.

Each case has a plausible stellar explanation for one input.
Chance alignments are possible. The worst omitted-night errors
are 4.42 and 164 arcsec. Independent warp stacks have 11 and 14
usable dates but recover zero of 24 and 23 planted sources at
the respective faint-end assumptions. Those images give no useful
exclusion. Neither path has reliable independent support.

Run `python survey_api.py && python four_repeat_report.py`.
To rebuild from the 8950 search, run `python four_repeat_stars.py`
after `four_mixed.py`. Run `four_warps.py 8950-016-152 8950-016-74`
and repeat with `--measure` then run `four_repeat_report.py --freeze`.

### Five earlier nights for 2025 NL192 and a further night for 2025 OK344

The 25 positions for **2025 NL192** span 56 days. Nine Rubin
detections bring this to 501 days. Seven of the nine appear in
the alert table of [Cerati (2026)](https://arxiv.org/abs/2611.38833).
I found no DECam entry for this designation in its archival table.

In eleven NOIRLab Source Catalog measurement queries, 311 rows
gave nine initial candidates and one consistent set of five dates.
The 34-point solution predicts the five within 1.68 arcsec.
Adding just exposure 659982 in 2017 predicts 769488, 771856,
772230 and 885322 in 2018–2019 within 0.177 arcsec. These dates
were selected during the search. This tests internal consistency.
The joint fit has 39 observations over 3,405.83 days, 0.149 arcsec
RMS, r = 44.45 au and q = 43.52 au. Withholding each entire year
in turn gives a maximum error of 0.342 arcsec. Giving each night
equal total weight within its survey gives 0.340 arcsec.

For **2025 OK344**, two 2013 DECam positions passed. Exposure
197631 is shared with the earlier catalog. Its four archival
positions and the 23 original measurements predict our other
exposure 198674 within 0.260 arcsec. Without the three published
intervening dates the omitted-year errors reach 8.24 arcsec.
Including them yields 35 unique measurements over 4,961 days,
0.148 arcsec RMS and worst omitted-year error 0.438 arcsec.
The extra measurement adds a night within the existing arc.

These are proposed recoveries relative to the frozen comparison
sets. Both bodies already have designations. Reproduce with

```sh
python survey_api.py
python rubin_five_years.py
python rubin_prior.py --name '2025 OK344'
python rubin_seasons.py '2025 OK344'
```

For refreshed queries run `rubin_legacy.py` and then
`rubin_dig.py '2025 NL192' '2025 OK344'` with the earlier
DECam exposure metadata present. Repeat the first two analyses
with `--freeze`. The frozen files include the queried neighborhoods,
matched exposures, orbit states, covariance and date checks.

### A five-detection Rubin arc and four spurious archive extensions

In bright tile 69 the four X05 detections of 069-0-1 cover
16.92 days in June and July 2026. An independent extraction
of 6,535 rows in a 0.82 degree cone without the short-object
cut adds alert 170644228532601399 on July 8. The four-point
orbit misses it by 0.088 arcsec. The fifth detection adds no
new night. The unregularized five-point fit gives 0.038 arcsec
RMS and r = 33.93 au with a linear distance uncertainty of
3.87 au. With a radial velocity prior of 0.0011 au/day the fit
gives 34.02 au and H approximately 7.87. This implies 177 km
at assumed albedo 0.04. Reaching 400 km requires about 0.00785
at those parameters, without a phase correction. The size
estimate has no thermal measurement.

None of the five IDs occurs in the Cerati alert table. The
nearest nominal catalog orbit was 2023 PN5, but forcing its four
published measurements together with the four seed observations
gives 29.54 arcsec RMS. The identity remains open.

I found a failure mode in the archival screen. Dropping individual
bright measurements left pairs with missing magnitudes. Each pair
appeared to link the Rubin arc back to 1998. Refit with the first
point restored in each case, using the same four Rubin measurements.

| Archive group | First R | RMS with pair | RMS with all three | End-to-end motion error |
|---|---:|---:|---:|---:|
|05508M|18.3|0.077|1.541|5.100|
|0550DO|17.8|0.214|1.167|4.058|
|0550DQ|17.9|0.058|1.201|3.854|
|06T009|18.5|0.224|0.587|1.823|

All errors are arcseconds. The last column compares the measured
and modeled displacement vectors over each complete early group.
The XMM screen now rejects bright groups together. The new test
also retrieves observations outside the initial ellipse.

The ellipse screen selected 8,126 of 8,809,470 archive records.
I restored the full groups by identifier and site, splitting at
gaps over half a day. The 3,166 groups with at least two selected
records contain 8,114 observations, including 83 outside the cut.
After brightness, 10 arcsec/hour plus 2 arcsec endpoint tolerance,
and 2 arcsec linearity checks, 188 remained. Of the 14 formal
fits below 0.5 arcsec projected RMS, all were unbound. A
first-order sky ellipse over decades and a local differential
correction cannot exhaust all possible orbits. This remains
a small, one-season possibility.

Run `python survey_api.py && python rubin_july_report.py`.
Add `--full` to repeat the 188 archival trials. Rebuilding from the
bright search through tile 69 and the parsed isolated observations
uses `rubin_july.py 069-0-1`, the same command with `--archive`,
`rubin_intact.py` and `rubin_july_report.py --freeze`. Generate
the 2023 comparison with `rubin_within_prior.prepare('2023 ')`
after setting its module variable `out` to `rubin_brighter.area`.

### Why the deeper mixed-field search has 253 hits

I raised the per-group cap to 15,850 across 45 overlapping groups
from 183 distinct NSC fields. The search selected 681,472 inputs
with repetitions across groups. It retained 98,848 four-point
solutions for 145,989,124 predictions. After the 1.1 arcsec and
0.86 magnitude cuts, the true coordinates gave 253 apparent
extra detections. The eight shifted controls gave 146 to 179 each.

I fit published positions for three bodies and propagated to W84
without fitting any of the candidate W84 points. None of these
catalog snapshots contained a W84 observation. Several NSC entries
average two visits, so the timing and positions in this analysis
are the same effective ones used in the original search.

| Known body | Input MPC positions | NSC entries | Hit count | Worst prediction error in arcsec |
|---|---:|---:|---:|---:|
|2014 HB200|114|7|72|0.170|
|2014 AL55|166|4|26|0.199|
|2014 WS510|227|2|2|0.097|

These 13 NSC entries explain 100 hits. The remaining 153 lie
inside the raw shifted range. Repeated detections, pointing overlap
and selection after inspecting the data preclude a significance
claim. This comparison does not establish that the remaining 153
are unrelated to any other known object. Tile 26 includes another
four-night group under separate investigation.

There are 76 gravitational fits spanning at least five nights and
three seasons. Five repeat lists of IDs from the smaller search.
Fifteen pass the uncertainty-weighted check at p above 0.05 and
three of those predict every omitted night to within one arcsec.
Two of the three are the persistent DECaPS stars in group 5.
The third is 031-6938, under independent image checks.

Run `python survey_api.py` then

```sh
python four_collect.py --cap 15850 --limit 45 --tag deepmix --no-image
python four_excess.py
```

Rebuild from the initial field tables using
`python four_mosaic.py --cap 15850 --stop 45` then
`python four_mixed.py --cap 15850`. Add `--freeze` to the
two replay commands with the parsed observation reader available.
The MPC files can change as more observations arrive.

### Independent images for five of the deeper mixed-field fits

The only remaining orbit with subarcsecond omitted-night errors,
031-6938 at 61.93 au, has seven useful Pan-STARRS dates. Its
fixed stack score is −0.304. Of 160 offset tests, 114 match or
exceed its best perturbed-orbit score. The 103.11 and 60.32 au
fits 031-1 and 031-8056 give −0.112 and −1.700 on ten and eleven
dates. The 28 files have distinct hashes. At the respective
faintest input V proxies of 21.39, 22.40 and 21.26 and assumed
band colors, all 72 injections passed a score of five. None did
before injection. The stacks give no independent support.

DECam r exposure 379331 had usable pixels for 031-8056 and
031-13620, with peaks 1.50 and 1.22 over 317 offsets within
1.2 arcsec of each prediction. In each cutout, 13/80 controls
and 80/80 with a 12-sigma synthetic source passed five.
The other two paths fell outside the usable detector regions.

For 018-2302 at 58.00 au, DECam i exposure 491003 was 324 days
from the nearest input date. The initial 21 by 21 pixel fit
gave −8.07 sigma. A bright peak 13.5 pixels from the center
can affect the fitted sky. I repeated the sky and source fits
in circular regions with radii from ten down to five pixels.
The nominal scores are between −0.64 and 0.23. The largest score
within 0.45 arcsec is 1.43. I placed the same artificial source,
normalized to a 12-sigma signal in the original filter, at each
of 45 offsets inside that radius in the actual target patch.
The full square recovered 19/45 above five. Every smaller region
recovered 45/45 with 0/80 blank controls passing. These are
sensitivity checks correlated across radii, without a photometric
zero point. The negative score depends strongly on the background
region. No fit reveals a source consistent with the prediction.

Run `python survey_api.py && python four_mixed_pixels.py --deep && python four_aperture.py`.
To rebuild, run `four_warps.py` with keys 15850-031-6938, 15850-031-1
and 15850-031-8056 and `--limit 18`, repeating with `--measure`.
Run `four_mixed.py --cap 15850 --key 018-2302 --image 2` and
`four_common.py --cap 15850 --group 31 --exp 379331`. Repeat the
two replays with `--freeze`.

### Two 2018 nights consistent with 2025 ON343

Seven NSC queries yield 244 measurements around predictions
based on 21 catalog positions and 11 Rubin detections in 2026.
Six of the latter also appear in Cerati's alert table. I found
no archival positions for ON343 in that comparison.

The 32-point fit predicts g exposure 768302 to 0.791 arcsec
and r exposure 769165 to 0.972 arcsec. They are 2.15 days apart.
Adding the former predicts the latter to 0.340 arcsec. Reversing
the test gives 0.085 arcsec. The 34-position fit has a 2,993-day
arc and RMS 0.173 arcsec, with a barycentric distance of 40.76 au.

Of 113 measurements with acceptable flags and estimated colors,
only this pair inside 39 arcsec of the predictions has offsets
agreeing within 0.4 arcsec across different dates. Translating
the search along a grid of 440 offsets yields two controls with
two nights inside 2 arcsec. Neither pair agrees within 0.4 arcsec.
The test reuses nearby sources and follows selection of the
object. It cannot measure the false discovery rate of the full survey.

Adding the 2018 positions to the catalog and six shared alerts
improves the worst prediction of the other five Rubin detections
from 0.977 to 0.279 arcsec. These are retrospective tests. When
all of 2026 is omitted the maximum error is 7.00 arcsec, with a
formal major-axis uncertainty of 4.39 arcsec. This is a tentative
association with a known body and merits another archival season.

```sh
python survey_api.py
python rubin_five_years.py --name '2025 ON343'
python rubin_on343.py
```

Use the same earlier-season workflow as for NL192 to refresh the
observations. Individual measurement IDs, year-by-year tests and
the orbit covariance are included in the ON343 tables.

### Two independent Rubin pairs

I tested motion within each of two nights without requiring the same
alert object ID. Within a pair the separation must exceed 0.155 arcsec
over 0.006 to 0.21 days. The two starts can be 0.62 to 151 days apart.
I compared both displacements to the parallax and mean motion over
a grid of 104 distances, then fitted gravitational trajectories.

The three samples cover 90 bright, 123 general and 35 late field
queries, including empty responses and overlapping fields. Of 1,227
initial pairs, 2,153 combinations survived the coarse cuts, 12 passed
the grid and three distinct visit sets survived the fits. The six
positions of 2025 NB192 and two nested sets of six and ten for
2025 NS88 reproduce 16 previously linked measurements. Fourteen
also occur in the Cerati table. One NS88 solution trained on July 6
and 8 predicts four June 26 positions to 0.205 arcsec or better.
This is a retrospective test on the same search data. A two-night
fit can give an unstable range, especially for NB192, where adding
two more visits changes the inferred distance from 75 to 45 au.

```sh
python survey_api.py
python rubin_two_report.py
```

The replay refits the listed pairs and checks every associated visit.
To repeat selection after populating the archive caches as above, run
the following commands. The live alert sample can change.

```sh
python rubin_brighter.py --stop 90
python rubin_dec_sky.py --stop 35
python rubin_two_rates.py bright --stop 90
python rubin_two_rates.py sky --start 23 --stop 146
python rubin_two_rates.py late --stop 35
python rubin_two_report.py --freeze
```

### Twenty-one proposed earlier measurements of 2026 TO128

Four NSC group positions from the mixed-field search near RA 135.5°
were measured within five days in January 2018. The fit to the 24
published 2026 observations alone misses them by about 30 arcsec,
within the formal 114 arcsec major axis. Adding just the first group
predicts the other three within 0.136 arcsec. The grouped positions
include means of two exposures. I used their effective times for this
first check and switched to individual DECam measurements for the
orbit below.

The updated orbit guided 25 NSC DR2 measurement queries. I selected
measurements within 5 arcsec and 4.5 error units, with a one magnitude
tolerance, flags below four, magnitude error below 0.22, FWHM 0.35 to
2.8 arcsec and axis ratio above 0.46. The two isolated earliest
dates got a separate check with Pan-STARRS DR2.

* Exposure 300935 in 2014 misses the fit to 2016 onward by 1.516 arcsec.
  A fixed source at that position has 53 good PS1 measurements within
  0.38 arcsec on 27 nights spanning 1,846 days. I excluded it.
* Exposure 429298 in 2015 misses by 0.109 arcsec. The PS1 search
  returned no detection within 17 arcsec there. This is a single
  measurement and remains provisional.

The 21 retained W84 measurements on 13 nights plus 16 X05 and eight
T09 positions give 45 measurements over 4,211.54 days, up from
223.45 days in the MPC extract. The gravitational fit has 0.174
arcsec RMS, a semimajor axis of 39.37 au and perihelion of 30.17 au.
Leaving out one early calendar year at a time gives a worst error
of 0.209 arcsec, also below 0.2 arcsec with equal nightly weight.
Fitting just the 2015–2018 observations from initial ranges of 30,
35 and 40 au predicts every 2026 position within 1.884 arcsec. These
are retrospective tests since the 2026 orbit guided selection.
The largest joint residual is 0.918 arcsec at Subaru. Omitting that
measurement yields 0.105 arcsec RMS on the remaining 44. The frozen
solution retains it. The formal covariance omits survey systematics.

The Cerati tables have no entry under this designation. The separate
anonymous-archive screen found zero coarse matches in 8,809,470 rows.
These checks cannot establish priority. This is a proposed arc
extension of a known body with a rough absolute magnitude of 7.8.

```sh
python survey_api.py
python four_to128.py
python four_to128_report.py
```

The replay uses the frozen grouped positions, individual measurements,
PS1 visits, catalog starting state and MPC observations in the TO128
tables. It checks the fitted and omitted residuals. For the archive
comparison after running the full `fetch.py` setup, run
`python four_to128_prior.py`. To refresh the data after regenerating
the deep mixed-field run, use `python four_to128.py --freeze`, then
`python four_to128_visits.py` and `python four_to128_report.py --freeze`. The 25-query count and the
initial seed count refer to the frozen survey version.

### Second deep image at two southern field predictions

Exposure 497730, a 400 second r-band DECam exposure, covers two
additional predictions. The measured positions for track 031-6938
fit a 61.93 au orbit and survive omitting individual nights to
0.375 arcsec. In this unused image 9.12 days from the nearest
measurement, the predicted uncertainty is 0.130 arcsec along the
major axis. The score is −1.56 at the prediction and at most 2.38
over 317 offsets within 1.2 arcsec. For 031-8056, the corresponding
scores are 0.57 and 2.43. The third prediction 031-1 falls outside
the active detectors.

A 12-sigma artificial source in each of 80 nearby real backgrounds
on each chip passed the threshold of five in all 160 trials.
The recovered peak lies within 0.4 arcsec of the injected location
in 149 trials. The corresponding unmodified patches exceeded five
in 18 trials. These are tests of sensitivity in units of local sky
noise, without a new photometric calibration. Neither predicted
location has support in this exposure.

```sh
python survey_api.py
python four_mixed_later.py
```

To repeat from the full mixed-field search, run
`python four_common.py --cap 15850 --group 31 --exp 497730` and
`python four_mixed_later.py --freeze`. The replay uses the two
measured stamps, filters and neighboring patches.

### A Galactic plane search using DECaPS2 singletons and rapid groups

I searched in a strip near RA 258°, declination −29°. The
[DECaPS2 object table](https://datalab.noirlab.edu/data/decaps)
combines detections from different images. For a single detection,
I matched the epoch and filter to an exposure start within 0.2
seconds and used its midpoint. For a group of 2–6 detections
spanning 0.0004 to 0.24 days, I required a unique set of exposures
matching its mean time, time range and filter counts. I used the
average of their midpoints. This approximates the time of the
catalog centroid. The time assignment and the astrometry can be
biased by crowding. A group is one position regardless of its
number of contributing images.

Four positions spanning three seasons seed a fit. I projected
each surviving orbit to additional dates in DECaPS2 and 592,786
NSC positions. A match needs an extra date over 0.6 day away,
agreement within 1.05 arcsec and a brightness proxy within 0.91
mag. For the grouped search at least one of the first four
positions must come from a rapid group. I repeated the test at
eight offsets with east and north components of 0 or ±11 arcsec.

| Sample | Timed entries | Predictions | Matches | Shifted range | Fitted sets | All withheld nights within 1 arcsec |
|---|---:|---:|---:|---:|---:|---:|
| Seven fields, single detections | 30,224 | 21,403,939 | 97 | 103–141 | 28 | 1 |
| Seven fields with groups | 72,089 | 17,985,512 | 191 | 171–251 | 46 | 1 |
| Eleven fields with groups | 129,053 | 19,522,045 | 247 | 227–316 | 97 | 7 |

The samples overlap. Across them there are 145 distinct sets of
IDs. Each fit covers five nights. The 11-field sample has no
excess above the shifted range. In that sample trial 21990 has
the smallest RMS, 0.060 arcsec, but misses a withheld night by
26.5 arcsec. Trial 25677 has 0.069 arcsec RMS and a worst omitted
error of 0.653 arcsec. Its perihelion is just 10.15 au and the
brightness proxy gives around 331 km at albedo 0.12. Trial 26485
contains six positions but two groups reuse exposures 647142 and
647143. Its extra point cannot be treated as independent evidence.
These short lists require additional nights and checks for false
associations. No discovery is inferred from a good fit.

```sh
python survey_api.py
python decaps_report.py
```

The replay recomputes the gravitational fits and omissions for
the lowest RMS and all subarcsecond holdouts in each sample.
Use `--all` to check the other fits too. To repeat selection after
assembling the mixed-field NSC data and exposure tables as above,
run the following. The external NSC sample depends on the pointings
in the local search archive. The searches use anonymous Data Lab
queries. Their availability and returned rows can change.

```sh
python decaps_strip.py --stop 11
python decaps_group.py --stop 11
python decaps_search.py 7 --cap 13900
python decaps_search.py 7 --cap 14700 --groups
python decaps_search.py 11 --cap 16800 --groups
python decaps_report.py --freeze
```

### Recheck against the December 15 MPC files

The 18:32 UTC ITF has 8,797,174 usable positions. Relative to
the initial file, 4,984 entered and 17,280 left. The 13:01 UTC
Distant file contains eight additional names relative to the
previous snapshot. The original file's 24 RL00URK detections
coincide in time and position with X05 entries for 2026 DB87.
Counting anonymous and designated observations separately here
would double count them.

I queried public ALeRCE Rubin alerts in five cones of radius
0.152 degrees. The 16 Subaru observations of 2026 DA87 predict
ten positive detections in two nights to within 0.456 arcsec.
The joint 26 positions span 59.92 days at 0.187 arcsec RMS.
For 2026 DB87, 301 matches include the 24 repeats. The other
277 over five nights bring the fit to 313 positions at 0.127
arcsec RMS. The distance is only about 17.5 au. None of the 311
alert IDs occur in the Cerati table used above. The three empty
queries provide no exclusion. All additions here are proposals
relative to the MPC observations retrieved at the time.

Two false leads illustrate why the daily list needs checking.
At the four A11L2ve times, JPL Horizons for Oberon (704) from
R17 agrees to 0.143 arcsec or better. RL025KY appears slow for
parts of its week. Fitting all 36 observations from three starting
distances instead yields r = 3.31 au with 0.152 arcsec RMS.

Replay the matches, overlap checks, fits and night omissions with
the included measurements and the Cerati source tables above.

```sh
python survey_api.py
python daily_report.py
python daily_moon.py
```

To repeat the live comparison, retain the original parsed file
and previous Distant snapshot from daily_change. The public inputs
are rolling files. SHA256 prefixes for the original and third ITF
are c1f6125647b4 and f773f0eaa9ad. The second and third Distant
files start with ade5996bb778 and b32599fd93d5. The comparison
needs the same releases to reproduce these designations.

```sh
python daily_next.py
python daily_resolve.py
python daily_designations.py --fetch
python daily_alerts.py
python daily_report.py --freeze
python daily_moon.py --freeze
```

### Five independent nights in the eleven-field test

For each shifted sample I translated the fifth position back to
the test orbit before fitting. I discarded reused frames and days
and merged repeated sets of positions. A shifted tuple preserves
the identity of the displaced point. I kept bound solutions with
q above 5 au and RMS below 0.4 arcsec, then refit five times,
leaving out each night in turn.

The unshifted sample produces 100 such fits from 232 distinct
sets, of which six predict every night within an arcsecond.
The eight displaced samples give 6, 6, 6, 10, 5, 5, 9 and 5.
Two on-target sets also have RMS below 0.18 arcsec, compared with
0 to 3 per control. The best displaced RMS of 0.053 arcsec beats
the best real-position RMS of 0.069. These tests use a common
seed pool. They estimate contamination and do not assign
independent probabilities to individual orbits.

I also checked all 36 positions in the original seven solutions
against Pan-STARRS DR2. One position in trial 25677 coincides
with a source repeated on at least three nights over 300 days.
Both g measurements are within 0.34 arcsec and 0.20 mag.
Only 114 of 4,096 translated trials for this orbit had any such
persistent source. This flags possible contamination. Lack of a
repeat for the others does not demonstrate motion.

```sh
python survey_api.py
python decaps_control.py
python decaps_foreground.py
```

The first replay checks membership and recomputes all subarcsecond
fits and omissions. Use --all for other fits. To rebuild after
the 11-field search, run decaps_null.py --build, then
decaps_control.py --freeze. The independent catalog check uses
decaps_visits.py and decaps_foreground.py --freeze.

### Two one-season Subaru links in the new COSMOS records

I searched the difference between the first and third isolated
observation files in a box within 1.3 degrees of RA 150 and
declination 2 on each axis. The 201 Subaru positions form 30
anonymous groups. The search uses times, positions and approximate
colors, with no ordering information from the names. Three-night
solutions give seeds for a wider search. I refit all observations
in a proposed set without the radial-velocity prior and repeat the
fit with each date absent.

| First label alphabetically | Nights | Positions | Days | Distance in au | RMS in arcsec | Worst withheld night error in arcsec |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| H501077 | 5 | 48 | 36.08 | 43.69 | 0.209 | 0.683 |
| H501198 | 12 | 92 | 94.76 | 50.54 | 0.191 | 0.649 |

Starting from 45 au and fitting only the first 35 and 68 positions
predicts the last 13 and 24 within 0.529 and 0.503 arcsec,
respectively. These retrospective checks use selected associations.
Both objects appear small. Approximate V absolute magnitudes of
9.96 and 8.82 imply diameters of 68 and 114 km at albedo 0.04.
The estimates use the earlier color offsets without a phase correction.

The prior screen found no earlier ITF positions within the 15 arcsec
coarse search along the nominal paths. The nearest approximate
Distant ephemerides at the sample middle observations were 526 and
1,217 arcsec away. These screens do not rule out prior discoveries
or establish novelty. The fits cover only one season apiece.

```sh
python survey_api.py
python daily_hsc_find.py
```

With both snapshots as described above, use
`python daily_hsc_find.py --freeze` to reselect the field and
`python daily_hsc_prior.py` to repeat the catalog and ITF checks.

### Five earlier Pan-STARRS positions for 2019 BX15

[MAST documents PS1 time in TAI](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391).
I converted detection midpoints to UTC for gravitational fits and
updated the four grouped control orbits above. I had used the raw
catalog times as UTC there. The three main controls retain all
77 positions and 36 motions. The largest change in any of their
season omission errors is 0.021 arcsec. For the 14-position Haumea
control, excluding the middle year gives 12.72 arcsec instead of
15.46. The old mean-epoch screening and previously frozen image
plans retain their original time convention for replay. The
warp reduction uses TIMESYS and adds half the exposure duration.

The 38 ZTF observations of known 2019 BX15 in this MPC snapshot
span 2,118 days. Without fitting any Pan-STARRS positions, they
predict five earlier detections to within 0.503 arcsec. I queried
28 nights, and 25 returned sources on the target night. I required
an offset under 3.5 arcsec, normalized error below four with a
0.18 arcsec noise floor, approximate V between 20.9 and 23.3,
PSF quality above 0.8 and flux S/N above 4.5. No other day has a
detection within 0.65 arcsec of any of the five in these cones.
The maximum count was two nights among 4,096 paths displaced
6 to 15 arcsec. The joint fit spans 5,112.7 days at 0.331 arcsec
RMS and r = 44.15 au. Omitting each early night gives a worst
error of 0.540 arcsec. These are proposed precoveries relative to
the retrieved record. The earlier anonymous file yielded no
15 arcsec coarse match.

I then used one planned warp per night and omitted all five
fitted PS1 dates. Of 23 remaining frames, 16 had usable pixels
and calibrations. Their combined flux at the fixed orbit reached
8.28 robust control scatter units. No translated path among 160
scored as high. Removing the date with a low-quality nearby
detection still gives 7.54. All 24 planted sources at a nominal
V of 22.12 exceeded five on the same 16 images. The alternative
fit to ZTF only gives 8.19 on 19 usable dates. These reductions
share images. The scores are local comparisons without an
assumption of Gaussian tail probabilities.

```sh
python survey_api.py
python pan_time.py
python daily_bx_report.py
python daily_bx_stack.py --both
```

The replay uses archived detection measurements and filtered
image scores. To regenerate measurements with the snapshot
downloaded for the December 15 check, run the following.

```sh
python daily_ps1.py '2019 BX15' --limit 28
python daily_warp.py
python daily_bx_report.py --freeze --prior
python daily_bx_stack.py --freeze --both
```

### Four-night motion search in VISTA infrared catalogs

I used the ESO [VIDEO release](https://www.eso.org/rm/api/v1/public/releaseDescriptions/189)
and selected 30 short stacks from 15,836 ESO source-list entries.
The pointings deliberately include known objects and paths from the
earlier DECam search. The linkage itself sees no catalog orbits.
Coordinates are individual VIRCAM stack positions at mid-exposure.
I used station W91. The V column in the compact files is a relative
magnitude from aperture 3 for screening. It is not a V-band estimate.

I rejected repeats within 0.92 arcsec on different dates and required
good detector confidence, usable morphology and S/N above 5.15.

| Region | Stacks | Catalog positions | Selected | Four-night sets |
| --- | ---: | ---: | ---: | ---: |
| XMM-LSS | 12 | 226,202 | 30,242 | 262 |
| CDFS | 18 | 374,773 | 29,688 | 0 |

Of the 262 proposals, 65 have a bound solution with q above 5 au
and RMS below 0.39 arcsec using a weak radial velocity prior. Only
five predict another selected date within two arcsec and 140 days
of the mean epoch. All five trace the same known object, 2014 QS441.
The five withheld errors run from 0.035 to 0.702 arcsec. A separate
free fit to all five gives 0.051 arcsec RMS over 63.93 days.
A four-night solution also recovers 2013 TV158.

A separate pointed check against the catalog orbit finds 2013 TV158
on all six selected dates within 0.264 arcsec and 2014 QS441 on
five of six. That includes an edge measurement for QS441. Four
visits put 031-1 safely on a detector, with no source within
2.25 arcsec of the prediction. None of the planned frames for
031-6938 or 031-8056 passed the detector margin checks. They do
not constrain those paths. No size exclusion follows from these
catalog non-detections.

```sh
python survey_api.py
python vista_report.py
```

The compact replay repeats the two searches, both control
comparisons and the fifth-night tests on the control orbits.
Use --all to refit every quartet and test every accepted orbit.
To rebuild the catalogs using the saved DECam inputs from the
mixed-field search, run the following. Row indices assume the
same ESO inventory. The compact frame table also records product
identifiers and SHA256 hashes.

```sh
python vista_plan.py VIDEO
python vista_select.py
python vista_select.py --gather 6
python vista_measure.py
python vista_blind.py XMM
python vista_blind.py CDFS
python vista_fit.py XMM 12
python vista_report.py --freeze --all
```

### A five-night 87.6 au solution fails an independent image test

Continuing the DELVE and NSC search in fields 16 through 67,
19 of 52 pointings had the coverage to combine. They contributed
22,428 newer seed rows including overlapping fields. There were
11,422 refined seeds and 2,951,331 predictions. The 17 matches
at the predicted positions compare with 10, 18, 27, 17, 18, 12,
13 and 15 in the offset samples.

Four paths fit five nights each. Leaving out one night at a time
gives maximum errors of 10.86, 0.71, 9.90 and 4.98 arcsec in
fields 17, 28, 30 and 64. Only field 28 looked convincing in
that check. Its orbit at 87.60 au has 0.181 arcsec RMS over
2,510 days, with an approximate V absolute magnitude of 2.82.

I tested that path on the independent DECam r exposure 205671.
On detector N27, the fitted prediction uncertainty along its
major axis is 0.15 arcsec. The center score is −0.04 and the
maximum is 1.16 across 317 positions within 1.2 arcsec.
Adding artificial point sources with nominal S/N 12 to 80
local control stamps produced 80 scores over five, 77 within
0.4 arcsec of the planted point. Six of the control stamps also
exceeded five before injection. The test checks the filter using
real sky noise. It does not calibrate a limiting magnitude.
With no supporting signal in this deep exposure, I reject this
association as a discovery candidate.

```sh
python survey_api.py
python delve_extend.py
```

To repeat the image download and reduction after the earlier
DELVE search has processed through field 67, run
`python delve_extra.py 28 288 --exp 205671` followed by
`python delve_extend.py --freeze`. The scanner persists the
archive plan separately from the downloaded detector.

### One grouped ZTF visit in each of four seasons

I looked for objects appearing at widely separated oppositions
in the ZTF same-night data. I used 104 of the first 108 cones,
retaining those with at most 3,800 groups. There were 110,020
groups across overlapping cones. For the initial search only, I
retained one group per year on previously matched tracks with
all positions within 1.5 arcsec of a known object. I tested the
predictions against the full selected data. The value 20 in
temporary orbit files is a placeholder unused for photometry.
I retrieved actual magnitudes and times for the final check.

The search made 26,142,375,079 tests of intermediate positions.
There were 371 fitted seeds, 364 of them the same 182 Eris
combinations in two overlapping cones. The only two extended
solutions describe the same 177 groups from 165 nights. The
joint fit to group means spans 3,015.8 days in nine seasons
with 0.238 arcsec RMS. The largest error leaving out a night
is 0.733 arcsec. The Eris orbit from Distant predicts every
group within 0.732 arcsec.

The other seven sets have no fifth-night match. Refitting each
to its individual exposures gives 0.604 to 1.566 arcsec RMS,
with within-night motions opposing the fitted track on at least
one night each. In field 10 the mean positions give 0.113 arcsec
RMS at 64.1 au, yet the nine individual alerts have a 3.59 mag
range after approximate color corrections. Two field 23 paths
share the same physical alert under two object IDs. The code
keeps both associations and checks that no fit counts it twice.

```sh
python survey_api.py
python ztf_yearcheck.py --all
```

Without --all the replay skips the 165 omissions and individual
control subarc fits. For the live search, use these commands with
the same public broker snapshot. Fields without complete data
are skipped, so inspect coverage before comparing counts.

```sh
python ztf_nightly.py --stop 108
python ztf_oppositions.py --stop 108 --cap 3800
python ztf_yearcheck.py --freeze --all
```

### Subaru triples from the full archive checked in deep optical coadds

I included all 875,996 Subaru T09 positions from the original
ITF and the 1,791 new positions in the December 15 difference.
This union includes older entries that have since left the file.
Of 227,304 visit groups, 31,456 passed the initial cadence,
endpoint and linear residual tests. I used 22,078 groups on
236 dates for the three-night search. They include objects
whose within-night motion is statistically indistinguishable
from zero. The initial search allows distances from 27 to
650 au, spans of 4 to 125 days and overlapping sky fields.
Only the central cell can contribute the first member of a
triple, to avoid duplicate trials.

The 488 candidate triples give 70 fitted sets after the
gravitational fit with a weak radial velocity prior and a
search for additional dates. Six contain four or more nights.
They include both faint COSMOS sets from the earlier search.
Three of the 70 have a screening absolute magnitude below 6.6,
using approximate V minus ten times the logarithm of the
fitted distance. I tested all nine of their positions in
[Legacy Surveys DR10](https://www.legacysurvey.org/dr10/).

| Trial | AU | H proxy | RMS in arcsec | Weakest central score across the three positions |
| --- | ---: | ---: | ---: | ---: |
| 59 | 65.67 | 6.11 | 0.160 | 13.55 |
| 74 | 100.19 | 4.27 | 0.153 | 11.00 |
| 83 | 77.61 | 4.68 | 0.253 | 9.09 |

All nine positions coincide with strong sources in three
or more bands. The scores use the local median absolute
deviation after smoothing and combining the four bands.
I shifted each triple together to 4,096 offsets between
2.5 and 14 arcsec and compared the weakest of its three
scores. No shifted triple matched the unshifted result
in any of the three cases. This is a local comparison,
not a global false-alarm probability. The coadds alone
cannot establish that a source is stationary. With no
convincing motion within those nights and strong evidence
of contamination at every position, I reject all three.

```sh
python survey_api.py
python hsc_test.py --all
```

This repeats all 70 fits and the tests on the nine FITS
cutouts. For the live search after the snapshot comparison
and with the original observations still available, run

```sh
python hsc_all.py
python hsc_triplets.py
python hsc_triplets.py --fit
python hsc_static.py
python hsc_test.py --freeze --all
```

### Let two ZTF visits fall in the first or last observing season

I tested the first 125 cones in the short-duration ALeRCE
survey. The 140,011 groups include overlaps between cones.
This search allowed the first or last season to supply two
positions within 90 days. I retained the earliest and latest
representatives of previously identified sequences in each
season. To avoid integration at Pluto's center I removed groups
within 1.5 arcsec of its predicted position before seeding.
This affected field 35. This variant uses the closer-distance
profile from `pan_closer.py`. The earlier four-distinct-season
pass had a 54 au cut inside its approximate orbit solver,
even when the initial screening distance was set to 40 au.

The new pass refined 3,924 seeds and searched 1,355,869
additional positions. It produced 16 fits with at least five
groups. A constant placeholder for magnitude in the initial
search has been removed from the saved tables. The follow-up
uses measured brightnesses. One Orcus group has three alerts
in the detection table and two in the object summary. I kept
the additional exposure. Five detections occur under multiple
identifiers. I checked their coordinates and times and counted
each detection once per orbit.

* Fifteen fits correspond to eleven known bodies. I propagated
  their December 15 MPC Distant.txt states independently of the
  ZTF fits. All 606 distinct detections on these paths fall
  within 0.79 arcsec. The 164 Makemake positions cover eight
  seasons with a fitted RMS of 0.073 arcsec.
* Field 23, trial 71 appeared to trace a 68.85 au object across
  three seasons. Its five group centers fit to 0.330 arcsec
  RMS. Omitting one night gave an error of 111.58 arcsec.
  Two of five groups move against the predicted direction
  and the ten individual alerts fit to 0.635 arcsec RMS.
  I reject this association. The nearest catalog name in
  the table is over 2,300 arcsec away.

Replay the fits and catalog predictions from the archived
measurements and states with

```sh
python survey_api.py
python ztf_outer_report.py
```

To repeat the live queries with the original and updated
MPC inputs available, use the following commands. The live
broker and orbital elements can change.

```sh
python ztf_nightly.py --stop 125
python ztf_outer.py --end 125
python ztf_outer_report.py --freeze 125
```

### Three seasons with six measured velocity components

I used 30,609 groups of observations, including 24,209 from
Subaru, in a search that permits different observatories.
Each group gives a position and an approximate two-dimensional
angular velocity. The first and last dates constrain distance
and speed. The middle date constrains depth and radial motion.
I tested 1,820,786,629 middle dates in overlapping fields.
The solver kept 93,930 approximate orbits before looking at
the six components of measured motion. Of these, 621 passed
the velocity test and 554 passed the next position refinement.

I fit the individual observations of all 554 with gravity and
light time. I used assumed per-coordinate errors of 0.165
arcsec at the best measured sites, 0.205 for Sloan and 0.28
elsewhere. The chi-square probabilities help rank these
selected fits. They depend on the error model and cannot
establish a discovery. Of the 197 fits with p above 0.01,
44 had an approximate absolute magnitude brighter than 5.5.
This estimate uses available band-adjusted measurements
and the distance at the fit epoch. It does not measure size.

I searched the original MPC isolated observations and the
December 15 additions for positions more than 0.45 day
from every fitted date. For the original file, a daily
geocentric path and a 150 arcsec window precede the precise
topocentric prediction. I also tested further observations
carrying the same labels, including those without brightness
information. Labels can be reused. Dates outside MJD 49300–61420
and very uncertain extrapolations can be missed. The test ran
on the 366 bound fits with p above 0.0001. I retained predictions
within 4 arcsec or five standard deviations in the orbital
covariance ellipse after adding 0.30 arcsec per coordinate.

The retained positions involved 15 fits. None was among the
44 bright fits. Ten of those 44 conflict with later or earlier
measurements under the same labels by more than eight standard
deviations. For example, trial 2 connected H468700, RAS27 and
RL00jtc from Subaru, DECam and Rubin over 2,911 days. The nine
input observations fit to 0.274 arcsec RMS at 81.85 au with
approximate H of 4.91. The four DECam observations the next
night miss by 54–55 arcsec. The six other Rubin positions miss
by 14–725 arcsec. These independent tests rule out the proposed
link. The remaining unsupported paths are hypotheses only.

The archived inputs and retained tests are in
`measurements/parallax-mixed-*.csv`. Replay all fits and held
observations below. Omitting `--all` selects 19 examples including
all 15 with retained predictions.

```sh
python survey_api.py
python parallax_replay.py --all
```

To rerun the search with the two ITF snapshots used in R186,
the original `tracks.py` outputs, and the extended `hsc_all.py`
inputs, use

```sh
python parallax_sites.py
python parallax_sitefit.py
python parallax_archive.py
python parallax_replay.py --freeze --all
```

### Test three measured motions on a fourth ZTF night

I applied the three-season solver to 18 ZTF cones. From
37,293 short groups I selected 23,628 using individual
alert brightnesses, motion fits and quality fields. I
thinned dense repeats of known bodies before testing
3,389,508,174 possible middle visits. There were 80,857
refined triples and 101,439,011 further predictions within
the search fields. I kept additional groups within two
arcsec and 1.3 magnitudes and repeated the search at eight
offsets using the combinations of 0 and ±11 arcsec in
the two tangent coordinates.

The 14 resulting orbit fits include seven recoveries of
five known objects. Eris, Uni, Makemake, Orcus and Varuna
predict all 657 distinct detections on those paths within
0.63 arcsec using separately propagated MPC elements.
The other 13 fields gave 74 additional matches before
the final orbit tests. The shifted counts were 62, 87,
51, 34, 32, 55, 92 and 77. Repeated paths are correlated.

The seven remaining fits contained 69 distinct detections.
Every one had only four UTC nights. A single detection can
appear under multiple broker identifiers, so I deduplicated
by detection number and withheld entire nights. Even the
smallest worst-night miss was 334 arcsec, in field 14.
The initial two paths in field 2 missed by up to 7,807
and 826 arcsec. There is no credible new orbit in this set.

Replay the archived detections and the omission tests with

```sh
python survey_api.py
python parallax_ztest.py
```

For a live run after obtaining the orbital and station
files, including the December snapshot in R186, use

```sh
python ztf_nightly.py --stop 18
python ztf_multi.py --stop 18
python parallax_z.py
python parallax_four.py
python parallax_ztest.py --freeze 18
```

### Predict older DECam visits from one night of Rubin motion

I used two single-night Rubin groups with measured motion,
170653057310261654 and 170635519557370015. The first has
three positions spanning 42.5 minutes on July 10, 2026, and
the second has two spanning 44.8 minutes on July 6. I used
an initial prograde circular orbit to select two older
fields per group, near plausible locations a decade earlier.
The actual search allows eccentric and inclined orbits.
The range is poorly constrained at the outset. This test
only covers part of the possible sky.

The inputs are positive [ALeRCE](https://science.alerce.online/services/accessing-data-tap/)
Rubin detections and the [NOIRLab Source Catalog DR2](https://datalab.noirlab.edu/data/nsc)
as served by [SkyMapper](https://skymapper.anu.edu.au/table-browser-standalone/dr4/)
in `ext.nsc_dr2`. I matched the NSC positions to DECam exposure
times, used mid-exposure epochs and required morphology and
brightness compatible with the Rubin measurements.

I tried 463,846,217 pairs of older detections among 67,659
selected rows, counting field overlaps. With the Rubin visit
as the origin I solved for inverse distance and radial rate,
tested the measured velocity and corrected the surviving
orbits. The 256,179 refined paths gave 11,345,493 predictions
in the fields. A third DECam night was within 1.5 arcsec for
286 matches. Eight shifts of the predicted positions by 11
arcsec along one or both tangent coordinates gave 299, 284,
317, 302, 297, 307, 318 and 307 matches. I saw no excess.
There were 166 bound gravitational fits below 0.34 arcsec RMS
after joining these nights. All had just three DECam nights
in the filtered input plus one Rubin night.

For field 1 the lowest residual fit, trial 68620, used six
positions spanning four seasons. It gave 59.81 au,
approximate H of 5.02 and RMS of 0.060 arcsec. I predicted
a position on DECam 558552, over eight days before the
first input. The major-axis formal uncertainty was 0.156
arcsec. I used the separate r-band image from the
[Legacy Surveys viewer](https://www.legacysurvey.org/viewer)
with its local point spread function. The fitted central
signal was −0.30 in units of local noise and the largest
within three pixels was 0.92. I expected 12.73 at the
median estimated brightness. At 80 offset sites, a
threshold of five recovered all 80 planted sources and
77 of 80 half a magnitude fainter. None of the 80 original
sites crossed the threshold. This tests detectability under
the adopted flux and point spread model. I reject this
particular orbit. The other paths still need independent
evidence and checks for known objects.

The input coordinates, original detection IDs, fitted states
and a small independent image with its point spread model
are archived under `measurements/reflex-*`. For a complete
offline search after obtaining the ephemeris files, run

```sh
python survey_api.py
python reflex_replay.py --all
```

Omit `--all` to reproduce only the counts, trial 68620, the
unused exposure prediction and the injection test. For a live
run, start with the first 130 fields from `rubin_groups.py`,
the R186 catalog, and `north_fields.py` exposure data. The
following stages can also be run independently using their
cached outputs. A changed archive can change trial numbers.

```sh
python reflex_return.py
python reflex_nsc.py --limit 0
python reflex_anu.py --limit 4
python reflex_search.py
python reflex_plan.py
python reflex_pixels.py --minutes 15
python reflex_inject.py 1 68620 558552
python reflex_replay.py --freeze --all
```

### Foreground identifications resolve all 166 paths in R197

**Both Rubin anchors in R197 are consistent with previously
known main-belt asteroids.** Their apparently slow retrograde
motion lasted only near a turn on the sky. The remote
interpretation of all 166 paths fails. I also found a similar
case in a third field.

I fit each anchor's motion on a grid of distance and radial
velocity suitable for inner solar system orbits, propagated
those states to the other exposure times, and paired
observations that implied compatible corrections to the
initial velocity. I then fit the individual positions under
gravity and checked predictions on other visits. The nominal
catalog positions shown below were calculated separately at
the observing site with [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/).
I used [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/)
for possible names, including at earlier dates where motion
was more conspicuous. An empty response at the original
location of 2021 TW219 would have missed this association.

| Group | Likely identification | Arc in days | Fitted distance in au | Fit RMS in arcsec | Largest JPL separation in arcsec |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | 2021 TW219 | 14.96 | 2.147 | 0.064 | 0.190 |
| 3 | 2005 TH64 | 17.96 | 2.552 | 0.043 | 0.910 |
| 5 | 2026 QO6 | 15.96 | 2.758 | 0.109 | 1.778 |

Each fit uses seven detections on four nights. The
separations of 2005 TH64 and 2026 QO6 have a systematic
component. After subtracting the mean two-dimensional offset,
the largest deviations are 0.062 and 0.195 arcsec. I report
the unadjusted separations in the table. The largest errors
on the individual additional detections used for selection
were 0.616, 0.503 and 0.551 arcsec respectively. With a whole
night removed and the other nights refitted, the worst errors
were 8.45, 0.19 and 1.43 arcsec. The four-night fits have
limited predictive precision. The catalog trajectories and
measured changes in direction provide the stronger evidence
for a foreground origin.

To replay the gravitational and catalog checks offline using
the frozen position tables after ephemeris setup, run

```sh
python survey_api.py
python reflex_verify.py
```

To regenerate the associations in the live R197 search workspace
after `reflex_return.py`, run

```sh
python reflex_alias.py
python reflex_sky.py
python reflex_other.py
python reflex_inner.py
python reflex_verify.py --freeze
```

### Alternative explanations for the last 34 bright mixed-site fits

R195 had 44 three-season orbits with nominal H below 5.5 and a formal
fit probability above 0.01. Ten already conflict with visits recorded
under the same labels. None of the other 34 succeeded on the independent
dates searched there. Here are two additional tests.

I examined common positions first and stopped checking a path once a
[Legacy Surveys DR10](https://www.legacysurvey.org/dr10/) coadd showed a
central score of at least six local robust scales with at least two bands
at three or above. The filter and annulus match the Subaru image test.
Seventeen of 25 retrieved cutouts pass, flagging 29 paths. In 4,096
repetitions I displaced each center independently by 4 to 14 arcsec,
uniformly in area, using one displacement per shared group. The mean was
1.50 flagged paths and the maximum was 14. This describes how often a
source falls on these particular positions. The cutout choice was
adaptive, the fits overlap, and the coadds can include survey exposures.
These are confusion warnings, with no formal false-alarm probability.

* Trials 118 and 119 share 92E118 and UY919C7. The Pan-STARRS DR2 stack
  has primary sources 0.653 and 0.953 arcsec from the respective group
  centers. UY919C7 also has a strong DR10 signal in only one band. Both
  links remain unresolved. A nearby source alone cannot exclude motion.
* Trials 503, 508 and 517 each use one of H500027, H500003 and H500013.
  All 13 positions together form the seven-day Subaru arc from trial 466
  in the earlier Subaru search. With the same short-arc radial speed
  prior it fits at 49.79 au and 0.211 arcsec RMS, with nominal H 8.65.
  The three long fits at 94.6 to 107.5 au miss the omitted 2015 positions
  by 21.1 to 82.9 arcsec. Refitting all 20 positions from each initial
  state gives 21.24 arcsec RMS. The short arc is a compelling alternative
  association. Its range remains dependent on the prior.

Run `python survey_api.py && python parallax_follow.py` to repeat the
photometry, shifts, catalog separations and gravitational checks with
the archived FITS bytes and positions. After the full R195 build,
`python parallax_common.py` requests coadds and
`python parallax_follow.py --north --freeze` requests the four
[Pan-STARRS stack](https://catalogs.mast.stsci.edu/panstarrs/) cones and
regenerates the image archive. Live service coverage may change.

### Older trails and a missed prediction in four more fields

Two additional slow Rubin groups, 9 and 11 in the R197 ranking, did not
yield a secure inner orbit in the R198 check. I tested their four
preselected NSC fields (11 through 14). The 91,483 input records include
overlap between cones. A total of 233,722 preliminary orbits gave 320
matches on another DECam night, compared with 300 to 392 at eight offset
positions. Of these, 182 bound fits passed the initial checks. Searching
the original and neighboring fields at another 78,414 predicted visit
times found no further match within 1.5 arcsec and 1.1 mag. Missing
coverage and depth mean that many predictions never received a sensitive
test.

I also checked whether the *older* detections themselves move too fast.
A pair defines a constant-velocity track and the search collects other
sources within 0.55 arcsec of the track on that night. The line fitted
to the resulting group must have maximum residual at most 0.29 arcsec,
a distinct exposure at every point and speed over 8 arcsec per hour.
There are 25 distinct tracks of five or more detections crossing the
inputs of 38 fits. Across these cases the largest disagreement with the
distant orbit ranges from 4.83 to 147.19 arcsec. The same 17-position
trail at 21.09 arcsec per hour affects two nominally bright solutions
in field 14. The extra detections were selected for agreement with the
line. No formal significance or identification is inferred from them.

The best RMS in field 13 was 0.047 arcsec, across 2017, 2018, 2019
and 2026. The 66.29 au orbit (trial 37851, nominal H 4.65) predicted
RA 332.820870 and Dec −12.059870 degrees in r exposure 771853 with
formal major-axis uncertainty 0.138 arcsec. The measured score was 0.43,
peaking at 1.02 within three pixels. The expected score was 8.52.
The R197 injection test passed 80/80 at the predicted brightness, 47/80
half a magnitude fainter and 0/80 blanks. This is strong evidence against
that constant-brightness interpretation. None of the 182 fits has
independent support here.

Run `python survey_api.py && python reflex_screen.py --all` to restore
all 182 gravitational fits, check the archived competing tracks and
repeat the image test. Omit `--all` for the 39 fits behind the trail
and image checks. Aggregate search counts are archived. For a fresh
search extend the R197 NSC acquisition to `python reflex_anu.py --limit 15`
and rerun the search and plan, then use the following with the earlier
adjacent NSC fields available.

```sh
python reflex_further.py
python reflex_trails.py 11 12 13 14
python reflex_pixels.py --start 11 --skip-near
python reflex_inject.py 13 37851 771853
python reflex_screen.py --freeze --all
```

### Linking separate DECam detections by their measured motion

I searched 232 fields for pairs of different NSC DR2 objects moving in
the same night. The 9,517,237 input rows include overlapping fields.
I required a separation above 0.43 arcsec, a time difference between
0.09 and 6 hours, approximate V difference below 1.12 and consistency
with a distance between 27 and 700 au under a generous bound on sky
motion. There are 12,485 unique pairs on 437 dates. The three-season
search also used 30,597 isolated groups from the MPC file, 46,380
Palomar groups and 386 Rubin groups. Each retained triple must contain
a new DECam pair.

The search generated 79,815 preliminary trajectories. Projecting them
onto other DECam nights gave 147 distinct trial and detection matches
within 2 arcsec and 1.25 mag. Eight shifts gave 134 to 202. Tightening
these thresholds to 0.55 arcsec and 0.85 mag gives eight versus one to
ten. All 140 trials with a match received gravitational fits for each
additional detection and, where possible, the combined set. Of 152 such
fits, eight have a formal fit probability above 0.01. With an entire UTC
night omitted, each of those eight has at least one miss of 2.94 arcsec
or larger. These were selected fits with uncertain extrapolations. No
single cutoff is proof against an association.

The two fits with the smallest maximum withheld error also fail a
separate test. [SkyBoT](https://ssp.imcce.fr/webservices/skybot/) supplied
possible identifications. I requested astrometric coordinates for each
date and observatory from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/).
For trial 3582, three of its four nights actually follow three different
asteroids. The last two ZTF groups in 3582 and 3673 share two detections.

| Object | Site | Distinct positions | Worst error in arcsec | Preliminary triples using the group |
| --- | --- | ---: | ---: | ---: |
| 2002 SZ40 | DECam | 2 | 0.067 | 1,095 |
| 1998 SU89 | ZTF | 2 | 0.166 | 5 |
| 2002 CH146 | ZTF | 5 | 0.522 | 22 |
| 2003 SF118 | DECam | 2 | 0.053 | 767 |
| 2001 RP132 | DECam | 2 | 0.020 | 2,493 |

The five identifications affect 4,369 distinct triples and ten fourth-visit
fits. The DECam positions in trial 2697 match 2003 SF118. The two very
bright 88.7 au fits both use the 2001 RP132 pair. No new object has
survived independent checks.

Run `python survey_api.py && python decam_replay.py --all` to refit
all 152 links, predict the fourth visits, repeat the night omissions
for the retained subset and compare against the archived JPL positions.
The default replay checks twelve fits, including all eight above 0.01.
Full discovery searches need the local NSC, Rubin, ZTF and R195 inputs.
The original pair list used the first 14 SkyMapper regions except 7,
which was unavailable. Region 7 was available at the fourth-visit test.
The ZTF motion set used cones 0 through 37 except 35. Start with an
empty motion directory and use the following sequence.

```sh
python decam_motion.py --last 14
python decam_join.py --ztf 38
python decam_fourth.py
python decam_gravity.py
python decam_prior.py 3673
python decam_names.py --count 0
python -c "from decam_prior import jpl,time; jpl(82562,'2002 CH146'); time.sleep(43); jpl(82474,'2002 CH146')"
python decam_replay.py --freeze --bodies 41920 41929 46288 81444 82474 82562 --all
```

## A two-night track near the Galactic center (R202)

Extending R201 pairs within each night produced 345 sequences of three
or more detections over 76 nights. Of these, 150 pass a permissive
apparent-velocity test for a bound body at 28 au or farther. An
approximate MPC Distant.txt propagation puts 39 within 20 arcsec of a
catalog entry. Among the others, 48 admit a rough absolute magnitude
brighter than 6.1 somewhere within their speed range. These counts
include chance alignments and repeat detections of the same object.

The best measured sequence (16) has 19 separate DECam r exposures
over 8.99 hours on June 12, 2013 UTC. The previous night has four
positions (146). At the mean time of the longer sequence the direction
was RA 268.80246°, Dec −27.00373°. The two nights independently predict
each other. Across the sampled bound states the median prediction RMS
is 0.385 arcsec for June 11 and 0.156 arcsec for June 12. The joint
short-arc RMS is 0.086 arcsec. The nominal nearest catalog direction
in the screening run was 2,360 arcsec away (2025 LM6). This screen
cannot establish novelty, especially for poorly determined orbits.

The 30.27-hour arc supports distances spanning at least 37.3–55.9 au
on the grid. Median r is about 22.52. An assumed V minus r of 0.30
gives a rough H range of 5.4–7.2 before phase correction. Distance,
color and albedo are too uncertain for a diameter claim.

I projected a grid through 234 potential DECam visits on 36 nights.
A broader search in the surrounding NSC DR2 fields examined 461,909
filtered positions, retaining 8,050 within 44 arcsec of a grid prediction.
I refined a two-body orbit with each retained point and tested bound
fits below 0.17 arcsec RMS against other nights. Requiring the new
point to be within 1.15 mag of V = 22.8 gave four matches inside one
arcsecond versus 2–7 at eight displaced locations. There were zero
inside 0.5 arcsec versus 0–2 in controls.

With the wider photometric window and a 4 arcsec radius, 20 ordered
links (18 distinct pairs) have the two later visits separated by over
130 days. I fit all 25 positions with planetary perturbations, light
time and topocentric parallax, then omitted each later visit in turn.
All misses exceed 2 arcsec. Some formal prediction ellipses are much
larger than this. The data provide little discrimination among the
links. Trial 4615, for example, fits to 0.087 arcsec RMS but predicts
the omitted points 7.35 and 2.68 arcsec away. Both are about 1.57 mag
too bright. No secure third season emerged.

Run `python survey_api.py && python decam_bridge.py` to regenerate the
short-arc grid, predict the withheld nights, count controls and repeat
all 20 gravitational tests using the frozen measurements in
`measurements/galactic2013`. The live MPC screen changes with the
catalog epoch. Starting with the full R201 local survey cache, the
discovery sequence was

```sh
python decam_trails.py
python decam_speed.py
python decam_bulge.py
python decam_corridor.py
python decam_recover.py
python decam_bridge.py --freeze
```

The frozen tables include the 345 tracks, the tested offsets within
4 arcsec, and all inputs for the gravitational fits. Repeating the
wide search requires the original survey cones and exposure lists.

## Independent pixels for two more R200 predictions (R203)

Two fits in field 12 use the same three Rubin positions and different
sets of older DECam positions. One calibrated DECam r exposure on
August 27, 2019 UTC tests both, on separate detectors. The exposure
was outside both fits by at least 1.1 days. I fetched NOIRLab InstCal
`c4d_190827_073353_ooi_r_v1.fits.fz` (MD5
`7fc54447121864d88e16c14bd6130f3c`), verified the checksum and used
the full chip WCS to extract the two 173 by 173 pixel cutouts.

| Trial | Chip | Fitted r (au) | H proxy | RMS (arcsec) | Major axis σ (arcsec) | Center | Peak | Expected |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 12105 | S13 | 57.63 | 5.62 | 0.072 | 0.182 | 0.53 | 1.02 | 9.14 |
| 16581 | S6 | 57.71 | 5.62 | 0.117 | 0.127 | 0.37 | 0.97 | 8.52 |

The last three columns are filtered pixel scores in units of local
robust scatter. The peak is the maximum within 2.5 formal standard
deviations or 0.45 arcsec, whichever is larger. I compared narrow and
broad Gaussian smoothing using the exposure FWHM. Three and five
nearby repeated NSC DR2 sources with reliable r photometry establish
the median peak response scaled to r = 22.92. Some references are
extended. The most stellar references individually predict scores of
about 12. The reference matches are all within one pixel.

Injecting a Gaussian at the median scaled response at 80 positions
per chip gives 77 and 76 scores above five versus 3 and 1 before
injection. At half a magnitude fainter the counts fall to 59 and 54.
These are sensitivity tests on the actual backgrounds with an assumed
profile and color. Unknown light curves or a large brightness error
could change the interpretation. Neither predicted source is visible
at its expected brightness. This result weakens both associations
and leaves the shared Rubin observations unresolved.

Run `python survey_api.py && python reflex_chiptest.py` to refit both
orbits, verify the precomputed sky predictions and repeat all pixel
and injection tests. The cutouts, local reference tables, pixel
origins and exposure metadata are in `measurements/mosaics`. The
optional commands `python reflex_mosaic.py 12 890766` and
`python reflex_stars.py` retrieve fresh survey inputs, including the
321 MB original mosaic. The analysis uses the frozen cutouts by
default.

## Extending 48 individual DECam motions (R204)

I used the R202 velocity measurements to search for two additional
detections within 124 days. This permits isolated points on nights
without a second exposure. In a tangent plane the required velocity
depends approximately linearly on inverse depth and fractional radial
velocity. I screened both quantities using escape speed, then refined
the survivors with two-body propagation and light time.

Of the 48 sequences that pass the loose brightness and prior screens,
37 have at least one plausible extra detection and 25 have possibilities
on two dates. There are 1,878 possible extra positions before linking.
The final screen yields 31 combinations. Twenty describe the two known
nights of R202. The other eleven span three nights each and come from
six starting sequences. Four of the eleven include positions on one
11-point rapid track. Another includes a position on a 15-point rapid
track.

Sequence 259 has two overlapping solutions. Together they give six VR
detections in 56.75 days in 2015. Omitting either position from the
earliest night gives bound-grid prediction errors of 0.17 and 0.19
arcsec. The middle night is less secure at 0.87 arcsec. The unrestricted
fit is hyperbolic. A bound short-arc fit has RMS 0.092 arcsec and coarse
support from 38.6 to 45.2 au. At the far end the magnitude proxy is
still about H = 7.4. With assumed albedo 0.04 this corresponds to about
220 km. The short arc remains provisional.

After the rapid-track check I projected up to 1,400 bound states per
remaining sequence through the local DECam fields, then tested the
151 retained extensions against other visits. None predicts another
position within three arcseconds. Two apparent three-season links
appear inside eight arcseconds. Both fail full gravitational checks
with 0.155 arcsec uncertainty per coordinate.

| Sequence | Years | Positions | Distance (au) | Joint RMS (arcsec) | Worst omitted night (arcsec) |
|---|---|---:|---:|---:|---:|
| 327 | 2016–18 | 7 | 107.17 | 1.053 | 20.26 |
| 259 | 2014, 2015, 2019 | 8 | 44.24 | 1.249 | 742.74 |

These errors reject the multi-year associations. The poor 259 fit
with two extra seasons leaves the original 2015 track open.

To repeat the linking of the 1,878 positions, the rapid-motion check,
range profiles, counts and last two orbit fits, run

```sh
python survey_api.py
python decam_triangle_test.py
python decam_profile.py
python decam_finish.py
```

The input positions and later projection hits are archived in
`measurements/short2015`. The optional wide search uses the R202
local data and DECam exposure lists. Run `python decam_short.py`,
`python decam_triangle.py`, `python decam_triangle_test.py --freeze`,
`python decam_long.py`, `python decam_calendar.py` and
`python decam_finish.py --freeze` in that order.

## Testing 179 sky predictions on one southern mosaic (R205)

I refit all 323 R201 triples centered near RA 318°, Dec −66°.
I selected a deep r exposure for trial 57845, then projected the whole
set onto that exposure before looking at the pixels. No orbit used
DECam exposure 562034 in its fit. This is NOIRLab InstCal
`c4d_160809_035601_ooi_r_v1.fits.fz` with MD5
`4c41962598e21938990a633872b58440`. It was taken on August 9, 2016.

I kept elliptic trials with an observational gap above 0.55 day,
pointing separation below 1.09°, formal major-axis uncertainty below
1.1 arcsec, H proxy below 6.35 and estimated r brighter than the
NSC depth95 value plus 0.3 mag. Of 225 predictions, 179 fell inside
usable regions of 16 detectors. The nearest observation in the fit
was more than 130 days away for 173 of these. The orbits share many
input positions, so the tests are correlated.

I compared narrow and broad Gaussian smoothing at the prediction
and at eight locations on a circle 22 pixels away. The score is the
difference in units of local robust scatter. I also took a maximum
within 2.5 formal standard deviations, clipped to 1.6–4.6 pixels.
Controls use the same aperture as the associated prediction.

| Sample | Count | Center above 5 | Eight controls | Peak above 5 | Eight controls |
|---|---:|---:|---|---:|---|
| All usable | 179 | 5 | 6, 2, 4, 2, 9, 3, 7, 3 | 8 | 11, 4, 9, 10, 12, 5, 9, 10 |
| Orbit fit p above 0.01 | 30 | 0 | 1, 0, 0, 1, 2, 0, 2, 1 | 1 | 1, 0, 0, 2, 2, 0, 3, 2 |

Trial 57845, initially a 116.24 au orbit with 0.092 arcsec RMS and
estimated r of 23.15, predicts a fourth season on detector N17.
Its center score is −1.52. A separate forced PSF fit tied to 169 Gaia
sources gives S/N −2.73. The best nearby peak on trial 57915, the only
peak above five in the better fits, sits on the edge of the search
aperture. A much brighter source 2.39 arcsec from the prediction
matches a persistent NSC source with 588 detections.

All eight fields with an aperture peak above five have a brighter
local maximum within 3.16 arcsec that matches a persistent NSC entry
to within 0.36 arcsec. Those entries have 256–919 detections spanning
at least 1,869 days. This makes contamination plausible even where a
peak does not fall exactly on a star. No reliable moving source was
recovered.

Run `python survey_api.py && python decam_contrast.py --all && python decam_ties.py`
to refit all 323 orbits, measure the archived 81 by 81 pixel cutouts,
check the WCS projections and compare local maxima to the NSC
references. Omitting `--all` refits the 42 selected orbits with
p above 0.01. Both runs test all cutouts. The separate Gaia-tied PSF
measurement is archived as `pixel-562034.csv`. Repeating that specific
fit needs the full chip and Gaia access. After building the local R201
cache, the original exposure can be analyzed with

```sh
python decam_check.py 57845
python decam_batch.py --prepare
python decam_more.py 562034
python -c "from decam_check import original; original(57845,562034)"
```

The general mosaic utility writes outputs into an exposure-specific
directory. The frozen version uses the original single-exposure
directory. `decam_fixed.py` contains the SkyMapper TAP query for the
local NSC reference sample.

## A curvature search across ZTF field boundaries (R206)

The starting data are the grouped ALeRCE ZTF alerts from
`ztf_nightly.py`, two or more detections spanning 0.012–0.4 day.
There are 203 available 5.5 degree fields from indices 0 through 204,
excluding 164 and 166. I collapsed duplicate object IDs and retained
136,870 groups for prediction. I excluded 631 previously identified
groups from the initial triple search. Each starting group belongs to
one field but its partners can come from any field in a larger local
neighborhood. Within 3.4–162 days I require gaps of at least 0.62 day
and a middle point displaced at least 0.78 arcsec from straight
interpolation. The departure must be compatible with reflex motion
over the projected inverse-distance interval (nominally 28–1800 au).
The 110,441,630 endpoint pairs count overlapping searches.

Of 7,460 distinct triples, 3,968 align with Pluto and 50 with other
nominal distant-object positions at all three times within 4 arcsec.
Another 3,014 are within 700 arcsec of Neptune throughout. This is a
directional exclusion. After additional checks for partial matches,
426 go on to a bound-state search. Of these, 39 give a grouped RMS
below 0.55 arcsec. I retrieved 182 distinct alert IDs, covering 87 of
88 groups. ZTF24abutjet had no rows in the detection query. Among
the 38 complete triples all seven unconstrained fits under 0.4 arcsec
are hyperbolic. This alone is weak evidence over such short arcs.

I also searched bound alternatives using the individual astrometry.
Nine have grid RMS at most 0.56 arcsec. For each I propagated 520
samples across the archive, tested 55 possible extensions in total
within 129 arcsec and kept 17 fits below 0.51 arcsec at more than 28 au.
These come from just four starting triples. Refitting each with the
additional individual alerts and planetary gravity, the lowest RMS
is 0.331 arcsec but the estimated V magnitudes span 5.83 mag. The
closest unused group to any of the 17 nominal trajectories at a time
at least 0.63 day from every fitted measurement is 31.23 arcsec away.
These sparse groups and nominal predictions cannot rule out
unobserved objects or alternatives within the orbit uncertainty.

Run `python survey_api.py && python ztf_bendcheck.py --all` with a
C++17 compiler to repeat the geometric search, group screening from
archived catalog distances, short and extended fits, and propagation
at all group times. Omit `--all` for just the final fits, predictions
and counts. The frozen inputs in `measurements/bends` include the
field list, source groups, classifications, detections and intermediate
fits. With a populated nightly cache the live sequence is
`ztf_bends.py`, `ztf_bendfit.py`, `ztf_bendobs.py`,
`ztf_bendyears.py` and `ztf_bendtest.py`. Live catalog results change.

## Four further Rubin groups and an independent 2017 image (R207)

I searched eight overlapping fields for earlier DECam detections of
groups 14, 18, 20 and 27 from R197. These are fields 19–24 and 33–34.
The 144,930 input rows count overlap. Of 1,015,474,629 pairs, 315,691
paths went through refinement. The initial search found 295 third-night
matches versus 303–374 at each of eight displaced positions. After
selection there were 128 fits (126 distinct sets of measurements).
At 54,534 further predicted times the R200 search found zero matches
within 1.5 arcsec and 1.1 mag. One control had a single match.

Seven of the fitted paths use an older position also on a much faster
same-night track. Three of the tracks have at least six measurements.
They move at 32.91–42.80 arcsec per hour and the worst positional
disagreements with the distant orbits are 9.98, 11.94 and 29.64 arcsec.
These tracks were found in a search seeded with the original detections.

I checked eight predictions in the 2017 September 21 r exposure
679801, file `c4d_170921_004031_ooi_r_ls9.fits.fz` (archive MD5
`b61e323fee85e2268fc7fe02203f10b9`). Six were inside the detector
margins. In particular trial 44334 has **no measurement** on this
image. I fit again from the initial state and verified each of the
six image predictions before measuring the filtered response inside
the larger of 0.45 arcsec and 2.5 times the formal major-axis error.
The highest peak was 1.65 times the robust background scatter.

I used 14 repeat sources on five detectors to estimate the median
filtered response at r = 22 across this exposure. The 16th, 50th and
84th percentiles were 27.14, 30.24 and 33.46 in detector units.
Each site received 80 separate Gaussian source injections. The table
counts scores above five at the injected coordinates. The assumed
brightness uses median V from each linkage and the fixed r conversion.
The same locations were used at both magnitudes and for blanks.

| Trial | Gap in days | H | Measured peak | Blank | Nominal | 0.5 mag fainter |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 71094 | 361.99 | 5.74 | −0.12 | 1 | 39 | 3 |
| 60952 | 349.12 | 5.45 | −0.07 | 0 | 65 | 6 |
| 55682 | 3.96 | 4.98 | 1.65 | 2 | 66 | 12 |
| 55004 | 361.99 | 4.50 | −1.44 | 1 | 73 | 7 |
| 86603 | 3.96 | 4.93 | −0.75 | 2 | 40 | 5 |
| 35081 | 56.82 | 4.52 | 0.86 | 2 | 42 | 3 |

The test is most informative for 55004 at nominal brightness.
Sensitivity falls sharply if the objects are fainter. The calibration
assumes similar photometric response across chips, and an injected
Gaussian is only an approximation to the measured point spread function.

Run `python survey_api.py && python reflex_eight.py --all` to refit all
128 paths, check the archived rapid motions and repeat the image
tests from `measurements/reflex-eight`. Omitting `--all` refits the
13 paths used in the trail and image tests. The full field counts
are archived. For live acquisition use the R197 inputs and exposure
lists, the R200 neighboring fields and the following commands.

```sh
python reflex_anu.py --limit 35
python reflex_search.py
python reflex_plan.py
python reflex_further.py
python reflex_trails.py 19 20 21 22 33 34
python reflex_mosaic.py 22 679801
python -c "from reflex_stars import folder,photometry; photometry(folder/'22-679801.npz')"
python reflex_eight.py --freeze --all
```

## Four more positions on the Galactic center track (R208)

I reopened the NSC DR2 data around R202 without requiring a single
detection or the original quality cuts. For groups containing up to
four detections I searched for a unique set of nearby DECam exposures
reproducing both the mean epoch and the span to 0.000005 day. Of 94
catalog entries, 49 have reconstructed times. Four additional entries
are within 0.219 arcsec of **every** sampled bound prediction at their
times. Two are single detections with errors above 0.20 mag.
Two combine three detections apiece. Their eight inferred exposures
are distinct from the 23 used previously. The combined measurements
contribute one centroid each at their mean time.

The result is 27 positions representing 31 exposures in 31.41 hours.
The best sampled fit has RMS 0.087 arcsec with median r = 22.50.
At a nominal 0.15 arcsec error per coordinate, the best fit in the
55–57 au bin is only about three units of chi-square above the minimum
near 37 au. Color, albedo and distance are insufficiently constrained
to infer the size. Four May 5 visits are being checked separately.

I searched 24 overlapping strips in the 2014 June 6 and 23 observations.
Of 1,111 distinct entries, 1,110 have unique reconstructed times including
371 with multiple detections. I took r-band entries between 21.2 and
23.8 mag within 24 arcsec of a dense grid prediction. I tried all 79
as separate extensions. The closest nominal two-body prediction across
the two 2014 nights for a fit under 0.15 arcsec missed by 31.91 arcsec.

Of 79 gravitational fits to 2013 plus one 2014 position, 55 are
elliptic with RMS at most 0.145 arcsec. Each was tested against 234,401
later positions excluded from the fits at 522 times spanning 2016–19 from
the R202 fields, within 1.15 mag of V = 22.8. Two predictions land
within 10 arcsec, compared with 1–6 at the eight offset directions.
The closest is 9.38 arcsec away. The formal major-axis uncertainties
for both exceed 400 arcsec. These nominal forecasts give no persuasive
third season, while allowing many orbits away from the central values.

Run `python survey_api.py && python decam_newseason.py` to reconstruct
the four positions and repeat the distance test, 2014 selection,
gravitational fits and full later comparison. The archive includes
all 234,401 later positions in `measurements/galactic2013/visits.npz`.
For a fresh query start from the R202 working tables and run
`python decam_strip.py --last 26`, `python decam_blends.py --freeze`
and `python decam_newseason.py --freeze 26`. The last command needs
the local R202 window table.

## A possible 34-day arc and two competing predictions (R209)

For the crowded R208 field I used [Pan-STARRS1 warp images](https://ps1images.stsci.edu/)
from July 1, 6, 13 and 15, 2013. The frozen set includes 22 attempted
science cutouts and 35 comparison cutouts at the same sky positions
in other seasons. Some have entirely missing pixels. I required matching
sky grids, scaled reference images using header photometry and combined
them by pixel median. A regularized 7 by 7 convolution kernel plus a
sloping background fits the science frame outside the central search
box. I filtered the difference image at the seeing scale, rejecting
masked positions and kernel sums outside 0.5–1.5.

I evaluated the 55 elliptic predictions of R208 in these images. The
best fixed path, based on NSC 141952_117771 on June 23, 2014, scores
6.35 across ten usable image positions. None of 1,024 shifted searches
at radii 6–18 arcsec has a maximum as high. This comparison shares
images and sky pixels between trials. The input set and reference
images evolved during inspection. The score is a weighted sum of
clipped, normalized residuals, not a Gaussian detection significance.

I then measured the peak on each night over a common tangent-plane
offset of up to 1.1 arcsec per axis, requiring at least 96 percent
coverage of the search grid. Nine warps yield three provisional
centroids. July 6 gives no centroid with that coverage rule.

| UTC date | Filters | RA (deg) | Dec (deg) | Peak |
| --- | --- | ---: | ---: | ---: |
| 2013 July 1 | gg | 268.362552 | −26.966222 | 4.54 |
| 2013 July 13 | iir | 268.098886 | −26.937505 | 5.73 |
| 2013 July 15 | iirr | 268.057597 | −26.932493 | 5.72 |

The 27 DECam positions plus these three nightly centroids span
34.28 days with 0.092 arcsec RMS. The gravitational solution gives
41.79 au and approximate H = 6.64. Adding the original 2014 lead
gives 40.92 au and 0.134 arcsec RMS. The short fit predicts the
2014 point 682 arcsec away, with a formal major-axis uncertainty of
341 arcsec. The 2014 position helped select the 2013 measurements,
so this is not independent validation. Both fits imply a diameter
under 320 km at assumed geometric albedo 0.04. A diameter of 400 km
would require an albedo near 0.024 or lower at H = 6.64. The evidence
does not justify that assumption or establish novelty.

The archived `forecasts.csv` records predictions at the listed F51
visit times before testing their flux. In particular, the two orbits
differ by 3.07 arcsec on July 28 and 10.29 arcsec on August 12.
Some images were already requested. These nights are outside both
centroid fits. Accurate tests should use the UTC mid-exposure time
from each image header.

Run `python survey_api.py && python decam_pancheck.py` for the
fixed-path search, shifted controls, centroid measurements, both
perturbed orbit fits and forecast checks. The data in
`measurements/galactic-ps1` include the specific science and reference
cutouts used here. The exploratory family scan in `decam_pansearch.py`
is separate. For live data use `python decam_warps.py`, then
`python decam_panpix.py` and `python decam_predict13.py`. A fresh
retrieval can include more reference images than the frozen analysis.
The starting coordinates, group times and DECam positions come from
R202 and R208. Pan-STARRS1 data are served by STScI through MAST.

## Checking the published 2013 predictions against unused PS1 images (R210)

I tested the two R209 forecasts on July 28, August 8 and August 12.
The six distinct usable PS1 warps comprise three r, one g and two r
frames respectively. For overlaps I kept one image per exposure using
the valid fraction across the frame. Detector gaps and quality masks
also limit coverage at the target itself.

The 2013-only orbit scored −0.35 on four valid positions. The orbit
including the 2014 point scored −0.80 on five. Out of 2,048 random
offsets at 5–17 arcsec, 1,301 and 1,115 respectively had coverage on
the same set of frames. Of these, 798 and 859 equaled or exceeded the
unshifted score. The test clips individual responses to ±4 and uses
the header photometric estimate, taking g to be 0.73 mag fainter
than r. These images do not corroborate either fixed prediction.

A separate scan along each uncertainty ellipse allows centering on
positive residuals. On July 28 the best short-orbit sum was 5.07,
2.2 arcsec along the major axis away from the nominal prediction.
The individual values were masked, 2.21 and 6.36. On August 12 the
best short-orbit score of 4.09 required an 11 arcsec displacement
along the major axis. These are selected peaks. There is insufficient
evidence for adding them to the orbit.

I also reexamined the projected uncertainty of the short fit in the
R208 detections. I used the 234,401 later positions plus 282 possible
2014 measurements with 20.9 < r < 24. Among 2,593 inside a 4.6
formal-error ellipse, I tried 2,002 within 3.8. The calculation adds
0.22 arcsec per coordinate in quadrature in this first screen.
For 1,910 elliptic refits with RMS at most 0.16 arcsec I searched
within four formal errors on
other nights among positions within 0.95 mag of V = 22.8, with a
3,000 arcsec limit on the coarse search and a 0.175 arcsec floor.
Eight ordered associations correspond to five distinct pairs. Each
pairs one June 2014 position with one September 2018 measurement.
The joint gravitational RMS values are 0.105–0.143 arcsec. Omitting
the 2014 point yields 1.88–4.03 arcsec errors. Omitting 2018 yields
64.12–112.15 arcsec errors, against major-axis uncertainties of
45–46 arcsec. A good combined RMS alone is inconclusive on these
sparse arcs. There is no reliable third season.

Run `python survey_api.py && python decam_panfollow.py` for image
subtraction, fixed and offset tests, comparison of the eleven 2014
options inside the initial ellipse, joint fits and omitted-night
predictions. Add `--all` to regenerate the large association search
from R208 and R209. This takes several minutes. The exact image
inputs and tested links are in `measurements/galactic-follow`.
For live cutouts after R209 use `python decam_panpix.py --first 56501
--last 56501` and `python decam_pannext.py 56516 56512`.

## Three foreground bodies per false orbit in the wider ZTF search (R211)

I extended R196 from 18 to 90 overlapping fields. The 124,111
same-night groups give 76,251 after cuts and 75,954 after thinning
dense repeats. Across 6,954,770,765 middle-visit tests, 161,350
refined triples led to 36 retained fits. The 75 fields without a
retained distant-object control contribute 170 additional matches
versus 293, 279, 171, 180, 170, 179, 297 and 321 at shifted positions.
The counts include repeated associations.

Twenty fits align with twelve known distant bodies. Propagating
their archived catalog states independently puts all 960 distinct
control detections within 0.783 arcsec. Each of the 16 remaining fits
uses four nights. On omitting entire nights one at a time, even the
smallest worst error is 84.14 arcsec.

For the nine newly added fits without distant identifications I
searched [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/)
for foreground names and queried [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
at the individual ZTF times and Palomar site I41. All nine have
at least two detections matching a named body within 1.5 arcsec.
Fifteen asteroids account for 38 distinct alerts (44 of 84 appearances).
Three fits have all eight detections accounted for. Each combines
three different known objects.

| Field | Trial | Matching objects | Largest separation in arcsec |
| --- | --- | --- | ---: |
| 19 | 583 | 1999 FJ, 1999 RB187, 2000 AL154 | 0.335 |
| 31 | 90 | 2003 OX21, 2004 PA54, 2007 PU1 | 0.257 |
| 61 | 1232 | 1994 PG22, 1998 QP45, 2003 PS8 | 0.491 |

The last of these is the fit with the smallest worst error. It
appears to trace a 56.59 au orbit with RMS 0.379 arcsec. In fact,
1994 PG22 accounts for the 2022 pair, 1998 QP45 for the 2023 pair
and 2003 PS8 for both 2026 nights. For the six partly matched cases
I leave the remaining detections unassigned.

Run `python survey_api.py && python parallax_ninety.py` to verify
the catalog predictions, repeat all gravitational fits and omissions,
and measure the archived Horizons offsets. Use `--live` to request
current foreground ephemerides. To regenerate the working data,
extend the two R196 ZTF acquisition commands to `--stop 90`, then
rerun `parallax_z.py`, `parallax_four.py`, `parallax_field.py --begin
18 --end 90` and `parallax_ninety.py --freeze`. Fresh broker and
ephemeris results can differ. The full search counts are frozen in
`measurements/ninety`.

### One orbit across seven Pan-STARRS nights near the Galactic center

Four more unused nights give nine usable PS1 exposures. The exact R209
forecasts each have seven measurements after masks. The short forecast
scores 0.545 with 237 of 800 usable displaced controls as high. The
forecast including the 2014 association scores −0.244 with 356 of 569
as high. The frames available at different positions can differ.

I also searched these and the six R210 images together. The leading
two directions of the projected orbit covariance move the predictions
by RMS 13.39 and 1.81 arcsec per standard deviation. The remaining four
together contribute 0.237 arcsec RMS. A grid over the first two
directions contains 24,331 trial states. I retained 24,026 bound states
within ten chi-square units of the R209 short fit on its training points.
I interpolated the nonlinear gravity predictions using a Chebyshev
polynomial in each direction. The largest discrepancy at 15 test states
was below 0.00001 arcsec. The peak also received direct integration.

For each orbit, clip each available image score at ±3.5, sum within a
night, divide by the square root of its exposure count, then clip at ±3.
Combine nights in the same way without the final clip, requiring at least
four usable nights. This statistic has no assumed Gaussian calibration.
The short prediction scores −0.221. The best grid point scores 4.640
on six nights. In 26 of 512 complete searches displaced by 7–22 arcsec
the peak is at least that high. This local comparison shares sky pixels
and covers only two uncertainty directions. It does not establish a
counterpart or extend the 34-day arc.

[Predictions for May 5](measurements/galactic-check/may.csv) record
the short, 2014-linked and peak trajectories for four DECam exposures
before measuring those images. The grid peak is exploratory. All sky
coordinates are in degrees, the times are UTC MJD and the uncertainty
columns are formal major axes in arcsec.

Run `python survey_api.py && python decam_correlated.py` for the full
test. The new PS1 crops and acquisition lists are in
`measurements/galactic-check`. The earlier crops and orbit states come
from R209–210. To fetch the newer crops in the working directory,
run `python decam_pannext.py 56387 56525 56543 56544` after preparing
the R210 inputs, then `python decam_correlated.py --freeze`.

### Cross-checking the mixed-site triples with other Palomar nights

Starting from R201, I used the ZTF alert groups on other nights as
a separate check. I considered bound preliminary orbits with median
estimated V below 22.85 within a 21 degree chord-distance screen of
each field center. Of the first 221 fields, 147 contributed to this test.
There are 106,530 group entries and 1,186,516 field and trial combinations,
including overlaps. The predictor made 48,153,119 in-field projections.

The 2.2 arcsec search returned 60 matches to 59 preliminary trajectories,
compared with 59, 73, 178, 53, 51, 176, 95 and 39 at the eight offsets
on the 11 arcsec grid. The counts are correlated. Only 18 additional
alert groups appear in the unshifted matches. Some fourth nights can
also serve as a seed for the reverse test. The 60 four-night fits
represent 35 different sets of positions, with 126 distinct detections
across those sets. No fit counts a detection twice.

All 60 gravitational fits have nominal chi-square tail probability
below 0.000001 using 0.17 arcsec DECam and 0.205 arcsec ZTF errors.
The best RMS is 0.503 arcsec. In each test the largest error in
predicting the extra observations from the original three nights is at
least 1.147 arcsec. For the 14 elliptic solutions below 0.6 arcsec RMS,
leaving out each whole UTC night gives at least one error over 1,162
arcsec per solution. Short or poorly constrained arcs can make this
extrapolation very unstable.

Among the 126 detections, 30 match ten objects in the archived
[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) checks within
0.302 arcsec. These identifications affect 29 tests. All detections
in eight tests, four distinct sets, are explained. Trials 76035 and
76151 combine 2001 RP132, 2013 EL60 and 1998 ST19. The other six
combine 1994 GM3, 2000 DH111 and 1999 LA7. These checks were targeted
and incomplete. No inference of novelty follows for the rest.

Run `python survey_api.py && python decam_paltest.py && python decam_palprior.py`
for the individual predictions, refits, omissions and checks against
the archived foreground positions. Search counts and matched inputs
are in `measurements/palomar-mixed`. The distant catalog file has only
a header because no first group position generated a match within the
25 arcsec screen. With the original R201 working files and the expanded
ZTF data, run `python decam_pal.py --last 221` followed by
`python decam_paltest.py --freeze`. The foreground search used
`decam_names.py --count 42` and the first seven calls of
`decam_palnames.py` before `decam_palprior.py --freeze`. Live
catalogs, availability and query order can change.

### ZTF at 34–55 au across four observing seasons

I repeated the four-season search in the nearer distance range using
221 fields. The field cap of 7,500 included the three densest regions,
with 7,289, 6,593 and 7,028 groups after filtering. I kept one group
per season for already identified bright controls during seeding and
restored the others in follow-up. I excluded Pluto within 1.5 arcsec.
The geometry screen uses a common placeholder magnitude for all groups.
The individual alert test uses the measured brightnesses.

After filtering, 162,517 field entries led to 58,867,152 endpoint pairs
and 41,865,115,955 intermediate-position tests. The search retained
6,039 four-season fits. These are heavily correlated combinations of
the same groups. Of these, 5,969 consist entirely of group IDs found
in the 18 longer recoveries. Those recoveries correspond to 13 known
bodies with 522 distinct groups. The largest discrepancy between a
group position and the propagated catalog orbit was 0.922 arcsec.
For example, 2004 XA192 has 22 nights in field 173 and a maximum
catalog discrepancy of 0.371 arcsec.

I returned to the individual detections behind the other 70 four-season
fits. These use 250 groups with 746 alert memberships and 739 distinct
alert IDs. In 14 groups the alert count differs from the object-table
count. A direct query by ID returned the same memberships. I kept
detections inside the reported time interval with 0.001 day tolerance
and marked affected fits. Fourteen fits have a count discrepancy,
seven use at least one single remaining position, and none counts
the same alert twice.

Trial 5964 in field 210 fits eight positions across 2,587 days with
0.329 arcsec RMS. The g and r detections are consistent in brightness
between seasons. All eight positions match the previously known
2004 TY364 orbit within 0.975 arcsec, even though a measured short
displacement points against the predicted direction. This is a reason
to avoid rejecting candidates solely on the sign of a noisy motion.
The other 69 fits have individual RMS of at least 0.536 arcsec.
Each has a group whose measured displacement differs by at least
1.419 arcsec from that predicted by the fit to the group positions.
These discrepancies and incomplete inputs leave no secure discovery.

Run `python survey_api.py && python ztf_innercheck.py --refit && python ztf_innerprior.py`
to propagate the archived catalog states, refit the longer paths,
repeat the individual alert tests and verify the extra identification.
`measurements/ztf-inner` contains all preliminary fits, participating
groups, individual follow-up alerts and per-field counts. The live
discovery pass requires the ZTF nightly groups and prior identifications
from the earlier search. Use `python ztf_years_inner.py --end 221 --cap 7500`,
then run both verification scripts with `--freeze`. The public broker
data and catalog states can change.

### Search for moving sources merged into a single multicolor entry

I ranked DECam fields by the number and distribution of nights with
closely spaced exposures in different filters. A distant object can
move little enough that the [NSC DR2 grouping procedure](https://doi.org/10.3847/1538-3881/abd6e1)
puts the measurements into one catalog object. For the first two
regions I queried these groups directly through
[SkyMapper TAP](https://skymapper.anu.edu.au/how-to-access/).
The groups have two to nine detections over 44 seconds to 1.85 hours,
with usable magnitudes in at least two bands. Reconstruct exposure
identities by requiring a unique set compatible with the recorded
mean start, time span, pointing and filters. Use the mean of exposure
midpoints for the group position.

| Region near RA and Dec in degrees | Returned | Timed | Broad selection | Stricter selection | Three-season fits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 35.87, −5.13 | 3,035 | 2,918 | 1,661 | 605 | 4,811 |
| 149.68, +1.57 | 1,807 | 1,405 | 1,182 | 738 | 7,321 |

The three-season search uses the stricter shape and color cuts, no
velocity penalty and a screening limit of H 5.15 using approximate
band offsets. I narrowed this search after the broader pilot exceeded
the profile limit. The 12,132 retained orbits yield 10,233,959 in-field
projections. None matches an additional group on another night within
1.65 arcsec and 1.1 mag. Eight shifted comparisons give 0, 2, 6, 0, 2,
1, 0 and 2 matches. The fourth-visit test covers all timed groups in
these fields, including ones that failed the seed cuts.

I separately searched the broader selection for one group in each of
four observing seasons. All 15 preliminary fits came from the first
field. None predicts another timed group within 1.65 arcsec. I used
the [NOIRLab Astro Data Lab](https://datalab.noirlab.edu/data/nsc)
to retrieve all 117 distinct underlying measurements. I refit each
path with a gravitational integrator, then predicted each night's
individual positions after omitting that whole night. All 15 have
nominal chi-square probabilities under 0.00062 and at least one
omission error above 1.65 arcsec. The estimated errors are approximate.

| Trial | Distance in au | Screening H | Group RMS | Individual RMS | Worst error with a night omitted |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9 | 71.32 | 4.17 | 0.160″ | 1.283″ | 11.986″ |
| 14 | 78.46 | 4.20 | 0.295″ | 0.823″ | 11.922″ |

Both apparent bright solutions disagree with their constituent
measurements. The distances and magnitudes in the table describe rejected
hypotheses. There is no supported new detection here.

Run `python survey_api.py && python decam_colorreplay.py` to reconstruct
the exposure sets, repeat both searches, propagate the trial orbits
and check the measurements. Use `--fits-only` for the shorter replay.
The inputs are in `measurements/chromatic`. To repeat the live queries
with the full DECam exposure inventory, use `python decam_async.py 0 12`,
then `python decam_chromatic.py && python decam_colorfour.py` and
`python decam_colorid.py 0 --measure && python decam_colortest.py 0`.
The exposure inventory and service responses can change.

### Resolving all 31 June astrometric measurements and testing the May predictions

[NSC DR2](https://datalab.noirlab.edu/data/nsc) returned the underlying
31 measurements from the 27 R208 groups. I required distinct
exposures and used the exposure midpoints. Keeping the three provisional
PS1 positions from R209, the refitted 34-position orbit has RMS 0.093
arcsec and distance 41.76 au. Changing from a common astrometric error
to bounded per-detection errors gives 0.093 arcsec and 41.83 au.
The approximate H values are 6.59 and 6.58. The two fits miss the
suggested June 2014 position by 658 and 715 arcsec. Their propagated
formal major axes there are 336 and 345 arcsec. Including the disputed
point forces both fits near 40.92 au. That agreement cannot validate it.

* For the 112 June 2013 exposures along the R209 path I looked at 90
  nearby catalog IDs. All 27 input groups are represented. I retrieved
  477 measurements of 14 other objects. Two additional positions are
  within 0.15 arcsec of the prediction, but both belong to 142974_71463,
  also measured there in 2014 and 2017. I excluded these potential blends.
* In 2014, a search by catalog ID returned 1,480 measurements of
  39 objects near the long forecast. Only the input point itself was
  within 2 arcsec at a matching exposure. The predicted position is
  outside the DECam pointings for four of the six dates and near the
  edge for the other two. This is a limited identification check.
* I tested all three R212 May forecasts against 1,945 detections from
  four exposures on May 5. The nearest object to the short forecast
  has 124 measurements over 2,267 days. In exposure 204186,
  143487_12105 falls within 0.955 arcsec of the long prediction and
  0.677 arcsec of the grid peak. It was also measured there on June
  11 and 12, when the moving object would be far away.

I independently subtracted the [PS1 r stack](https://ps1images.stsci.edu/)
from the S16 crop of 204186. The archive mosaic MD5 is
`6283c2418892676fd6ee6a821436a492`. A broad background filter
gives a misleading score of 10.02 at the short prediction. The
neighborhood is dominated by bright residuals. A compact Gaussian
filter with background estimated on the same pixels gives 0.51,
0.44 and 2.05 at the short, long and peak positions. Of 4,096 nearby
offsets, respectively 1,304, 1,284 and 433 score at least as high.

Ninety comparison stars give a median instrumental zero point of
30.15 for this filter. An r = 22.5 point source would add about 2.6
score units. I tested Gaussian additions at the comparison positions
using the linear filter response with the subtraction kernel fixed.
Only 42 of 4,096 exceeded the original local 99th percentile for
each forecast, compared with 41 by construction before adding flux.
This crowded exposure has little power to rule out the object. I do
not extend the arc or infer an absence from this image.

Run `python survey_api.py && python decam_mayverify.py`. The replay
uses archived measurements, PS1 and DECam pixels, WCS, forecasts and
the earlier R209 states. Live retrieval uses `decam_bulgeobs.py`,
`decam_juneall.py`, `decam_bulgeindex.py`, `decam_may.py --live`,
`decam_maycut.py 204186`, `decam_mayref.py` and `decam_maycal.py --download`
with the full local DECam inventory. The optional `decam_bulge14.py`
tries direct measurement cones. The successful 2014 replay uses
the smaller object-ID queries.

### Four-night and four-season predictions in three additional DECam fields

I searched 8,272 multicolor NSC DR2 groups in fields 4, 1 and 8, of
which 7,980 could be timed. The direct four-season search returned
13, 0 and 3 fits. Predicting a separate night from triples gave
17, 0 and 2 centered matches within 1.65 arcsec and 1.1 mag.
In field 4, the eight displaced counts were 13, 8, 8, 5, 9, 14, 14
and 11. A centered match can use the same detections as another
association in a different order.

I refit the 28 distinct sets using the 241 original measurements.
For each set I omitted one group at a time, refit with gravity and
predicted each individual position in the missing group. Nineteen
sets had at least one initial H estimate below 5.5. Their largest
omitted-position errors were all at least 3.74 arcsec and their
largest full-fit chi-square tail probability was 0.0083 under the
adopted errors. The 124.6 au fit, initially H = 1.64, missed by
4.06 arcsec. The cuts and repeated use of the data matter when
interpreting the probabilities.

The best worst error was 0.698 arcsec for field 4 trial 5. Its
eight points give r = 53.32 au and preliminary H = 5.97. Two pairs
have displacement opposite the prediction. I ranked exposures on
60 other nights by limiting magnitude, image quality, field radius
and prediction uncertainty. The first 36 measurement cones yielded
seven rows. The closest was 2.427 arcsec away, and all seven missed by
over ten times the combined formal major-axis error and a 0.2 arcsec
floor. No independent match so far. Chip gaps, blending and exposure
depth prevent interpreting empty cones as exclusions.

Run `python survey_api.py && python decam_colormore.py` from this
directory. The archived plan includes all 60 predictions and the
first three batches of 12 cone results. The replay checks the ranked
forecasts, reruns both searches and compares the individual fits.
For live collection see `decam_async.py`, `decam_chromatic.py`,
`decam_colorfour.py`, `decam_colorid.py`, `decam_colortest.py`,
`decam_colorhits.py` and `decam_colorextra.py 4 5`. These use the
local DECam exposure inventory. No new candidate passes.

### Predicting additional DECam nights from measured multicolor motion

The first 312 selected groups in each of fields 0 and 4 give 1,916
individual positions. I computed a weighted mean direction and fitted
two components of angular velocity within each group. I propagated
the observer position over each visit and screened against the range
of speeds possible for a bound body. I used measured rates again
when linking three different seasons. This enables a fainter search
through approximately H = 6.5 and an empirical check on known objects.

In field 0 the search refined 26 triples. It searched the 4,065
groups across fields 0 and 1 for another night. None matched.
In field 4 it refined 612 triples and found 2,575 associations within
1.5 arcsec and 1.05 mag on another night, compared with 0 to 2 in
each of eight displaced grids.

Those 2,575 matches are 2,095 distinct four-group sets built from
just 42 groups. I retrieved all 161 individual positions in the
42 groups. Integrating the MPC nominal orbit of (674546) 2015 PF312
to the individual W84 times predicts 132 detections on 31 nights
over 864 days within 0.258 arcsec. All four groups match that body
in 2,571 associations. Three more contain one or two of those groups.
The last association, trial 460, includes group 100156_7826, where
(534073) 2014 QL441 predicts all measurements within 0.095 arcsec.
Every centered match contains a known body. Four bright three-night
fits without a close nominal identification need further checks.
A catalog miss alone does not establish novelty.

Run `python survey_api.py && python decam_colorproof.py`. The
replay reconstructs the groups, recomputes motions, reruns both
triple searches and makes nominal predictions. The MPC catalog
can change. The original labels and separations are archived in
`measurements/chromatic-rates`. For fresh measurements use
`python decam_colorbulk.py 0 4 --batches 2` on the R215 and R217
working data, then `python decam_colorlink.py 0 1` and
`python decam_colorlink.py 4` before acquiring additional IDs
with `python decam_colorvotes.py --live`. The original search used
field 1 only for extra nights, before its motion measurements arrived.

### Testing the last 24 dates of R217 and the four remaining bright R218 triples

All 60 independent DECam measurement queries for the 53.3 au fit
have now returned. Ten rows are near the forecasts. Every one
belongs to an NSC object spanning more than a year. The closest
position is 0.537 arcsec away on exposure 494697. Group 98620_110744
has 717 observations over 2,438 days. Its r magnitude on this date
is 20.37. The data supply no convincing new point on the orbit.
A moving body blended with a persistent source could still be missed.

For the four R218 fits I used the same cuts on brightness, error
probability, eccentricity and perihelion as in the initial check
(H below 5.5, p above 0.01, e below 1, q above 10 au). I tested
17 other dates for each fit. I also checked SkyBoT names at the
start of each group against [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
astrometric positions from W84 at the individual mid-exposure times.

| Trial | Nominal matches | Largest miss for each group |
|---|---|---|
| 286 | 2015 XO172 | 0.082 arcsec |
| 41 | 2017 SD63 and 2011 GB68 | 0.070 and 0.133 arcsec |
| 244 | 2016 SK127 | 0.142 arcsec |
| 14 | No secure identification | Unresolved |

Each match accounts for all three measurements in that group.
Only two entries in the independent object cones were within
10 arcsec and 0.055 days of an intended point. The nearest for
trial 244 misses by 6.02 arcsec at its own exposure time. For
trial 14, the 73.8 au fit, the additional source misses by 1.44
arcsec or 6.82 times the combined formal uncertainty. Four of
its six original positions have widths below 0.27 or above 2.47
times the seeing. Those widths raise doubts about the astrometry.
I have no independent confirmation of this orbit.

Use `python survey_api.py && python decam_coloraudit.py` to check
the stored forecasts, measurements and JPL positions. The replay
verifies the positions on selected dates. For live queries see
`decam_colorextra.py`, `decam_colorlate.py`, `decam_colorblind.py`,
`decam_coloradd.py` and `decam_coloridentify.py`. SkyBoT nonreturns
are inconclusive. The four trials were selected before testing
the additional dates.

### Testing the R205 orbits on two more DECam images

I applied the existing position, uncertainty, depth and brightness
cuts to exposure 454911 (2015 July 8, r, 250 s) and 761877
(2018 August 4, i, 330 s). The NOIRLab file checksums are
`7bb051e1c96221504ac8d575ed35bc7a` and
`b9348bf6bb9848e390a3e602395b8d77`. I refit all 323 paths
and rescored the pixels on these images and the 2016 R205 image.
None of the three exposures was used to fit the orbits.

| Trial | 2015 center / peak | 2016 center / peak | 2018 center / peak |
|---|---|---|---|
| 57844 | −1.031 / −0.136 | 0.840 / 1.087 | 2.682 / 3.267 |
| 57845 | −0.402 / 0.950 | −1.520 / −1.257 | −0.053 / 1.005 |

The values use the R205 local scatter and aperture definition.
There were 120, 179 and 178 usable predictions respectively, covering
236 distinct trials. Among the 170 paths covered at least twice,
none scored above 3 at the center twice. The only trial with two
local peaks above 3 was 57835. Its positions are 0.696 and 1.045
arcsec from catalog sources recorded 688 and 256 times. Its fit
has p about 0.00001 and its 2018 center score is −13.87. Among
the 31 with p above 0.01 the largest second-best peak was 1.767.
For 71 paths measured in all three frames the best minimum peak
was 1.365, compared with 0.885 to 3.163 for the eight offset grids.
No orbit has convincing repeated support. Scores are correlated
and subject to crowding. An individual low score cannot exclude
an object without an efficiency estimate.

Run `python survey_api.py && python decam_southern_check.py --full`
to refit all paths and recompute the scores and control grids.
Omit `--full` for two orbit checks and the same full pixel test.
The archived data include the cutouts, transformations, control
sources and predictions. With the working survey cache use
`python decam_more.py 454911 761877` to extract the cutouts again.

### The May residual near the R212 prediction

I used the 2019 May 2 r exposure 853840 as a reference for 204186
(NOIRLab checksum `24ad4653a450db314cfe6ad42e7592c6` for the new
reference). The R212 peak was selected from Pan-STARRS data before
looking at these May pixels. Its compact difference score is 3.471.
Of 3,996 valid displaced controls, 235 are at least this high.

The scores are sensitive to very bright stars. In an exploratory
second analysis I compared controls with a similar maximum template
brightness above sky in a 21-pixel square, within a factor of two
after flooring the brightness at six robust scatter units. None
of 1,173 such controls scored as high as this forecast. A Gaussian
addition at r = 22.5 passed their 99th percentile at 1,165 of 1,173
positions. This assumes a fixed linear subtraction and filter,
without additional shot noise. It measures sensitivity conditional
on this image and background selection. The controls overlap.
The selection was devised after seeing the images, so the rank
is not a discovery significance.

There is also a source, 143487_12105, seen at nearly the same location
in June 2013. Its mean June position is 0.912 arcsec from the prediction.
A local Gaussian fit with free center and sloping background gives a
centroid 0.53–0.55 arcsec from the R212 peak and 0.50–0.54 arcsec
from the June source, depending on fitting aperture. At radius
10 pixels the estimated r magnitude is 22.34. The brightening could
be a blend or variable stationary light. Motion is unconfirmed.

Conditionally assigning this centroid to the short track with a
0.20 arcsec error, I refit May through July with gravity. The fit
gives 41.10 au and H near 6.66. Two choices of weights miss the
proposed 2014 position by 109.6 and 107.7 arcsec. For the equal-error
case I queried two June 2014 prediction regions, with 8,011 and
9,090 catalog entries. On June 23 twelve groups spanning less than
half a day gave thirteen individual positions. The old identification
is closest in the uncertainty ellipse, 4.86 formal deviations away.
No short group matched the visit times on June 6. These tests can
miss blends or faint sources near the camera boundary. I retain
the original arc and make no new seasonal association.

Run `python survey_api.py && python decam_maytest.py` to replay
the subtraction, brightness-matched comparison, conditional fits
and next-season checks. The live data steps are `decam_maycut.py`
with exposure 853840, `decam_mayfuture.py` and `decam_mayfind.py`.

### Six more DECam fields and an independent test at 123 au

Fields 9 and 10 used the SkyMapper mirror. Four additional fields
used NSC DR2 at NOIRLab directly. The two sources have the same
input selection. Of 18,415 entries, 17,629 could be assigned to
exposures and 7,003 passed the strict cuts. The three-season search
refined 91,674 triples. Field 22 was partitioned by the first
observation with all other dates available to each block. In the
direct four-season pass I used its 2,477 strict groups because
the broader cuts selected 5,263.

There were 18 fourth-night associations and seven direct fits.
After grouping duplicates this gave 20 sets with 193 distinct
measurements. Five sets have a full-fit chi-square tail probability
above 0.01. Each of these five has at least two pairs with negative
displacement dot products and a worst omitted-night error above
5 arcsec. A negative dot product alone carries little weight when
the expected displacement is very small.

The brightest initial fit is field 22 follow-up trial 10, with
approximate H = 2.67 and r = 123.28 au. Eight detections on four
nights give RMS 0.185 arcsec, but a fit omitting the 2014 night
misses it by 33.1 arcsec, compared with a 14.2 arcsec formal major
axis. I tested predictions on 33 additional dates using NSC object
cones. The nearest entry within 0.055 days of a test exposure
is 7.87 arcsec from the forecast. This search can miss objects
merged with longer-lived sources. There is no independent recovery.

Run `python survey_api.py && python decam_sparseproof.py && python decam_sparsereview.py`
for the complete search and the independent positions, or
`python decam_sparseproof.py --stats` for a summary. The live
steps use `decam_colorsparse.py`, `decam_colordense.py`,
`decam_sparsetest.py` and `decam_sparsepredict.py` with the
existing DECam working inventory.

### Searching both sides of a measured motion

A nearby object near its apparent turning point can mimic a slow
distant body. I measured motion within 1,385 reconstructed groups
in fields 0, 1, 4, 8, 9 and 12. Of 88 groups with at least three
measurements passing the rate and smoothness cuts, 58 matched
integrated distant-object ephemerides and five already had JPL
matches. I searched around the first 12 remaining anchors using
NSC DR2 entries within 17 days, including single observations.

Run `python survey_api.py && python decam_arcproof.py`. The replay
starts with those anchors and their fixed search regions in
`measurements/local-arcs`. The 118,488 entries across overlapping
regions give 447 proposed three-group paths. Fitting the individual
positions at exposure midpoints gives 151 short-arc solutions
within 0.45 arcsec RMS. These are approximate fits with a very
short baseline and poorly determined distances. Six anchors match
JPL predictions within 0.19 arcsec at every measured position.
They contribute to 32 fits, including three of the six with
estimated H below 6. The other three share one anchor and have
H above 5.83.

No fit predicts an additional entry within 1.65 arcsec and
1.25 mag more than half a day from each fitted group. Eight
offsets of 9 arcsec on either or both axes give 1, 0, 2, 0, 0, 0,
0 and 0 matches. This last test uses catalog mean times plus a
fixed exposure correction. Its scope is limited by the catalog
selection, footprint and time coverage. The live steps use
`decam_colorstrong.py`, `decam_colorarc.py`, `decam_colorcurve.py`,
`decam_colortri.py`, `decam_colorcomplete.py`,
`decam_arcprior.py` and `decam_colorfourth.py`.

### How known asteroids generate apparent fourth-night matches

I extended the search to fields 31, 34, 35 and 37. The 260,814
refined triples gave 124 fourth-night associations. Direct
four-night searches contributed 16 more. Reordering and overlapping
observations reduce the total to 86 distinct sets with 430 individual
measurements.

In field 35 the 35 associations exceed all eight shifted controls
(5 to 18). Sixteen include 2017 RB82 and four include 2006 UJ386.
Both bodies move slowly between these particular nights. Field 37
has 79 associations, 75 involving a group matched to 2012 XB183.
Four exposures on one night and ten on the next show two objects
crossing this region at 16.47 and 16.57 arcsec per hour. JPL
Horizons predictions for 2012 XB183 and 2015 GE81 match two
exposures apiece. The two fields illustrate how reusing positions
amplifies the apparent excess.

The four identifications contaminate 49 of the 86 sets. Of the
remainder only three have estimated H below 5.5 and a fit tail
probability above 0.01. All are in field 31. I tested these on
26, 26 and 25 additional dates respectively. No NSC object within
0.055 days of a test exposure falls within 11.6 arcsec of its
prediction. For the best omitted-night result, follow-up trial 3,
all nights predict to within 0.67 arcsec but the three exposures
on the first night show a net displacement inconsistent with the
fit by 1.13 arcsec. The fits lack independent support.

Run `python survey_api.py && python decam_pairproof.py` for the
search and exposure-level fits or add `--stats` to reuse saved
fits and rerun the prior and additional-date checks. The archive
is `measurements/chromatic-pairs`. Live checks use
`decam_nightpair.py`, `decam_nightspeed.py` and the
`follow()` function in `decam_pairproof.py`.

### Linking CANFind DR1 tracklets and testing additional DECam dates

I used the [tracklets2 file](https://katiefasbender.wixsite.com/physics/research)
from [Fasbender and Nidever](https://arxiv.org/abs/2109.00088).
The downloaded FITS table contains 442,830 rows. This count applies
only to that file. Use the measurement ID and MJD together. The
listed position can be in the middle or at the end of a group. The
velocity columns in this file are in degrees per day. Multiply the
RA component by cos(dec) for an on-sky rate. In a check near
declination −51.6 degrees, the raw RA rate of −3.18 arcsec/h
becomes −1.97 arcsec/h, agreeing with a known object's ephemeris.

The initial bound-motion and approximate brightness screen kept
1,349 rows, including 50 positions within one arcsec of 39 known
objects integrated from MPC Distant orbits. The range of allowed
distances is deliberately generous. Motion at high declination
often has low significance. I looked for repeat visits and compared
against the MPC isolated-tracklet archive. Independent NSC DR2
reductions of the same exposures can recover individual measurements.
They do not by themselves add independent nights.

The compact replay begins with the selected tracklets and the
associated NSC DR2 cones. Run
`python survey_api.py && python canfind_proof.py`. It reconstructs
six pairs from the first retrieval batch, profiles a grid of
line-of-sight distance and velocity with bound two-body dynamics,
checks predictions with a planetary integrator, and refits with
individual measurements from additional dates. The grid range
with change in chi-square under nine is descriptive and depends
on measurement errors and orbit restrictions.

* Rows 47561 and 49810 (zero-based) span 27 days. A search of 18
  other exposures on four intervening nights adds six positions
  within 0.92 arcsec of the nominal two-night prediction. The
  12-position gravitational fit gives RMS 0.181 arcsec, chi-square
  17.17 for 18 degrees of freedom and barycentric distance 43.69 au.
  The profiled range is 41.84–45.65 au. On removing the last night
  the unconstrained fit becomes unbound and misses it by 33.24 arcsec.
  The last three measurements overlap MPC tracklet S014003 to
  within 0.11 arcsec. The identification remains open.
* The estimated V-band H of 7.19 uses approximate color offsets,
  without a phase correction. Using the standard reflected-light
  diameter relation gives 242 km at albedo 0.04, 171 km at 0.08
  or 125 km at 0.15. A diameter of 400 km would require an albedo
  near 0.015 at this H. There is no supporting albedo measurement.
* Rows 152374 and 152376 have one further detection 0.086 arcsec
  from the nominal prediction in a search of 22 exposures on five
  other nights. The seven positions span four days, the free fit
  is unbound and the bound grid spans 53–76 au. Neither link
  establishes a new dwarf planet candidate.

To repeat the large initial search, run `python fetch.py` then
`python canfind_rate.py && python canfind_known.py && python canfind_history.py`.
The CANFind archive is checked against its SHA-256 digest. Current
MPC files can change the matches. The live measurement queries use
`canfind_cones.py`, `canfind_profile.py`, `canfind_extra.py` and
`canfind_solve.py` with the DECam inventory from `north_fields.py`.
`canfind_prior.py` queries SkyBoT, where an empty response is
inconclusive. The additional-season search starts with
`canfind_span.py`, `canfind_other.py` and `canfind_link.py`.

### Thirteen proposed earlier positions of 2026 GH24 in four seasons

CANFind tracklet 216417 has a rate within 0.024 arcsec/h of the
nominal MPC orbit of 2026 GH24. Integrating that orbit back
to 2014 gives a 31.56 arcsec positional offset, so a simple
one-arcsecond veto would miss this possible identification.

I fit 28 MPC observations from Rubin spanning 82.78 days and
added the three W84 measurements of the 2014 tracklet, which
overlap MPC isolated tracklet RL00k1q. The original arc by itself
has a formal one-sigma major axis near 219 arcsec at that epoch.
The joint solution predicts six other measurements 29–30 days
later to within 0.35 arcsec. After including those six, the
orbit predicts one position in 2015, two in 2016 and one in
2019 within 0.154 arcsec. The two other measurements considered
in the later years miss by more than 44 arcsec. All 13 proposed
earlier detections have zero NSC flags.

The final planetary fit spans 4,476.89 days. All 41 observations
give 0.062 arcsec RMS and a maximum residual of 0.163 arcsec
rounded up. Barycentric osculating elements at the catalog epoch
include a = 43.654 au, e = 0.0936 and i = 8.293 degrees. Removing
each of 2014, 2015, 2016 and 2019 in turn gives maximum prediction
errors of 0.184, 0.060, 0.045 and 0.146 arcsec respectively.
Starting from the 2014 data and fitting only the earlier years
predicts all 28 Rubin positions within 0.392 arcsec. This reverse
check is conditional on the selected associations, since the
discovery orbit guided the search.

Run `python survey_api.py && python canfind_gh.py` to reproduce
the fit and omission tests from `measurements/canfind-gh`.
The live search uses `canfind_validate.py`, `canfind_windows.py`,
`canfind_watch.py`, `canfind_nights.py`, `canfind_identify.py`,
`canfind_extend.py`, `canfind_forecast.py` and `canfind_chain.py`.
The MPC identification script uses the parser from `python fetch.py`.
These are proposed archival associations for a known object.
No external observations have been submitted.

### From S014003 to a three-season recovery of GCT0263

The 12 measurements from 2014 in the CANFind search now link
to 17 positions in 2017 and one in 2018. The orbital elements
and dates strongly identify this as **GCT0263**, already listed
by [Gioele Cerati](https://cerati.org/astronomy.html). I used
[the pinned catalog](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv)
for the numerical comparison after recovering the 2017 track
and finding the March 2018 entry. I have no individual GCT0263
positions for a direct residual check.

I propagated 408 allowed states to identify regions to search.
The seven archived regions give 2,960 test entries. Adding one
entry at a time to the 2014 positions yields 2,764 attempted fits,
of which 2,490 pass the screening cuts. Testing these on other
nights gives 18 directed matches within one arcsec, all involving
the same five 2017 entries. In particular, the orbit through
the 2014 data and 105975_17711 predicts the four other entries
within 0.29 arcsec. These matches selected the second season.

Fitting all 29 measurements in those two seasons gives RMS 0.148
arcsec. I tested predictions on 22 exposures across 12 further
nights. The only matching entry is c4d.730204.47.724 on March 14,
2018. The measured separation is 0.184 arcsec and the formal major
axis is 0.545 arcsec. Across all 30 positions on 11 dates the
RMS is 0.149 arcsec over 1,474 days. Median approximate H is 7.13.
Cerati lists 14 observations on nine nights with the same first
and last dates. At MJD 58191 the fitted barycentric semimajor axis
and inclination differ from the listing by 0.00085 au and 0.00037
degrees. The heliocentric node and argument of perihelion differ by
0.00017 and 0.00250 degrees, consistent with the earlier convention
test. The [catalog](https://cerati.org/astronomy.html) estimates
a diameter around 140–240 km.

Run `python survey_api.py && python canfind_gct.py` to replay the
prediction search with the saved fits and refit the recovered
object. Use `--fit-only` for the selected track, or `--full` to
recompute all 2,764 fits. Live steps include `canfind_second.py`
and `canfind_third.py`. The data are in `measurements/canfind-263`.

## Proposed DECam recoveries of four short Rubin arcs

I matched CANFind motions to previously designated objects and
checked the complete 2026 MPC astrometry in each saved arc. The
table gives the number of observations in that arc, proposed
DECam positions, distinct earlier nights, joint angular RMS and
worst residual for any omitted DECam year. Angles are in arcsec.
The years were omitted one at a time and the orbits refitted.
The measurements are candidate associations for review.

| Object | Rubin | DECam | Nights | Earlier years | RMS | Omitted max |
|---|---:|---:|---:|---|---:|---:|
| 2026 GE24 | 23 | 14 | 6 | 2014–17, 2019 | 0.094 | 0.207 |
| 2026 EM127 | 41 | 6 | 3 | 2014, 2015, 2017 | 0.067 | 0.080 |
| 2026 EE141 | 27 | 6 | 2 | 2015, 2019 | 0.115 | 1.537 |
| 2026 EH146 | 16 | 28 | 8 | 2013–16, 2019 | 0.102 | 0.237 |

I fit the unflagged initial night and Rubin positions, tested
additional nights within one arcsec and 1.2 mag, refit, then
tested the remaining positions within 0.5 arcsec. The latter
step adds three measurements of GE24 within 0.115 arcsec. The
first two orbits match the isolated tracklets RL00jxg and
S010560 within 0.094 and 0.147 arcsec respectively. I excluded
two flagged positions for EE141. This linkage is less certain,
with a single 2019 detection and 7.74 arcsec formal uncertainty
when omitting 2015.

For the three objects with at least three DECam seasons I also
initialized an orbit from the first night alone, fitted all
associated DECam measurements and predicted the 2026 positions.
The maxima for GE24, EM127 and EH146 are 1.294, 3.142 and 0.359
arcsec or less. The maximum formal major axes are 1.372, 16.550
and 0.878 arcsec or less. Selection used the published arcs, so
these checks measure consistency conditional on the associations.

Run `python survey_api.py && python canfind_set.py`. The saved
data are in `measurements/canfind-set`. Live lookup steps are
in `canfind_identify.py` and `canfind_forecast.py`. These four
objects contribute zero new candidates.

## A test of 19 additional DECam fields

The direct NSC color search returned 47,555 catalog rows in
fields 11, 13–18, 20, 23–25, 27, 29, 30, 32, 33, 36, 38 and 39.
I assigned exposure times to 42,120 rows and selected 12,603
groups. There were 59,418 refined triples. Two centered matches
to another date led to the same set of four groups. The direct
four-season search added 18 sets. The 19 distinct sets contain
160 unique measurements. These counts can include overlapping
sky coverage.

Three sets have a joint fit with tail probability above 0.01.
All three include at least one group with its measured motion
opposite to the fitted motion. The 88.91 au trial in field 15
has approximate H 4.13 and perihelion 7.31 au. It misses a withheld
group by 2.30 arcsec. No time-matched NSC object was within 15.8
arcsec on 23 additional dates. This last check uses the catalog
mean epoch within 0.055 day of each exposure. A missed catalog
match alone cannot exclude a faint source. I found no credible
candidate in these sets.

Run `python survey_api.py && python decam_sparsewest.py --full`
to rebuild and refit from the saved catalog rows. Omit `--full`
for counts and the 23-date check. Data are under
`measurements/chromatic-next`.

## Using catalog motion over fractions of a day

The NSC DR2 object table sometimes groups several detections of
a moving body and stores the inferred proper motion. I converted
both components from milliarcsec per year to arcsec per hour,
projected the observatory velocity onto the sky and tested a grid
of bound solutions. This works with observations in a single band.
A short baseline gives weak distance constraints. I used individual
exposure times and positions for gravitational fits.

A 1.38 degree radius query near RA 150.0104, Dec +5.3178 returned
1,279 entries. I measured 32 groups selected by motion significance,
number of detections and photometric consistency. Pairing the broader
set of compatible rates over up to 52 days produced six links. The
four strongest by weaker endpoint belong to two known bodies.

* Three links connect three nights with 14 measurements consistent
  with the ten published positions of 2026 BP17. Testing the joint
  orbit at 17 more visits on ten dates recovers five measurements
  in June 2019, 116 days from the mean of the seed. Individual
  offsets before refitting are 0.254–0.447 arcsec. The joint fit
  spans 2,624 days. RMS is 0.1315 arcsec and every omitted DECam
  night is predicted within 0.447 arcsec. Estimated H is 6.12.
* Six i-band detections of 2026 EN138 led to a separate search of
  47 exposures on 18 dates. Fifteen further positions in 2019
  predict a 2016 detection within 0.194 arcsec when combined with
  the 12 published positions. The 34-point fit gives 0.124 arcsec
  RMS. Omitting 2019 gives maximum error 3.35 arcsec or less.
  This association relies on a single 2016 detection.
* Fourteen measurements over two nights in 2017 fall within 0.384
  arcsec of the published orbit fit for 2005 GH228. These are
  within its existing observational interval.

Run `python survey_api.py && python decam_angularproof.py` with
the saved data in `measurements/angular-1003`. This replays the
motion selection, pairs, forecast positions for the selected
visits and orbit fits. Live retrieval and ranking use
`decam_angularsmall.py`, `decam_angularprior.py` and
`decam_angularmore.py`. The two weaker pairs require separate
checks. None of the three named objects is a new candidate.

## Why two apparent 140 au orbits fail

Two separate three-season fits in region 1007 give distances
140.56 and 140.74 au, approximate H 1.83 and 1.79 and tail
probabilities 0.738 and 0.669. They share 2014 and 2015 endpoints
and use different short groups on the same night in 2019. Taken
together, the 11 positions that night move 6.31 arcsec in 2.08
hours. Each fit predicts only 2.16 arcsec. The independent MPC
orbit of 2015 HP198 predicts every one within 0.33 arcsec.

In region 1002 I screened 66 two-night links. The 52 retained
exposure-level profiles all match the same known object at both
ends, with four bodies accounting for the set. The three-season
fits are more susceptible to mixing bodies. Of 32 fits there and
41 in region 1007, 36 include a group matching a known body
within 1.5 arcsec on every exposure of that group. Four combine
two different known objects. An unmatched group may still be
a known body with an uncertain ephemeris.

Two 11-day pairs in region 1003 and a 28-day pair in region
1006 admit very bright solutions. Each has at least one measured
width below 6 percent of the exposure seeing. Searches at seven,
six and nine other visits respectively returned zero short-lived
NSC entries in the predicted regions. The queries require
fewer than 35 detections, use a time window of ±0.035 day and
expand the orbit family by 4.2 arcsec. I found no independent
support for these three pairs.

Run `python survey_api.py && python decam_angularstats.py`. This
recomputes the pair and triple searches for the comparisons above
and checks the prior orbits and additional visits with data in
`measurements/angular-pairs`. The known-object matches depend on
the epoch and contents of the MPC Distant catalog.

## Alternative extensions of a nine-position CANFind arc

I recovered nine DECam positions on four nights spanning 31.90
days in 2013, beginning with CANFind track 99232. The best
bound profile has RMS 0.090 arcsec at 46.30 au and estimated H
6.93. I retained 818 states within nine chi-square units of
the minimum to search for later seasons.

Across nine regions I found 4,541 entries to test. Fitting
one entry at a time gave 4,001 successful fits, with 2,130
passing the orbit and residual screens. Four directed predictions
reached another night within one arcsec. I examined those four
and two wider alternatives using individual exposures. Here are
the reasons I would leave the object as a one-season lead.

* The closest 2017–2019 match has RMS 0.120 arcsec over eleven
  positions, but the two later sources have widths only 9 and
  34 percent of the image seeing. Neither this solution nor a
  second 2017–2019 alternative got a time-matched entry at any
  additional exposure in 187 and 188 tests respectively.
* Two 2015–2019 alternatives include a fast object in 2019.
  For one of them, two of the positions are part of a clear
  18-position sequence moving 13.52 ± 0.15 arcsec per hour.
  A separate four-position sequence includes the other false
  match and moves 15.95 ± 0.30 arcsec per hour. A conservative
  speed limit for a bound body beyond 30 au at those times is
  about 6.55 arcsec per hour, allowing the full escape speed.
* The two remaining solutions each had 188 further exposures
  checked. The nearest time-matched entries were 7.18 and 7.35
  arcsec away. The original 2013 arc has no secure attribution
  from these tests and appears too faint intrinsically.

Run `python survey_api.py && python canfind_nine.py` to
reconstruct the profile, use the saved fits, check predictions
and refit the individual associations. Add `--full` to recompute
the 4,001 fits. The archive is `measurements/canfind-99232`.
The search for other exposures uses short-lived catalog objects
and does not establish an image-level nondetection.

## Predicting the 2026 EZ132 arc from 2013–2019 measurements

The June 2013 track has 30 measurements but spans just 3.06
days. Its initial bound profile admits distances from 27 to
97 au and H from 3.28 to 8.87. Matching this track against
the 48 published positions of 2026 EZ132 predicts the April 3
detection c4d.193699.57.218 within 0.950 arcsec. Independently,
the track-only grid comes within 0.741 arcsec of this position.

Adding April to June and the published arc brings eight
intervening positions within 0.727 arcsec of prediction. The
final fit has 39 DECam positions on nine nights and 48 Rubin
positions, spanning 4,788 days. RMS is 0.077 arcsec. The largest
omitted-year error over 2013, 2015, 2017, 2018 and 2019 is
0.362 arcsec. The joint distance at the reference epoch is
40.78 au and approximate median H is 6.98.

Fitting the proposed DECam observations alone from a June-only
initial state predicts all 48 later positions within 1.522
arcsec. This checks the linkage after selection. The Rubin
observations helped choose the associations.

I also tested three different 2014 tracks against 2026 GO22.
Only one gives a small joint residual. Fourteen positions in
2014 and one in 2016 fit with the ten published positions at
0.122 arcsec RMS. This is a weaker identification. The 2016
measurement is 0.889 arcsec from the prediction and omitting
2014 gives maximum error 4.40 arcsec.

Run `python survey_api.py && python decam_angularrecover.py`
to rebuild both associations from `measurements/angular-recover`.
The saved tests cover 45 and 35 forecast visits respectively.
Live grouping and prior identification are in
`decam_angulargraph.py` and `decam_angularcompare.py`.

## Testing 35 apparent three-season orbits on unused nights

In fields 1002, 1005 and 1007, I selected bound fits to three
separate groups of detections with approximate H below 5.8,
perihelion above 15 au and nominal fit probability above 0.01.
The groups are separated by at least 260 days. Fitting all their
individual positions gives 0.090–0.337 arcsec RMS and nominal
distances of 47–141 au. Many alternatives share observations.

The next test was to look for an independent detection. I dropped
seven tests that landed on an input night across midnight UTC.
Of the remaining 636 orbit and night combinations, 551 had an
estimated limiting magnitude at least 0.3 mag fainter than the
median estimated V. The closest separate short-duration NSC entry
at the expected time was 2.24 arcsec away. Even the smallest offset
relative to the predicted major axis uncertainty combined in
quadrature with 0.26 arcsec was 5.80 times that scale. These fits
lack corroboration. Magnitude estimates, catalog grouping, gaps
between detectors and the time cut can all cause missed matches.

Run `python survey_api.py && python decam_angularhold.py` for
the gravitational fits, verification of predictions and search
of archived NSC responses. The live query is in
`decam_angularpredict.py`. The alternate ranking in
`decam_angularbest.py` excludes input nights before querying.

## Two-night fits in two deep fields

I selected 26 pairs of short-duration entries more than five
days apart in fields 1011 and 1012. Each passed the two-night
astrometric screen, allowed H below 5.4 in the coarse distance
profile, and lay more than 20 arcsec from the nearest nominal
catalog orbit at the initial screen. I profiled each pair on
a finer grid of distances and radial velocities. For each pair
I used up to six separate nights within 75 days of the mean
date and a forecast radius below 120 arcsec.

25 pairs had such visits, giving 106 predictions. Of those,
77 had estimated depth at least 0.3 mag fainter than the
median V inferred from the input observations. I compared
separate short-duration NSC entries to the set of predicted
positions for each exposure. The closest was 2.79 arcsec
from the grid, for a pair with a persistent source near one
input position. In all, five tested pairs had a persistent
source within 1.3 arcsec of an endpoint. This is evidence
against promotion of these fits, subject to the finite grid
and catalog incompleteness.

Run `python survey_api.py && python decam_angularoutside.py`.
The archived inputs are in `measurements/angular-pair-tests`.
The planning and catalog queries are in `decam_angularsurvey.py`.

## Seventy proposed additional positions of two known objects

Two multi-night groups from 2014 lead to new measurements on
ten nights each. Starting with each group plus its published
arc, I tested other DECam exposures. I added positions in the
same season within one arcsecond, refit and tested the remaining
years at the same threshold. For 2026 EL144 this step matters.
The 2019 pair was initially about 7.2 arcsec away, dropping to
0.09 arcsec or less after the 2014 data were extended.

| Body | Proposed DECam positions | Published positions | Joint RMS | Worst omitted-year error |
| --- | ---: | ---: | ---: | ---: |
| 2026 EL144 | 37 | 17 | 0.095″ | 0.221″ |
| 2015 HD195 | 33 | 15 | 0.085″ | 0.161″ |

The combined arcs span 4,813 and 4,787 days. Added positions
come from 2013, 2014, 2016 and 2019. As a consistency check,
I initialized from the 2014 profile, fitted only the proposed
positions and predicted the published ones. The largest errors
were 1.798 and 0.321 arcsec respectively, rounded up. Removing
three flagged EL144 positions increased its maximum to 2.942
arcsec, with a formal major axis uncertainty up to 4.11 arcsec.
The published positions helped select the associations.

Run `python survey_api.py && python decam_angularseasons.py`
to verify the measurements and repeat the fits. Live association
and follow-up use `decam_angularcompare.py` and
`decam_angularmore.py`. The archived data include all queried
positions and the input and published arcs for these two checks.

## Does the May 2013 residual move?

I added the three preceding May 5 exposures, 204183–204185,
to the analysis of 204186. The sequence spans 315 seconds.
The predicted displacement is 0.180 arcsec west and 0.009
arcsec north. I measured 90 common comparison stars, finding a
median first-to-last shift of 0.015 arcsec west and 0.007 north.
I then removed the median frame offsets before fitting the
difference images with independent fluxes and sloping backgrounds.

Holding the predicted rate fixed while allowing a common position
offset improves the weighted residual sum of squares over a
stationary model by 6.01 for the 2019 DECam template and 5.87
for the Pan-STARRS r stack. Letting the speed vary along the
predicted direction gives 1.65 ± 0.59 and 1.23 ± 0.54 times the
predicted motion. The errors are local formal estimates. Shared
templates and crowded-field subtraction produce correlated noise.

Both reductions use the same four science images. The centroids
differ by 0.185 arcsec, comparable to the expected displacement.
I treated each reduction separately as one possible May position
with 0.20 arcsec uncertainty. The resulting fits give 41.11
and 41.08 au, H near 6.66 and misses of 118.2 and 92.6 arcsec
on the tentative 2014 identification. The motion remains uncertain.

Run `python survey_api.py && python decam_mayfour.py` to repeat
the comparison from the image sections in `measurements/may-motion`,
`may-check` and `may-later`. The cutout extraction code is in
`decam_maycut.py`.

## A precise slow track belonging to a main-belt asteroid

The 22 z detections of NSC 131114_2483 on 2014 February 22
span 74 minutes. Their apparent drift is (−0.916, −0.185)
arcsec per hour with RMS scatter of 0.042 arcsec. Restricting
the fit to bound distant orbits with the transverse rates
optimized at fixed distance and radial speed yields 65.6–74.8 au,
with estimated H from 2.99 to 3.56. This grid is conditional on
the measured motion. It does not measure a distance interval.

SkyBoT reports (299364) 2005 TD83 within 0.125 arcsec. Horizons
at the DECam site and the 22 actual midpoints gives a median
offset of 0.035 arcsec and a maximum of 0.0994 arcsec. This is a
main-belt asteroid moving slowly on the sky. The null result at
three March visits is inconclusive in isolation. Even the nearest
of 819 detections near the predicted paths lies more than
149 arcsec from its search center, suggesting incomplete coverage.

Run `python survey_api.py && python decam_angularstation.py` to
verify the rate, conditional profile and identification with the
saved SkyBoT and Horizons replies. Live prioritization and checks
are in `decam_angularsingle.py`.

## Continuing the search after Wonder R238

The following results continue the same search in this repository.
The last result accepted on Wonder was R238. No previously
uncatalogued object has passed all of the discovery checks.

### 84 proposed additional positions for known objects

I screened candidate identifications by computing directions
from catalog elements at five dates within the reported span
of a one-opposition orbit. I used these synthetic directions
only for ranking. All measurements in the table below are actual
astrometry. The long-arc 2015 HN198 match came from the separate
nominal-position screen. A one-opposition screen alone would
miss that association.

For each match I combined the multi-night seed with published
astrometry, accepted additional same-season positions within
0.40 arcsec, refit, then used the same cutoff in other seasons.
I chose this stricter threshold after inspecting some larger
residuals under the previous one-arcsecond rule.

| Body | Proposed | Published | Joint RMS | Worst omitted W84 year |
| --- | ---: | ---: | ---: | ---: |
| 2026 EW145 | 20 | 14 | 0.075″ | 0.387″ |
| 2026 EL146 | 14 | 14 | 0.080″ | 0.398″ |
| 2026 GR22 | 15 | 23 | 0.081″ | 2.364″ |
| 2015 HN198 | 35 | 18 | 0.122″ | 0.347″ |

The GR22 identification is less constrained. EW145 includes
one flagged measurement. Fitting the 35 proposed positions of
HN198 alone predicts all 18 of its published positions within
0.715 arcsec, conditional on how the observations were selected.

Run `python survey_api.py && python decam_angularmatches.py`
for the real-astrometry fits and held-out checks. The live
one-opposition ranking code is `decam_angularreverse.py`.

### An ambiguous set of three-season fits from a one-day DECam arc

I combined 40 individual DECam positions around NSC DR2
119349_8474 with two from the preceding night. The 42 positions
span 0.991 day. As a control on timing and centroids, 46 positions
from a separate group around 100082_8289 agree with the JPL
prediction for 2007 TC116 to within 0.237 arcsec.

I projected a sample of the allowed bound orbits to earlier
observations. Of 12,655 catalog entries, 9,675 were near enough
for a two-body refinement. 7,048 gave RMS below 0.32 arcsec, with
2,531 directed matches within 12 arcsec on another night. I ranked
pairs separated by over 290 days with an initial miss below 2.7
arcsec using position and brightness, then retrieved the individual
measurements for 55 distinct pairs.

All 55 gravitational fits were bound at 42.73–46.67 au. Only 23
had source widths between 0.52 and 1.58 times the frame seeing.
Sixteen of those also stayed within 0.7 mag of the May median.
Approximate H ranged from 7.13 to 7.51 across the full set.

The nearest of 47 short-duration catalog entries in unused exposure
828210 was 3.10 arcsec from any prediction, or 4.93 arcsec for the
16 passing both checks. Catalog incompleteness and orbit uncertainty
limit this test. No association is established and the brightness
does not substantiate a 400 km diameter.

Run `python survey_api.py && python decam_angularverify.py` to
rebuild the shortlist from archived search inputs, refit the
individual positions and check the unused exposure. The saved
trials also let the fit test run if rounding changes the ranking.

### Four unused nights for a second split track

The group around 117812_12300 supplies 39 positions in one
night. Two additional positions on one night and three on
another give an arc of 3.003 days. The last three have flag 3.
A bound profile of 6,558 states spans 49.07–71.12 au and
approximate H of 5.22–6.85. I sampled 720 states in order of
fit quality to search six date windows in 2014–2016.

Of 8,541 entries, 6,811 entered the two-body refinement, 4,298
passed the RMS cut and 1,347 directed pairs passed the positional
screen. As in the preceding test, I refit the 55 highest ranked
distinct pairs with planetary perturbations. The additional
entries contributed 119 unique measurements across all trials.
All 55 solutions were bound, 51 had extra-position errors under
0.7 arcsec, 20 also passed the width cut and 18 passed all three
checks. The new fits span 49.20–56.45 au and H of 6.19–6.79.

I compared predictions with every single detection in the
retrieved short-duration catalog sample timed to within 8.64 s
of an exposure start on four unused nights. Of 48 such entries
in five exposures, the closest was 9.81 arcsec from any of the
55 predictions. This sparse sample provides no confirmation.
The original three-night track remains unresolved.

Run `python survey_api.py && python decam_angularverify44.py`.
The replay uses the initial field inputs from `angular-stitch`
and the additional observations in `angular-april`.

#### Coverage correction for the 44-position search

The first exposure list was restricted by distance from one nominal
path. None of its 141 pointings came within 2.10 degrees of any
of the 236 sampled solutions with H below 5.8. The preceding
tests therefore say little about the brighter part of the family.

I removed that restriction and projected all 236 solutions onto
the full 236,633 eligible DECam visits more than 125 days from
the reference epoch. All 236 pass within 1.08 degrees of a pointing
center. A looser 1.20 degree cut returns 178 exposures on 17 nights.
These are geometric opportunities. Chip gaps, limiting magnitude
and catalog selection still matter. Run `python decam_brightpaths.py`
after the survey setup for this log comparison. Add `--retrieve`
to request the candidate catalog strips.

### Two five-night arcs from separate catalog entries

I searched DECam sequences with at least 15 good exposures over
1.18 hours or more. The search pairs short groups and individual
detections by position, time, brightness and consistency with
the projected motion of a bound body. It then tests every available
individual position in each selected group. For field 0, centered at
214.65244°, −12.26982°, 13,739 entries yielded six proposed trails.
Reversing the predicted reflex direction yielded ten proposals.
Raw pair counts alone give little evidence of real motion.

Four trails survived tests on the individual positions. I requested
236 additional measurements in 136 groups near the predicted paths.
Two of the trials could be extended to five nights, each covering
about 36 days in April and May 2019.

| Trial | Positions | Distance | Approx. H | RMS | Largest miss with a night omitted |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 63 | 45.49 au | 7.42 | 0.158″ | 0.766″ |
| 3 | 35 | 45.10 au | 7.34 | 0.142″ | 0.386″ |

For every omission I regenerated a bound grid from the remaining
nights, then fit the state under planetary perturbations without
imposing an energy constraint. Both full fits are bound. Trial 2
became unbound when I omitted its last night, illustrating how
little this arc constrains radial velocity. Night omissions test
internal consistency conditional on selection. They do not provide
independent discovery evidence. Both tracks remain single-season
and neither supports a 400 km diameter.

Run `python survey_api.py && python decam_fragmentreplay.py` to
rebuild both arcs and repeat the omitted-night tests from the
archived catalog and individual measurements, including the
positions in `measurements/fragment-stare/arc-2.csv` and
`arc-3.csv`. The live search starts in `decam_fragments.py`,
followed by `decam_fragmentlink.py`, `decam_fragmentfollow.py`,
`decam_fragmentextend.py` and `decam_fragmentomit.py`.

### Three unusually slow four-position tracks

In the long-stare search I checked three groups where an
unconstrained angular motion missed the range of bound velocities.
For each sampled distance and line-of-sight speed I projected the
transverse velocity onto the allowed disk when needed, adjusted
the position at the mean emission time and iterated with light
time and two-body acceleration. All three minima land on the speed
limit with eccentricity about 0.99996. Distances in this table
describe the constrained fits and are unreliable as estimates of
a physical object's distance.

| Field and group | Hours | Grid distance | RMS | Other positions within ±9 h | Nearest miss |
| --- | ---: | ---: | ---: | ---: | ---: |
| 11 / 2 | 7.87 | 144 au | 0.351″ | 51 | 0.713″ |
| 9 / 33 | 3.70 | 223 au | 0.278″ | 137 | 1.084″ |
| 9 / 36 | 2.66 | 248 au | 0.329″ | 114 | 0.689″ |

The final column compares additional detections in the nearby
catalog groups with the linear motion fit. The 302 positions
all missed by over 0.6 arcsec. In 11 / 2 the middle two positions
also fell within 0.53 arcsec of detections of 150140_84945 on a
different night. One position of 9 / 36 has an invalid negative
width. I excluded all three groups. This does not measure survey
completeness.

Run `python survey_api.py && python decam_slowreplay.py` to
check the neighborhood and speed fits from the raw positions.

### Third-night predictions for the brighter 44-position solutions

I queried the bright-orbit strips in ten windows covering the
17 nights from the revised footprint search. Of 27,077 unique
NSC DR2 entries, 17,915 passed the timing and magnitude filters.
The coarse orbit screen selected 10,312 for refinement, 6,031
passed the 0.32 arcsec RMS cut and 2,833 directed pairs lay within
12 arcsec on a different night.

Two tests used these data.

* For the first three query windows I froze 22 pairs and retrieved
  56 individual measurements. All 22 fits were bound, but only three
  passed the position, source-width and brightness cuts. No
  prediction came within 11.72 arcsec of a timed singleton on the
  four unused nights in 2019. In the older catalog strips, excluding
  each orbit's fitted nights, the closest entry was 3.64 arcsec away
  and the closest for those three fits was 12.64 arcsec away.
* From all ten windows I chose distinct pairs separated by more
  than 173 days with a miss below 10 arcsec. Of 996 such pairs,
  321 passed a second two-body fit and photometric screen. I tested
  each on the remaining nights. Sixty directed predictions came
  within 9 arcsec and only one within 1 arcsec. The third positions
  were selected after searching the sample, so these are checks on
  the proposed associations and have no assigned detection significance.

I retrieved 58 individual measurements for the 18 predictions
within 4.5 arcsec. None had both a training error below 0.8 arcsec
at every added point and a maximum third-group prediction error
below 1 arcsec under the gravitational model. The closest prediction
in the catalog search, 0.827 arcsec, came from an association that
requires motion of 2.34 arcsec per hour in the 2014 exposures.
The five positions of 116791_9104 show only 0.054 arcsec per hour
with a formal component uncertainty of 0.098. That association fails
even before considering the third night.

Run `python survey_api.py && python decam_brightreplay.py` to
regenerate both shortlists and test the individual positions.
The 44-position arc remains unresolved. Catalog filters, missing
detections and incomplete sky coverage limit these negative results.

### Three 2014 motions predict positions across a decade

A search for new distant bodies recovered three motions in the same
DECam pointing in April 2014. Each is consistent with a short published
2026 orbit. The proposed associations add 64 DECam positions to those
reported earlier here. All 78 archival positions have distinct
measurement identifiers. Fourteen for 2026 EL146 were in the earlier
report. None of these three objects qualifies as a new discovery.

| Designation | Archival years | DECam positions / nights | Published positions | Joint RMS | Largest season omission error | Largest 2026 prediction error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 2026 GY26 | 2013–16 | 27 / 10 | 17 | 0.106″ | 0.211″ | 0.814″ |
| 2026 GU23 | 2013–15, 2019 | 17 / 8 | 15 | 0.105″ | 0.202″ | 0.369″ |
| 2026 EL146 | 2013–16, 2019 | 34 / 16 | 14 | 0.119″ | 0.305″ | 0.656″ |

The 2026 measurements alone predict the first two 2014 nights poorly.
Maximum offsets for the three bodies in table order are 815, 63 and
254 arcsec. Formal major-axis uncertainties reach 1,219, 258 and
913 arcsec. I used a gravitational fit to the published measurements
and the 2014 pair of nights to search other dates. The initial 0.40″
radial cut missed a coherent set of 2013 positions for GY26. After
inspecting these offsets I allowed 2013 entries within the larger of
1.15″ or one formal major-axis uncertainty. Refitting with those
provisional entries predicted five 2015–16 GY26 positions within
0.192″ and both 2019 GU23 positions within 0.066″. I kept individual
follow-up positions within 0.45″ at this stage. Selection was exploratory.

For the omission column I excluded each archival calendar year in turn
and refit, initialized with the joint solution. For the last column I
initialized from an admissible grid on the 2014 seed and fit only the
archival positions. The 2026 records and catalog state are absent from
that numerical fit, although the earlier selection used them. Maximum
formal major-axis uncertainties for those predictions are 3.16″,
1.16″ and 1.29″. Removing one flag-1 GY26 measurement increases its
maximum error to 1.13″. All other retained measurements have zero
flags. Independently, the earlier EL146 fit predicted the eight
April 2014 seed measurements within 0.282″.

Run `python survey_api.py && python decam_angular2014.py` with
`measurements/angular-2014` and the earlier
`measurements/angular-matches/2026-EL146` and associated visit table.
The replay reconstructs the seed associations, checks exposure times
and measurement identities, and repeats the predictions. Live inputs
come from NSC DR2 and the MPC observations via
`decam_angularcompare.py` and `decam_angularmore.py`, using field
1048 groups 1, 2 and 0 respectively. No measurements were submitted.

### When a 44.7-day arc predicts the wrong sky

In field 1053, five low-residual links between two nights in 2017
reuse just two first-night sources. All five fail to establish
a third night. For each link I refit the individual DECam measurements,
sampled the bound solutions within nine chi-square units of the
minimum and searched the NSC DR2 object table on nine additional
nights within 75 days of the mean date. Distances below are ranges
on this grid. The last column gives the nearest time-compatible
catalog centroid to any sampled prediction.

| Link | Positions | Grid RMS | Distance (au) | Other visits | Closest |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 13 | 0.164″ | 152–189 | 18 | 25.34″ |
| 1 | 6 | 0.142″ | 144–180 | 18 | 6.85″ |
| 2 | 8 | 0.160″ | 65–87 | 17 | 1.05″ |
| 3 | 7 | 0.135″ | 83–111 | 17 | 27.52″ |
| 4 | 5 | 0.170″ | 66–88 | 16 | 10.71″ |

The NSC query selects entries with fewer than 48 detections spanning
less than 0.38 days. Centroids can hide motion, and geometric coverage
does not establish sensitivity or even that a source fell on a chip.
The stronger evidence comes from testing for light at fixed locations.
Seven of eight distinct endpoints, including those of a sixth poorer
fit used for comparison, have [Legacy Surveys DR10 South](https://datalab.noirlab.edu/data/legacy-surveys)
source models within 0.20″. The remaining offset is 0.72″.
I used the [Tractor catalog fields](https://www.legacysurvey.org/dr10/files/)
for morphology and band significance. The surveys share images, so
these coincidences alone cannot establish persistence.

Of four requested image sets, three returned usable individual
exposures. At each endpoint I measured a point-source amplitude and
compared it with identical measurements at nearby sky offsets. After
excluding **both** discovery nights, I took medians within nights,
then across nights. Controls had to be measurable on every night.

| Fixed NSC position | Links | Images / nights | Median S/N | Controls as high | Minimum predicted displacement |
| --- | --- | ---: | ---: | ---: | ---: |
| 154630_16172 | 0 | 22 / 9 | 2.19 | 8 / 244 | 221″ |
| 154120_15332 | 2, 3, 4 | 10 / 5 | 4.53 | 0 / 244 | 308″ |
| 154119_15285 | 3 | 13 / 8 | 1.36 | 0 / 91 | 319″ |

For 154120_15332, five exposures have S/N above five, including
detections 990 days before and 85 days after the original night.
The controls are spatially correlated. Their ranks are diagnostic
and have no calibrated false-positive probability. Persistent light
can also coincide with a moving source. Link 1 has only the catalog
and prediction checks. I retain none as a dwarf-planet candidate.

Run `python survey_api.py && python decam_pairreplay.py` from this
directory. The replay uses `measurements/angular-pairs/1053`, including
the per-exposure scores at every control location. The live search
and image extraction are in `decam_pairwindows.py`,
`decam_pairfollow.py`, `decam_pairtractor.py`, `decam_pairpixels.py`
and `decam_pairstack.py`.

### A background check on 152 apparent three-season orbits

I screened 152 fits in 18 fields from the angular-motion search. Each
joined three groups separated by at least 180 days, with 6–14 measured
positions per fit. The selection in `decam_angularbest.choose` requires
no direct catalog match, orbital fit p above 0.01, eccentricity below
one, perihelion above 15 au, approximate H below 5.8 and V spread
under 1.05 mag. I also required the measured widths to pass the
`canfind_validate.rate` check. These fits share data.

Of 309 distinct group centers, 258 have a nearest
[DR10 South Tractor](https://www.legacysurvey.org/dr10/files/) source
within 0.7″ with flux times square root of inverse variance above five
in at least two of g, r, i and z. Of these, 204 have an extended model.
The number of coincident centers per fit was three for 95 fits, two
for 38, one for 16 and zero for three. This is a prioritization test.
Shared DECam images, blends and incompleteness preclude identifying
every coincidence as an unrelated source.

For the remaining three I recalculated the gravitational predictions
from the individual positions. I queried the NSC DR2 measurement
table at a selected exposure on each additional night, using a
radius of 5″ plus four formal major-axis uncertainties. For the
last column I divided each offset by the quadrature sum of the
predicted major-axis uncertainty and 0.20″, then took the minimum.

| Field / trial | Positions | RMS | Range (au) | Other nights | Entries | Closest | Minimum ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1011 / 42 | 6 | 0.260″ | 93.4 | 23 | 7 | 1.87″ | 8.01 |
| 1011 / 81 | 6 | 0.264″ | 88.5 | 23 | 6 | 3.37″ | 5.41 |
| 1040 / 3 | 9 | 0.213″ | 82.2 | 8 | 1 | 3.22″ | 11.72 |

The two field 1011 fits share their final two groups, each just two
positions with nonzero flags. Neither gained a supporting detection.
These catalog checks cannot rule out a faint source on the images.
Field 1040 gave a stronger rejection. Four of its 2014 positions lie
on a 30-exposure track spanning 1.39 hours. The measured east and north
rates are −7.24 and +2.49 arcsec per hour. A straight line fits at
0.137″ RMS. Even allowing a best-fit speed on the escape-speed
boundary, a bound 29–1,100 au grid gives 1.426″ RMS and a maximum
error of 2.37″.

Run `python survey_api.py && python decam_modelreplay.py` with
`measurements/angular-models`. This repeats all 309 counterpart
checks, the three orbital fits, 54 predictions and the 30-exposure
speed test. Live queries are in `decam_angularmodels.py` and
`decam_modeltests.py`. The original fitted nights are excluded from
each prediction list. No discovery is claimed.

### Two competing names for a 2014 track and three 2017 tracks

A search of dense DECam sequences recovered **25 possible archival
positions of 2026 DV69**. Nine positions from the first night alone
can also be combined with 2026 EJ129. I used the published observations
for each designation and those same nine positions to predict the
following night. An initial search around the DV69 forecast found six
matching positions. A wider search from the first night alone returned
17 individual measurements on the second night, including those six.

Sixteen lie within 0.332″ of the DV69 prediction. The seventeenth
misses by 22.91″. The closest EJ129 prediction for any of those 16
misses by 8.12″. All 16 have zero flags. Three fail the test requiring
widths between 0.48 and 1.85 times the image seeing, including one
negative catalog width. The fits below show the effect of removing
all three. RMS values include the nine original measurements and each
designation's published arc.

| Second-night data | 2026 DV69, 15 published | 2026 EJ129, 20 published |
| --- | ---: | ---: |
| None | 0.102″ | 0.208″ |
| Initial six | 0.122″ | 0.742″ |
| All 16 matches | 0.134″ | 0.667″ |
| 13 passing the width test | 0.137″ | 0.687″ |

This favors DV69. Its 2026 positions alone miss the first night by up
to 84″ with a formal uncertainty near 2,000″. The second-night
measurements were selected using the DV69 prediction, so the
comparison is conditional on that selection. Five entries returned
at other forecast dates failed a two-dimensional residual check.

In field 13, three disjoint tracks contain **118 distinct NSC DR2
measurements** across four nights each in March and April 2017.

* The 47-position track fits ten published observations of 2026 FT37
  at 0.127″ joint RMS over 3,373 days. Omitting each 2017 night
  in turn gives a worst prediction error of 0.282″. The 2026-only
  forecast misses by up to 380″ with a 453″ major-axis uncertainty.
* Combining 39 positions with three 2015 observations filed under
  S040973 predicts 15 published positions of 2016 FB59 within
  11.55″, with an 8.12″ maximum major-axis uncertainty. The joint
  57-position RMS is 0.279″. Attribution is tentative. Fitting just
  2015 and 2016 misses 2017 by up to 312″ with a 325″ uncertainty.
* The remaining 32 positions plus the 2015 triplet S041015 give
  0.160″ RMS at 39.9 au. At median estimated V of 23.86 this
  gives H near 7.9. The object search at 30 other exposures on nine
  nights returned 19 measurements. The nearest, 26.1″ away, misses
  by 10.0″ across the narrow direction of the prediction, whose scale
  including measurement error is 0.32″. None is within four combined
  uncertainty units. This leaves two possible seasons for a faint body.

Run `python survey_api.py && python decam_fastreplay.py` with
`measurements/fast-arcs`. The replay starts with individual catalog
records, exposure start times, the two MPC isolated-observation
triplets, and published astrometry and starting states for the named
objects. The live searches use `decam_longstay.py`,
`decam_longextend.py`, `decam_angularreverse.py`,
`decam_angularmore.py`, `decam_fragmentseasons.py`,
`decam_fragmentthird.py` and `decam_fragmentcov.py`. No observations
were submitted.

### Testing a possible retrograde orbit against unused dates

Three June 2013 nights in field 1074 have 19 DECam detections. A
two-position track from Kitt Peak in 2001 (MPC isolated observations
MB39020) appeared consistent. Fitting those 21 positions gave 0.127″
RMS, inclination 98.3°, distance 62.94 au and perihelion 55.47 au.
I reject this linkage after two tests.

**A fourth June night.** I searched 29 DECam exposures, recovering
six catalog entries in five images. Two g-band detections of
149201_19430 fit the June motion. The original Kitt Peak solution
misses them by 1.88″ and 1.81″, about six combined uncertainty units
each. Adding them raises the common fit's chi-square from 18.48 to
98.74. A separate bound grid on the 21 June measurements alone gives
0.095″ RMS and 44.1–51.6 au within nine chi-square units of its
minimum. The corresponding approximate H is 6.69–7.38. A five-day
arc gives little information on radial velocity.

**Three nights in 2017.** I kept the fourth June night out of the
fit. The predicted major-axis uncertainties in 2017 reach 97″.
Of 2,243 individual measurements in four search cones, 85 were
within four units using the full two-axis prediction covariance
plus catalog errors and a 0.20″ floor. I refit with each measurement
separately and searched for a different object ID on another night.
The same two entries qualified in both directions. Their estimated
V magnitudes, 20.97 and 20.65, are much brighter than the 23.83
median of the original June positions. The joint model misses the
two withheld June measurements by 2.34″ and 2.26″.

NSC DR2 source 155345_4547 accounts for one of the two 2017 entries.
Its five independent exposures span 112.8 days with maximum pairwise
separation 0.10″. At one of those exposures the proposed orbit puts
the moving object 3,848″ away. A positional overlap with a real
moving object is still possible, but these data provide no persuasive
third season. The other 2017 detection is flagged.

Run `python survey_api.py && python decam_kittreplay.py` with
`measurements/kitt-link` to repeat both tests, including all 85
refits. The search uses `decam_fragmentprior.py`, `decam_longthird.py`
and `decam_kitt.py`. The replay starts from the stored hypothesis
and uses the actual midpoint of each individual exposure.

### Five slow main-belt objects in SkyMapper

The [SkyMapper DR4](https://skymapper.anu.edu.au/table-browser-standalone/dr4/)
master table combines exposures. To recover short arcs, I took
the first 224 entries in a ranking by detection count, flags, image
width and stellar appearance. These were drawn from 25,756 short-lived
entries in 86 fields. I joined the individual measurements to image
start times, using the exposure midpoints at Siding Spring (Q55).

Of 2,046 individual rows, 1,860 passed the measurement cuts. Fifty
time series span 15 minutes to 11 hours. Of these, 48 pass the
motion and consistency cuts. Five have a velocity within 2.6
estimated errors of a bound orbit between 28 and 880 au. Four
would pass with the velocity reversed. The cuts also recover a
three-position series of Neptune's moon Nereid over 53 minutes.

I looked for known objects with [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)
and compared every retained position against the corresponding
[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) prediction.
The following residuals are angular separations in arcseconds.

| Minor planet | SkyMapper ID | Positions | Median | Largest |
|---|---|---:|---:|---:|
| 11195 Woomera | 2008844207 | 12 | 0.134 | 0.310 |
| 4785 Petrov | 2008867087 | 17 | 0.093 | 0.181 |
| 99476 (2002 CU133) | 2013992367 | 11 | 0.184 | 0.416 |
| 3513 Quqinyue | 2013999151 | 13 | 0.061 | 0.133 |
| 139796 (2001 RN8) | 2014181259 | 15 | 0.213 | 0.392 |

All five have convincing foreground identifications. Petrov would
have admitted a nominal distance of 68–117 au in this velocity
test alone. The selection favors well sampled objects, so the
foreground fraction here need not hold across the survey.

Run `python survey_api.py && python sky_driftreplay.py` to repeat
the test from [the measurements and ephemerides](measurements/sky-drift).
The query and fitting code is in `sky_drift.py` and `sky_driftfit.py`.
The live counterpart checks are in `sky_driftprior.py` and
`sky_drifthorizons.py`. Running `sky_driftreplay.run(live=True)`
also requests the numbered ephemerides again.

### A false six-year link between SkyMapper and ZTF

In 77 regions I combined [SkyMapper DR4](https://skymapper.anu.edu.au/table-browser-standalone/dr4/)
positions at Q55 with groups of positive or undetermined
[ZTF alerts from ALeRCE](https://alerce.online/) at I41. The initial
search required two pairs of dates in two seasons, with both surveys
represented. Each observation uses the corresponding observatory.
The 102,517,572 initial pair tests led to 236 preliminary orbit
hypotheses and 146 refined two-season fits. Many share observations.
The gravitational fits started from 290 distinct SkyMapper sources
and just 25 ZTF groups.

* Of 664,677 comparisons to unused positions, one was within 2.5″.
  The eight 11″ component shifts gave seven matches combined. The
  central match belonged to field 50, row 5. Replacing its nightly
  averages with the individual ZTF detections raised the fit RMS
  from 0.238″ to 0.725″.
* I made that replacement across all 146 fits using 53 distinct
  individual alerts. Only field 3 passed the bound orbit, perihelion
  above 10 au, RMS below 0.36″ and maximum below 0.8″ cuts. Using
  both original SkyMapper midpoints gives a seven-position fit with
  RMS 0.215″, distance 39.92 au and approximate H of 3.58.
* All five 2023 detections match (25652) Maddieball within 0.37″.
  The two SkyMapper observations in January and April 2017 lie
  0.630″ and 0.058″ from (15849) Billharper and (449588) 2014 JD39,
  respectively. These are [Horizons](https://ssd.jpl.nasa.gov/horizons/)
  predictions checked after [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)
  field searches. The Billharper identification rests on one noisier
  measurement.
* I ranked independent [ZTF images at IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html)
  by depth, seeing, band and prediction uncertainty. The largest
  response at the predicted center in eight r-band images on
  separate nights was 0.94 times the local noise. The two best
  ranked images give 0.21 and 0.28. Prediction uncertainty matters
  on the more distant nights. Together with the foreground matches
  these checks rule out the proposed association.

The [replay files](measurements/mixed-south) include the seeds,
coordinates, state estimates, alert measurements, field counts,
ephemerides and eight original compressed cutouts. Run
`python survey_api.py`, `python sky_jointverify.py` and
`python sky_jointreplay.py`. The last two work offline after the
basic inputs are in place. They repeat the individual-alert fits
and image checks. The initial field search uses `sky_joint.py`
and `sky_jointtest.py` with locally cached survey samples. The
live image selection is in `sky_jointpixels.py`. The search counts
include overlapping trials and are specific to the cached sky coverage.

### A faster possible track in the August 2019 DEEP images

A DECam source in [the DEEP B1 footprint](https://iopscience.iop.org/article/10.3847/1538-3881/ad1528)
has 11 NOIRLab Source Catalog positions on August 30 over 40 minutes.
They suggest motion of (−1.70, −0.46) arcseconds per hour in the
east and north directions. A possible association with two September
positions suggested about 75 au. Its August 28 and 29 predictions
gave mean image responses of +0.13 and −0.27 times the local noise.

I used eight other August 30 images to search for a different motion
independently of that September pair. A faster path near (−2.43, −1.05)
crosses peaks in all eight. Five images on the preceding nights were
used to refine this choice. A separate, brighter alternative near
(−2.58, −1.30) runs close to two sources in the DR10 South models.
The images helped select the velocity, so these tests are exploratory.

I kept seven possible distances on the faster track and checked
five additional [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/)
images acquired for this analysis after the predictions were fixed.
The statistic is the mean of clipped, individually standardized
responses. The control paths have the same offsets across exposures
and use the same maximization over trial distances.

| August test | Exposures | Best mean | Shifted paths as high out of 404 |
|---|---:|---:|---:|
| August 28 | 891177–891179 | 3.16 | 12 |
| August 29 | 891452 and 891561 | 3.25 | 1 |
| Both nights | 5 | 3.17 | 11 |

The late August 29 image alone gives only about one noise unit.
The translated paths sample real background sources and the tests
share observations. These ranks do not give a discovery probability.
An exploratory fit using the 11 original positions and seven approximate
centroids from the image groups gives 0.195″ RMS. The profile within
nine units of minimum chi-square still spans 43–65 au. This is just
one season, with neither the distance nor the diameter established.

Run `python survey_api.py && python decam_endpointreplay.py`.
The [August packet](measurements/august-2019) includes 18 losslessly
compressed cutouts, their archive identifiers, image geometry,
catalog positions and the seven trial forecasts. The replay checks
hashes and FITS checksums, repeats the refined grid, measures the
offset paths and estimates the distance range. It begins with the
chosen velocity neighborhood. The original archive reader is
`decam_endpointpixels.py`. It checks the compressed detector extension
on these frames. It reads only the beginning of the mosaic and
cannot verify the whole mosaic checksum. Files for subsequent
September tests are separate from this August replay.

### Three seasons using SkyMapper and ZTF

I searched the 77 overlapping regions from the earlier two-survey
experiment with a new time pattern. One end of a four-night arc must
have two visits 0.69 to 71 days apart. The other two nights must come
from separate observing seasons. I required both [SkyMapper DR4](https://skymapper.anu.edu.au/data-release/)
and [ZTF alerts via ALeRCE](https://science.alerce.online/services/accessing-data-tap/)
in every proposed arc. The optical magnitudes of the southern entries
must span less than 1.35 mag. ZTF nightly positions enter without
photometric constraints until the individual alerts are restored.

Across 177,412 field memberships the search returned 11,802 preliminary
combinations and 7,286 refined states. Of these, 5,929 came from field
50 alone. The gravitational fits yielded 36,935,907 comparisons with
visits more than half a day from any fitted time. I measured separation
from each prediction and eight offsets on an 11 arcsecond grid. The
unshifted positions have a large excess inside 2.5 arcseconds.

| Group | Within 2.5″ | Interpretation |
|---|---:|---|
| Field 0 | 44 | All 42 initial links include ZTF positions consistent with Eris. |
| Field 42 | 439 | 437 of these predictions pick up Nereid in ZTF. |
| Field 50 | 29 | Two proposed sets of five nights survive the first check on individual measurements. |
| Other regions | 0 | No unshifted match at this radius. |
| Eight control positions, all fields | 43, 72, 22, 23, 24, 20, 23, 17 | The underlying visits recur across different trials. |

The Eris matches explain the ZTF side of the arcs. They do not establish
the southern identifications. For Nereid I compared all 42 distinct
detections from 19 groups with [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
at Palomar. Median separation over 27 days was 0.180″ and maximum
separation was 0.558″. This is an example of how a genuine moving
source on a short arc generates many incorrect links across years.

I retained individual alert associations with the pair of keys
`(oid, candid)`. There are 3,183 associations for 3,140 distinct
detections. One of 1,408 seed groups had no individual measurements
in the cache. Of 1,861 preliminary fits passing the distance, residual
and prior filters, ten reuse an exposure and one lacks data. Restoring
the individual positions, checking displacement and brightness and
requiring positive flux left 410 fits to repeat under gravity. Of
these, 131 have perihelion above 10 au, eccentricity below one, RMS
below 0.34″ and maximum error below 0.73″. Only two retain an
unshifted extra visit. One includes Nereid. The other is the first
of the two field 50 sets below.

In field 50 I restored six SkyMapper exposure midpoints and the
individual ZTF measurements for all three preliminary links with an
additional visit. Two of the links use the same five nights. Each
set has seven positions and eight nominal degrees of freedom.

| Trial | Nominal distance (au) | RMS | Chi-square | ZTF misses on leaving out each ZTF night |
|---|---:|---:|---:|---|
| 3780 | 56.17 | 0.559″ | 50.42 | 24.6″ and 49.4″ |
| 5111 and 5115 | 88.36 | 0.650″ | 71.00 | 13.4″ and 33.6″ |

The fits fail on the available exposure astrometry. The leave-one-night-out
distances are descriptive because some extrapolations have large
formal uncertainties. In a separate field, all six ZTF measurements
used across 28 links agree with (16882) 1998 BO13 to within 0.227″.
Other four-night fits without a fifth night remain unconfirmed.
No new dwarf planet follows from the apparent excess.

The [measurement packet](measurements/three-season-mixed) includes all
7,286 gravitational states, the nightly inputs, individual ZTF
associations, control matches, the six southern measurements and a
subset of the independent ephemeris checks. Run the following from
this directory to rebuild the summaries and repeat all 410 refits.

```sh
python survey_api.py
python sky_edgereplay.py --full
```

With the earlier SkyMapper and ZTF survey caches, run
`python sky_jointedges.py`, then
`python -c "from sky_jointedges import folder; from sky_jointtest import run; run(folder)"`,
`python sky_edgeaudit.py`, `python sky_edgeextra.py` and
`python sky_edgefive.py`. The catalog and ephemeris lookups for
selected controls are in `sky_edgeprior.py`. Subsequent independent
identification checks can change the remaining four-night count.

### Nine predictions in SkyMapper data from DECam-based motion fits

I took 76,875 bound three-visit states from the earlier mixed motion
search, each including a DECam pair, with nominal V below 23.05 and H
below 6.7. I propagated them to [SkyMapper DR4](https://skymapper.anu.edu.au/data-release/)
times in 80 fields. States can cross several fields. Of 13,372,908
checks inside the search footprint, nine unshifted associations pass
the 2.2″ radius and 1.25 mag difference cuts. The same tests on eight
nearby shifted paths yield 15, 14, 9, 13, 8, 6, 7 and 3 associations.
The search shows no excess in these data.

I obtained all 11 SkyMapper exposures of the nine sources. I tested
each association separately with gravitational fits to the original
measurements and the new positions. Three single-exposure sources fail
the usual photometric error cut of 0.32 mag. I retained them for a
sensitivity check with increased astrometric errors. Even the best of
the nine joint fits has a nominal chi-square tail probability of 0.0069
under the working uncertainty model.

The closest match illustrates the problem. In trial 74087 a prediction
made from three nights lands only 0.477″ from a fourth visit. However,
[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) explains every
original position with three separate asteroids. The fourth visit is
unidentified here.

| Epoch | Station | Body | Larger of two residuals |
|---|---|---|---:|
| 2013 | W84 | (16882) 1998 BO13 | 0.035″ |
| 2020 | I41 | (128189) 2003 SR6 | 0.091″ |
| 2023 | I41 | (230173) 2001 RC27 | 0.295″ |

[Replay data](measurements/southern-forecast) include the measurement
inputs, field and control counts, reported positions and comparison
ephemerides. Run `python survey_api.py && python sky_decverify.py`.
The regeneration scripts are `sky_decforecast.py`,
`sky_deccombine.py` and `sky_decprior.py`. They use the mixed search
and SkyMapper caches, and query [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)
and Horizons for prior identifications. To repeat the export, run
`python -c "from sky_decverify import export; export()"`.

### Why the 67 au path fails, and an audit of all 131 mixed shortlists

In a new cross-match I used the 108 cached DECam fields and the
86 available SkyMapper samples. I searched for sets of four nights
over three observing seasons with both instruments represented,
allowing the pair of nearby dates in the first, middle or last
season. The search uses the measured brightness of all four inputs.
I first processed the smaller lists after cuts on image quality and
source shape. Wider searches are still in progress.

In DECam field 16 the edge search produced a striking example. Three
positions from DECam and one from SkyMapper predicted the missing
March 2017 visit within 0.306″. With the SkyMapper exposure midpoint
restored, all five measurements over three seasons fit at 0.130″
RMS, with chi-square 4.99 for four degrees of freedom. At face value
the distance is 67.47 au, perihelion 38.25 au and nominal H is 2.72.
There are warning signs. The estimated V values span 1.60 mag.
Omitting the southern 2020 exposure gives a prediction error of 6.68″
with a formal major-axis uncertainty of 8.88″.

A search through the unnumbered asteroids identifies the April 2017
measurement `110621_16248` with **2019 SP191**, an asteroid with
semimajor axis 3.066 au. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
places it 0.079″ from the observed position. This compromises one of
the four inputs to the prediction. I reject this five-night orbit as
evidence for a distant body.

The same procedure resolves a limitation of the previous SkyMapper
and ZTF search. **All 131 selected links include at least one visit
within one arcsecond of a known asteroid.** For a ZTF visit to count,
at least two distinct detections had to agree with the same body and
every available detection assigned to that visit had to pass. A single
southern position is a weaker check. Superpositions remain possible.

| Number of visits with a match in each four-night fit | Fits |
|---:|---:|
| 0 | 0 |
| 1 | 48 |
| 2 | 59 |
| 3 | 15 |
| 4 | 9 |

At 0.5″ the corresponding test still finds a match in 129 of the
131 links. Several fits share the same detections. There is no basis
for multiplying individual match probabilities across those fits.

I started with the [JPL Small-Body Element Tables](https://ssd.jpl.nasa.gov/sb/elem_tables.html).
I used elliptic asteroid states with epoch MJD 61200 TDB, perihelion
above 1.53 au and semimajor axis below 15 au. This gives 888,860
numbered and 568,314 unnumbered bodies. It deliberately leaves out
many possible contaminants. The downloaded gzip SHA-256 digests
were `bf5e2a9d8664fa2f6bd89c859fbbc43b9355cd3ee6680c53ae0d7793a808a0fa`
and `cf78b1015df238643f5f01cf291a3d98bd75b87e7a67cbb766a3e726fe4a06b0`
respectively.

A fourth-order symplectic composition propagates batches in the
solar system barycentric frame. The force evaluations use the Sun,
the planets with the Earth-Moon barycenter, and Pluto from DE440s.
I used a four-day step for the first pass, an angular prefilter,
cubic Hermite interpolation between steps and iterated light time
at each observatory. The second pass at 1.2 days finds 3,240 of
9,387 input positions within 1.5″ of a catalog body. These are
selected positions from several searches and include both individual
and averaged astrometry. A miss has no special significance.
I checked the 175 selected comparisons in the replay by independent
adaptive integration. The largest change in separation was 0.028″
or less. Both methods start from the same rounded element tables.

The [compact packet](measurements/local-foreground) has the relevant
elements, all comparison targets, the selected measurements and the
five-night tests. Run `python survey_api.py && python south_replay.py --full`
with a C++17 compiler. This repeats the matching calculations on the
selected bodies and checks every leave-one-out prediction. To repeat
the much larger foreground search with the current JPL files and
a clean output directory, use the following commands.

```sh
python south_elements.py
python - <<'PY'
from south_priorbatch import base, batch
import shutil
base.mkdir(exist_ok=True)
shutil.copyfile('measurements/local-foreground/all-targets.csv.gz', base/'targets.csv.gz')
for name in ['NUMBR','UNNUM']:
    batch(base,name)
PY
python south_matches.py
```

The DECam and SkyMapper search itself uses `south_crossfields.py`,
`south_crosssearch.py` with `run()` and `run(middle=True)`, then
`south_crossreview.py`. These require the original survey caches.
The specific five-night fit and additional lookup are in `south_case.py`.

### September images support the faster August track

I followed the August DECam source into September using 14 new
[NOIRLab archive](https://astroarchive.noirlab.edu/) cutouts. The
initial seven forecasts missed the signal. I searched the broader
August family of 605 states with common displacements up to 4″
on a 0.25″ grid. The strongest maxima in the first night were next
to persistent [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/)
sources. Four exposures on September 28 and one on September 29
also supported a fainter moving peak. These five frames entered
the selection. The selected starting point is trial 45 with east
and north offsets +1.50″ and +1.25″.

After centroiding these two groups and combining them with the
August data, I fixed the predicted coordinates for nine further
images. Seven of those nine share the September 28 observing
sequence. One falls on September 29 and the other on September
27. All nine give positive matched-filter responses, with a clipped
mean of 3.33 in units of local scatter. Eight of 404 translated
paths score at least as high. Correlated background sources and
the exploratory path selection preclude a calibrated significance.

There is a second test within September 28. Across 1.077 hours,
the forecast moves 2.67″ west and 1.10″ south. I scaled that
displacement from −1 to +2 in steps of 0.125 and allowed each
trial to recenter within 1.6″. The best multiplier was +1 for
both the full sequence and the seven reserved exposures.

| September 28 sample | Reversed | Stationary | Forecast motion |
|---|---:|---:|---:|
| All 11 exposures | 1.55 | 2.03 | 3.28 |
| Seven reserved exposures | 1.78 | 1.58 | 3.36 |

The entries are maximum mean filter responses. A gravitational fit
to the original 18 August measurements and four September group
centroids gives 0.209″ RMS at a nominal 45.84 au. The earliest
September image has only a weak response of 2.26 and its centroid
misses by about 0.47″. The bound short-arc grid within nine units
of minimum chi-square spans 43.41 to 51.95 au and H about 7.00
to 7.79. This is still one season.

Using the August brightness as a proxy for V gives H about 7.55
at the best constrained fit. The usual reflected-light calculation
gives 205, 145 and 118 km at geometric albedos 0.04, 0.08 and 0.12
respectively. Reaching 400 km would require albedo near 0.011 at
that H. I have no evidence for such a dark surface. The data support
a moving-source interpretation but establish neither a new
identification nor a dwarf planet candidate.

The [September packet](measurements/september-2019) contains all
14 losslessly compressed cutouts, their hashes and archive
identifiers, the August state family and the forecasts. Run
`python survey_api.py && python decam_endpointproof.py`.
The replay loads only the five selection cutouts until the
predictions have been reproduced. It then opens the nine reserved
frames, compares rates, measures the group centroids and repeats
the orbit fit.

### Two visits in the middle season of a SkyMapper and ZTF link

I changed which season supplies two dates in the three-season
search. The middle pair was allowed to be 0.45 to 71 days apart.
The same three-season test on the 77 available fields gave
7,176 refined gravitational fits. Predictions at 36,699,983
other entries gave 16 matches within 2.5 arcsec. The eight
11-arcsec-grid shifts gave 28, 32, 18, 25, 19, 31, 32 and 22.
The trials reuse measurements, so these are dependent counts.

I replaced ZTF group positions with the individual Palomar alerts.
The first quality screen included 1,777 fits and identified 39
cases with a reused exposure. After checking the motion within each
group, photometric spread and difference sign, 1,004 links went
to a gravitational refit. Of those, 397 passed the established
bound-orbit, perihelion and residual cuts. Only one had a fifth
visit within the search radius.

* For 228 of the 397, [JPL asteroid elements](https://ssd.jpl.nasa.gov/sb/elem_tables.html)
  predict at least one visit to within 1.5 arcsec. I required
  the same asteroid to match every alert of a Palomar group.
  At 1 arcsec the count is 199. The independent adaptive
  integrations change the 105 tested separations by at most
  0.030 arcsec. The partial foreground census cannot certify
  the identity of an unmatched detection.
* The other 169 links use 81 Palomar groups. Of these, 51 lie
  within 0.7 arcsec of a [Legacy Surveys DR10 South](https://datalab.noirlab.edu/data/legacy-surveys)
  model detected at more than five sigma in at least two bands.
  Those groups account for 115 links. Proximity alone does not
  prove an association. None of the 54 other links has a fifth
  visit passing the positional screen.

The three predictions closer than 1 arcsec before the cuts all
reproduce the same five visits in tile 50. For row 2111, fitting
four individually timed SkyMapper exposures and both Palomar
positions gives chi-square 30.27 for six degrees of freedom and
0.429 arcsec RMS. Without the SkyMapper visit on MJD 58068, the
prediction misses it by 0.876 arcsec with a formal major-axis
uncertainty of 0.107 arcsec before measurement noise. The Palomar
group is 0.622 arcsec from a bright four-band point-source model.
I reject this link.

The [middle-season packet](measurements/middle-season) contains
the search counts, states, hits, photometry, individual alerts,
asteroid elements and comparison catalog. Run `python survey_api.py`,
`python sky_middleprior.py --full` and `python sky_middlemodels.py`
to check the numbers and refits. The full option repeats all
1,004 individual-alert fits. The initial search is in
`sky_jointmiddle.py` with the shared geometry in `sky_joint.py`.
The additional asteroid screening uses `south_expandedpriors.py`
and the integration code described above.

### A ten-year identification of 2026 DO69 from three observing seasons

Seven [NOIRLab Source Catalog DR2](https://datalab.noirlab.edu/data/nsc)
positions in DECam field 1111 made a coherent moving track in March
2016. I searched 17 unused exposures along the range of allowed
orbits. All seven further detections lay within 0.183 arcsec of the
mean predicted position. The 14 measurements span four nights.

A nearby catalog orbit deserved a test despite an apparent offset of
almost one arcminute. The [MPC](https://data.minorplanetcenter.net/api/get-obs)
record used here has 17 observations of 2026 DO69 from Rubin between
February 25 and June 8, 2026. I assigned those measurements 0.16
arcsec per coordinate and used the survey errors with the DECam
floor from `decam_colortest.py`. The 2026-only orbit misses the older
source by about 52 arcsec. The formal major-axis uncertainty at those
dates is 127 arcsec. A common gravitational orbit fits the 31
measurements with 0.100 arcsec RMS.

I used that fit to predict nine other exposures in 2014 and 2019.
A broad exploratory request for a different night in 2014 had
reached its row limit and was discarded. The targeted requests
returned three nearby measurements, all from 2019. The residuals
are 3.91–4.13 arcsec, directed along the long axes of the prediction
ellipses. Each is within one standard deviation including measurement
errors. I then added one 2019 position at a time to the 31-point fit.

| 2019 exposure added | Errors on the other two exposures in arcsec |
| --- | --- |
| 820939 | 0.044, 0.080 |
| 822865 | 0.031, 0.099 |
| 827419 | 0.092, 0.120 |

The source in 820939 has a suspiciously narrow reported width of
0.29 arcsec. The test adding 822865 predicts 827419 without using
that measurement. These are catalog checks, with no independent
pixel confirmation yet.

The combined 34 measurements span 3,722.90 days with 0.099 arcsec
RMS and a maximum residual of 0.297 arcsec. The fitted semimajor
axis is 40.49 au, perihelion 37.90 au and inclination 15.74 degrees.
The 2016 heliocentric range is 40.78 au. The approximate visual H
from the broad VR band is 6.49 without phase correction, corresponding
to about 334 km at a geometric albedo of 0.04. Albedo is unmeasured.

**I count this as a recovery of 2026 DO69.** The 17 archival
positions support that identification. No observations have been
submitted. The [replay packet](measurements/march-DO69) includes
the dated MPC observations, DECam source rows, exposure metadata
and catalog initializer. Run `python survey_api.py` and then
`python decam_marchproof.py`. The script reads the 2019 measurements
only after refitting the 2016 and 2026 positions.

### Predicting a fourth night from a catalog rate and two single detections

I tried a search that can use one rate measured within a single
DECam visit and two isolated positions on different nights. For
the fast search I represented each rate as a pair of nearby
directions with a time separation set by the rate uncertainty.
Those directions share the same input data. All final fits use
the individual measured coordinates instead.

| Stage | Count |
| --- | ---: |
| Regions with input on both sides | 82 |
| Rate entries including field overlap | 8,953 |
| Single detections including field overlap | 3,024,658 |
| Proposals from the distance and velocity calculation | 17,347 |
| Bound refinements passing the range and RMS cuts | 14,097 |
| Provisional H below 6.22 | 7,243 |
| Other-night matches within 0.81 arcsec and 1 mag | 49 |
| Distinct sets of four sources | 36 |
| Gravitational fits passing the four-night screen | 14 |

The eight displaced searches produced 25, 33, 28, 27, 27, 29, 25
and 21 matches. Repeated use of the same sources matters. Six
matches in field 54 reduce to two four-source sets. All nine
distinct positions from those two sets are within 0.191 arcsec
of the orbit of (472231) 2014 FU71.

I retrieved 123 measurements for the 112 distinct sources in the
36 shortlisted sets. The four-night screen requires e below one,
perihelion above 10 au, a chi-square tail probability above 0.01
and maximum residual under 0.69 arcsec. Only four of the 14 sets
passing it also have every image width within 0.54–1.76 times
the exposure seeing. Predictions at 1,312,871 unused entries gave
two hits within 1.6 arcsec, 1.1 mag and 3.6 standard deviations.
The eight shifts gave two in total.

Both hits belong to trial 31 at a nominal distance of 73.4 au.
Its five original positions span two observing seasons. The two
additional catalog detections have flag 3. With both included,
the tail probability falls from 0.026 to 0.00000054. Including
either alone gives a probability below 0.0001. I also tested
the original fit at 114 other nights in four observing seasons.
The restricted NSC object queries yielded 110 time and position
comparisons. The closest was 2.12 arcsec away. Five fell within
two formal standard deviations, so the absolute separations
alone do not exclude the orbit. The discrepant individual
measurements and the lack of a precise additional match prevent
a discovery claim.

The [replay packet](measurements/hybrid-motion) contains the
per-region counts, close forecasts and all shortlisted
measurements. Run `python survey_api.py` and
`python decam_hybridproof.py`. This rebuilds the native search
in field 54, checks the known orbit and refits the 36 links. It
also recomputes trial 31 and verifies its 114 forecasts. The
remaining regions use saved search results. The acquisition and
full search are in `decam_hybrid.py`, `decam_hybridlink.py` and
`decam_hybridverify.py`. The next observing windows are chosen
by `decam_hybridplan.py`.

### A prediction test for all 54 residual SkyMapper and ZTF links

I returned to the exposure tables for the 54 paths without an identified
foreground body or a close multiband background coincidence in the
middle-season search. Using individual times and positions, I refitted
the orbits and predicted other nights at DECam. I required a formally
bound fit with perihelion above 15 au, fit probability at least 0.005
and approximate V range at most 1.38 mag. I used at most 16 test nights
per orbit and searched small cones in the NSC DR2 object table.

| SkyMapper selection | Orbits | With test dates | Predictions | Closest positional match |
|---|---:|---:|---:|---:|
| Usual magnitude error limit of 0.32 | 40 | 24 | 319 | 9.446″ |
| Additional noisy photometry through 0.57 | 14 | 8 | 126 | 2.885″ |

These are 445 predictions on 76 distinct exposures. The two batches
share some exposures. The second uses the actual photometric errors to
inflate the positional uncertainty. The first screen accepts sources
within 0.09 day, so an entry may come from another image.

For trial 2832, the closest apparent match came from exposure 233496
in z instead of the selected i exposure 233494. Recomputing the
prediction at the source's actual midpoint gives a 3.002″ miss with
a 0.635″ major-axis standard error. Its V proxy is 1.75 mag fainter
than the median. The six-position gravitational fit gives chi-square
183.89 for six degrees of freedom. I reject this addition. Nothing in
the two searches confirms an extra night. Camera gaps, depth and
catalog selection preclude treating all the absent matches as exclusions.

Run `python survey_api.py && python sky_middleforecast.py` to repeat
the two fits and searches from the saved inputs. The replay uses
metadata for the selected test images plus the actual image for
2832. To repeat exposure selection and queries, populate the DECam
logs as above and run `python sky_middleforecast.py --live` in a fresh
survey workspace. The inputs combine SkyMapper DR4, the ALeRCE ZTF
archive and the NOIRLab Source Catalog.

### Independent pixel checks in the third season of 2026 DO69

For each February 2019 image I used the 2016 and 2026 data plus a
single **different** February night. I measured the flux at the predicted
coordinates without searching for a better position. The catalog matches
had already been selected. This tests what is in the pixels at each
prediction, with no new discovery claim.

| DECam exposure | 2019 fit exposure | Formal major axis | Filtered response | Controls at least as high |
|---|---|---:|---:|---:|
| 820939 | 822865 | 0.212″ | 5.773 | 0 / 404 |
| 822865 | 827419 | 0.131″ | 9.360 | 3 / 404 |
| 827419 | 822865 | 0.206″ | 12.562 | 3 / 404 |

I checked the FITS extension checksums of CCDs 2, 2 and 55 from
the [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/).
The response is the difference between two Gaussian smoothings scaled
by local median absolute deviation. The values are empirical scores.
The nearby controls share pixels. A separate fit to the point-spread
function of 827419 in the [Legacy Surveys viewer](https://www.legacysurvey.org/viewer/)
gives i = 22.11. These are two reductions of one exposure.

A June 7 exposure, 862941, has no corresponding entry in the selected
NSC measurements. With 822865 as the February anchor, forced photometry
at the June prediction gives g = 23.76, score 3.99, with 13 of 987
controls at least as high. The highest score at the same sky coordinates
on 15 other exposures is 0.85. Subtracting the median of three other g
images gives a 0.302 nanomaggy excess. In this last test, 14 of 708
comparison offsets are at least as high. The offsets are detector-relative
and need not sample identical sky patches across exposures. I leave the
June indication out of the orbit.

After `python survey_api.py`, run `python decam_marchphot.py` to
recompute the predictions and scores from the small archived cutouts,
image headers and PSF models. Use `--live` with the previously generated
2016 and 2019 track files for archive retrieval. Internet services and
image processing versions can change. Only the relevant chips of the
large mosaics were verified. No full-file digest was computed.

## Two measured velocities across three seasons

I searched for two DECam motions and a SkyMapper position in any
time order, with one group per observing season. The 33,427 possible
DECam anchors included 10,682 pairs assembled across catalog IDs.
In 80 fields, 19,700,467 combinations reached the triple test, 55,564
passed the geometric cuts and 2,189 passed the motion test. Refinement
left 1,927 distinct triples.

Searching the available DECam, SkyMapper and ZTF samples for another
night produced 37 coincidences within 3.6 arcseconds. Moving the
predictions on a grid with 11 arcsecond spacing gave 36, 73, 30, 26,
43, 22, 52 and 60 at the eight surrounding positions. The central
count is unexceptional. All 37 central matches came from DECam. None
survived a gravitational fit to the individual exposures. The largest
nominal chi-square tail probability was below 3e-9. One test required
including a SkyMapper point with a 0.4034 mag error, using that error
in the positional uncertainty model.

I could reconstruct all three visits for 1,784 triples. The other 143
remain unresolved. Of the 67 bound solutions with q above 15 au,
nominal p above 0.01 and approximate H below 6.2, 19 had a magnitude
range below 1.4 and passed a loose width check. The check counts
SkyMapper positions as passing and requires more than 75% of the
measurements to pass overall. Eighteen of those 19 shared at least
one position within 1.5 arcseconds of a propagated JPL asteroid.

Field 12 trial 20 was the exception. Omitting the 2017 SkyMapper
position gives a miss of 466 arcseconds with a formal major-axis
uncertainty of 183 arcseconds. A stronger reason to reject it comes
from DECam exposures 437260 and 437269. Both belong to (523705)
2014 HE200. Integrating the MPC orbit gives a maximum offset of
0.071 arcseconds. [IMCCE SkyBoT](https://ssp.imcce.fr/webservices/skybot/)
independently gives offsets of 0.044 and 0.025 arcseconds.

After `python survey_api.py`, run `python south_tworeplay.py --full`
with a C++17 compiler to refit the archived observations and repeat
the positive catalog matches. Omit `--full` to refit only the
additional-night tests and read the archived three-visit fits.
The packet starts at the 1,927 triples and the offset search results.
It contains the relevant catalog elements for the matches. A complete
new foreground search needs the full catalogs.

For the live search with the earlier angular-motion, southern
survey and ZTF caches, run the Python scripts `south_twomotions`,
`south_twojoin`, `south_twoextra`, `south_twodata`, `south_twoprior`,
`south_twofit`, `south_twoother` and `south_twocase` in that order
with the .py suffix. The last script includes optional archive checks.
Use `south_tworeplay.py --freeze` to prepare the packet for this run.
New survey coverage or catalog revisions can change the selected rows.

## Five nights resolve an ambiguous DECam association

In field 1509 I found two ways to link the five DECam observations in
NSC group 119346_2161 on April 2, 2019 to observations on May 5.
One gave an apparent distance of 89.7 au and H near 4. Its second
group has a median width 1.93 times the seeing, with a Legacy Surveys
point source 0.40 arcseconds from the average position.

The other path linked 35 observations. Searching the predicted region
turned up five positions on three additional nights. Each lies within
0.27 arcseconds of at least one trial path on the 35-position grid.
The more distant alternative misses all five by at least 26 arcseconds.
I also recovered 23 more detections from the original two nights.

The joint fit to all **63 distinct exposures** from April 2 through
May 8 has 0.158 arcsecond RMS, distance 45.49 au and approximate
H = 7.46. The largest residual when omitting each entire night in turn
is 0.77 arcseconds. These are internal checks after selecting the
association. Correlated errors and short coverage limit the orbit.
A grid of bound states within nine units of the minimum chi square
gives H from 7.19 to 7.71. At the nominal value a geometric albedo
of 0.08 gives about 151 km, and a diameter of 400 km would require
an albedo near 0.011. This one season does not establish a new object
or support a dwarf planet claim.

A separate three-night link in April 2014 belongs to
[GCT0309 in the SkyDex archive](https://github.com/macrogrants/skydex/tree/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos).
Fitting the seven published observations predicts all 16 NSC positions
within 0.203 arcseconds. Seven times overlap within three seconds.
The other nine exposures include two on April 24 between the first
two reported nights.

Another field illustrates the need for deeper background checks.
Two groups of faint z detections 24 days apart fit a nominal 157 au
orbit. Both line up with extended DR10-South sources within 0.21
arcseconds. I reject this association.

After `python survey_api.py`, run `python decam_branchproof.py` to
replay these three checks from the exposure tables and catalog samples
in `measurements/branch-2019`. The live two-night search uses
`decam_branch.py` on the angular field 1509 cache. The three-node
search uses `decam_pathtriples.py` on the pair graphs. The packet
includes the selected observations and the alternatives tested here.
It does not reproduce a full-area catalog search.

## Recovering 2026 FP35 in two fields and a long DECam sequence

The short-track search in field 1517 turned up eight measurements in
April 2013 close to the extrapolated position of 2026 FP35. Field
1504 supplied another ten from April 2014. I used those 18 positions
and the 22 published Rubin measurements to predict a DECam sequence
on February 11, 2019. The NSC group 122411_12818 contains 71 distinct
exposures over 2.55 hours. Its measured velocity in arcseconds per hour
is (−0.611, +0.102) east and north. The prediction was (−0.605, +0.098).
Fitting a stationary point gives 0.494 arcsecond RMS compared with
0.140 for a linear drift.

The full gravitational fit to 111 positions gives 0.129 arcsecond
RMS and a nominal barycentric semimajor axis of 44.68 au. The suggested
89 earlier positions span six DECam nights. The following errors are
in arcseconds, refitting after removing the entire indicated year.

| Omitted season | Positions | RMS | Maximum | Largest formal major axis |
|---|---:|---:|---:|---:|
| 2013 | 8 | 0.109 | 0.166 | 0.062 |
| 2014 | 10 | 0.108 | 0.220 | 0.049 |
| 2019 | 71 | 0.144 | 0.333 | 0.273 |
| 2026 | 22 | 2.071 | 2.371 | 13.737 |

These checks are conditional on the selected association. In particular,
the 2026 positions helped identify it. The three DECam seasons also
reproduce the last row starting from a preliminary two-body solution
without the Rubin measurements or their orbit in the fit. Many
measurements share a night and their errors can be correlated. I left
out a persistent group in 2014 and a much brighter isolated source
in 2015. This is a recovery of a known object.

After `python survey_api.py`, run `python decam_fp35.py` for a local
replay using [the exposure data](measurements/fp35). The live options
`--live --freeze` require the earlier angular caches and the motion
pool. The script uses the MPC observations as retrieved for this run.
The stored orbit starts the catalog-based fits.

I also started a wider search across pointing boundaries. The initial
pool covers 153,347 distinct motion groups. I projected 516 short arcs
to the times of other seasons, screened angular velocity, and retained
1,948 preliminary associations. These are trials, with many shared
positions. Run `decam_transfer.py` to build this search from the earlier
angular and long-stare caches. Use `prepare(True)` in
`decam_transferfit.py` for additional exposure retrieval and run that
script to fit the individual observations. `decam_transferoutside.py`
checks for persistent sources and other nights. These live searches
depend on cache coverage. The recovery test in `decam_fp35.py` uses
a wider initial brightness range and denser sampling so that the
fainter control object can pass. Its reduced input contains only the
relevant groups and cannot measure the false association rate.

## Four nights can agree with a false cross-field orbit

I screened 1,948 initial associations for previously identified groups
and obtained 992 exposure-level fits. Of those, 296 pass the initial
dynamical cuts (bound, perihelion above 15 au and nominal fit p above
0.005). For a more inclusive second test I used 330 bound fits with
perihelion above 12 au, p above 0.001, estimated H below 6.85 and
photometric range below 2.1 mag. I projected each trajectory into the
153,347-group pool, excluding the fitted groups and times within 0.65
days of the input positions. I also displaced predictions by 180″ in
each of four tangent-plane directions.

| Test | Groups within 72″ after preselection | Passed position, rate and magnitude cuts |
| --- | ---: | ---: |
| Predicted | 97 | 8 |
| Shift east | 94 | 0 |
| Shift west | 99 | 0 |
| Shift north | 72 | 0 |
| Shift south | 75 | 1 |

The cuts use a covariance-scaled position error below 5 with a 0.20″
floor, a rate error below 4 with a 0.055″/h floor, and a magnitude
difference below 1.15. The predictions share measurements. The control
counts alone give no calibrated significance.

I refit 11 earlier recoveries and compared the predicted position with
**every** exposure in a group, accepting a match only if the largest
error was below 1.5″. This identified 22 groups affecting 54 of the
992 trials. All eight unshifted passes contained three or more groups
of known objects. They give five distinct four-night sets.

| Known track | Sets | Result |
| --- | ---: | --- |
| 2026 BP17 | 2 | One consistent set. The other adds a 2017 group about 7,046″ from the recovered orbit. |
| 2015 HD195 | 2 | The competing 2017 groups miss by about 23,624″ and 23,949″. |
| 2026 EW145 | 1 | The 2016 group misses by about 19,604″. |

The false EW145 link fits all 17 positions with 0.069″ RMS. The
withheld group was only a day from the rest of the 2014 track.
Predicting a nearby night can therefore succeed even with a spurious
link to another year. None qualifies as a new body.

Run `python survey_api.py` and `python decam_transferids.py` here.
The [compact inputs and passes](measurements/transfer) contain the
992 initial solutions, 2,321 measurements and the 437 preselected
comparisons. The replay checks the cuts, recomputes the predictions for
every passing case and refits each unshifted association. It uses the
earlier recovery packets in this directory. To regenerate the full
search from live caches, run `decam_transfernext.py` after the transfer
fits, then `decam_transferids.py --freeze`. The supplementary
`decam_transferdes.py initial` checks DES DR2 coadds after the DR10
background search. A coadd coincidence alone cannot prove persistence.

## Testing moving TESS peaks in withheld blocks

I searched six 92 by 86 pixel [TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html)
fields near the Galactic plane in sector 7. I reserved one out of
every three consecutive 0.83-day blocks before subtracting the static
sky or estimating correlated variations. I reduced each split
separately. The known Sedna field from sector 5 served as a control.

For each field I searched paths for ranges from 30 to 360 au with a
grid spacing of one pixel in total displacement. The model includes
Earth and TESS motion. I also reversed every displacement. I ranked
the peaks using the training blocks only, downweighting pixels with
high temporal scatter. I adjusted endpoints using that same split and
tested consistency by leaving out successive fifths. That consistency
check still depends on the initial ranking. The withheld blocks provide
a separate check on the fixed path.

| Field | Training frames | Withheld frames | Forward evaluations | Forward passes | Reversed passes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sedna | 747 | 369 | 1,156,965 | 8 | 0 |
| 0 | 690 | 369 | 5,784,968 | 0 | 0 |
| 1 | 690 | 365 | 5,712,929 | 0 | 0 |
| 2 | 665 | 360 | 5,766,666 | 4 | 2 |
| 3 | 678 | 352 | 5,708,186 | 0 | 0 |
| 4 | 695 | 335 | 5,591,165 | 0 | 1 |
| 5 | 690 | 362 | 5,796,435 | 0 | 0 |

I tested up to 30 ranked paths per direction. Both checks require
positive scores in at least four of five time segments, total score
above three and relative weight above 0.4. Scores use the scatter of
translated tracks. The evaluations are correlated, the thresholds are
exploratory and multiple peaks can represent the same source. Sedna
ranked first with 0.077 pixel RMS on withheld times.

Field 2 warrants caution. After subtracting row, column and local sky
variations from the same withheld frames, one forward and both
reversed paths remained positive across all five segments. For that
forward track, 22 of 5,095 translations scored at least as highly.
The one reverse-direction pass in field 4 falls from 3.018 to 1.076
with local sky subtraction, with 760 of 5,340 translated paths scoring
as highly. There is no persuasive new detection in this test.

I added eight synthetic sources in each field before reduction, with
ranges from 53 to 240 au and a Gaussian profile of width 0.76 pixel.
I reran the blind search separately at each flux. I associated a
simulated object with a selected track only if the three sampled
positions agreed to within one pixel RMS.

| Added electrons per second | Selected out of 48 | Passed both checks |
| ---: | ---: | ---: |
| 0 | 0 | 0 |
| 0.18 | 0 | 0 |
| 0.30 | 6 | 4 |
| 0.48 | 24 | 17 |
| 0.72 | 44 | 37 |

These are small, correlated tests on the same backgrounds. They
cannot establish a sky-wide completeness limit or a size constraint.

Run `python survey_api.py` and `python tess_blockreport.py` for the
[stored field positions, rankings and checks](measurements/tess-blocks).
The replay recomputes the cuts and checks three sky positions against
Sedna. A new image search needs a C++17 compiler and archive access.
Use the following commands in order.

```sh
python tess_blocks.py -1 0 1 2 3 4 5
python tess_quiet.py -1 0 1 2 3 4 5
python tess_blockshape.py -1 2 4
python tess_blocktest.py 0 1 2 3 4 5
python tess_blockreport.py --freeze -1 0 1 2 3 4 5
```

The stored hashes refer to the extracted FITS files. Use a fresh
cache for a new image reduction. MAST can regenerate file headers
and the catalog used for the Sedna reference can change.

## Identifying 2025 ND189 across nine years

I found a proposed extension of **a known object** while testing
whether a velocity measured on a single DECam night could be linked
to a Rubin night many years later. Some of the tested associations
predicted another nearby Rubin night but used the wrong DECam
observations. Comparing the two Rubin nights with 2025 ND189 then
led to a separate prediction for April 2017.

The [measurement packet](measurements/ND189) includes 27 positions
from the MPC, six additional [Rubin alerts from ALeRCE](https://science.alerce.online/services/accessing-data-tap/),
and the original [NSC DR2](https://datalab.noirlab.edu/data/nsc)
measurement query around the predicted 2017 location. A fit to
2025 alone misses the six 2026 measurements by 23.82–24.02″. The
formal major axis reaches 59.35″. Adding either 2026 night predicts
the other within 0.119″.

I used the 33 Rubin positions to search 12 DECam exposures on
April 5, 2017. Of 5,796 measurements, 37 passed a magnitude,
astrometric and flag screen. Six from three source IDs agree within
0.32″ of a common offset from the moving prediction. Their offsets
are 14.53–14.68″ along an elongated uncertainty region with major
axis 38.24″. The positions move 1.49″ over the sequence. Fitting
a constant offset from the moving path gives χ² of 2.79 versus
94.11 for a stationary position, with two fitted coordinates in
each case. The nearest saved DR10 source is 3.58″ away.

Using just the first selected 2017 position with the Rubin fit
predicts the other five within 0.166″. All six were involved in
selection. Two have unusually small catalog image widths. The
measurements share one night and could have correlated errors.
Omitting entire years is a harder test.

| Omitted year | Measurements | Largest error | Largest formal major axis |
| --- | ---: | ---: | ---: |
| 2017 | 6 | 14.68″ | 38.24″ |
| 2025 | 27 | 35.17″ | 244.70″ |
| 2026 | 6 | 12.35″ | 30.48″ |

The 39-position gravitational fit spans 3,380 days with 0.152″ RMS.
The fitted barycentric semimajor axis is 45.95 au, perihelion
41.47 au and inclination 1.43°. This is a proposed identification.
The year omissions show that two seasons alone leave considerable
prediction uncertainty.

Run `python survey_api.py` followed by `python rubin_ndproof.py` to
repeat the fits, the DECam search and the stationary comparison.
Alert identifiers are stored as decimal integers. Read them as
strings when importing CSV files.

### Screening two widely separated angular velocities

The local [ALeRCE](https://science.alerce.online/services/accessing-data-tap/)
cache yielded 2,188,246 distinct positive detections after cuts.
I considered pairs even across different object identifiers. Of
5,702,977 pairs tested on the range grid, 1,652,772 passed the
loose velocity screen. Many share detections from densely sampled
fields. Rejecting recurring positions and imposing quality cuts
left 218,682 edges on 8,602 detections in 1,829 connected groups.

For two measured angular rates I solved four tangent-plane equations
for the two distances, updating two-body propagation coefficients and
applying a weak radial velocity constraint. On 3,000 simulated orbits
with independent Gaussian rate errors of 0.18″/h per component,
2,905 passed that step. The median initial position error among those
retained was 4.16 au. This tests the equations alone, before cadence
and detection cuts. Use `python rubin_decatest.py` to repeat it.

For a live search with the earlier survey caches, run
`rubin_decadrift.py`, `rubin_decaquiet.py`, `rubin_decagroups.py` and
`rubin_decacross.py` in that order. The first pass compared 2,459
DECam groups and 744 Rubin groups. It retained 2,321 combinations.
`rubin_decaprior.py first --live` retrieves the individual measurements.
`rubin_decaveto.py first` tests for overlaps with the cached GCT data
from `dad_prior.py` and [Cerati's alert list](https://arxiv.org/abs/2611.38833).
The latter flags 562 combinations missed by nominal-position checks.
Use `rubin_decafit.py first` and `rubin_decaconfirm.py first` to fit and
test additional groups. These scripts depend on local coverage and
changing catalogs. Group numbers in `rubin_nd189.py` refer to this
snapshot. The compact replay above needs no local survey caches.

## How a third Rubin night can give a misleading orbit

I tested 1,216 pairs of nightly motions after removing direct prior
matches and overlaps with the earlier inventories. A free gravitational
fit passed the orbital and residual cuts in five cases. Searching the
other Rubin nights gave 70 possible extra measurements and another 178
across four searches displaced by 54 arcseconds. None of those 248
additions survived a joint gravitational fit.

Short arcs often admit many bound solutions even when the free fit
diverges. I profiled 65 pairs separated by less than 196 days, varying
distance and radial speed while fitting the other four coordinates at
the X05 site. I searched the 33 families that allowed H below 7.25 for
additional detections in 2,188,246 positive alerts across 114 nights.
A two-body screen selected 188 associations for a full refit.

| Search | Tested with gravity | Passed |
| --- | ---: | ---: |
| Predicted strip | 102 | 50 |
| Four offset strips combined | 86 | 61 |

These are counts of associations. Many come from the same night or
the same moving foreground source. The offset searches sampled very
different source densities. The counts do not estimate a discovery
probability. A good fit after adding one point can still join unrelated
objects.

### Independent identification check

I screened provisional names by fitting the two nights together with
five samples from each catalog orbit near its published arc. Those
samples only select names to investigate. For ten matches I replaced
them with the original MPC observations and predicted each new night
using the earlier observations plus the other new night. Identification
used the full pair, so omission tests measure consistency after
selection. The [packet](measurements/rubin-days) includes the positions,
alert identifiers, starting states, and [fit results](measurements/rubin-days/results.csv).

Nine of the ten passed the held-night and orbit checks, including
2025 ND189 from the preceding recovery. For 2025 MG348 the largest
error from the original arc was 48.91″. Including either Rubin night
brought the prediction for the other within 0.063″. For 2025 NM547
the largest held-night error was 1.50″, exceeding the 1.05″ cut, so
I kept it flagged. Searching the joint predictions yielded six
additional alerts within 0.082″ across 2025 KJ59, 2025 NM547 and
2025 NN191. They are not included in the two-night orbit fits.
The estimated absolute magnitudes depend on approximate band
corrections. No pair here establishes a new dwarf planet candidate.

Run `python rubin_decapacket.py` with the three basic ephemeris and
catalog inputs to replay the ten fits, including the failed check,
and verify the nearby alert distances. The replay does not require
the bulk survey caches or a live query. To repeat the selection on
the original caches, run these stages after `rubin_decadrift.py`.
The name search uses the MPC observation service for uncached names.

```sh
python rubin_decadays.py
python rubin_decafollow.py
python rubin_decaverify.py
python rubin_decaprofile.py
python rubin_decaprofile.py --centers
python rubin_decascan.py
python rubin_decarefine.py
python rubin_decanames.py --find
python rubin_decanames.py
python rubin_decapacket.py --more
python rubin_decapacket.py --freeze
```

## A fifth season for 2026 FP35 from two DECam images

I predicted positions in exposures 432572 and 432593 on 2015 April 14
from the 111-position solution above. Neither exposure entered that fit.
The [image measurements](measurements/fp35/independent) use the archive WCS
and a circular Moffat profile with a sloping local sky. The two centers
are 0.175″ and 0.132″ from the forecasts. Over 3.696 hours the measured
displacement was −9.743″ east and +3.584″ north. The predicted vector
was −9.647″ east and +3.603″ north, a vector difference of 0.098″.

As a check against stationary sources I sampled the predicted location
and the other exposure's predicted location on each image. The filtered
contrasts at the correct times were 23.69 and 24.49 in units of robust
local scatter. The swapped locations gave 0.47 and −0.06. None of 404
offsets from 5 to 18 arcseconds reached the observed minimum of the
two correct-minus-swapped contrasts. The offsets share pixels and this
comparison is not a formal false-alarm probability.

Adding both centroids at an assumed 0.20″ per coordinate yields a
113-position gravitational fit with 0.129″ positional RMS. Refitting
just the 91 DECam positions predicts the 22 Rubin positions within 0.994″,
with a maximum formal major axis of 4.515″. This is a retrospective
test because the image selection used the Rubin measurements.
The result supports the identity of a known object.

For each original InstCal mosaic I streamed the whole response from
[NOIRLab](https://astroarchive.noirlab.edu/) and verified its MD5
against the archive record. Both compressed CCD 16 extensions summed
to 0xffffffff under FITS one's-complement arithmetic. Astropy's
separate extension checksum check returned 0 for both. The conflict
remains unresolved. The packet records that flag, the digest of each
mosaic and the SHA-256 of each raw extension.

Run `python decam_fp35centroid.py` to replay the predictions, controls
and refits using the packet and basic ephemeris inputs. For a pixel
reduction from scratch, run `python decam_fp35centroid.py --fetch --freeze`
with a fresh survey data directory and the same ephemeris inputs. The
two mosaic streams total 637,603,200 bytes. Only small cutouts are
retained locally.

### A four-season recovery consistent with SkyDex GCT0320

A looser search for third nights recovered a previously reported object
in the NOIRLab Source Catalog. Start with 15 W84 VR measurements on three
nights in April 2014. Two more 2014 positions constrain the range and
range rate. Three catalog objects then supply four measurements in
2015–2016. Their approximate two-body predictions miss one another by
16.76 to 31.13 arcsec. All three links fail the earlier 12 arcsec cut.
Use 70 arcsec for proposals here and require full gravitational fits at
individual exposure midpoints to assess them.

The 21-position fit through 2016 predicts two 2019 detections within
1.037 and 0.801 arcsec. One z detection has a DR10 single-band PSF
source only 0.031 arcsec away. It may share the exposure. The full fit
has 0.072 arcsec radial RMS across 23 measurements on ten nights.
Four separate 2015 W84 positions from isolated tracklet G5ro1me, left
out of the fit, fall within 0.173 arcsec. These tests assess a selected
association, so the residuals cannot give a blind false-positive rate.

The [SkyDex catalog](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv)
has the same first observing date, 2014-04-23. At the last listed date,
2023-05-09, the differences in barycentric a, e and i are 0.00142 au,
0.00011 and −0.00023 degrees. The heliocentric node and argument of
perihelion agree within 0.010 degrees. The public row lacks orbital
phase, so this is a strong identification by elements and observing
history. Exclude it from the new-candidate list. SkyDex gives 163–283 km.
Our approximate H of 6.77 from mixed filters without phase correction
would require geometric albedo near 0.022 to reach 400 km.

Run `python decam_gct320.py` with the basic ephemeris inputs to replay
the range profiles, nominations, predictions, season omissions, isolated
tracklet test and catalog comparison from [the selected measurements](measurements/gct0320).
The packet contains the three successful other-season objects for the
proposal test. It does not reproduce the full field search.

### Recovering orbital phase to check prior identifications

The [SkyDex table](https://github.com/macrogrants/skydex/blob/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv)
omits orbital phase. Start with an approximate conic projection, rank
using sky-plane offset and the displacement over the short track, then
solve for a Cartesian state at the last listed date. Fit the first W84
direction and five rounded elements, using barycentric a, e and i and
heliocentric node and perihelion argument. The scales in the score are
heuristic. The remaining positions test motion. They also help select
the shortlist, so the test is conditional on that selection.

Run `python decam_phasetest.py` for the [nine selected examples](measurements/phase-prior)
or add `--catalog` to reselect matches from the pinned public table.
The default needs only the usual ephemeris inputs. Six of the nine have
public W84 positions more than 90 days from the input track in the
[SkyDex files](measurements/dad-gct-files.json) read by `dad_prior.py`.
The six combined fits have radial RMS of 0.081–0.117 arcsec. The GCT0054
test starts from 16 detections in April 2014. The orbit constructed from the
first direction and catalog row predicts eight May 2016 positions within
0.181 arcsec. Those positions may have contributed to the published row.

GCT0296 illustrates the limits of rounded elements. Extrapolation misses
by as much as 31 arcsec. Fitting the 25 distant-in-time W84 measurements
alone predicts the six short-track positions within 0.296 arcsec. The
checks support prior identification. A missing match cannot establish
novelty. These selected examples do not measure completeness.

The new VR search uses repeated W84 imaging in April 2014 and
April–May 2015. It starts from short-lived NSC DR2 objects without
a catalog proper-motion cut. With DECam visit logs available, run the
following stages in order. They use bounded polling windows to support
processing while the preceding stage continues. Reruns use cached tiles.

```sh
python decam_vrcampaign.py
python decam_vrlink.py
python decam_vrcheck.py
python decam_vrforecast.py
python decam_vrextend.py
python decam_phasescan.py
```

The stages collect repeated fields, link three nights using topocentric
parallax, profile the exposure-level observations, nominate extra visits,
test the extra measurements against the same orbit family, and flag prior
identifications. Use `python decam_phasescan.py --archive` on the earlier
angular-search groups. Field numbers in the selected packet refer to
those groups except field 2, which comes from the VR search.

### Testing a May 2015 DECam track on June images

This is a one-season association with the ITF tracklet G5sd1ur. It
remains too short for a discovery or size claim. The
[replay packet](measurements/june-dipole) contains 11 NSC centroids
from May 20–22 and DECam InstCal subimages from June 21. Both complete
mosaic streams matched the NOIRLab archive MD5 and both extracted
compressed extensions summed to 0xffffffff. Astropy returned 0 on the
extension checksum test in both cases. That discrepancy remains
unresolved. The stored cutouts carry their own checksums.

I sampled 1,500 orbits from the May track and projected both June
epochs. I registered the images, cross-smoothed them and fit a flux
scale, spatial derivatives and a background plane. A test requiring
separate high-pass peaks in both images failed. A bright star makes
the local background negative in the late image. Inspecting the
difference instead revealed two opposite peaks with the expected
motion. This change of statistic was exploratory. Some bright-star
residuals away from the path also score highly. The image centroids
agree within 0.224 arcsec with the two G5sd1ur positions recorded for
the same exposures. I did not count these twice.

The 13-position gravitational fit has 0.146 arcsec radial RMS and
predicts the June 22 ITF position within 0.401 arcsec. Radial velocity
is poorly constrained and the unconstrained optimum is unbound. A
separate grid of bound states within nine units of the minimum chi
square predicts the same position within 0.574 arcsec. Approximate H
spans 5.89–6.46 with uncertain colors and phase correction.

Run `python decam_juneforecast.py` with basic ephemeris inputs. The
[four frozen predictions](measurements/june-dipole/test.csv) use the
13 measurements only. Radii give the spread of the bound grid before
adding measurement error. The first is an interpolation to exposure
452584 at RA 235.980773°, Dec −18.540322°. The other three predict the
June 24 return. The predictions precede inspection of the pixels in
these four images. Some catalog entries in these regions have already
been examined.

### A likely 2019 recovery of 2026 BP17

Three W84 groups on three nights in February and June 2019 gave a
16-position trial. It predicted four more detections on a fourth night,
February 16 UTC, within 0.296 arcsec each. The 20 measurements span
117.8 days. Extrapolation to Rubin in 2026 misses by 191–219 arcsec,
inside the large formal major axes of 765–882 arcsec. This extrapolation
alone is weak evidence.

I tested the association with all ten X05 measurements of 2026 BP17
from the MPC archive. A gravitational fit to the W84 set and the first
six X05 measurements predicts the remaining four within 0.434 arcsec.
The full 30-position fit has radial RMS 0.129 arcsec. Omitting each
entire W84 night and refitting from the published nominal orbit gives
worst errors of 0.181, 0.186, 0.068 and 0.421 arcsec. The identification
was selected on orbital compatibility. The omissions test consistency
after selection. This recovery belongs with the known-object results.

Run `python decam_bp17.py` with the ephemeris inputs for a replay using
[the NSC measurements, visit log rows and discovery observations](measurements/bp17).

### Four spurious Rubin returns of the May–June 2015 track

Using the 11 May W84 positions, two June image centroids and the last
G5sd1ur position, I searched two 0.84 degree cones centered at
(248.4, −21.2078) and (249.72, −21.38864) degrees via ALeRCE using
`rubin_patch.request` at MJD 61198 ± 80 days. The initial search had
5,392 distinct positive alerts after cuts. Of 103 candidate pairs,
four survived the bound gravitational fit with q > 13 au and χ² < 60.
The best fit has an RMS of 0.155 arcsec across 16 positions.

I rejected all four associations. Each of the eight positions is within
0.37 arcsec of a different Pan-STARRS DR2 source with 22 to 84 detections.
Each Rubin template flux is at least 4.7 times the difference flux.
Variability and image subtraction residuals are plausible explanations.
These positions supply no reliable second season. The fitted H column is
a brightness proxy using the heliocentric distance twice.

Run `python decam_juneveto.py` with the ephemeris inputs and the previous
[2015 packet](measurements/june-dipole) to refit and check the
[four selected pairs](measurements/june-veto). This replay includes the
local PS1 matches and starts for those fits, without the full alert cones.

## G5sd1ur and a possible four-season orbit

**Update.** See the [2025 MF352 identification](#the-2025-mf352-identification-and-g5sd1ur) before interpreting the original catalog checks below.

Three NSC DR2 single detections in 2017, 2018 and 2019 link to the
2015 May–June track. The 17-position gravitational solution has an
RMS of 0.149 arcsec and χ² of 12.60 for 28 degrees of freedom. Its
barycentric a is 44.35 au, e is 0.0409, q is 42.53 au and i is 2.27°.
These are provisional. A visual absolute magnitude around 6.1 would
need an albedo near 0.04 or lower for a 400 km diameter. The size and
novelty requirements are open.

| Year | NSC object | Band | Omitted position error in arcsec |
| --- | --- | --- | ---: |
| 2017 | 131156_24478 | VR | 0.031 |
| 2018 | 131158_27930 | z | 0.110 |
| 2019 | 131672_32556 | g | 0.125 |

The 2018 detection has flag 2 and a FWHM 1.60 times the visit value.
It may be blended. Selection involved many combinations and the
omissions are consistency checks. In the search I tried extending the
2015 arc with one position, propagated the uncertainties, then fitted
two additions together and checked the predictions against the rest.
The 2018 and 2019 pair predicted the 2017 position within 0.031 arcsec.
The 2015 inputs include the third ITF position and the independent
centroids on the first two ITF images, counting each exposure once.

Run `python decam_g5four.py` with the standard ephemeris inputs for a
replay from [measurements](measurements/g5-four) and the earlier
[2015 images and positions](measurements/june-dipole).
`decam_junemix.py` and `decam_junethree.py` document the search over
local survey caches. Only the selected measurements are bundled.

I recorded [DECam predictions](measurements/g5-four/predictions.csv)
and [DELVE visit windows](measurements/g5-four/later.csv) before testing
this orbit in additional pixels. Catalogs in these areas have been
searched. The raw March 2016 strips are still downloading. W84
524204 should be near (238.834579, −19.179291) degrees and 524489
near (238.831963, −19.178466) degrees. The predicted motion between
them is about 9.4 arcsec. The formal major axis is 0.18 arcsec.
The camera footprint and depth still need to be checked.

### Further predictions from the archive log

The [expanded sky positions](measurements/g5-four/mosaic.csv)
cover 174 distinct DECam exposures on 35 nights. Some pointings include
the target only within a bounding circle. Chip gaps are especially
relevant in March 2016. I added predictions for two more nights in
May 2016, the April 2018 i band, additional May 2019 images, and
2021–2025. This table uses the same 17 measurements as before. Run
`python decam_g5more.py` to recompute and compare the sky positions.

I corrected the timestamps for the DELVE windows. The NOIRLab
`dateobs_center` field already includes the half-exposure interval.
For 1019496, its difference from the image start time plus 50 seconds
is below 0.001 seconds. This changes the July forecast times by 50
seconds and the sky coordinates by about 0.02 arcsec. It does not
change any of the 17 fit inputs. To inspect the July exposures in
the order chosen by date, filter and time, run `python decam_g5july.py 4`
with the archive available. The script verifies the original detector
HDU checksum and stores a local crop. The MD5 field identifies the
archive file, whose other detectors are skipped.

### Size and prior-orbit checks on G5sd1ur

The four-season object is a plausible trans-Neptunian association.
**It does not yet pass the 400 km test.** I used the median of four
nightly VR medians after distance corrections, an illustrative V−VR
offset of +0.10 and a linear phase slope of 0.14 mag/degree. The
resulting H proxy is 6.32. The slope is a [literature reference
value](https://ntrs.nasa.gov/api/citations/20210019255/downloads/Ferna%CC%81ndez-Valenzuela_2021_Planet._Sci._J._2_10.pdf).
These four nights span only 0.03 to 0.46 degrees of phase. No rotation
model or calibrated conversion to Johnson V is available.

With the [standard diameter relation](https://cneos.jpl.nasa.gov/tools/ast_size_est.html)
the proxy gives 193 km at albedo 0.14, the [reported median for cold classical
objects](https://real.mtak.hu/188796/), or 362 km at 0.04. It would take
albedo 0.033 or lower for 400 km at this brightness. Assuming an additional
0.35 mag of brightness and 0.04 albedo gives 425 km. Neither assumption
has independent support for this object. The [sensitivity table](measurements/g5-four/diameter.csv)
is a set of scenarios. The albedo is unmeasured.

For the [JPL SBDB query](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html)
I selected asteroids with a > 18 au and e < 1. Of 8,872 returned
solutions, 2002 PD153 lacks a mean anomaly. All other solutions were
compared with this object's direction both at their osculating epochs
and at the 17 observation times. I used a two-body screen with numerical
integration for 100 cases outside the screen and a full gravitational
check on the 40 nearest by either criterion. The closest of those 40
at any of our 17 times was 2015 KO162, at 445.75 arcsec. This test of
nominal orbits cannot rule out all short-arc identifications, unpublished
discoveries or objects outside the query.

Run `python decam_g5size.py` and `python decam_g5jpl.py` to repeat the
photometric and orbital checks from the saved inputs. The second command
uses the [40 selected solutions](measurements/g5-four/jpl-close.csv).
Add `--live` to run the full comparison using the cached or current
SBDB query. The original JSON SHA-256 was
`f13e04b8fcccf63d42d25f12ad38d2d3f719258bad8d363207075fe64a30909b`.
Under the assumed independent astrometric errors, the middle 95% of
4,000 normal covariance draws have a between 44.329 and 44.364 au.
These limits exclude systematics and association uncertainty.
Omitting all 14 positions from 2015 leaves three measurements. That
fit misses the 2015 positions by up to 20.8 arcsec with a formal
major axis of up to 39 arcsec.

### Three independent image tests of the 17-position orbit

I measured light at fixed sky positions in three i-band exposures
after publishing their predictions. Each local reference frame uses
Gaia DR3 stars propagated to the exposure date. Pan-STARRS1 DR2 stars
supply an approximate i-band zero point. The offsets use separate fits
to the local pixels. The responses use the original predicted sky
positions, with only the stellar correction.

![Image tests at fixed predicted positions](measurements/g5-images/forecasts.png)

| W84 exposure | Gaia stars | Response | Offset in arcsec | Equal or stronger controls |
| --- | ---: | ---: | ---: | ---: |
| 739512 | 5 | 2.10 | 0.237 | 14/814 |
| 739853 | 9 | 8.71 | 0.067 | 2/801 |
| 1019496 | 11 | 3.45 | 0.246 | 5/806 |

**The April 28 source is the strongest independent support.** Dropping
the flagged 2018 z detection before predicting 739853 gives an offset
of 0.062 arcsec. In that fit the predicted April 27–28 motion is
(−60.49, +12.20) arcsec east and north. The measured displacement is
(−60.65, +12.30) arcsec. The first exposure alone is weak.
The July 2021 response is also tentative. No new position in this
table entered the orbit used for prediction.

I divided the filtered values by a robust background scale. I displaced
all three positions by the same angular offset, kept positions clear of
catalogued stars brighter than i = 20.5 by 2.5 arcsec, and clipped the
three responses to ±5 before summing. Zero of 758 common controls
reached the target sum. These controls are correlated and conditional
on the selected exposures. The ratios do not estimate a discovery
false-positive rate. I have not established motion in 2021. Transfers
of two other July images failed before the detector checksum test.

Run `python decam_g5test.py` for a replay from the [archived cutouts,
reference stars and controls](measurements/g5-images). The optional
`--retrieve` mode checks the original compressed extensions against
the stored SHA-256 digests. With Matplotlib installed, run
`python decam_g5plot.py` to redraw the figure.

## A bright three-night Rubin link fails the foreground test

This search starts with single positive alerts. It does not require a
measurable velocity on any night. I screened 3,437,884 rows in local
ALeRCE query caches. After removing duplicates, applying brightness and
template cuts and checking for repeated sky positions, 518,661 alerts
remained. I excluded the two most crowded RA ranges, 144–155 and
185–190 degrees, leaving 141,412 points in 48 observing nights.

The endpoint screen compares the transverse speed to escape speed
over a brightness-dependent interval of distances. Intervening visits
are tested against the resulting segment of sky after observer motion.
Of 8,107,264 nearby endpoint pairs, 131,303 passed the speed check.
The 1,690 triplets join into 128 connected groups. Groups can merge
unrelated detections. They are hypotheses for further testing.

In group 92 an elliptic trial suggested a distance of 72.07 au and
a brightness proxy of H = 4.29. The fit was poor, with 0.366 arcsec
RMS and an unconstrained optimum at eccentricity 1.69. Two other
alerts 1.86 hours before the first detection indicated a much faster
source. The foreground path continued across two visits the next
night and one five days later. A fit using these six measurements
predicted another five alerts within 0.379 arcsec.

Removing the shared position entirely, ten alerts on six nights give
0.088 arcsec RMS and predict the shared position to 0.072 arcsec.
The distance is 3.14 au. This rejects the 72 au assignment.

Run `python rubin_single92.py` with the ephemeris inputs to repeat
both tests from [the saved positions](measurements/rubin-single92).
Selection used the shared point. Removing it tests consistency after
selection. To run the broader search over local Rubin TAP caches, run
`rubin_singlechain.py`, `rubin_singlearc.py` and `rubin_singlegroups.py`
in order with Python. The caches are separate from the replay packet.

### A held-out image between two June observations

Run `python decam_junemiddle.py` on the
[three DECam cutouts](measurements/june-dipole). W84 452584, CCD 16,
is the first prediction in the [previously published test table](https://github.com/Krishiv-Thakuria/wonder/blob/bf4ce5c3556daa72669369d3651cf34e3f9f3a6d/find-a-new-dwarf-planet-candidate-beyond-neptune-by-searchin/measurements/june-dipole/test.csv).
Its positive image lies 0.084 and 0.065 arcsec from that position after
subtraction of 452575 and 452593 respectively. Both fits allow a negative
image near the position in the corresponding reference. The mean position
misses by 0.065 arcsec. Both subtractions use the same target pixels.
13 of 1,282 grid locations meet the same weaker signal threshold. These
are empirical controls in a field with residuals, not independent draws.
This is one more check on the motion within June 21, 2015. It adds no
new season and leaves the separate four-season fit unchanged.

The [archive file](https://astroarchive.noirlab.edu/api/retrieve/f68d8bb5d460154f1d300354b0ad3ad3)
passed the archive MD5 and the original compressed HDU checksum
(0xffffffff). Astropy's extension check on the reconstructed image
returned 0, a discrepancy retained in EXTCHECK. The saved crop passes
both FITS checks. The optional `decam_marchqueue.py` download helper
takes exposure numbers and prior local search products including the
constrained sample. It checks full mosaics before extraction. For 524204
on March 7, 2016, the predicted position is outside CCD 20 by 3.54 pixels.
Do not count this as a non-detection.

### Testing bright distant solutions against shorter orbits

Run `python rubin_fastcheck.py` with the ephemeris inputs and
[the saved X05 positions](measurements/rubin-fast). The three distant
assignments lose at least one observation to a much better supported
foreground track. Each new fit omits **every** detection shared with
the corresponding distant proposal.

| Trial | Original distance (au) | Other positions / nights | Foreground distance (au) | Fit RMS (arcsec) | Omitted residuals (arcsec) |
| --- | ---: | ---: | ---: | ---: | --- |
| 824 | 64.34 | 7 / 3 | 2.259 | 0.040 | 0.065 |
| 776 | 68.25 | 7 / 3 | 2.407 | 0.068 | 0.054 |
| 635 | 48.40 | 12 / 7 | 2.689 | 0.089 | 0.032, 0.012 |

Trial 776 has only three positions and six orbital parameters. Even an
RMS of 0.0043 arcsec on its distant solution offers little protection
against this error. The shared points guided selection, so these are
post-selection checks. The short arcs suffice to challenge the links.
Precise asteroid elements would require further work.

`rubin_singlefine.py` profiles individual distance and radial speed
families from the earlier single-alert search. `rubin_foreground.py`
looks for alternative, faster motions over three nights and searches for
further support in a local XMM field table. In that table UTC is in
`utc` and the timestamp as delivered by TAP is in `mjd`. For 776 a
separate pass used the first seven positions over two nights, a grid of
450 inverse distances from 1.35 to 4.6 au and 39 speeds, retaining
solutions within 16 in chi squared. The nearest third-night detection
to this grid was 4.83 arcsec away. All eight are included in the packet
for the final gravitational test. The packet uses UTC throughout.

### A possible extension of G5sd1ur to 2013

Run `python decam_g5past.py` with the [image and calibration packet](measurements/g5-past).
It reproduces the published 17-point predictions before considering any new centroids.
The following numbers use the same local comparison grid and Gaia correction as
the earlier pixel tests.

| UTC day | W84 image | Band | Fixed response | Miss (arcsec) | Approximate magnitude |
| --- | --- | --- | ---: | ---: | ---: |
| 2013 March 1 | 182992 | r | 3.48 | 0.237 | 22.94 |
| 2013 March 1 | 182993 | r | 5.32 | 0.078 | 22.49 |
| 2019 May 15 | 858182 | i | 7.52 | 0.242 | 22.19 |

Three of 810 control offsets in the March pair reach at least 3.48 in
both frames. The frames are 129 seconds apart and have essentially
the same predicted position. They support one possible earlier night.
Motion within that pair is too small to establish an identification.
The [Legacy Surveys DR10 March field](https://www.legacysurvey.org/viewer/?ra=235.11082766&dec=-18.27089024&layer=ls-dr10&zoom=16)
and the PS1 r stack return 0.24 and −1.12 on the same line of sight.
In the [May field](https://www.legacysurvey.org/viewer/?ra=241.80731448&dec=-19.86442538&layer=ls-dr10&zoom=16)
the corresponding DR10 i response is 0.53. These checks weaken the
case for persistent sources. A coadd can include the exposure under test.
Responses are scaled by the local robust scatter of a filtered image.
Correlated noise, source confusion and the number of images examined
preclude interpreting them as Gaussian discovery significances.

Even excluding the previously selected 2019 May 13 detection, the
orbit predicts the 2019 May 15 centroid within 0.199 arcsec. Including
all three new measurements in a conditional five-season gravitational
fit gives 0.146 arcsec RMS across 20 positions, a = 44.35 au and
q = 42.54 au. The weights include a 0.125 arcsec term on both March
positions as an allowance for shared uncertainty. The diagonal weighting
is approximate. This strengthens the arc without resolving its size.

The archive MD5 identifiers for the DECam images appear in
[the original forecasts](measurements/g5-four/mosaic.csv). These small
crops use the compressed CCD checksum and the saved FITS checksums.
For the reference stacks use the Legacy Surveys viewer `fits-cutout`
endpoint with layer ls-dr10, griz, size 372, pixel scale 0.262, and
the predicted coordinates. PS1 uses the STScI fitscut service, size 372
and the image name in `ps1-r.csv`. The calibration subsets are from Gaia
DR3 and Pan-STARRS1.

### Recovering the rapid motion hidden inside a burst of Rubin alerts

The high-cadence fields are a useful test of chance alignments. In the COSMOS
region I screened 31,052,345 endpoint pairs after the angular cut, requiring
at least two detections per six-minute bin in the earlier, crowded data
through night 61100. The [counts](measurements/rubin-bursts/counts.csv) include
overlapping combinations. For three exceptionally bright apparent solutions,
the individual alerts show much faster motion in one of the proposed nights.

| Trial | Distant screen (au) | Alerts used for fast fit | Hours | Speed (arcsec/h) | Two withheld errors (arcsec) |
| --- | ---: | ---: | ---: | ---: | --- |
| 989 | 113.16 | 201 | 4.95 | 32.57 | 0.116, 0.105 |
| 965 | 95.02 | 100 | 1.58 | 33.57 | 0.208, 0.268 |
| 1333 | 99.51 | 106 | 1.59 | 31.95 | 0.018, 0.041 |

Run `python rubin_burstreplay.py` with the ephemeris inputs and the
[alert subsets](measurements/rubin-bursts). It fits the distant hypothesis
to individual alerts and a local quadratic in the tangent plane to the
other fast detections from that night. The two points shared between
hypotheses guided selection and are entirely omitted from the quadratic
fit. This is a check on the assignment of those detections. It does not
determine orbital elements for the faster object.

For the wider search run `python rubin_shortbins.py --search` on the output
of `rubin_singlechain.py`, then `python rubin_burstfit.py` and
`python rubin_burstcheck.py`.
All packet times are UTC. The two counters labelled fitted sets include
known matches and variations on the same group.

## The 2025 MF352 identification and G5sd1ur

**Prior identification update, December 16.** The proposed G5sd1ur
orbit predicts all 21 Rubin observations in the 2025 part of the MPC
record for 2015 KO162. This disqualifies the association from our
search for a previously uncatalogued object. It also raises a question
about which 2015 observations belong with those 2025 observations.

[JPL lists 2025 MF352 under 2015 KO162](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2025%20MF352&alt-des=true).
The [MPC record](https://minorplanetcenter.net/db_search/show_object?object_id=2015+KO162)
supplied eight W84 measurements on May 27–28, 2015 and 21 X05
measurements from June 21 to July 20, 2025. I checked them separately.
The earlier screen of nominal orbits at the DECam epochs missed the
connection. The crucial test was to predict the *actual dates of the
published measurements*.

| Fit using DECam observations only | Positions | RMS at the 21 X05 positions | Largest X05 miss | Smallest miss at the eight W84 positions |
| --- | ---: | ---: | ---: | ---: |
| [Original four seasons](https://github.com/Krishiv-Thakuria/wonder/commit/42227cd0ebc8188a46d2c81e5b39eedb2636f70a) | 17 | 0.249″ | 0.418″ | 2,223.97″ |
| Including the 2013 pair and 2019 May 15 | 20 | 0.396″ | 0.554″ | 2,223.97″ |
| Including six 2021 images | 26 | 0.329″ | 0.490″ | 2,223.97″ |

These are related tests on the same 2025 data. The original fit was
published before examining this MPC observation set. Its formal major
axis at the 2025 dates is about 2.12″. All three rows extrapolate
position and motion over the whole Rubin month.

The catalog association is plausible when considered in isolation.
Propagating JPL orbit 3 gives 0.300″ RMS across the 29 MPC positions.
An independent gravitational fit of those 29 gives 0.296″ RMS. JPL
reports 17 observations used, so the latter fit has a different
selection and weights. **An alternative association** includes the
26 DECam positions and the 21 X05 measurements only. It gives 0.173″
RMS, a = 44.350 au, q = 42.540 au, e = 0.0408 and i = 2.269° over
seven observing seasons from 2013 through 2025. The two RMS values
describe different input sets. The evidence for reviewing the linkage
is the prediction of all 21 points from the earlier seasons. The
identity of the body seen on May 27–28 remains an open question.
No catalog change, official classification or submission is implied.
The photometry still does not establish a 400 km diameter.

### Independent motion in the 2021 season

The six i exposures on the night of July 24–25 span 4.44 hours.
The fixed DECam prediction moves at (−1.320, +0.171) arcsec/hour in
east and north. A line through the measured centroids gives
(−1.277, +0.199). Since the centroid windows were centered near the
predictions, I also measured flux directly on the predicted, stationary
and reversed paths. The clipped stack scores are 9.45, 2.63 and 0.77.
Zero of 775 nearby clean tracks match the predicted-path response.
Fourteen of 832 translated paths match or exceed its advantage over a
stationary position. These are comparisons in a crowded field, with
overlapping apertures and shared pixels. They are not Gaussian confidence
levels. The first i exposure was noticed before completing the sequence.

The [full table](measurements/g5-july/responses.csv) includes failed
and weak forced measurements, including negative responses on the
previous night. Close to a catalog source, the first two responses
on that night are −8.78 and −12.54. They offer no positive confirmation.
The 2021 positions used in the fit are all six i exposures in the
log for the later night. The fit uses conservative uncertainty
allowances and assumes diagonal errors.

### Replay the identification

Use the [frozen files](measurements/g5-july) with the ephemeris inputs
from the export instructions.

1. Run `python decam_g5six.py` to reproduce the pixel tests and
   six-season state. The reference i plane uses LS DR10 griz, 372 pixels
   at 0.262 arcsec/pixel, centered on the prediction for 1019496.
2. Run `python decam_g5alias.py --catalog` to reproduce the 2025
   predictions, both gravitational fits and the shortlist comparison.
   The archived [derived astrometry](measurements/g5-july/published.csv)
   uses the MPC get-obs OBS80 response for 2015 KO162. The packed
   labels appear as supplied. The [identification](measurements/g5-july/alias.json)
   is from the JPL SBDB query for 2025 MF352.
3. Inspect [the individual prediction errors](measurements/g5-july/predictions.csv)
   and [the residuals of the proposed association](measurements/g5-july/combined.csv).
   The earlier nominal comparison was repeated on the 26-point arc
   with the same 8,871 SBDB solutions. The nearest approach from
   the 40 shortlisted orbits was 110.67″, also 2015 KO162.

## Searching the Galactic bulge from Kepler

This experiment uses [K2SUPERSTAMP from Cody et al.](https://archive.stsci.edu/prepds/k2superstamp/)
and [MAST channel 31, C92](https://archive.stsci.edu/hlsps/k2superstamp/c9/ch31-c92/).
Run `python k2_validation.py` with a C++17 compiler and the
[packet](measurements/k2-test) to repeat the second-patch test offline.
It includes 384 × 384 detector cutouts from eleven 2016 cadences over
1.839 days. The manifest includes the source filenames and SHA-256
digests through the end of the image HDU. The retrieval script checks
the FITS checksums before square-root encoding unsaturated pixels.

The telescope's changing pointing produces large variations in this
dense field. Five local temporal components, chosen on a different
patch, remove much of the variation. I filtered residuals on the detector
and tested 477 motion hypotheses with the individual image WCS solutions.
The trajectories use [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
barycentric ICRF vectors for [Kepler, target −227](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/IDL/req/naif_ids.html)
every four hours. The code approximately removes the barycentric timing
correction at the field center and includes object light time. The
first screen uses two-body orbits, integer shifts in tiles and a
clipped weighted sum. The score is a ranking statistic.

| Injected electrons per second | Recovered | Planted |
| ---: | ---: | ---: |
| 0 | 0 | 34 |
| 4 | 0 | 37 |
| 8 | 0 | 36 |
| 16 | 1 | 39 |
| 32 | 23 | 36 |
| 64 | 39 | 40 |

The artificial signal was added to real images before removing the
star field. It uses a pixel-integrated Gaussian with 0.69 pixel width,
without additional shot noise. Recovery requires a peak above 6,
within 1.65 pixels at the central epoch and a path RMS under 1.45 pixels.
The real image search had eight peaks above 6 and the reversed-motion
control had six. None is yet an identification. These counts illustrate
why even a high score needs confirmation.

`k2_predict.py` records [the eight paths](measurements/k2-test/hypotheses.csv)
and their [predicted directions](measurements/k2-test/predicted.csv)
before measuring the [eleven interleaved holdout cadences](measurements/k2-test/holdout.csv).
Use the states to evaluate exact observation times. For public data
retrieval, `k2_bulge.py` inspects five channels and `k2_observe.py`
samples 96 cadences in channel 31 with a local copy of the included
`kepler.csv` under `$SKY_DATA/epoch/k2c9`.

### An independent Pan-STARRS test of the 2025 identification

The G5sd1ur fit with the 21 Rubin positions predicts a stronger signal in
2010–2014 [Pan-STARRS1 warps](https://ps1images.stsci.edu/) than either
DECam-only solution. I used no PS1 warp measurements to adjust any of
the three orbits. The 47-position test was added after inspecting the
first two stack scores.

| Positions used for the prediction | Robust contrast | Translated paths equal or higher |
|---|---:|---:|
| First 17 DECam | 3.13 | 1/268 |
| Extended 26 DECam | 3.72 | 0/268 |
| Extended DECam + 21 Rubin | 4.86 | 0/268 |

From 105 unique times, 64 exposures pass the image and weight checks.
57 have usable pixels on the 26-position prediction over 29 UTC dates.
The filter estimates stellar flux relative to local background. Weights
use seeing, image noise, exposure, zero point and an assumed color.
Responses are clipped to ±4 before stacking. Each path is normalized for
available weight. Contrast is relative to the median and scaled median
absolute deviation of shifted paths. These controls can overlap and
share foreground structure. The scores are not Gaussian significances.

2013 contributes most. Omitting the entire year lowers the 26-point
contrast to 2.15 (2/268) and the joint contrast to 2.95 (0/268).
Removing any other single year keeps the joint contrast above 4.2.
An exploratory scan over the leading projected uncertainty of the
17-position fit peaked at +0.50 nominal standard deviations (5.23).
It uses these same pixels. No PS1 centroids have been promoted to
observations. This supports the link to the already designated Rubin
arc and does not settle the identity of the May 2015 W84 positions.

Run `python decam_g5pan.py` to replay all stacks, including year omissions,
from the [frozen samples](measurements/g5-july/ps1). The first three
columns of the last array axis are the fixed predictions in table order.
The rest follow the saved uncertainty grid. Row zero of the offset axis
is the actual path. To repeat from images, use the export ephemerides
and `python decam_g5pan.py --download --images`. This uses the saved
MAST file list, 208-pixel cutouts and the original predicted centers,
then checks the remeasured values against the stored samples.

## K2 C9 follow-up finds fast curvature in three repeat signals

Two of the eight frozen paths repeat on interleaved images. The other six
score between −1.02 and +1.09. A search across 1,126,400 detector pixels
and 482 velocity templates on the original 11 frames also finds a third
signal. Three full-field peaks exceed 7 in the forward search and one
in the reversed control. The full-field and small-patch rankings use
different tile centers. Wide 2 and 3 overlap patch 1 and 2 respectively.

| Wide rank | Initial score | Interleaved score | Translated controls at least as high | Measured positions |
|---|---:|---:|---:|---:|
| 1 | 9.22 | 7.69 | 0/280 | 32 |
| 2 | 8.42 | 5.07 | 0/279 | 34 |
| 3 | 7.12 | 4.37 | 0/278 | 29 |

These interleaved exposures share the same star field and span.
I examined subsequent pixels after the interleaved test. The peaks
systematically leave the predicted tracks. I followed that curvature
using quadratic offsets and local weighted centers in 36 frames across
4.41 days. The following fits are exploratory. Centroids selected
around a fitted curve are correlated.

| Wide rank | Near fit, heliocentric AU | Near RMS, arcsec | Distant RMS, arcsec |
|---|---:|---:|---:|
| 1 | 2.74 | 1.27 | 13.34 |
| 2 | 2.28 | 1.53 | 18.74 |
| 3 | 2.16 | 1.32 | 14.12 |

I sampled spacecraft ranges of 0.4–10 and 25–300 AU, profiling 23 radial
velocities and adjusting both transverse positions and velocities.
Propagation uses bound heliocentric two-body dynamics, solar barycentric
displacement, light time and Kepler's own trajectory. All three distant
fits hit the lower range boundary. The short arc and grid leave large
uncertainty in individual elements. I reject all three as searches for
a distant object based on this curvature. I have not established asteroid
identities. The [later predictions](measurements/k2-test/hold/curve/future.csv)
compare the six fitted paths before testing the next seven cadences.

* Run `python k2_holdout.py` for the [interleaved sample](measurements/k2-test/hold).
  Use `python k2_curve.py` with DE440s for the
  [matched-filter maps, centroids and range fits](measurements/k2-test/hold/curve).
  The response maps include negative and weak visits. The program verifies
  the residuals by propagating the saved state columns.
* From the full MAST frames, use `python k2_blind.py 11 5` in a fresh
  cache after retrieval, then `python k2_holdout.py --freeze` and
  `python k2_curve.py --freeze`. Rebuild forecasts with
  `python k2_future.py --plan`. The three wide paths were ranked before
  the interleaved test. Only the eight patch paths were public at that time.

## K2 C9 across 5.72 days

The next seven [reserved exposures](measurements/k2-test/hold/curve/check.csv)
give near versus distant scores of 3.46 vs 0.38 for wide 1 and 3.50 vs
2.22 for wide 2. Only four and two visits respectively carry usable
weight at the near predictions. Wide 3 leaves the detector with a single
usable near measurement. These are weak checks. I base the rejection on
the measured curvature.

The [32-frame search](measurements/k2-test/hold/long) includes the
original 11 training times and those seven later exposures. It is a new
search of overlapping data. I projected out ten temporal modes per tile
and tried 3,977 motion templates on 1,126,400 anchors. At a score over
5.5 there are 1,116 forward peaks and 960 reversed peaks. Above 7 the
counts are 12 and 6.

Eight of the 12 forward peaks pass within 2.6 pixels of one of the three
foreground tracks on at least four usable dates. Omitting those visits
reduces all eight interpolated scores below 5.5. The strongest remaining
peak, trial 2, has a fixed-path score of 9.91 with most of the signal in
one part of the sequence. A new curved track follows it through 27
images. A near solution around 2.15 AU fits with 1.62 arcsec RMS, versus
33.16 arcsec for the best distant solution on the grid. Removing visits
near this fourth track reduces trial 2 to 1.65. The fits illustrate how
a short part of a curved trajectory can look like a slower object.

The remaining high peaks, 7, 11 and 12, need separate data. I saved all
1,116 models before evaluating the other time samples on these paths.
The [planned split](measurements/k2-test/hold/long/plan.csv) interleaves
two further groups. Eleven group B images were already used in the
short-baseline experiment. The archive entry for 1722 has no reference
direction and quality word 32800. It is excluded.

* Run `python k2_fourth.py` and `python k2_long.py` with the export
  ephemerides to reproduce the fourth fit, crossing counts and the
  seven-frame scores offline. The maps are normalized filter outputs.
* To repeat the image search, populate the cache as above, then run
  `python k2_blind.py 32 10` in a clean output directory,
  `python k2_future.py --save`, `python k2_fourth.py --freeze`
  and `python k2_long.py --freeze`. The three earlier fits must be
  present. Only run the freeze commands to rebuild derived products.

## K2 trial 486, a prediction for an earlier interval

Trial 486 is an unresolved moving signal. No distance, diameter or
discovery is established. I compared the fixed 1,116 models with the
first 27 additional usable frames available from the two interleaved
groups. In this section A means the original 32 and B means these 27
additional frames, including times from both planned groups. The
[files](measurements/k2-test/hold/long/trial486) list their exact members.
The earlier 11-frame cutout test covered a different detector region.

After omitting close crossings by the four fitted foreground paths, two
of 1,116 validation scores exceed 4. Trial 486 is the strongest by
combined score among paths with at least 18 unaffected training frames
and over 55% usable validation frames. It has a positive response over
0.45 in 21 of 24 weighted B frames. The two groups sample the same
crowded sky at similar times. A systematic feature could repeat in both.

| Position and velocity | A score | B score |
|---|---:|---:|
| Original template, interpolated | 5.20 | 4.50 |
| Adjusted using only A | 6.22 | 5.30 |
| Adjusted using only B | 6.01 | 5.42 |

The adjustment is a bounded fit of detector position and linear motion.
In the joint fit, the response peaks within one pixel of the original
path. The combined score 8.17 includes the fit and selection. It cannot
be interpreted as an independent confidence level.

At TDB MJD 57566.536894 the joint apparent direction from Kepler is
approximately (269.63740°, −28.69956°) with east and north rates of
(−2.425, +0.032) arcsec/hour. Holding this motion fixed, I tested a
grid of ranges and radial velocities. The 2,180 bound solutions span
28.8–55.0 AU from the Sun. This is a grid extent, not a credible
interval. Even the nine zero line-of-sight velocity examples yield
scores between 7.79 and 8.16. Their
[forecasts](measurements/k2-test/hold/long/trial486/forecast.csv.gz)
differ by up to about 32 arcsec at TDB MJD 57557. The next tests use
the remaining interleaved visits and an earlier six-day window.
These forecasts precede inspecting trial 486 on either sample.

Run `python k2_lead.py` and `python k2_486.py` to repeat the local
adjustments and range scan offline. To reproduce the measurements from
the archive, use the saved manifests and the earlier channel 31 collection
instructions. The original comparison was `python k2_groups.py BC 9`
with only the 27 listed B exposures present outside the first 32.
For an exact rerun with a larger archive pass the saved B indices to
`k2_groups.inspect("BC", 9, only=indices)`. Use
`python k2_lead.py --freeze` to regenerate the local maps and
`python k2_486.py --save` to write new forecasts. The additional
earlier window is collected separately by `python k2_extend.py`.

## Four seasons combining SkyMapper DR4 and ZTF

I searched 77 mixed fields with 177,412 input rows counting field
overlaps. Each trial needs four distinct seasons. The native search
evaluated 582,336,113,859 combinations at its last preliminary geometry
cut. These share observations. It returned 785 coarse solutions.
Refinement and photometric cuts yielded 319 fits. The gravitational
prediction screen compared 1,194,012 other rows more than half a day
from the seeds. There were no unshifted matches within 2.5 arcsec,
and four across eight shifted controls.

The individual exposure audit obtained 1,737 measurements for 1,069
of the 1,114 distinct seed identifiers. Of 319 trial sets, 44 lack a
usable group, two reuse an exposure and 273 admit numerical fits. Five
pass the additional cuts on bound motion, perihelion over 10 AU, RMS
below 0.34 arcsec, maximum residual below 0.73 arcsec and magnitude
range under 1.5. All five fail further checks.

| Field and row | Individual RMS | Evidence against a distant moving body |
|---|---:|---|
| 14 / 22 | 0.224″ | Both ZTF23abtuibx difference detections are negative |
| 16 / 3 | 0.339″ | Four separate known bodies explain the four groups |
| 17 / 1 | 0.302″ | 9395 and 18092, including both ZTF detections of Reinhold |
| 50 / 5 | 0.320″ | Asteroid 441516 at the shared 2015 SkyMapper position |
| 50 / 6 | 0.197″ | Same 441516 observation and no expected PS1 signal |

For 16 / 3, SkyMapper positions match 312369 and 46726 within 0.37″.
The ZTF pairs match 206785 and 268907 within 0.67″. Field 50 row 2
was promising using group coordinates but loses a SkyMapper source
at the exposure quality cut. Two other exposures there match 73114.
These checks use [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)
for identification and [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
for predictions at Q55 or I41 at the measurement times.

I also tested 20 [Pan-STARRS1 warps](https://ps1images.stsci.edu/)
on the two apparent four-season solutions with good predicted
coverage. Nine images for 50 / 6 and five for 16 / 3 have usable
central pixels. No predicted center exceeds 2.12 in local noise units.
No peak in the search radii exceeds 3.45. The simple photometric
model predicts responses of at least 14 and 23 respectively, subject
to color and brightness uncertainty.

The [replay files](measurements/mixed-four) include the full list of
refined states, raw exposure queries for those groups, background
checks and the individual fits. With the ephemeris inputs, run
`python sky_fourfit.py`, `python sky_fourid.py` and
`python sky_fourwarp.py` to repeat these tests offline. The fit
status column records incomplete groups. Use the sign of
`isdiffpos` in the associations table to distinguish positive and
negative difference detections. To repeat the wider search with
the original survey caches, use `sky_jointfour.py`, the `one`
routine in `sky_jointtest.py` and `sky_edgeaudit.py` with
the mixed-four output folder.

## June 2015 test of the 2015 KO162 identification

I checked a second location in each of W84 exposures 453597, 453606
and 453615 on June 24. CCD 24 contains the predicted location
of the nominal 2015 KO162 solution. The three images span 99 minutes.
I found no convincing moving source there at the reported brightness.

At each image time I measured both the JPL orbit 3 prediction and the
independent gravitational fit to the 29 positions grouped by the MPC.
The fitted prediction in the middle exposure is (236.591764°,
−18.706292°). The JPL direction differs by 2.38 arcsec. The refit
has formal one-sigma axes of 0.10 and 3.67 arcsec.

* The difference-image responses at the JPL prediction are 0.25,
  −1.22 and −1.63. At the refit they are 0.41, 2.12 and 0.68.
* After adding 0.3 arcsec in quadrature for registration and other
  common errors, I sampled 2,113 translations within the refit's
  three-sigma ellipse. No path has a weakest response over 1.15.
  The search of 68,075 bound example states fit to May alone yields a
  maximum weakest response of 1.85. This latter grid samples ranges
  and radial velocities, holding the other coordinates at their best
  fit for each pair. It does not cover all allowed position errors.
* I planted point sources on 20 separated test tracks in four batches.
  At a rough r-equivalent magnitude of 22.6 all 20 have all three
  responses above 3. The counts are 19/20 at 23.6 and 1/20 at 24.4.
  The broad VR exposures use local PS1 r standards. These tests reuse
  the same images and neglect color terms and source photon noise.

An earlier screen searched the first and last frames alone. One
strong last-frame signal near the May family did not repeat at the
predicted location in the middle exposure. A weaker pair had plausible
relative motion, but only 1.52 in the middle image. I retain neither
as a usable measurement. The predictions are conditional on the
association and its measurement errors. The original published May
magnitudes vary considerably, and a substantially fainter or offset
object could be missed. These negative results leave the actual
identity of the eight May detections open.

Use `python decam_konominal.py --verify` with the ephemeris inputs and
the [image and test packet](measurements/g5-july/ko15) to repeat the
catalog screen, artificial sources and endpoint search. The cropped
images preserve the original compressed-extension checksum and SHA256
as well as the local FITS checksum. For a new retrieval,
`python decam_ko15.py 453597 453606 453615` extracts those extensions
from [NOIRLab's archive](https://astroarchive.noirlab.edu/).

### Trial 486 brightness and tests reserved in advance

I subtracted pixel-integrated artificial Gaussian sources on the predicted
track, starting from the original images and repeating the temporal
filter. Interpolation to zero response with a 0.69 pixel Gaussian
sigma gives 12.83 electrons/s in A and 13.17 in B on template 0.
Changing the assumed width to 0.56 or 0.84 pixels moves the estimates
to roughly 11 or 16 electrons/s. This approximate photometry uses no
color measurement. The central value gives Kp about 22.37 for an
assumed zero point of 25.15, midway through the 25–25.3 aperture
range reported by [Aigrain et al.](https://academic.oup.com/mnras/article/447/3/2880/2892909).
It is not a local channel calibration.

The [size examples](measurements/k2-test/hold/long/trial486/conditional.csv)
use the [JPL size relation](https://cneos.jpl.nasa.gov/tools/ast_size_est.html).
For illustration only, equating Kp to zero-phase apparent V gives
about 192 km at 35.3 AU or 418 km at 51.8 AU for visual albedo 0.08.
The latter example is highly retrograde. The measurements do not justify
choosing it over the smaller solutions. No 400 km lower bound follows.

The 36 remaining visits with a reference direction are divided by
time into two sets of 18, C (later) and D (earlier). The new interval
preceding the original six days is split into two interleaved sets of
18, E and F. Each test uses seven temporal modes, the nine frozen
templates and translated controls. The quantity of interest is the
score at each prediction. I also compare the best across all nine
ranges with the best across those same ranges for each control.

Run `python k2_flux.py` and `python k2_size.py` for the saved
measurements. Use `python k2_flux.py --measure` to repeat the
subtractions with the original 59 images. The independent tests are
implemented in `k2_reserved.py`. The Earth-view cutout program
`k2_ground.py` targets CCD regions intersecting the full grid of
Kepler solutions, including the four 300-second g exposures
547328–547331 in NOIRLab program 2016A-0951.

### Trial 486, a specific prior-object hypothesis

Set C, 18 previously unused visits, scores 2.75–2.94 along the
nine fixed paths. None of 245 common control offsets scored as
high when maximizing over those same paths. That local rank has
no correction for the original all-channel selection. For the
middle template, 11/16 usable samples have positive sign and 10/16
exceed 0.45. The score is 2.27 to 3.06 when omitting one frame.
Reproduce with `python k2_reserved.py C ABC`.

The closest nominal orbit at the middle K2 epoch missed by 4,408
arcseconds in 18,428 comparisons, counting records in both catalogs.
A different test suggests a possible identification with
[2026 NA6](https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=2026%20NA6).
The [MPC measurements](measurements/k2-test/hold/long/trial486/na6/x05.csv)
at X05 span only July 6–13, 2026. The nominal orbit misses the
K2 sky position by about two degrees. Using the K2 motion to search
at the observed dates instead finds a nearby family member.
A gravitational fit adjusting all six parameters can accommodate
both data sets approximately.

The two spacecraft constraints are directions on the 41 AU
template at the first and last A epochs, assigned 1.5 arcseconds
each. They summarize a fitted image path and are correlated.
For the six MPC points I tried five assumed uncertainties.
At 0.10 arcseconds per coordinate, the maximum residuals are
2.51 arcseconds for K2 and 0.16 arcseconds for X05. The fitted
barycentric distance in 2016 is 34.26 AU. With that orbit fixed,
the K2 scores are 5.39, 5.02 and 2.49 on A, B and C respectively.
A and B informed the fit. C is a check inside the same time span.

I am treating this as a possible prior identification. It does
not support a new object claim. The [predictions](measurements/k2-test/hold/long/trial486/na6)
for earlier K2 images and W84 in June 2016 use the 0.10 arcsecond
fit. Ellipse axes are formal one-sigma values in arcseconds.
The time span and image systematics make independent tests essential.

* Run `python k2_na6.py A B C ABC` for a local replay with DE440s,
  observatory codes, the saved K2 patches and the six X05 points.
  `--freeze` re-creates predictions using the original inputs.
  The MPC OBS80 response for 2026 NA6 had SHA256
  `2591feb532d6915f6a9fac7c5c3363529c9ec9e07f2c301ff3cd6f3010fe0ff1`.
* Run `k2_identify.py` in an empty identification cache with
  Distant.txt and the SBDB selection in `decam_g5jpl.py` for the
  nominal comparison. This integrates 9,557 MPC and 8,871 JPL
  entries. 2002 PD153 lacked a JPL mean anomaly. Pluto uses the
  DE440s system barycenter. Catalog snapshots change over time.
* Run `k2_epochprior.py` for the approximate two-body reverse
  screen at 26,925 date endpoints. Dates lacking month or day
  are omitted. `k2_trackprior.py --compare` narrows JPL matches
  with approximate endpoint constraints before testing selected
  objects using actual measurements. A failed fit or a wide nominal
  miss alone cannot establish novelty.
* `k2_previous.py` collects the earlier interleaved G and H visits
  listed in `na6/previous.csv` for a wider time baseline.

### Independent earlier K2 images and the leading identification

The 18 E visits extend the test to MJD 57557–57563. At the
nine fixed paths derived from A and B alone, 36 of 241 common
control shifts scored at least as high as the best unshifted
path. All seven paths with ranges of 34.5 AU and above had
negative scores. These particular paths assumed zero radial
velocity. Their failure does not reject every object at those
distances.

The frozen 2026 NA6 orbit scored 1.48 on E with 13 of 268
nearby controls as high. On C it scored 2.49 with 3 of 256 as
high. The combined CE score is 2.89, with 1 of 262 as high.
C was already available at the time of the prior-object test.
Treat this as local consistency information. The E signal on its
own is weak.

For a sensitivity check I inserted 13-electron/s sources at
nearby offsets in the original frames and repeated the temporal
and spatial filters. The 10th, 50th and 90th percentiles were
1.39, 2.96 and 4.18 for the 76 E injections with enough
usable samples. The corresponding C values were 1.79, 2.99 and
4.40 for 74 injections. Source profiles and response vary across
the field.

[Endpoint tests](measurements/k2-test/hold/long/trial486/na6/endpoint-fits.csv)
included 163 JPL objects after the proximity screen and exclusion
of Pluto. 2026 NA6 was the closest joint fit. For the
[ten comparisons using individual MPC observations](measurements/k2-test/hold/long/trial486/na6/individual-fits.csv)
I assigned 0.6 arcseconds to ground measurements and 1.5
arcseconds to the two K2 trial positions. Fitting 2025 ML398,
the next closest by endpoints, gave 5.27 arcseconds RMS at K2
and 1.80 on the ground. Some poor fits are unbound. The energy
column is the ratio of squared speed to squared escape speed.

Run `python k2_reserved.py E` and
`python k2_na6test.py C E CE ABCE` on the published patches.
Use `python k2_na6test.py C E --inject` with the original visits
for the sensitivity tests. `k2_trackprior.py --raw` requires the
MPC OBS80 parser and original MPC inputs, with a read-only
lookup on cache misses. The individual-measurement and
endpoint screens use different weights and numbers of data
points. Compare fits within each table.

### Blind recovery in a 91-image K2 patch

The next search uses 16 local temporal modes, masks 3.1 pixels
around four tracked foreground objects and accumulates compact
integer-valued filter responses. In a patch comparison against the
floating-point search the median absolute score difference above
2.5 was under 0.01. The refinement returns to floating-point
samples and fits both position and angular velocity. The peaks
remain subject to selection effects.

For a test around trial 486 I used 91 available images, a
256 by 256 pixel region and 4,086 orbits. The highest peak was
0.63 pixels from the predicted location with integer score 9.83.
Among the 170 highest peaks retested, this was the only one to
exceed 6 after refinement. Its interpolated score was 9.41, with
quarter scores of 5.01, 3.74, 4.19 and 5.84. Removing the four
largest positive contributions left 7.92. This repeats a search
on overlapping data. It supports the presence of a signal but
cannot identify it independently.

In a separate pass I inserted sources at 138 positions in that
patch. Recovery required a peak above 5.5 within 1.75 pixels of
the central position. One of the 8-electron/s locations already
had a passing peak in the original images.

| Electrons/s | Positions | Recovered | Above 7 |
| ---: | ---: | ---: | ---: |
| 0 | 27 | 0 | 0 |
| 6 | 22 | 7 | 2 |
| 8 | 25 | 9 | 3 |
| 11 | 21 | 19 | 12 |
| 14 | 20 | 20 | 19 |
| 20 | 23 | 23 | 23 |

[Per-source measurements](measurements/k2-test/hold/long/trial486/sensitivity-91.csv)
and [refined peaks](measurements/k2-test/hold/long/trial486/refined-91.csv)
are included. Run `python k2_dense.py --test` for numerical tests,
`python k2_sensitivity.py` for a new injection pass, and
`python k2_dense_refine.py --test` to remeasure the original
peaks from the images. The 95-frame search uses `python k2_dense.py`
and `python k2_dense_refine.py forward reverse`. It excludes
index 1722 from `k2_observe.keys()` because the reference
direction is missing. The patch test also excludes indices 1618,
1627, 1635 and 1644.

### K2 486 and the full 173-image follow-up

I tested the fixed 2026 NA6 hypothesis through the earlier part of
C9b. Together the eight groups cover MJD 57536.704–57569.418.
A and B supplied the 486 position and motion. C was available before
choosing the particular catalog association. D through H were
tested after the joint prediction was saved. The interleaved
groups have separate exposures and separate temporal filters,
but nearby paths can pass the same stars or detector defects.

| Visits | Images | Usable | Positive samples | Fixed score | Offsets at least as high |
| --- | ---: | ---: | ---: | ---: | ---: |
| D | 18 | 16 | 12 | 2.61 | 4/250 |
| E | 18 | 13 | 7 | 1.48 | 13/268 |
| F | 18 | 14 | 6 | 1.27 | 25/262 |
| G | 21 | 16 | 13 | 2.36 | 3/262 |
| H | 21 | 19 | 15 | 1.99 | 5/250 |
| G and H | 42 | 35 | 28 | 3.08 | 1/238 |
| E through H | 78 | 62 | 41 | 3.58 | 0/239 |
| D through H | 96 | 78 | 53 | 4.40 | 0/221 |
| All groups | 173 | 147 | 114 | 8.75 | 0/169 |

Here positive means above zero. The different threshold of 0.45
in the template score tables is a separate statistic. These scores
are weighted filter outputs. Neighboring offsets are correlated and
the number of trials in the larger search is substantial. Do not
interpret the ranks as discovery probabilities.

I also checked the local K2 astrometric reference against the
[ESA Gaia archive](https://gea.esac.esa.int/archive/). Of 36,356
Gaia DR3 records brighter than G = 16.5, 253 passed the brightness,
isolation and astrometric quality filters. For each visit I estimated
a translation from up to 60 nearby usable stars after propagating
their proper motions. Applying those translations to the predicted
path gives 4.08 for D through H and 8.71 for all groups. The fixed
prediction still recovers a signal. The identification with 2026 NA6
is plausible, although the early images individually give modest
scores and other orbit solutions remain possible. I exclude 486
from any novelty claim.

Use the [saved measurements](measurements/k2-test/hold/long/trial486/na6)
and the following commands to replay the tests without downloading
the original images.

```sh
python k2_na6test.py D E F G H GH EFGH DEFGH ABCDEFGH
python k2_epochs.py AB CD E F G H EFGH DEFGH ABCDEFGH
python k2_register.py ABCDEFGH GH EFGH DEFGH CDEFGH ABCDEFGH
```

With the source images, use `k2_register.py ABCDEFGH --stars` to
repeat the Gaia calibration. The original query response had SHA256
`e456f92680ca23ba484c780756b49b721799dc4b08364f4a733da3474dafff82`.
This work uses data from the European Space Agency mission Gaia,
processed by the Gaia Data Processing and Analysis Consortium.
The code also includes the earlier C9a visit selection and a way
to retain W84 primary-header calibration values during extraction.

### Full 95-visit search and forecasts for an earlier observing campaign

I searched 4,100 motion templates on channel 31 over 5.824 days
using the 95 visits. At a score threshold of 5.5, the integer
search found 468 forward peaks and 412 reversed peaks. After
subpixel refinement, 21 forward and 23 reversed peaks exceeded
6. The four reversed peaks above 7 occupy one small region and
each receives most of its score in a single quarter. Such
contaminants make score alone unreliable.

Of the 468 forward peaks, 453 admitted bound templates on
a 25–400 AU grid at zero radial speed with the fitted transverse
motion. The 15 others are unresolved under this restriction.
I tested 65 ranges per motion on the four reserved groups E
through H. I kept only paths with at least seven usable visits
in each group and at least 42 overall. All four groups must
use the same range and a common orbit. The translation controls
receive the same maximization over ranges. The combined ranking
weights the two scores by the square root of their image counts.
These are comparisons, not Gaussian significances.

| Earlier score above | Paths | Mean per translated sample |
| ---: | ---: | ---: |
| 2.5 | 31 | 23.15 |
| 3.0 | 6 | 8.15 |
| 3.5 | 1 | 1.70 |
| 4.0 | 0 | 0.20 |

Of 301 covered trials, 71 are positive in every quarter of the
original search and every earlier group at the selected range.
The top combined result is the same signal as 486, now called
trial 1 in the 95-visit list. Trial 349 is second, with original
score 5.42 and earlier score 3.72 at a range of 54.43 AU.
The illustrative orbit is nearly polar. The control results
allow an accidental association at this level. There is no
evidence yet for a particular diameter, multiple seasons or
novelty.

I froze the [top 25 orbits](measurements/k2-test/hold/long/dense/c9a-models.csv)
and [C9a positions](measurements/k2-test/hold/long/dense/c9a-sky.csv.gz)
before testing them on channel 31 in C9a. I also began a second
field on channel 32. The 95-image list uses a new trial number
sequence. In the [joint table](measurements/k2-test/hold/long/dense/common.csv)
`-inf` denotes no qualified earlier path. Model columns in those
rows are placeholders.

Use `python k2_dense_joint.py` for an offline replay of the
common-range ranking from the published component sums. For
the original-image analysis, run the 95-visit search and
refinement above, then the following commands with the earlier
images from `k2_extend.py` and `k2_previous.py`.

```sh
python k2_dense_future.py --freeze --save
python k2_dense_previous.py --reduce --save
python -c 'from k2_dense_previous import *; z=pd.read_csv(deep/"range-grid.csv.gz"); [search_block(k,z) for k in "EF"]'
python k2_dense_joint.py --generate
```

The first two scripts also give exploratory rankings allowing
the ranges for EF and GH to differ. Only the common-range test
feeds the new predictions.

### Ground-based test of the 2026 NA6 hypothesis in June 2016

The independent ground check is inconclusive. Three 300-second
DECam g images (547329–547331) from [NOIRLab](https://astroarchive.noirlab.edu/)
program 2016A-0951 passed the archive MD5 and relevant raw FITS
checks. The predicted displacement from the first to last of
these is only 2.48 pixels compared with a point-source width
around 4.5 pixels FWHM. Subtraction against the much later
547513 exposure cannot test the center because of a CCD gap.
Subtraction against 645441 shows large residuals near a masked
bright star. I did not count those as detections.

The primary test uses the three deep exposures alone. After
matching the images I compared the positive and negative sides
of the expected motion in each pair. The exact forecast scored
1.12. The largest scores inside the formal three-sigma ellipse
overlap bright sources. Of 1,949 trial pixels in the ellipse,
1,570 had enough overlapping coverage and 1,116 also passed a
diagnostic cut on the local background. This cut excludes
locations where the smoothed intensity exceeds the field's
20th percentile by at least 350 counts in any image. I chose
it after seeing the bright-star residuals. No retained location
scored above 5. Correlated pixels and the reuse of exposures
within pairs preclude simple significance estimates.

Scaling the July 13, 2026 X05 g point by the two modeled
distances gives g = 23.34 for June 2016 if phase and rotation
are ignored. I inserted Gaussian sources trailed across each
exposure on a 9 by 9 grid and repeated the subtractions. At
78 usable positions the number scoring above 5 was 4 at
g = 23.84, 27 at g = 23.34 and 48 at g = 22.84. The median
score gain at the predicted brightness was 4.76. The exact
center reached 5.87 with the source added.

**Supplementary test only.** The full 547328 archive failed
the expected MD5 on two transfers. Both gave
`0c0732f340569c11b0960719a7c6a7e4`. I found an extension
starting off the FITS block boundary elsewhere in the file.
The original primary header and CCD 35 passed raw checksums,
including reconstruction of the stored checksum strings and
independent DATASUM checks. Astropy's checksum on reserialized
headers differed. The provenance table records the failure of
the full archive check. Adding CCD 35 gave 0.78 at the exact
position, no score above 5 in the retained ellipse and 47/78
injection recoveries at the predicted brightness.

Run `python k2_motion_replay.py` with the [registered image
patches and test results](measurements/k2-test/hold/long/trial486/na6/earth)
to verify both experiments. To build the primary test from the
archive, run `python k2_ground.py 547329 547330 547331` followed
by `python k2_motion_test.py 547329 547330 547331 --save`.
`k2_547328.py` isolates the supplementary chip only for the exact
file described here. `k2_reference.py` and `k2_parallax.py` cover
the additional reference-image checks.

## Trial 349 in the 95-frame search

The second-ranked path in the frozen list has a nearly polar
trial orbit at 54.43 au from Kepler and 55.22 au from the Sun.
The 95-frame group L gave a fixed-path score of 5.34. The
nonoverlapping E, F, G and H groups gave 1.08, 2.39, 1.87 and
2.04. Of 160 usable measurements, 109 were positive and the
combined score was 6.50. Selection used all five groups.
The earlier control experiment predicts about 1.7 paths with
an earlier-group score above 3.5 by chance. Only one passed.
This is an exploratory lead with a substantial false-alarm risk.

I subtracted synthetic moving sources of 4, 8, 12 and 16
electrons per second from the original pixels and repeated
the reduction. The scores crossed zero at 3.11 to 7.03
electrons per second. Weighting by squared response to a
12-electron-per-second subtraction gives 5.66 and Kp ≈ 23.27.
This estimate is subject to selection and PSF errors. If
zero-phase V equals Kp, H ≈ 5.88. The corresponding diameters
are 443, 314 and 237 km at geometric albedos of 0.04, 0.08
and 0.14. Reaching 400 km requires an albedo at or below
0.049 under these assumptions. Neither distance nor reflectivity
has been measured independently.

The nearest of 18,428 comparison orbits at the central epoch
was 2,494 arcsec away. Comparing the 65 original range templates
to 26,925 catalog endpoint rows gave a minimum of 766 arcsec.
The nominal gravitational path had no 15 arcsec preliminary
match in the unlinked observations. Orbit uncertainty and
catalog coverage prevent an inference of novelty.

Replay the [series, flux tests and comparisons](measurements/k2-test/hold/long/dense/t349)
with `python k2_349.py EFGHL` and `python k2_scale349.py`.
Use `--measure` on the former to repeat the pixel tests with
the cached images. `python k2_349prior.py --save` uses the
catalog caches and the original range grid. `k2_c9a_test.py`
scores the frozen models and the 2026 NA6 comparison path
on the reserved I and J groups. `k2_additional.py` selects
two disjoint groups K and M of 30 exposures each between G/H
and E/F for another fixed-path check.

## A second Kepler field and a fixed prediction for 63 new images

I repeated the blind search on the available part of K2 C9b
channel 32. The first 32 visits span 5.721 days. I compared
3,993 motion templates per direction on the 888 by 947 pixel
rectangle. At the 5.5 cutoff the integer search returned
887 forward and 901 reversed peaks. After subpixel fitting,
27 forward and 46 reversed scores exceeded 6. None reached
7 in either direction after refinement. The excess in the
reverse control argues against treating a single fitted
peak as strong evidence.

Of the 887 forward tracks, 871 allowed a nominal bound
solution at zero barycentric line-of-sight speed. For
each I saved nine range samples. To avoid selecting distance
on noise I will test only the central template (path 4,
zero based) on 63 more images interleaved over the same
week. At the first and last of the 32 visits, separations
between the extreme templates were under 0.85 pixel.
The three reserved groups P, Q and R have 21 images each.
The primary score uses all three, requiring at least 10
valid samples in each and 36 total. Each path has up to
48 translated controls. The groups share sky and observing
conditions, so they only test repeatability within this week.

The [saved peaks, time series, states and split](measurements/k2-test/channel32)
precede validation. Run `python k2_channel32.py` for images,
`python k2_second.py 32` for the search, and
`python k2_second_test.py --plan` then
`python k2_second_test.py --monitor` to evaluate reserved
visits as they become available.

## Two independent checks and a 33-day curved-path search

**Earlier C9a visits.** Of the 25 fixed paths and 2026 NA6,
13 had at least 13 usable measurements in group I. None
scored 2 or higher. Trial 349 gave −0.368 on 21 measurements,
with 154 of 241 translated paths scoring at least as high.
I added Gaussian point sources at the estimated 5.66 electrons
per second to the raw pixel series and repeated the entire
local reduction. The central score rose to 1.451. Among 79
eligible offsets ten pixels apart, 27 passed 2 and five
passed 3 after injection. Three scored at or below the actual
central value. The low score weakens the case for the exact
trajectory. A high detection threshold would also miss many
real sources of this brightness.

**Second field.** Of 865 usable predicted paths, 500 gave
positive scores in P, with five above 3. Translated paths
predict 1.47 above 3. To assess correlation with selection,
I repeated the calculation on the reverse peaks. I reversed
the fitted detector corrections before generating the range
grid, then reflected the central predictions about the fixed
sky positions. Of 878 eligible reverse tracks, 504 were
positive and seven exceeded 3. Both groups have positive
mean scores, 0.252 forward and 0.188 reverse. Repetition
over adjacent exposures can give a misleading impression
of significance against translations alone.

Use `python k2_c9a_test.py I`, `python k2_test349.py I`,
`python k2_second_test.py P` and `python k2_reverse32.py P`
for the [earlier frames](measurements/k2-test/hold/long/dense)
and [second detector](measurements/k2-test/channel32).
The preselected K exposure 1242 lacks a pointing direction
and has QUALITY 32800. I excluded it without replacement.

**Month-long experiment.** I am now searching the combined
173 exposures G, H, E, F and L on channel 31 over 32.71 days.
This reuses the earlier search data. It can recover signals too
weak in L alone. I use a grid in inverse distance and two
transverse velocity components, taking account of the curvature
of Kepler's trajectory. QR decomposition of the linearized
track differences defines an RMS pixel metric after removal
of the mean offset. Two interlaced cubic grids select
7,373 templates from a low-discrepancy sample of prograde
trajectories at 48–260 au from Kepler. This is a restricted
velocity family with zero initial radial component relative
to the barycenter. On 512 independent simulated tracks using
the actual exposure times, optical projections and light
travel delays, the median RMS mismatch was 0.328 pixel and
the 99th percentile was 0.549. This measures the geometric
approximation before rounding and detector tiling.

The [headers, tests and search grid](measurements/k2-test/month)
support `python k2_month_verify.py` offline, including a
comparison of the compiled summation with direct array sums
and a synthetic test of the subpixel fit in both directions.
For the full search, run `python k2_month.py --search`
and `python k2_month_refine.py --monitor` with the same
G, H, E, F and L images as above. The search keeps local
maxima above 5.6 with at least 106 weighted samples, then
refits up to 1,500 per direction. I will score fixed tracks
on the disjoint I, J, K and M images. Some of these images
have already been used to test the separate 25-path list.

## A second season for the unresolved field 38 track

The December 16 [MPC isolated observations archive](https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz)
contains four Rubin positions under RL025Qf on two nights
in 2025. They support the [four 2026 positions previously
saved for field 38](measurements/winter-38-positions.csv).
The 2026 arc alone predicted those 2025 positions within
8.4 arcsec, with formal major-axis uncertainty about
28 arcsec assuming independent 0.13 arcsec errors.

A gravitational fit to all eight positions on six nights
spans 467.80 days, with RMS residual 0.098 arcsec and maximum
0.211 arcsec. The nominal barycentric distance at MJD
61253.31 is 38.16 au, semimajor axis 45.83 au, perihelion
37.68 au and inclination 10.09 degrees. Leaving out one
night at a time gives a worst offset of 2.10 arcsec on the
last date, down from 75.8 arcsec in the earlier four-date
test. Its predicted major-axis uncertainty on that date
is still 8.60 arcsec. No additional match was found in
the 8,809,284 modern rows of the initial archive. The nearest
nominal MPC distant-object prediction on the first date
was 1,225 arcsec away. Neither check establishes novelty.

The median approximate absolute magnitude is 7.81, using
band offsets, the central distance and no phase correction.
At 0.04 geometric albedo this suggests about 182 km.
I count this as a proposed association across two seasons,
well below the size sought here.

### How I found it

Differencing the latest two snapshots as multisets, ignoring
only line numbers, yielded 14,510 new and 6,650 removed optical
measurements. Of the additions, 12,066 were from Rubin.
I compared additions at supported observatories to 52,466
distinct bound hypotheses from 314 saved tables. These
include rejected and overlapping models. The only hits
within ten arcsec were the four RL025Qf measurements.
Separately, I screened multi-night names for slow apparent
motion, profiled distance and fitted 46 selected groups
under a radial velocity prior. Twenty passed the permissive
bound, distance and residual filters. The brightest nominal
solution, RL025RW, has just two nights. The formal distance
uncertainty of 56 au is nearly as large as its 61 au estimate.

The [data and fitted states](measurements/dec16) include the
full eight-position input, covariance, omitted-night results,
the 46 groups and the list of searched tables. Replay the
two-season fit with `python daily_qf.py` and the 46 orbit
fits with `python daily_fourfit.py --replay` after preparing
the solar system inputs. For the original screen use
`daily_four.py --snapshot` after the third snapshot,
then `daily_fourfit.py`, `daily_candidates.py` and
`daily_qf.py --local`. The public files change. The
December 15 and December 16 ITF SHA-256 digests were
`f773f0eaa9ad9152eee47981099efd4783cee3e687fa6f25ef59f36d4a200cba`
and `b12bf105f4e7d5b16505ca2232089617d5530c39b5af2c5a217277865e112158`.
The latter file's Last-Modified header was 2026-12-16 22:28:11 UTC.
