# 2022 OC in archival ZTF images

**Candidate arc extension for independent review.** A moving source follows the predicted track of the condition-9 Mars crosser 2022 OC. The public MPC record checked on 2026-12-12 contained 34 positions over three days, all outside ZTF. The additional measurements are from 2022 July 4 through August 3, a span of 29.98 days within the same apparition. This is an archival identification. A return at a different apparition and MPC confirmation remain open.

[Follow-up on identity](IDENTITY.md) compares the candidate to other cataloged asteroids and tests the ZTF-only orbit against the original observations.

## What the withheld images showed

The frozen fit used 34 historical observations and 11 ZTF centroids. In all 15 reserved ZTF images over eight nights, a positive difference peak passed the published gate. Comparing the same centroids to both predictions gives the following radial errors in arcseconds.

| Prediction | Median | RMS | Maximum |
| --- | ---: | ---: | ---: |
| JPL solution 1 | 9.139 | 12.967 | 22.021 |
| Frozen 45-point fit | 1.180 | 1.228 | 2.098 |

[Blind test measurements](evidence/validation.csv) · [July 4–10](evidence/primary-1.png) · [July 10–29](evidence/primary-2.png) · [July 29–August 3](evidence/primary-3.png)

No common translation among 20,000 local trials passed the peak prefilter on all 15 images. The plus-one estimate is about 0.00005 under this particular null. The original selection used the known track and image quality, so this is a local check only.

The [post-test orbit](evidence/refit-ZTF.json) fits [26 ZTF centroids](evidence/astrometry-ZTF.csv) with 0.248″ radial RMS and the original 34 MPC positions with 0.654″ RMS. The fitted semimajor axis is 2.61131 ± 0.00057 au (formal). Inspect July 10 at 08:30 UT, which has the largest ZTF refit residual at 0.83″. The two template reductions agree to 0.13″ in 13 of 15 images. On August 3 at 06:29 UT they choose different peaks 2.78″ apart. The supplementary PS1 choice leaves a 2.50″ residual against its own post-test orbit. Treat that choice as suspect. All scores retain the original measured peaks. No double counting of the two reductions.

## Reproduce the test

Run `python3 verify.py` from this folder with only the standard library. It checks the frozen table hash and train/test separation, recomputes separations from coordinates, checks the acceptance gates and reports the control counts. This is a numerical audit of the deposited tables. An independent pixel-level run needs the public input files.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python prep.py --all
python validate.py
python evidence_run.py
python figures.py
python refine.py
python refine.py PS1
python verify.py
```

`prep.py` caches FITS files under `data/` and backs off on errors. Rerun after an IRSA outage to resume. For a full historical fit, run `python train.py` in a separate checkout and compare the regenerated table numerically to [the immutable predictions](https://github.com/Krishiv-Thakuria/wonder/blob/e14456a4565dcfa5dc7d519eb203ef6306a6bab4/can-you-recover-a-lost-asteroid-from-archived-telescope-imag/evidence/predictions.csv). Floating-point and library differences can change the file hash. The validation code and decision rule were committed and published on Wonder before any held-out pixels were fetched. The exposure metadata and original Horizons locations were known. The prior is JPL solution 1.

- [Individual measurements](evidence/measured.csv) give ICRS degrees, peak signal-to-noise, radial distances and covariance-normalized errors. `ff` is the ZTF filefracday identifier. `jd` is mid-exposure UTC and `utc` is the exposure start truncated to seconds. Offsets are measured minus predicted, east and north in arcseconds.
- [All scheduled frames](evidence/coverage.csv) distinguish unavailable inputs, misses and hits. `PS1` denotes a separate reduction of the same ZTF pixels against a same-filter Pan-STARRS1 stack from [STScI](https://ps1images.stsci.edu/). It was added after IRSA temporarily failed to serve reference files. These reductions are correlated.
- [Training orbit](evidence/fit.json) and [training centroids](evidence/training.csv) describe the 45-point fit. Post-test orbits labeled `refit` use the held-out measurements too and are excluded from the prediction score. State order is x, y, z, vx, vy, vz in heliocentric equatorial ICRS axes at JD 2459779.5 TDB. Elements are ecliptic J2000.
- [Shift controls](evidence/controls.json) apply one common sky translation per trial, uniform in area in a 12–41 arcsecond annulus, using the same sky displacement across dates. Discard incomplete footprints. Count ≥5 peaks passing the initial pixel-distance gate, without requiring a successful fitted centroid. This overcounts possible false hits. The plus-one frequency is a local chance-match estimate under this translation model. Overlapping shifts reuse pixels. It is neither a global false-discovery probability nor a test against a different moving object. The discovery subset was selected after inspection.

## Image panels

The marked locations use the mid-exposure pointing, with each row independently stretched. Training positions use Horizons. Validation positions use the frozen fit. A cyan circle has a fixed display radius and is distinct from the statistical gate. Inspect the source against its static template, particularly crowded fields.

[Training 1](evidence/training-1.png) · [Training 2](evidence/training-2.png) · [PS1 test 1](evidence/holdouts-1.png) · [PS1 test 2](evidence/holdouts-2.png) · [PS1 test 3](evidence/holdouts-3.png)

## Experimental split

Use ZTF exposures on July 14–26 outside the MPC dates as training. Reserve **all** July 4–10 and July 27–August 3 images found in the index for validation. The exposure times and fields are known. The prediction table was frozen before reading those pixels. Each scheduled exposure is included.

## Survey discovery

From this directory use Python 3.12+ in a virtual environment. The live search depends on changing catalogs and takes minutes.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python search.py 0 1 3 2 4 5 8 9 11 6 7 10
python history.py
python reference.py 2022OC:last:0,1,2,3,4 2022OC:first:11,12,10,7,8,9
python subtract.py 2022OC:first 2022OC:last
```

`screen.py` requests full-precision JPL SBDB single short arcs, sorted by H, then uses an approximate two-body V estimate at the last observation date to prioritize follow-up. `archive.py` queries JPL Horizons for Palomar I41 and the NASA/IPAC IRSA ZTF science index. `history.py` retrieves the MPC ADES records. `pixels.py` and `reference.py` fetch small science and reference FITS cutouts. `subtract.py` registers and matches the reference on the science grid, reporting local maxima in east, north arcseconds and robust filtered signal-to-noise. The list includes artifacts. No maxima alone establish a tracklet.

Public sources include [JPL SBDB](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html), [Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html), [MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) and [IRSA ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html). Data products remain with their providers.

## Frozen prediction experiment

For the targeted run, use the checked-in list of exposure identifiers, initial orbit and historical MPC observation identifiers. Those fix the experiment even if the catalog changes. The astronomy archives serve the input pixels, observatory constants and astrometric values on demand. Run `python train.py` to regenerate the training fit and predictions. In a clean checkout, `python validate.py` reads the committed predictions directly, without fitting.

Training selects the nearest reference-subtracted peak with filtered signal-to-noise ≥5 and fitted position within 4 arcseconds of the original ephemeris. We had inspected these training peaks before establishing the rule. The held-out experiment uses the closest qualifying peak to the new prediction. Require filtered signal-to-noise ≥5, then a fitted radial separation ≤ max(1.5 arcsec, three times the quadrature sum of the major-axis formal standard deviation and 0.25 arcsec). Report misses, the radial errors against both orbits for accepted points and normalized offsets. The gate is circular, so acceptance alone does not establish consistency with the full covariance ellipse.

The force model integrates a test particle in heliocentric ICRS Cartesian coordinates with Newtonian accelerations from the Sun, eight planets and the Moon, interpolating Astropy's built-in ephemerides. It includes geocentric observatory offsets, time conversion, and iterative one-way light travel. Fit six components with soft-L1 loss, assumed 0.50 arcsec per MPC coordinate and 0.15 arcsec plus a centroid term in quadrature for ZTF. The covariance is a local approximation from the robust Jacobian, inflated when reduced chi-square exceeds one. It does not model catalog biases or nightly correlations. The element scatter comes from 2,000 draws of the state covariance. Do not extrapolate this short fit to other apparitions without further checks.

## How lost is the target?

The [SBDB record](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2022%20OC&alt-des=true) identifies JPL solution 1, a Mars-crossing asteroid with no alternate designation listed. The original arc spans just over three days in July 2022. `python uncertainty.py` requests the original Palomar ephemeris for December 12, 2026 00:00 UTC. The formal three-sigma sky ellipse has a 267,173 arcsecond (74.2 degree) semimajor axis. Linear uncertainty at that scale is an indicator of poor predictability, not a reliable search boundary. This is the operational basis for calling the target lost. No official lost-object classification is assumed.

`python audit.py` checks the MPC designated record, JPL aliases and a fresh copy of the [MPC isolated tracklet file](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) (about 130 MB compressed). See [the audit snapshot](evidence/reporting.json). Among 8,947,348 lines, only 40 were I41 records from July or August 2022. None was within 60 seconds of any selected exposure. There were no I41 observations in the designated record. This is evidence against a prior association in these sources only. It does not cover private or pending reports, deleted records, all alternate identities or every possible designation. An independent MPC cross-identification remains necessary.

For the initial twelve-object search, `python census.py` summarizes the cached live searches in [screening.csv](evidence/screening.csv). There were 256 candidate exposure overlaps, including 26 for 2022 OC. Approximate V is a prioritization estimate. Only the targeted follow-up uses full topocentric positions and pixel measurements.
