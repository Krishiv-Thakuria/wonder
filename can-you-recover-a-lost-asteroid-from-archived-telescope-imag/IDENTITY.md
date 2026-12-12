# Which asteroid is in the ZTF images?

**2022 OC is the only plausible match found.** The original 26 ZTF positions form a single track. A new fit using those positions alone reproduced all 34 original 2022 OC observations, made at 11 observatories, to within 1.61 arcseconds. This December 12, 2026 follow-up checks identity. The candidate still needs independent review.

## Positional and motion comparisons

| Check | 2022 OC | Closest competitor |
| --- | --- | --- |
| Nearest in a 1° radius at the 26 ZTF midpoints, SkyBoT | 26 of 26 | No other designation ranked first |
| Nearest in six 1° wide fields, JPL two-pass search | 6 of 6 | No other designation ranked first |
| Angular velocity on nine nights with repeat exposures | Worst error 0.96″/h | Best error of any other paired track 40.78″/h |
| Median separation over the month, 297 integrated MPCORB orbits | 3.63″ | 2014 XT6 at 7,215″ (2.00°) |

[Field queries and nearest matches](evidence/identity/fields.csv) · [Every returned object](evidence/identity/catalog.csv) · [Nightly motion](evidence/identity/motion.csv)

The [SkyBoT search](https://ssp.imcce.fr/webservices/skybot/api/conesearch/) used the ZTF observatory code I41, no positional uncertainty filter and no magnitude limit. It returned 719 rows and 235 distinct names. Four designations sometimes had an assigned number and sometimes lacked one. Matching by designation resolves those differences. The [JPL Small-Body Identification API](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html) used half-widths of 0.5° in both coordinates, the nearest UTC second and numerical second-pass propagation without a magnitude cut. The six dates sample the start, middle and end of the arc. For each night with multiple exposures, the comparison used the first and last points and every common SkyBoT name. Rate errors are lengths of differences between east/north velocity vectors.

The closest other object in any individual field was **2019 YV50** on July 10. [JPL Horizons at the exposure midpoints](evidence/identity/horizons.csv) puts it 194.10″ from the measured source with a 1.79″ formal three-sigma major semiaxis. The original 2022 OC orbit put it about 5.73″ away in that image. Catalogs use different orbit solutions. These figures compare nominal catalog predictions with the measurements, separate from the original 1.18″ median error of the revised orbit on 15 held-out frames.

## Checking orbits beyond nearby sky positions

The [Minor Planet Center's MPCORB file](https://www.minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz) contained 1,599,111 records. The scan included every record with no brightness cut. It used two broad screens.

1. Approximate two-body position on July 21 within 1° of the observed position, or within 6° and 35″/h of the ZTF-only motion. This first pass uses Earth's center, neglecting light time and planetary perturbations.
2. Similar shape and orientation to the ZTF-only fit, ignoring orbital phase. The tolerances were 0.35 au in semimajor axis, 0.12 in eccentricity, 5° in orbital pole and 15° in perihelion direction. This compares osculating elements at their listed epochs and is a heuristic.

The two screens flagged 22 and 52 objects respectively, with 2022 OC in both. Adding all 238 distinct objects from the two sky services brought the union to **297**. For these the code integrates the published states including planetary perturbations, Palomar's location and light travel. It uses the same force model as the discovery fit. All 26 measured positions were within 22″ of 2022 OC's MPCORB prediction. No alternative came within 193″ even once. See the [ranked orbits](evidence/identity/mpcorb.csv), [7,722 individual separations](evidence/identity/mpcorb-distances.csv) and [source checksum](evidence/identity/mpcorb-summary.json). Only the shortlist received full numerical integration.

## Checking the original observations in reverse

A fresh six-parameter fit used the measured ZTF directions, dates and station only. It initialized the range at 0.3, 0.6, 1, 1.5 and 2 au with zero radial velocity. All five starts converged to essentially the same solution. No original asteroid elements or historical positions entered this fit. The measured sources were originally selected near predicted positions, so this checks consistency and cannot replace a separate blind remeasurement.

| Inputs to the new fit | Median error against the 34 historical measurements | Maximum |
| --- | ---: | ---: |
| [26 ZTF positions](evidence/identity/ztf26-mpc.csv) | 0.426″ | 1.608″ |
| [Only the 15 outer ZTF exposures](evidence/identity/outer15-mpc.csv) | 0.377″ | 1.544″ |

A badly constrained orbit can put an alternative in the wrong part of the sky. For the 50 shortlisted objects with observation arcs listed in days, I checked the ZTF-only solution against their [actual MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/). Across the 49 alternatives and their 1,467 optical positions, the smallest nominal separation was 3.82°. For instance, 2025 WZ5 has very large uncertainty in 2022, but its nine actual November 2025 observations were about 152° from the extrapolated track. See [the comparison](evidence/identity/short-arcs.csv).

**Limits.** The catalogs draw on overlapping data. The filters can miss highly uncertain orbits. The longer extrapolations use the nominal ZTF solution without sampling all admissible orbit uncertainties. The checks do not exclude every possible object or show that the measurements are unpublished under every identifier. No observations from a new apparition have been identified here.

## Reproduce

Run from this challenge folder. The first command checks the deposited tables offline using standard Python 3.12 or later. It expects this catalog snapshot. The remaining commands refresh the analysis using the root README's virtual environment and the live catalogs, which can change. Use a fresh checkout if you want to retain the original tables. The FITS downloads are unnecessary for this comparison.

```sh
python3 verify_identity.py
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python identity_catalog.py skybot
python identity_catalog.py jpl
python identity_compare.py
python identity_reverse.py
python identity_mpc.py
python identity_horizons.py
python identity_arcs.py
```

The scripts cache public inputs under `data/`. MPCORB updates daily. The [Horizons queries](https://ssd-api.jpl.nasa.gov/doc/horizons.html) focus on the target, closest single-exposure and full-track alternatives, July 29 competitor, most frequently returned rival and closest motion competitor. The primary measurements are in [astrometry-ZTF.csv](evidence/astrometry-ZTF.csv).
