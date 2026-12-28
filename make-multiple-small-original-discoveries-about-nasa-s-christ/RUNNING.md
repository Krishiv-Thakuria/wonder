# Reproducing the search

The repository contains derived measurements, comparison tables, figures and frozen selections. Telescope files are fetched by the scripts. No login is needed for these public data.

## Quick checks without downloads

From this project directory run

```sh
python3 verify.py
```

The 11 tests use the Python standard library. They recompute quantities from the published tables, including the resolved variability ratio, forecast errors, infrared flux ratios, seasonal intervals, phase-group contrasts and treatment of flagged data. This checks internal consistency only. It takes less than a second on the original machine. An independent extraction from raw images is more informative.

## Recalculate from public archives

Start from a clean checkout with the committed `results/` tables present. The image manifests and frozen prediction tables are inputs. Python 3.11 or newer with compatible packages is recommended. Versions used here are listed in [tested.txt](tested.txt). Those exact wheels can require a recent Python.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python test_methods.py
python reproduce.py
python verify.py
git status --short
```

The seven synthetic-data tests in `test_methods.py` check centroids, aperture ratios, off-detector positions, bad pixels, visit grouping, sinusoidal fits, time gaps and the pass rule. These tests require the analysis packages but no network.

The main cache was about 8.2 GiB with additional exploration. Allow at least 10 GiB and enough time for several hundred throttled requests. For a smaller test pick a group below. Output tables and figures are regenerated in place. Use a clean checkout to see differences. Cached data default to `data/`, or point the environment variable `NGC_DATA` at another directory. After a complete run, `python reproduce.py --offline` treats a missing cache file as an error. Change cache directory after modifying source identity or selection cuts. Never use a partial download as a complete input.

| Group for `python reproduce.py --only GROUP` | Calculations | Main result |
| --- | --- | --- |
| `blinkers` | TESS windows, spatial and timing checks, ASAS-SN visits | [December dips](README.md#two-returning-blinkers) |
| `resolved` | Gaia transit matching, additional TESS targets and phase tests | [Which star varies?](PAIR.md) |
| `seasons` | ZTF DR24 member search, field controls and block permutations | [529-star screen](OPTICAL.md) |
| `images` | 28 science frames and four aperture variants | [Original images](IMAGES.md) |
| `infrared` | NEOWISE pilot, image photometry and matched optical frames | [Mon-935](INFRARED.md) |
| `forecast` | Fixed prediction scoring, irregular variability simulations, earlier surveys | [V366 Mon](RECURRENCE.md) |
| `field` | NEOWISE tile comparison, Gaia neighborhood and alert-star images | [Gaia19ave](FIELD.md) |
| `ground` | ASAS-SN camera comparisons using the later ZTF table | [GQ Mon](FOLLOWUP.md) |
| `rhythms` | Seasonal coefficients, matched nights, cadence injections | [Mon-21 and Mon-56](RHYTHMS.md) |
| `pairs` | Four-window shape sweep, injection recovery, random-phase test | [Double dips](DOUBLETS.md) |
| `neighbor` | Joint remeasurement on 44 frames | [V366 Mon and V585 Mon](RECURRENCE.md#could-a-nearby-variable-be-fooling-us) |
| `phase` | Fixed bright and faint groups on 36 ZTF frames and sensitivity audit | [Mon-21](PHASE_RESULT.md) |
| `flagged` | Background, pointing and window checks on flagged TESS cadences | [Mon-6975](EARLY.md) |

Groups run in the displayed order. Running one group can reuse committed tables from other groups. For instance `python reproduce.py --only rhythms phase` recalculates the seasonal fits and the Mon-21 image test. The comparison-star list comes from the ground group. `python reproduce.py --only forecast` uses the archived forecast. To regenerate the forecasts from today's metadata separately, see [the original protocol](FORECAST.md) and [the phase protocol](PHASE_TEST.md). Keep the original dates for scoring.

## Check the public inputs

[Archive inventory](results/archive_inputs.csv) lists 219 distinct inputs with public URLs, cache filenames, experiment names and SHA-256 digests. There are 88 ZTF images, 87 NEOWISE W2 frames, 36 TESS cutouts and eight bulk catalog partitions. Twelve files appear in more than one selection. This inventory covers the large surveys and images. The smaller cone queries and live ground-based data are described in their analysis scripts.

After populating the cache with the full analysis, run `python inventory.py`. FITS files from ZTF and NEOWISE and the eight catalog partitions are checked byte for byte. For the generated TESScut ZIPs we hash finite-time rows of the time, quality and flux arrays in that order, through BTJD 4390.352 for sector 111. We use little-endian 64-bit float, 32-bit integer and 32-bit float arrays respectively, normalize NaNs and ignore ZIP timestamps and FITS header metadata. This identifies changes to the scientific samples without depending on archive packaging.

On the original machine, all 219 entries matched the cache used in the second checkout. The 88 ZTF images and seven annual NEOWISE catalog partitions were shared with that checkout. A complete local replay of the original 38 scripts across all groups left no changes to the tracked results. The additional relative photometry script was then run on the cached images. The quick checks and seven synthetic tests also passed in the separate checkout.

## What can change

* The archive versions and credit links are recorded in the individual reports. All analyses used public data accessed on 28 December 2026 UTC. ASAS-SN Sky Patrol V3 can revise preliminary visits and its source catalog. Some scripts cap the dates to reduce drift. New reductions, changing catalog rows and updated release coverage can still change numerical outputs.
* The original machine used Python 3.14.5. Figures, table ordering, last digits and simulated draws may differ with software versions. Tests refer to this snapshot. A difference needs investigation before treating it as a physical change.
* The downloader uses delays, a temporary file and bounded retries. A transient HTTP 500 from the Gaia epoch service prevented one fresh V366 Mon historical query in the repeat checkout. The original public ZIP was used there. The main held-out image score has no dependence on that query. Rerun a failed script when its archive recovers. The driver continues other scripts, records failures and exits unsuccessfully if any script failed. Later stages may have read existing tables. Rerun the affected group after resolving the error.
* The work was rerun in a second checkout at the posted commits. Large raw ZTF frames and the annual NEOWISE partitions were reused for some runs. The WISE comparison matches were recomputed. These are same-author reproducibility checks. No outside replication or guarantee of discovery priority is implied.

## Useful independent checks

Re-extract Mon-21 with PSF photometry and a different sky model on the [frozen dates](results/phase_frames.csv). Test V366 Mon on another full low-to-high cycle with a constant bright-state benchmark specified in advance. Resolve the Mon-6975 pair during a dip. For Mon-935 and Mon-1074, independent astrometry and higher-resolution infrared measurements would help decide membership and blending.
