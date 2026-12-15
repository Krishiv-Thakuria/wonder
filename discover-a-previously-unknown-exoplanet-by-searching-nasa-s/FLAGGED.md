# When a transit looks like an outlier

![K2-371 b photometry and recovery counts across eight known planets](ever371.png)

The earlier [TESS timing benchmark](BACKWARD.md) missed several known planets at the K2 step. A second reduction helps explain why. In the [EVEREST 2.0 light curves](https://archive.stsci.edu/hlsp/everest), a flag can mean a measurement was an outlier **when fitting the correction**. A deep, real transit can qualify. The [file specification](https://luger.dev/everest/fitsfiles.html) calls this bit 25 in one-based notation. The exact integer for this flag alone is 16,777,216.

In the K2-371 b figure, all 64 plotted exposures within an hour of the predicted transit center have exactly that flag. Their corrected brightness falls almost three percent. The prediction used only later TESS data. This is a **known** planet.

## A sensitivity check on familiar stars

Use the first K2 campaign of each of 15 controls. Compare two data selections. The first uses only measurements with quality zero. The second also allows measurements whose sole flag is the outlier bit. No observations with raw spacecraft flags, known-transit flags or any other flags enter either selection. Use both EVEREST FLUX and FCOR. The latter includes a further correction using common brightness trends. These share exposures and processing.

Use the leading dip from TESS, with both the initial timing and the [TESS-only refinement](fineback.py). Require four usable windows across at least three quarters of the campaign, three windows positive in both products, a weaker score of at least three and at least two after dropping the biggest contribution in each product. Compare with the maximum across all 60 trials in each of 8,192 phase shifts. This is a descriptive benchmark used for development. The repeated use of known planets does not measure the discovery false alarm rate.

| K2 measurement selection | Initial timing | Refined timing |
|---|---:|---:|
| Clean only | 1 of 15 | 1 of 15 |
| Clean plus outlier-only flag | 6 of 15 | 7 of 15 |

The same seven all had matching catalog periods and times in TESS. K2-115 b had only one usable window under the refined prediction. The seven stars without a catalog timing match in TESS had no passes. A candidate supported only by outlier-flagged points needs scrutiny in the underlying photometry.

[All decisions](backexample.csv) · [Source URLs and SHA-256 for the first two FITS units](everfiles.csv) · [K2-371 b exposures](ever371.csv) · [A separate 15-minute grid comparison](evercontrols.csv)

The plot uses a line through median fluxes two to six hours to either side, with at least three points on each side. The search measures local brightness separately using shorter windows. Counts on the right are usable predicted windows from the ten-minute search grid. The 15-minute table is an intermediate diagnostic using the earlier timing benchmark's grid, with different coverage and no shift correction.

## Test rules for the separate 256-star sample

These choices precede downloading either mission's light curves for this sample in the reverse search. The [sample](backhosts.csv) does not overlap the two-mission pilot or 60-star split.

1. Search the 917 TESS products after excluding reported transit times and periods. Use the [sparse fold](twoscan.cpp) from 0.82 to 22 days, sampling phases every 15 minutes. Score the mean of clipped, standardized raw and corrected local contrasts. Require at least six events across the data and at least two sectors each with at least two events and a score of at least 1.25 in the same direction. Keep up to eight separated periods in each direction per star, including brightenings. Refit the timing on TESS alone as in the benchmark. Publish both sets of predictions before accessing the reserved K2 data.
2. Measure identically timed windows in each star's earlier K2 campaign. Use both EVEREST data selections and the same local measurement as [the K2 search](k2search.py), on a ten-minute grid. Retain the lower of the two summed standardized scores divided by the square root of event count. Apply the same coverage, sign, minimum score and drop tests as in the pilot. The score is a ranking statistic.
3. Split each K2 campaign into four equal time intervals. In each of 8,192 trials, offset each interval by a uniform fraction of an orbit, shared within a campaign across hosts, signs, ranks, flag policies and timing fits. Take maxima over both signs, both timing choices and both flag policies. The primary family includes only rank one on every star. A wider family includes all ranks on all stars. For a pass, at most 408 simulated maxima may reach the observed score in the applicable family. Both families will be reported. These trials do not reproduce all possible correlated noise and are not a correction for all experiments in this project.
4. A pass only selects targets for inspection. Check for overlaps with prior detections, known timing alternatives, orbital harmonics, stellar activity, eclipses on other stars and spacecraft effects. For any serious lead verify the brightness changes in independent extractions of the original K2 data. Report missing files and negative results.

## Reproduce

Start with the dependencies in the README. The first five commands check the saved reports, plot, sample and a synthetic injection. The injected 3.72323-day signal was recovered in a simulated earlier campaign with 18 clean windows. Another test assigns all affected points to the outlier category and loses the clean detection. These tests include direct grid comparisons at ten trial offsets for both signs and both selections.

    python recoverever.py --offline
    python backexample.py --offline
    python everplot.py --offline
    python backrun.py --check
    c++ -std=c++17 -O3 twoscan.cpp -o twoscan && python testback.py

To reproduce the controls from the archives, use a fresh checkout. Only the light-curve portion of each large EVEREST product is required. The downloader saves the first two complete FITS units, excluding subsequent pixel data. Repeat the retrieval if an archive request fails.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python backward.py --first --fetch
    python fineback.py
    python recoverever.py
    python backexample.py
    python everplot.py

For the separate search, build the same executable then run the following in a clean working folder. This stage only uses TESS.

    python backrun.py --fetch

The later K2 check in holdback.py needs the published predictions.
