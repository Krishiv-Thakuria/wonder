# Can CHEOPS predict transits on TESS without assuming an orbital resonance?

The [co-orbital test](TROJANS.md) selected long visits around known planets. Five stars have over 15 days of scheduled observations among those visits. Search these dates alone for other transiting bodies with periods from 0.4 to 7.5 days. This sample is conditioned on the known planets and prior work on both telescopes. The search uses CHEOPS alone to choose periods. Separate TESS photometry will test those specific predictions. Some TESS data are already downloaded, and earlier experiments including co-orbital tests use some of the same stars.

| Star | Visits | Scheduled days |
|---|---:|---:|
| 55 Cnc | 29 | 32.9 |
| HD 209458 | 10 | 37.8 |
| K2-138 | 31 | 16.5 |
| TOI-178 | 25 | 24.4 |
| WASP-76 | 16 | 30.2 |

## A first set of ten predictions

At **55 Cnc** the highest dip score is 6.73 at 2.803189 days. All seven usable visits dim in both fits at the chosen centers. The score remains 5.22 when dropping the strongest event in each fit. The fitted depths vary greatly. The strongest rise gives 5.64. Millions of periods, phases and widths were available. These scores describe the ranking. They cannot establish that a companion exists.

[Ten predictions](visitpred_332064670.csv) · [Event measurements](visitevents_332064670.csv)

SHA-256 of visitpred_332064670.csv before the TESS comparison

    4a4e36bc32a9dfc345a23c508514d434b0d5d39ca1cac92fcc2b693f435904d4

## Scan

At three-minute grid points compute paired local contrasts for widths 0.6, 1.2 and 2.4 hours. Use the [CHEOPS method](CHEOPS.md) with a line in time and a separate fit including the first two harmonics of roll. Use the same masks as the [co-orbital test](TROJANS.md), and exclude periods within 1% of a listed planet's period. At each duration, increment trial phase by one quarter duration. Use a uniform logarithmic period grid with one step drifting by about one quarter duration across the available span. When folding, only sum the scheduled intervals. Require six valid events across at least four visits.

At each period take the maximum of the weaker standardized contrast sum divided by square root of count, separately for dips and rises. Keep up to ten leading periods per duration and sign above the output floor of 2, separated by 0.5% in period. Merge durations into a final list of at most five per sign per star using the same separation rule. Keep aliases. Recompute every selected event in Python.

The test on simulated visits includes gaps, changing spacecraft orientation and synthetic dimmings and brightenings at different phases of a 1.4397-day period. The best dip recovers 1.439648 days and the best rise 1.439857 days. The script also checks the compiled phase scan against an independent enumeration for small arrays. [Simulated rankings](visitmock.csv) and [simulated events](visitmockevents.csv) are separate from real observations.

## TESS comparison fixed before evaluating the first list

Use the raw and corrected two-minute flux, masks, grid, standardized contrasts and 8,192 simultaneous sector shifts from the [co-orbital test](TROJANS.md). Use the prediction as written without searching any timing offsets. Require at least three events of the predicted sign in both reductions, at least two sectors, score at least 3.5 in both reductions and at least 2 after dropping the strongest in each. At most 408 of the 8,192 shifted maxima across **all** forecasts on all five fields including both signs may equal or exceed the held score. A single-field preview cannot count as passing. Save the complete forecast list before comparing the remaining stars. Check any pass against prior detections, shape, stellar variability, images, cadence aliases and phase of the catalog planets.

## Reproduce

    c++ -std=c++17 -O3 visitgrid.cpp -o visitgrid
    python visittest.py

For actual measurements, retrieve both sets of files with the commands in [the co-orbital design](TROJANS.md). Then run the following. The first pair covers only the published 55 Cnc prediction. The second pair covers the five fields.

    python visitscan.py 332064670
    python visithold.py 332064670
    python visitscan.py
    python visithold.py

The full prediction table and digest must be in the script directory before the last command. Data credits and archive links are in [the observing list](TROJANS.md).

## 55 Cnc comparison

**The predicted 2.803189-day dip fails on TESS.** No timing was adjusted. The first preview run stopped before evaluating the first TESS prediction because the event logger expected a numerical identifier. I supplied an identifier based on star, sign and rank. This change has no effect on the scores or forecasts.

![Losses at the same predicted timing on seven CHEOPS and fifteen TESS dates](visit55.png)

CHEOPS gives a median loss of 100 ppm with the roll correction and 86 ppm without it. The first measurement is particularly large. Of 15 TESS windows across four sectors, only seven dim in both estimates. The mean is 6.6 ± 7.4 ppm in corrected flux and 7.2 ± 13.0 ppm in raw flux. Uncertainties are standard errors across events. The spacecraft have different passbands and the events come from different observing windows.

[All ten tests](visittest_332064670.csv) give scores below 1 across [460 TESS windows](visitwindows_332064670.csv). The [local shifts](visitmax_332064670.csv) here cover only 55 Cnc. The planned five-star comparison is separate.

### Would the TESS test see the predicted depth?

I added flat dips on the exact schedule to both TESS products, repeated normalization, masking, local measurements and the comparison with shifted times. [The controls](check55.csv) also include the known planet, with its primary mask lifted.

| Measurement | Positive in both | Score | Score after dropping strongest |
|---|---:|---:|---:|
| Known 55 Cnc e | 118/119 | 51.59 | 51.35 |
| 2.803189 days | 7/15 | 0.07 | −0.61 |
| Same timing with 50 ppm added | 13/15 | 5.20 | 4.49 |
| Same timing with 100 ppm added | 15/15 | 10.18 | 9.29 |

The test has sensitivity at this exact phase and width. It does not exclude other orbits, transit timing variation or errors from extrapolating the period.

    python visit55plot.py

To redo the injection test after downloading the TESS products, run the following.

    python visit55.py

## All five fields before the remaining comparisons

The [50 forecasts](visitpred.csv) use [458 measurements](visitevents.csv.gz) from [the CHEOPS files](trojanfiles_cheops.csv). The first ten clocks reproduce the published 55 Cnc table exactly. The other four stars have a stronger rise than dip. The TESS half of the separate co-orbital analysis has been run, so these fields have prior scrutiny. No TESS scores at these 40 new timings were used in their selection.

| Star | Best dimming period (d) | Visits | Events | Dimming score | Best rise score |
|---|---:|---:|---:|---:|---:|
| 55 Cnc | 2.80319 | 7 | 7 | 6.73 | 5.64 |
| HD 209458 | 5.32259 | 6 | 6 | 8.80 | 8.92 |
| K2-138 | 1.36789 | 6 | 6 | 8.00 | 9.35 |
| TOI-178 | 1.33455 | 6 | 8 | 8.62 | 9.83 |
| WASP-76 | 5.34397 | 7 | 7 | 9.08 | 9.94 |

SHA-256 for visitpred.csv

    4bbd53bc57d435579fb59a7b9261bc12873e16656d6d9bd169240753c9878858

    python visitcheck.py
