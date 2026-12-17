# Can the small dips recover the stars' orbital period?

The periods and depths of the stellar eclipses tell us a great deal about the binary. In this test I will put them aside. I will give a search the dates of 13 conjunctions in [the short-pair sample](CMGEOMETRY.md) and the light within about half a day of each. Can it infer the period of the stars from the two small events at each visit? I keep the [sector 56 pair](CMRESERVE.md) as a separate timing comparison. These are all previously studied visits. The five-hour prediction in [sector 26](CM26.md) is outside this sample and remains a problem.

## Plan before fitting

1. Start with the original 27.9332-day recurrence and reference time BTJD 2318.69. In each visit find one small dimming between one and eight hours early, and another between one and eight hours late. Discard large changes in flux and their immediate surroundings. Do not use the times of the binary eclipses, star labels, measured stellar period, or a predicted transit duration. Use two-minute raw aperture data first and repeat on the corrected data. Keep the strongest pair in every visit, even if a dip looks implausible.
2. Approximate the stars as two equal masses in a circular orbit. Assume a common speed across the sky for the small object. At each crossing the object's displacement from a linearly repeating central time must follow one of two opposite sinusoids at the stellar frequency. Allow the two stars to exchange order in each visit. Fit the orbital frequency over periods of 0.4 to 6 days. Fit a common time, recurrence, phase and amplitude without requiring a gravitational relation between the two periods.
3. Report the best alternatives, including incorrect aliases. Compare with the period measured from eclipses and with the amplitude predicted for a circular orbit. As a diagnostic repeat the inversion using the [earlier timing table](cmtimes.csv), which drew on predicted windows. That table carries more information about the binary into the fit.

This cannot be a blind discovery test. The original search used the binary period to select the overall recurrence and the sample. Flux cuts around deep eclipses may imprint stellar timing information. Success here would show how well a two-star geometry explains the structure within the selected visits.

## Result

**The real binary period does not win.** The unrestricted fits favor 0.47732 days, far from the measured [1.268390011 days](cmclean.py). The 0.47732-day solution requires about 391 minutes for the object to travel one stellar orbital radius in projection. Circular, equal-mass orbits at these periods imply just 212 minutes. Its trajectories also give four crossings around the comparison conjunction in sector 56. The first through last extend from BTJD 2849.114 to 2849.477, missing the later observed dip around 2849.615.

As a second, exploratory test, I imposed the speed from Kepler's third law over the whole period grid. For a binary period B and outer recurrence P, both in days, the sinusoid amplitude in minutes becomes 1440 × (B²P)^(1/3) / (4π). This assumes equal stellar masses, circular motion, and nearly edge-on orbits. I use the original recurrence in this formula. The mass of the system cancels.

| Input | Free amplitude winner, days | Rank near 1.26839 | Circular speed winner, days | Rank near 1.26839 |
|---|---:|---:|---:|---:|
| Wide search, aperture | 0.477321 | 27 | 1.297740 | 2 |
| Wide search, corrected | 0.477321 | 30 | 1.297738 | 3 |
| Original timings, aperture | 1.240159 | 3 | 1.297782 | 2 |
| Original timings, corrected | 1.240163 | 2 | 1.297783 | 2 |

The nearby circular solution on raw data is 1.268303 days. The 1.297740-day alternative differs by almost exactly half a turn per outer cycle. This allows the stars to swap identities on successive visits. Its sector 56 predictions of BTJD 2849.25763 and 2849.60818 are both within ten minutes of the original predicted pair. The nearby 1.268303-day solution gives 2849.26004 and 2849.60514, also close. That comparison does little to separate the alternatives.

The extraction matters. In sector 52 the two strongest independently picked dips are just 246 minutes apart, compared with [roughly 500 minutes](CMBLINDPAIRS.md) in the earlier analysis. Both flux products give the shorter gap. I kept it. Scores in this experiment are discrepancies along the path, expressed in minutes by dividing by the assumed object speed. They are not errors on directly predicted times. No probabilities are assigned to this ranking.

## Reproduce

The [extractor](cminputs.py) reads the two-minute compact files from [the original search](CMDRA.md) and [the comparison](CMRESERVE.md). It removes points more than 15,500 ppm from the sector median, plus about 13 minutes to either side. It scores 26, 42, 58, 76 and 96 minute boxes against a local line on a two-minute grid. The [input table](cminputs.csv) gives the strongest feature on each side of each conjunction.

The [grid search](cminverse.cpp) uses 106,390 frequencies and 48 phases over half a turn. It assigns the later dip to the star with the larger projected coordinate for each pair and fits a linear recurrence with four passes of reweighting. The [refinement](cminverse.py) optimizes the leading 160 local minima using soft L1 loss with a 15-minute scale. Ranks refer to the retained, separated minima. Directly rerun this step from the timing tables with NumPy and SciPy.

    c++ -std=c++17 -O3 cminverse.cpp -o cminverse
    python cminverse.py
    python cminverse.py --circular

[Free amplitude](cminverse.csv) · [Individual crossings](cminversedips.csv) · [Circular speed](cminvcirc.csv) · [Individual crossings](cminvcircdips.csv)

## Next check

For each of the best five circular periods in the wide aperture search, omit one visit and refit the timings of the remaining twelve within that frequency peak. Predict the omitted portion of the raw light curve directly. Keep all 13 visits, even sector 52. Also test sector 56 with all 13 used in the fit. The period alternatives were selected on this sample, so this is a diagnostic of the timing ambiguity. I will compare equal stars with the independently measured unequal masses. For unequal masses fit both possible identities of the first star.

## What happened on the omitted visits

The simplified timing reconstruction cannot uniquely identify the measured binary period. Relearning on 12 of the 13 visits, I predicted the light in the thirteenth with a fixed radius of 1.4 Earth radii, edge-on circular motion and linear limb darkening. I repeated this with each visit omitted. For unequal stars the identity assignment came from the retained times only. The five families were already selected using the entire sample. All visits were known at this stage.

Each half-day has its own baseline line. The score measures improvement with the specified loss and a covariance consisting of white noise plus a 120-minute Matérn 3/2 term. Below I use the 1,500 ppm variability amplitude and unequal stars. Periods identify the starting peaks, which were locally refitted each time.

| Starting binary period, days | Omitted visits favoring dips | Summed gain | Separate S56 gain |
|---|---:|---:|---:|
| 1.297740 | 11/13 | 61.27 | 7.42 |
| 1.268303 | 12/13 | 151.78 | 14.26 |
| 1.328573 | 12/13 | 163.79 | 14.40 |
| 1.240169 | 7/13 | 4.99 | −11.78 |
| 1.360909 | 8/13 | −25.94 | 17.92 |

The family nearest the measured period wins at 3,000 ppm. The peak at 1.328573 days also wins at 500 ppm. With equal stars the 1.297740-day family wins at all three noise levels. These differences point to a meaningful ambiguity in the inversion.

### Extrapolation into the early visits

These simplified predictions are particularly fragile. Fitted on all 13 pairs, every family places dips outside the recorded portions of sectors 24 and 25 and loses to the local baseline in sector 26 with 1,500 ppm correlated variability. Among the 13 single omissions only dropping the anomalous short gap in sector 52 brings any of the unequal-star predictions back into the observed parts of sectors 24 and 25. For the family nearest the measured period, that omission gives a binary period of 1.26838267 days. The resulting gain is +5.6 in sector 24, −2.9 in sector 25 and −15.1 over the two parts of sector 26. The omission was investigated after noticing the gap. I would not treat that close period as validation.

This test withholds stellar timing information deliberately. It does not supersede the gravitational fits that use the measured binary clock. The [independent review note](CMREVIEW.md) includes both a strong and a failed comparison from those fits.

[Per-visit scores](cminvlight.csv) · [All noise settings](cminvsum.csv) · [Longer predictions](cminvlong.csv)

Run [cminvlight.py](cminvlight.py) and [cminvlong.py](cminvlong.py) in that order after the circular search, with Astropy installed. In the long comparison omit=0 uses all 13 short pairs. A nonzero value names the omitted sector.
