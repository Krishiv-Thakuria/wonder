# Using the delay between two dips to predict another transit

A planet can cross one star and then its companion during a single passage. At each crossing we can estimate where the planet was on the sky from where that star was. The separation between those positions divided by the time between dips estimates the projected speed. A circular orbit relates that speed to the orbital period. This gives a way to look for the next pair, even when the interval between the two dips changes radically from one orbit to the next. See [Kostov et al. on multiple transits in one conjunction](https://arxiv.org/abs/2008.02756) and [TIC 172900988](https://arxiv.org/abs/2105.08614).

## Data split

Using [Oddo et al.](https://doi.org/10.3847/1538-4357/ae0c0f) with the [corrected table of identifiers and coordinates](https://doi.org/10.3847/1538-4357/ae82f4), I applied the [earlier double red dwarf cuts](TWINS.md) to stars brighter than TESS magnitude 13.5, excluding CM Dra and systems in the fast, twin and detached binary searches. I computed nominal camera coverage with tess-point. Between sectors 27 and 109, 43 more binaries have at least four nominal visits after requiring a five-pixel margin. This sample is based on the existing stellar catalog. I have not checked every target for a previously reported signal. An [earlier search of red dwarf binaries](https://arxiv.org/abs/2610.22625) included a single-transit search in the same catalog.

[The observing plan](doubletlist.csv) assigns 158 visits to learning the binary clocks and looking for pairs. I set aside the last two nominal visits for each target, 86 in total. The [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) may lack files for some of these. A missing visit stays missing. I use its revised timestamps for sectors 74–79. The archive reports a separate timing problem in sectors 99–104. Flag these sectors and check the mutual stellar eclipse times before attributing a small offset to the outer orbit. The cuts and assignments use no flux from the reserved visits in this analysis. Photometry used by the published stellar catalog can overlap either set.

## Reproduce

Use the scripts and input lists in this directory with NumPy, SciPy, Astropy, requests and tess-point. The [selection and retrieval code](doubletlist.py) downloads and checks the three stellar tables and saves a small local cache for the public QLP light curves. Use the deposited list for exact sector assignments.

    python doubletlist.py plan
    python doubletlist.py train

Initial work uses only the listed training sectors. Predictions and comparison criteria will be recorded before retrieving the reserved observations.


## From individual dips to a period

Five of the expected files were unavailable. I checked 1,035,303 measurements in the other 153 files. After requiring at least two clean sectors and measurable stellar eclipses, 36 binaries contribute 670,212 samples. [Files and hashes](doublettrain.csv) · [Eligibility](doubletstatus.csv) · [Eclipse measurements](doubletclock.csv) · [Stellar model](doubletstars.csv) · [Retained samples](doubletclean.csv)

1. [Remove the mutual eclipses](doubletclean.py), estimate repeating stellar variation by binary phase and fit the slower trends locally. Find individual dips in windows of 16 to 230 minutes using both QLP channels. Repeat for brightenings.
2. [Try each ordering of two peaks](doubletseed.py) as crossings of the primary and secondary. Assume a circular binary and forward motion. Use the projected distance divided by the delay to estimate a trial velocity. Check the implied crossing durations against the relative velocities of the planet and stars. Keep up to 32 pairs per sector and sign.
3. Connect pairs in different visits. For each plausible integer count of cycles between them, solve for one period that puts the planet near both stars in both visits. Use the circular projected position, including the curvature of the path. Search from the larger of five days and 4.1 binary periods through 85 days. No unknown planet period is needed as input.
4. [Score each proposed orbit](doubletscore.py) on all the training data at the observed times. Each projected crossing has a half-width of 80% of that star's radius. Sum the clipped, noise-weighted losses with both reductions. Keep the weaker score, limited to 1.6 above the weaker star and 1.8 above the least favorable omission of a visit. Require three exposures on each star, twelve total and two sectors with at least five. Verify each selected orbit using the inverse phase projection in Python as well as the [direct calculation](doublet.cpp).

There were 42,945 ways to link the dip pairs and 42,797 to link the brightening pairs. Retaining at most six distinct periods per sign and star gave **203 dimming forecasts and 204 controls** in 34 fields. Of these, 20 dimmings on seven stars and 26 brightenings on nine stars reach the training cut of 4.5. The strongest dimming at 9.32 days toward TIC 363151957 scores 5.92. A brightening in the same field scores 5.95. [Counts](doubletcounts.csv) · [All fixed predictions and their starting pairs](doubletpred.csv)

## What does it recover?

[Artificial signals](doubletinject.csv) were placed at a single randomly chosen orbit per binary with adequate nominal coverage of both stars in at least two visits. I varied only depth and repeated the whole training search, including the stellar variability correction. An orbit had to agree within 0.2% in period and within 0.055 days at both ends of the time span. The planted paths use the same circular orbit assumptions as the search, with limb darkening and an average over seven samples per exposure.

| Maximum loss at each star | Training score ≥4.5 at planted orbit | Recovered among top six | Ranked first |
|---|---:|---:|---:|
| 0.5% | 18/36 | 5/36 | 5/36 |
| 1.0% | 31/36 | 20/36 | 19/36 |

The requirement for four individual peaks misses many faint signals. This is a selected sensitivity experiment with simplified geometry.

I also tried the approach on [the CM Draconis field](CMGUIDE.md). With 12 full-frame visits from sectors 52 to 86, a period of **27.93294 days ranked first among 2,117 links**. In just the eight full-frame visits from 2024 the best period was 27.93015 days. The original period is used to check recovery only. This field helped motivate the method. The observations overlap earlier work and cannot count as new confirmation. The column named at_truth in [these results](doubletcm.csv) refers to the earlier trial orbit, whose planetary interpretation remains uncertain.

## Rule before comparing the last two visits

Use [doublettest.py](doublettest.py) with the fixed periods, epochs and stellar clocks. Retain the same score, without the sector omission limit, and require at least three samples on both stars and twelve in total. One usable comparison sector can suffice if both stars are covered. Treat missing data as inconclusive. Record every eligible and ineligible trial in the available fields. Both the training and comparison scores must reach 4.5.

Draw 65,536 shifts, moving the planet phase independently per sector, sharing the fractional shift across all proposals per star. Use the maximum score over all saved periods and both signs for that star. Require the plus-one upper tail multiplied by 43 to be at most 0.05. This conditional test assumes exchangeable phases. Any pass still requires a direct examination of the events, stellar eclipse timing, contaminants and published signals.

    c++ -O3 -std=c++17 -fPIC -shared doublet.cpp -o doublet.so
    python doubletclean.py
    python doubletscore.py
    python doubletcontrol.py

The optional CM Dra comparison runs with the [existing CM Dra full-frame files](CMFULL.md) and the compiled library in that working directory.

    python doubletcontrol.py --cm

After publishing the predictions, run the comparison in the original search directory.

    python doubletlist.py test
    python doublettest.py

## Comparison result

None of the predictions with sufficient data passed. The [frozen predictions](https://github.com/Krishiv-Thakuria/wonder/tree/69a341582fc8f5a6d587df572fa022feff75c6f4/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) cover 34 fields. Of those, 23 had two usable comparison visits and three had one. Eight had none. There were 340,846 usable comparison measurements. Across the original 43 fields, 21 of 86 assigned full-frame products were unavailable at the specified addresses.

| Signal type | Reached training cut | Sufficient comparison coverage | Best score | Period in days |
|---|---:|---:|---:|---:|
| Dimmer | 20 | 15 | 2.70 | 12.63613 |
| Brighter | 26 | 17 | 2.91 | 8.34446 |

Both leaders are at TIC 363151957. The local shifted maximum exceeded the best dimming in 19,622 of 65,536 draws. Both adjusted probabilities reach one. An entry of −1000 means insufficient coverage. The remaining five dimmings and nine brightenings lack enough measurements to make the comparison.

[Files](doublettest.csv) · [Coverage](doubletcheck.csv) · [Results](doubletheld.csv) · [100 largest shifted maxima for each field](doubletmax.csv)
