# Looking for transits around small stars in two observing eras

**193 stars, 668 recent light curves for the search and 715 earlier ones reserved.** A small star can lose appreciable light even during the transit of a small body. Its crossing can be short. This sample includes 41 hot subdwarfs from the TESS Input Catalog, 150 stars below 4900 K and two between 4900 and 11000 K. Hot subdwarfs can pulsate and the tabulated masses and radii often repeat. Treat all stellar estimates as provisional.

## Sample

Start with the archival [TESS sector manifests](https://archive.stsci.edu/tess/bulk_downloads.html) for two-minute exposures through sector 109. Require at least three sectors from 98–109 and at least three earlier sectors. Use the latest era's noise tables. Exclude exact identifiers from the previously assembled TOI, community TOI, planet, [SPOC trigger](TRIGGERS.md) and three earlier target lists. This reduces rediscoveries but cannot guarantee novelty.

From [1,344 stars](latepool.csv) with recent noise estimates, use [TIC properties](lateparams.json) to select stars with radius 0.045–0.72 and mass 0.055–1.6 in solar units, effective temperature above 1800 K and reported contamination at most 0.8 when available. Sort by approximate Earth transit depth divided by hour-scale noise, scaled by the square root of the number of recent sectors. This ordering determines which systems get processed first. The [full cohort](latestars.csv) includes both sets of filenames. The older observations are set aside for a separate test.

## Recent search

For periods between 0.32 and 16 days, use three scales of each star's estimated central duration, with available templates from 14.4 minutes to 5.4 hours. Fit a trapezoid and a local baseline directly to native exposures. A four-minute grid moves the trial midpoint. Combine standardized scores from corrected and raw flux, weighting the quadratic baseline three times as heavily as the linear baseline. Cap individual contributions at five standardized units. Rank both dimmings and brightenings. For each sign, refine the top ten separated periods on two-minute grids. Every fourth star starting at index one also receives a synthetic transit in a separate copy of the data. A recovery must match period and phase in the first ten dimmings.

Processing had begun on the recent sample before this report. No older light curves were used to choose the method. A pilot on TIC 42071226 recovered the injected 0.668178-day signal at rank one. This is a software check.

    python latestars.py
    c++ -O3 -std=c++17 phase109.cpp -o phase109
    c++ -O3 -std=c++17 planeshape.cpp -o planeshape
    python latestars.py search
    python lateprofile.py 1
    python latefit.py

Run only the first command for the offline sample selection. The search downloads the public files, verifies the product IDs and retains compact time and flux arrays. Repeating the download step uses cached arrays. The selection inputs are snapshots. An optional catalog refresh uses latepool.py --fetch. The original sample construction in latepool.py requires the sector manifests from files109.py, the CDPP files named cd98 through cd109, catalog downloads toi.csv, ctoi.csv and ps.csv, and the trigger files listed in sources109.txt.

## Testing the number of elapsed orbits

Even a small period error can place an old transit hours from the predicted time. A free offset for each date could fit noise. Instead, anchor the midpoint of the recent search and allow **one common period correction** per prediction. Keep the cumulative correction across the recent search within 0.30 transit durations. Choose a grid fine enough that two adjacent corrections displace the most distant prior sector by at most 0.20 durations. Each sector uses its central cycle count for this displacement. The final event table records the deviation in minutes from an exact linear sequence including exposure rounding.

A [synthetic check](lateverify.csv) uses the first twelve stars in priority order. I superimposed a transit on the recent observations, advanced the reference epoch by about 2,000 days, then perturbed the period to accumulate about four durations of offset. Depths ranged from 582 to 3,607 ppm. This is a targeted recovery test with approximate period and width supplied, separate from the original blind scan. No reserved data are needed. The C++ calculation is checked against a separate vectorized Python implementation for the first 50 offsets.

* All twelve tests recover the injected sequence within a median timing error of 0.14 duration or better per star, across 667 measured windows in total.
* Median score with no period correction is approximately zero. The corrected median is 10.13. The check exercises 61–63 possible corrections per injection. The scores are empirical statistics, without an assumed Gaussian significance.

## Rule for testing the actual forecasts

Freeze up to four periods per sign per star on the recent observations. Rank by the minimum of the weaker quadratic score, the weaker linear score plus one, and the weakest score after leaving out a sector plus 1.6. Skip near integer multiples of preceding choices. At each period correction on the earlier observations sum the signed standardized event scores divided by the square root of their count. Cap that value at 1.6 above its weakest leave-one-sector-out score. Require at least six windows across two sectors.

For each of 32,768 simulations shift the phase independently per earlier sector. Use the same fractional phase across predictions in that sector. Refit the best allowed drift, then take the maximum over the predictions of **both signs** per star. Require (one plus the number of simulations at least as strong) divided by 32,769, multiplied by 193, to be at most 0.05. This approximates a search-wide comparison if the phase shifts represent the null. It cannot exclude recurring instrumental signals, variable stars or eclipsing binaries. Also require

* Recent weaker quadratic score at least 5, at least 2 after deleting a sector.
* Earlier capped score at least 4, both quadratic scores at least 3.5 and both linear scores at least 2.
* Four events with the predicted sign in both reductions, spanning at least two sectors.

Run the following after building the two executables above and obtaining the recent data. The first two commands check only the simulated cases. The last three condense actual forecasts and test the old data.

    c++ -O3 -std=c++17 latealias.cpp -o latealias
    python lateverify.py 12
    python latechoose.py
    python latestars.py hold
    python latehistory.py
