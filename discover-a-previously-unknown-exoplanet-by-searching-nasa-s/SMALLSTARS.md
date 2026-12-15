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
