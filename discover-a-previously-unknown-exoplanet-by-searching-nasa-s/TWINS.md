# Could a planet cross two moving red dwarfs?

The paired events in [CM Draconis](CMRESERVE.md) motivate a wider test. I searched 21 other eclipsing binaries with 1,539,989 usable two-minute TESS samples before cleaning. **54 separate observing runs are reserved for comparison.** The light of each pair is blended. A crossing assigned to a particular star is a model prediction.

## Training result

Across 97 observing runs I searched a total of 1,598,900 periods, each with two possible directions and a stationary control. The strongest moving dimming is a 33.26029-day trial around TIC 146712645. It scores 11.00, but a brightening on a different trajectory in the same system scores 10.96. The stationary comparisons include even stronger fluctuations. These numbers rank proposals. The training extremes give no reliable measure of significance.

[Stellar inputs and split](twinlist.csv) · [File names and hashes](twin_train.csv) · [Eclipse measurements](twineclipses.csv) · [Estimated binary clocks](twinstars.csv) · [Cleaning](twinclean.csv) · [Forecasts](twinpred.csv) · [Scores](twinscores.csv) · [Crossing windows](twinscores_events.csv)

## Selection and search

I used [Oddo et al.](https://doi.org/10.3847/1538-4357/ae0c0f) tables 2 and 3 and their [revised table 1](https://doi.org/10.3847/1538-4357/ae82f4). I found 128 unique identifiers with two-minute TESS files in sectors 1–109. The selection requires at least four observing runs, binary periods between 0.7 and 6 days, both eclipse depths above 1%, narrow eclipses, secondary minima within 0.01 cycles of halfway and no high-contamination flag. I excluded duplicate entries in the orbital or physical tables, very small fitted masses or radii, CM Dra and targets in the [fast series](EMBER.md). Reserve the second observation and every third thereafter, adding the last one if necessary to reach two. The external catalog used TESS data too. The blind split here applies to the new transit search.

Measure both stellar eclipse times using training data. Mask them, remove large flares, fit local brightness slopes and subtract typical variations with binary phase separately within each run. Approximate both stellar orbits as circular. Model each crossing with a projected half-width of 0.4 times the sum of the stellar radii. This simplifies unequal pairs and ignores eclipses by the planet during stellar eclipses. Search near-circular orbits longer than 4.08 stellar periods and at least 4.25 days, up to 45 days. Apply the [corrected coarse sign mapping](CMORIENTATION.md).

Use six-minute bins to find the eight best periods of each sign and path per system after suppressing near duplicates. Evaluate the same 1,008 predictions at two-minute cadence with no changes to period, phase or geometry.

## Frozen decision rule

1. Compute standardised sums for corrected and aperture fluxes separately, clipped at four local scatter units before summation. Keep the weaker score. Cap it at the weakest leave-one-run-out score plus 1.8. For moving predictions also cap it at the weaker star's score plus 1.8.
2. Require at least 32 in-window samples, at least eight in each of two runs and at least ten per projected star for a moving track. Require two covered planetary cycles in each split, training score at least 3, comparison score at least 4.5 and positive contributions in both fluxes from at least 65% of counted comparison runs.
3. Make 32,768 trials by shifting planetary phase independently per comparison run, retaining correlations within each run. Use the same fractional rotation across hypotheses for that run. Require a plus-one upper tail at most 0.05 against the maximum across all 1,008 predictions, including brightenings and stationary controls. This tests the assumed phase model. Coherent activity or a common instrument pattern could defeat it.

A pass flags a target for inspection. It cannot establish a planet.

## Reproduce

Run `python twinsummary.py` for the saved training results. The split is already included. To reselect from the original tables and TESS filenames, run `python files109.py` then `python twinlist.py select`. The full search needs a C++17 compiler.

    python twinlist.py train
    python twinclean.py
    c++ -std=c++17 -O3 cmfold.cpp -o cmfold
    python twinscan.py
    python twinjudge.py
    python twinsummary.py

Use a fresh working directory to avoid reusing earlier partial scans. Only after freezing the forecasts run the following.

    python twinlist.py test
    python twinjudge.py --held
    python twinsummary.py --held

Based on NASA TESS observations at MAST.

## Result after retrieving the comparison data

**No dimming passed.** The [frozen forecasts](https://github.com/Krishiv-Thakuria/wonder/tree/c600741cda1f6774501bd75d9dae47ec7e1fd08d/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) faced 850,087 usable two-minute samples in 54 new visits. Of 504 dimming forecasts, 315 had enough coverage to compute the comparison score. Across all dimmings the strongest eligible coverage score was just 2.20, below the required 4.5. The highlighted 33.26029-day trial at TIC 146712645 had one observed comparison cycle in one visit. It did not have enough coverage.

**One brightening passed.** A 24.50278-day moving-track control on TIC 146712645 scored 4.65 against the 95th percentile of 4.49. In 1,162 of 32,768 shifted trials a survey maximum met or exceeded its score. The plus-one tail is 0.0355. The two dates in sectors 30 and 106 contributed 41 and 49 samples. Aperture brightness rose by about 4,198 and 4,383 ppm respectively. Only one modeled stellar path contributed on each date. This does not have the sign of a planetary transit. A passing control underlines the importance of checking artifacts, correlated activity and false alarms.

[Files and checksums](twin_test.csv) · [Cleaning](twintestclean.csv) · [All comparison scores](twinheld.csv) · [Individual crossings](twinheld_events.csv) · [Trial maxima](twinmax.csv)

    python twinsummary.py --held
