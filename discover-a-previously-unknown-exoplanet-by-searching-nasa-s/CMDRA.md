# Could one planet cross both stars of CM Draconis?

**[Direction correction](CMORIENTATION.md)** The initial six-minute search used the opposite sign convention to the two-minute tests. The direction labels below refer to the two-minute tests unless stated otherwise. All 216 tests reproduce, including the four passes.

**Exploratory prediction before comparison.** In the first 14 sectors of the [file plan](cmdra_files.csv) used for training, the highest scoring dimming in both directions of motion repeats in about 27.93 days. These are correlated fits. Both stars have nearly the same mass and size. Reversing direction approximately exchanges their roles. A period near 22 binary orbits is particularly vulnerable to residual structure in the binary light. Several brightenings score even higher.

* Forward motion gives 27.931439 days. Six of eight usable sectors are positive in both flux products.
* Reverse motion gives 27.933203 days. All eight are positive. The training score is 10.86. This is a ranking statistic after searching many orbits. It does not measure independent significance.

CM Dra has a [long history of planet searches](https://research.iac.es/proyecto/tep/). Here I use the [binary parameters](https://arxiv.org/abs/2507.17035) with period 1.268390011 days and a primary minimum near BTJD 1738.66065 from the training observations. I neglect the small stellar eccentricity and inclination offset. I excluded sector 86, where I first saw CM Dra while inspecting the nearby white dwarf in 20-second data. I also excluded sector 56, reserved for that white dwarf. The new search uses the binary's own two-minute photometry, TIC 199574208.

## How a moving star changes the test

For each of 137,903 periods from 4.1 to 35 days, compute the size of a circular planetary orbit from the binary separation and mass. At each sample time use the projected position of **each** star to find the planet phase at which its silhouette would fall across that star. Each sample therefore tests two possible phases. The stationary comparison makes only one prediction per time.

Remove the mutual eclipses, large flares and local slopes. Aggregate the remaining 176,017 two-minute samples into six-minute bins. [Without additional treatment](cmdra_pro.csv), the strongest reverse-track dimming (original file label `pro`) has a period of 5.074 days, nearly four times the binary period, and similar strong peaks appear even in the [stationary control](cmdra_fixed.csv). Estimate a smooth curve of typical brightness versus binary phase separately within each sector and repeat. This may attenuate planets close to a resonance.

[Training observations](cmdra_search.csv) · [Cleaning counts](cmclean.csv) · [All 72 frozen forecasts](cmdra_predictions.csv) · [Full cadence training scores](cmdra_train.csv) · [Predicted crossings](cmdra_train_events.csv)

## Check with synthetic planets

I integrated a massless planet in the changing field of both moving stars. Near-circular starting velocities include an approximate orbit-averaged quadrupole correction. I calculated finite-disk, limb-darkened light losses with five subsamples per exposure, added them to copies of the measured training observations and repeated the cleaning and search. These are simplified tests with a nearly edge-on planet and fixed stellar flux fractions.

The [original reverse-track searches for the forward injections](cmphysics.csv) recovered all four 1.25 Earth radius injections in the first two dip predictions. Mean periods were 5.31, 8.60, 14.47 and 26.02 days. The shortest orbit's conjunction times varied by 30 minutes RMS from a linear fit. [Local searches](cmlocal.csv) around the known injected periods also recovered Earth-radius signals. That easier check does not establish blind sensitivity. The simulations used no comparison photometry.

## Frozen evaluation

Reserve sectors 76–80 and 82–85. For each direction and the stationary control keep 12 forecasts of each sign. Test the central period and two offsets that accumulate ±0.32 search widths in 1,200 days. On each held timestamp evaluate projected separation using a 0.210 solar radius cutoff, clipping residuals at four scatter units. Compare the two flux reductions using their lower score, limited by the weakest leave-one-sector-out score plus 1.4.

For 32,768 trials rotate planet phase independently between sectors, retaining the binary phase of every sample and using the same phase rotations for all forecasts. Compare each score to the trial maximum across all 216 choices. Require a plus-one adjusted tail at most 0.05, score at least 4.5, leave-one-out at least 3.2, four usable sectors, positive contrasts in both reductions on 65% of usable sectors, and four orbital cycles. Brightenings and stationary tracks are diagnostic controls. No pass alone demonstrates a planet.

    python cmdra.py search
    c++ -std=c++17 -O3 cmfold.cpp -o cmfold
    python cmscan.py
    python cmscan.py --phase
    python cmorbit.py
    python cmorbit.py --full
    python cmjudge.py

Only after saving predictions, run the comparison.

    python cmdra.py test
    python cmjudge.py --test

Based on NASA TESS observations archived at MAST.
