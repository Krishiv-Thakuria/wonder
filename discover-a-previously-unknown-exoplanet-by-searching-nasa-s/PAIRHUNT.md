# Search for planets passing across both stars of detached TESS binaries

I selected 150 additional binaries from the [Prša et al. TESS-EBs release](https://doi.org/10.17909/t9-9gm4-fx30). The [selection script](pairlist.py) uses positions in the binary orbit and eclipse measurements already estimated from TESS. It reads no light curves. It excludes the earlier [M-dwarf sample](TWINS.md), CM Dra and the white dwarf list. These 150 new systems have 1,894 two-minute visits across the first 109 sectors. Each has at least five visits, two stellar eclipses with similar depths and an orbital period between 0.8 and 6 days. The stars disappear behind each other roughly half an orbit apart. We use this to approximate circular motion.

The [input list](pairlist.csv) reserves every third visit starting with the second. The split applies to the new planetary search. The stellar catalog already drew on the first 26 sectors. Groups interleave targets by a brightness and size estimate at fixed total mass. The public list defines group membership.

## Search

Fit the two stellar eclipse clocks on training visits and mask their neighborhood. Reject inadequate eclipse clocks and very noisy or sparse data using [the scanner](pairscan.py). Use the [earlier algorithm](TWINS.md) to remove slowly changing light and the recurrent binary waveform. The scale of the binary separation cancels out of predicted crossing times. Approximate the half-chord in separation units as 0.4 times the sine of π times the catalog eclipse width in phase.

Try two approximations for the motion of the stars. The first assumes equal masses. The second uses the fourth root of the eclipse depth ratio as a proxy for the mass ratio. The latter is a search template only. Brightness, grazing geometry and stellar evolution can all break that relationship. Each approximation has both forward and reverse planet motion. Also search a stationary source. Test both dips and brightenings. Search periods from the greater of five days and 4.08 stellar periods out to 96 days or the phase resolution limit. Take eight leading separated periods per sign and path, then rescore those 80 predictions per star at native cadence.

## Reproduce from this folder

    python files109.py
    python pairlist.py select
    c++ -O3 -std=c++17 cmfold.cpp -o cmfold
    python pairlist.py train 1
    python pairscan.py 1

The first two commands reconstruct the selection and may be skipped when using the committed list. Replace 1 with another group number from 1 through 8 to run a different group. Observations come from [MAST](https://archive.stsci.edu/tess/).
