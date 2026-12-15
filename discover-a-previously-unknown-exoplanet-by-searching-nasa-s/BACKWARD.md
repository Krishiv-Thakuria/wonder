# Predict the past with a different telescope

The first two-spacecraft experiment used K2 to predict later TESS transits. This one uses years of TESS coverage to predict times inside one earlier K2 campaign. A short observation by the earlier spacecraft can check several close-in orbits. The key challenge is extrapolating a period precisely enough across the gap.

## A trial on 15 known systems

Take the first 15 stars in EPIC order from the [35 previous controls](K2LOCK.md), as their TESS files became available. Search 81 TESS sectors without supplying any planet periods, durations or transit times. Use the two-minute observations and require a dip to repeat in at least two sectors. Compare the leading dip against the catalog only after the search.

* [Eight of 15](backknown.csv) match a reported period to 0.1 percent with overlapping transit windows at both ends of the TESS baseline. Seven of those still overlap near the middle of the earliest available K2 campaign. An overlap means separation at most half the sum of the two durations using a single reported ephemeris. No additional timing matches appear among ranks two through eight.
* Three of the 15 reach a score of three in both K2 reductions using the original TESS prediction and strict K2 clipping. Even with a known signal, timing agreement does not guarantee a detectable dip.
* For the eight with TESS timing matches, repeat the TESS fit with the same duration. Permit the first and last predicted times each to move by at most 0.48 durations. Fit a common trapezoid on corrected flux, using the surrounding straight line to estimate stellar brightness and noise from first differences. No K2 measurements enter this fit. This stage admits deep dips suppressed by the initial outlier cut.

Compare both predictions with the [default catalog orbit](k2clocks.csv) at the transit nearest the middle of the first K2 campaign. The [median absolute difference](backprecise.csv) changes from 55.5 to 19.3 minutes. Five clocks improve and three worsen. In particular K2-114 b moves from a 203-minute difference to 2.6 minutes. K2-180 b moves from 50 to 76 minutes. Catalog timing can itself be uncertain. The comparison uses a different reference from the overlap test that allows any published timing.

The K2 comparison in this second table keeps all clean finite measurements without additional ten-sigma clipping. Each timing choice, including the default, gives at least three usable events for six of eight stars. Four of eight have that coverage and reach three in both reductions with the first forecast. Four also reach it with the revised forecast, with K2-114 b replacing K2-180 b. This is a small development exercise on known objects. No discovery evidence comes from the controls.

## Separate targets

[256 different stars](backhosts.csv) have a single eligible K2 campaign and at least three two-minute TESS products separated by at least 24 sectors, for 917 TESS files in total. The sample includes 48 hosts with multiple reported signals. Exclude the earlier 126 fields and the other target lists used by the original selection. Restrict K2 to campaigns 1–8 and 12–18. Use all reported K2 ephemerides with usable times to mask known signals, including alternate solutions. See [selection code](twosky.py), [NASA's K2 catalog](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html) and [MAST campaign data](https://archive.stsci.edu/missions-and-data/k2/k2-bulk-downloads).

## Reproduce

Use a clean challenge folder for each experiment. The first command checks the saved timing table offline. The next commands build and test the fold, retrieve the 15 control stars, search and refine. The last command rebuilds the separate sample after the manifest and catalog downloads in [the two-mission instructions](TWO.md). Archive revisions can affect regenerated lists. Use the committed sample for the search.

    python fineback.py --offline
    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python testk2.py
    python backward.py --first --fetch
    python fineback.py
    python -c 'from twosky import select; select(True)'

[Outlier flags and the test rules for the 256 new systems](FLAGGED.md)

[An alias that switches cycles between observing seasons](WRAP756.md) explains the leading TESS dimming on EPIC 210666756.

[Two eclipse sequences on EPIC 220204960](QUAD960.md) explain five of seven measured windows of one apparent orbit.
