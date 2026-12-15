# The 10.65-day timing test on 16 Cygni A

**Neither the Keck prediction nor the combined velocity fit produces a convincing dip in both telescopes.** The strongest shared dip across the [published timing bank](CYG.md) scores 2.489. It needed 3.5. A stronger or equal maximum occurs in 1,458 of 8,192 randomizations. The best brightening scores 2.362. The original velocity wave can still have a stellar origin, and a real planet need not transit.

![Scores on Kepler and TESS and sensitivity to artificial transits](cygplot.png)

## How repeated exposures were handled

The 26 [Kepler files](cygfiles.csv) contain exactly 16 distinct time series. For each of quarters 6 through 10 the three aperture products have identical time, SAP, PDCSAP and quality arrays including missing values. I verified those arrays and counted one file per quarter. Kepler cadence flags frequently mark a cosmic ray somewhere in this bright star's large aperture. The primary mask rejects bitwise overlap with 1130799, retaining corrected cosmic-ray and rolling-band flags. See the [flag definitions](https://github.com/lightkurve/lightkurve/blob/main/src/lightkurve/utils.py). The [stricter fit](cygalt.csv) also rejects bits 131072 and 262144.

After quality and local impulse cuts I used [56,788 Kepler and 216,315 TESS samples](cygprofile.csv) from sixteen quarters and [twelve sectors](cygtess.csv). I measure SAP and PDCSAP separately using a local quadratic baseline and repeat with a straight line. The trapezoid is integrated over the Kepler exposures. For each block and duration I standardize each depth times the square root of template information with the median and median absolute deviation and clip to ±4.5. Sum the signed standardized depths divided by the square root of count. Use the weakest score among both brightness reductions on both missions. Each randomized search shifts all timings by a shared fraction of the period within each observing block, independently between blocks.

## Why the second telescope matters

* The Keck-only timing at 5.09 hours gives a TESS score of 3.01, but Kepler gives −0.23. For the combined timing at that duration the two scores are 0.63 and −0.82.
* At [the best shared timing](cygselected.csv) the duration is 3.84 hours. Kepler has 111 usable crossings and TESS 23. Their scores are 2.68 and 2.49. Fitting straight lines gives 2.24 and 1.98. The stricter Kepler flag cut leaves just 35 crossings and reduces its score to 1.44. The lower coverage alone could account for part of that change.
* The 99th percentile of [the randomized maxima](cygrandom.csv) is 3.017. No signal reaches either threshold, so the proposed post-detection comparison with the other star is unnecessary.

I added synthetic transits lasting 3.84 hours to both flux series at every 64th timing in the variation bank, before clipping. At 0, 40, 80, 160 and 320 ppm, [respectively 0, 0, 18, 32 and 32](cyginject.csv) of 32 timings gave scores of at least 3.5 on both instruments at the supplied period, epoch and width. This measures sensitivity at specified times under an equal observed depth in the two bandpasses. It does not model dilution, selection across other targets or unequal responses to saturation.

## Reproduce

Run `python cygvet.py && python cygplot.py` for the offline [event](cygevents.csv), scoring, randomization rank and injection checks. For a raw-data run after installing the README dependencies, use a C++17 compiler and the frozen file names.

    python cygdata.py
    python -c 'from legphoto import ingest; ingest("files186.txt","cygtess.csv",12)'
    c++ -O3 -std=c++17 planeshape.cpp -o planeshape
    c++ -O3 -std=c++17 cygshape.cpp -o cygshape
    c++ -O3 -std=c++17 cygfold.cpp -o cygfold
    python cygprofile.py
    python cygvet.py --measure
    python cyginject.py
    python cygplot.py

The full run recomputes the original search and four random draws independently in Python using absolute cycle numbers, then checks the maxima and both winning indices against the C++ results.
