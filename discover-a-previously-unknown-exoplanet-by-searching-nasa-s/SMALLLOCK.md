# Predictions from 193 small stars before opening the earlier data

All 668 recent observations have been processed. The next test uses the [previously specified rule](SMALLSTARS.md) on 715 earlier observations. No earlier observations from this test have been opened at the time of this release.

* [Frozen predictions](latechosen.csv) contain 771 periods for dips and 770 for brightenings. Of these, 669 and 688 respectively meet the two training thresholds. All predictions stay in the comparison, including the ineligible ones.
* [Event audit](lateaudit.csv) finds 35 dips and 50 brightenings with merit at least seven. Both signs have strong peaks at roughly 0.354 days in TIC 80290366 and 0.364 days in TIC 170699229. Strong stellar variability is a concern. The highest dip score is from [a periodic waveform](HALVES.md).
* The search picked up [47 of 48 artificial signals](latecontrol.csv) in the ten best dimming periods on their respective data copies. The miss was a 4,187 ppm injection repeating every 6.447 days on TIC 170699229. These injections test the code at the simulated depths. They cannot establish sensitivity to smaller planets.

Run `python lateaudit.py` offline. This checks the [manifest](latefiles_search.csv), takes the [twenty best periods per star](latepred.csv) and independently rebuilds scores and selections from 121,742 windows in the three lateevents files. It checks the list of injection targets. To rerun the actual injection recoveries, use the full search below in a clean working copy. Keep the earlier files separate until the forecasts have been saved.

    python latestars.py search
    c++ -O3 -std=c++17 phase109.cpp -o phase109
    c++ -O3 -std=c++17 planeshape.cpp -o planeshape
    python latefit.py
    python latechoose.py
    python lateaudit.py --package --write

A repeat on earlier visits would be a reason to examine a signal's origin. A star can pulsate or rotate at a stable rate across years. Binary eclipses can do the same.
