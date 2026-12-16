# Longer orbits in compact Kepler systems

The earlier searches covered periods through 48 days. I extended the upper limit to 350 days using the [same division into quarters](DAWN.md). The comparison quarters have already been used for shorter-period experiments, so these are retrospective model checks on separate dates. I kept their brightness measurements out of this new period search.

## Can the search recover catalog signals?

I hid the ephemerides of each catalog signal with a period of 48–350 days and a depth of 80–500 ppm, one at a time, leaving other masks in place. The training search recovered **15 of 24**, all in first place. This includes Kepler-186 f at 129.951 days, compared with the catalog's 129.945. A match requires a period within 0.15% and a predicted center near the middle of the mission within one catalog duration.

For the first four groups, six of 20 controls pass the comparison criteria below. A real transit near a reference interval can cause an apparent increase in light at another phase of the same period. Brightening controls at the known periods of Kepler-201 c and Kepler-364 c also pass in those groups. Kepler-186 f has only two usable comparison events with a combined score of 2.8 and misses the threshold. These results demonstrate limited sensitivity and a need to inspect the source of any pass.

## Predictions and method

The 312 systems with sufficient coverage supply 2,496 forecasts including brightening controls. Of these, 938 dips and 1,012 brightenings meet the training criteria. Forecasts for groups [1](farpred1.csv), [2](farpred2.csv), [3](farpred3.csv), [4](farpred4.csv), [5](farpred5.csv). Hidden controls for groups [1](farcontrol1.csv), [2](farcontrol2.csv), [3](farcontrol3.csv), [4](farcontrol4.csv), [5](farcontrol5.csv).

1. Remove cataloged events and isolated spikes. For each possible center estimate the unobscured light by interpolating between averages on either side, allowing for gaps. Use up to six box widths of 7–39 Kepler exposures. Require 72% core coverage and at least 60% on each side. Scale each quarter and channel by the measured robust scatter at that width.
2. Accumulate these contrasts across periods from 48 to 350 days, using two long exposures per cell, duration estimates from the stellar density and at least three covered events. Refine period, phase and width on individual exposure centers and retain the top four separated predictions of each sign. The score uses the weaker channel, capped at 1.5 above its value after omitting the strongest event in each channel. Each event has a cap of seven scale units in each channel.
3. Require a training score of 4.5 and a separate comparison score of 4.25. Require two contributing quarters and 65% of events with the expected sign in both reductions in each set. Use the same period, phase and width on the comparison data.
4. For comparison scores of at least three with adequate coverage, use 131,072 random shifts within quarters. Preserve the spacing of multiple events in a quarter and condition on usable shifted coverage at all those centers. For lower scores assign a tail of one. Require a plus-one upper tail times 317 planned systems and eight forecasts at most 0.05. This is conditional on the circular shift model. It covers this search only. Inspect the [earlier detection lists](RAYCAT.md), timing artifacts and nearby sources for any promising signal.

## Reproduce

Review the saved predictions using `python farreview.py`. For a full rerun, use the [same observation files](QUARTERS.md) and the commands below. The download lines can be skipped when the matching quarter cache is present.

    c++ -O3 -std=c++17 phase109.cpp -o phase109
    for b in 1 2 3 4 5
    do
        python dawnload.py "$b" train
    done
    python farsearch.py 1 2 3 4 5 --controls
    python farsearch.py 1 2 3 4 5
    python farreview.py
    for b in 1 2 3 4 5
    do
        python dawnload.py "$b" check
    done
    python farjudge.py 1 2 3 4 5 --controls
    python farjudge.py 1 2 3 4 5
    python farreview.py --held

## Outcomes across all five groups

The [fixed predictions](https://github.com/Krishiv-Thakuria/wonder/tree/1d506bf12e524ab05ec9f01addae582b4e979deb/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) yielded **zero new passes** among 2,496 long-period predictions of both signs. The best eligible dimming had a comparison score of 2.92 at 118.82 days in KIC 8222813. It also had a prior pipeline detection. Even the best brightening fell below the comparison threshold.

Seven of 24 hidden catalog cases passed end to end at their own periods, including KOI 700.04 at 68.16 days. Kepler-186 f was recovered in training only (KOI 571.05). Two brightening controls also passed close to the hidden periods of KOI 655.02 and 2153.01. Baseline fitting near a deep dip can induce opposite-sign structure. The controls illustrate limited sensitivity and a need to inspect light curves even after a statistical pass. This experiment cannot rule out additional planets in these systems.

| Group | Predictions tested | Event measurements | Hidden signals tested |
|---|---|---|---|
| 1 | [Results](farheld1.csv) | [Dates](fardates1.csv) | [Controls](farctest1.csv) |
| 2 | [Results](farheld2.csv) | [Dates](fardates2.csv) | [Controls](farctest2.csv) |
| 3 | [Results](farheld3.csv) | [Dates](fardates3.csv) | [Controls](farctest3.csv) |
| 4 | [Results](farheld4.csv) | [Dates](fardates4.csv) | [Controls](farctest4.csv) |
| 5 | [Results](farheld5.csv) | [Dates](fardates5.csv) | [Controls](farctest5.csv) |
