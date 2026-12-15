# When an easy transit is hard to time

The search for very short transits sometimes finds a convincing series of dips but chooses a period too imprecise to recover them years later. The original search limits individual event scores to eight. This stops single excursions from dominating the result, but several timing solutions can tie when every transit is very deep.

## Injected tests

I added three artificial transits separately to the newest fast observations of each of twelve bright targets. I used the [first six](emberinject.csv) to develop a timing check. I then applied the same check to the [next six](embertime_check.csv) without changing it.

| Trial radius | First six, initial period in range | First six after timing check | Next six, initial period in range | Next six after timing check |
|---|---:|---:|---:|---:|
| 0.12 Earth | 3 | 3 | 1 | 1 |
| 0.27 Earth | 5 | 5 | 5 | 5 |
| 0.93 Earth | 2 | 6 | 3 | 6 |

The initial columns ask whether the top dip period is within the earlier-date search tolerance of the injected period. The final columns also require a predicted center within half the simulated duration. If the individual events are too weak to measure, retain the initial clock. These counts describe **timing coverage**, not the number passing all selection criteria. No earlier observations were used here.

For example, the original timing for the third injection missed the true period by 16.29 seconds. Eight measured centers cut the error to 0.16 seconds. On the next six stars, the largest error among the near-Earth-size trials dropped from 14.66 seconds to 1.10 seconds. For the smallest trial signals the procedure mostly leaves the estimates alone. [First six timing results](embertime.csv).

## Test design

* Each trial uses a nominal white dwarf of 0.60 solar masses and 0.012 solar radii. These are synthetic light losses applied to measured fluxes. We make no claim that individual stars have those parameters.
* Use a circular orbit, impact parameters 0.31, 0.76 or 0.94 and periods near 0.414, 1.395 or 3.157 days with reproducible random phase and period offsets. Integrate quadratic limb darkening with coefficients 0.3 and 0.1 at eleven times per exposure. Use the estimated target flux fraction to dilute the loss in raw aperture light. These are injections into processed photometry, so they do not test whether upstream processing preserves a transit.
* Search each light curve from scratch. For the leading dip, estimate each well-resolved event's center using flux loss after removing a local line. Require a connected interval and several samples with a strong excursion in both channels. Fit a straight line to center offsets versus cycle after clipping outliers. Accept only solutions with at least four centers, coverage in at least 55% of fitted windows over 45% of the baseline, small scatter and a limited shift.

## Implication for the survey

The first [white dwarf plan](EMBER.md) stays in place. The application of the timing check to the survey is an addition made during the latest-sector search, before opening reserved observations. Keep every original forecast that passed the stated cuts. Also record a second clock for any of those forecasts with usable individual midpoints, for either dips or brightenings. Its score and counts describe the original selection. Only period and epoch change. Use the total number of forecasts **including any extra clocks** in the correction for the extended test. Report the original-only analysis separately. An extra timing solution is no independent replication.

## Reproduce

```sh
c++ -O3 -std=c++17 phase109.cpp -o phase109
python emberinject.py
python embertime.py 6
python embertime.py 12 6
```

The last two commands rerun the blind searches and timing checks. After a full brightness group is available, use `python emberclock.py bright` to record its full prediction table. Following publication, use `python embertest.py bright --both` with the compiled program from the survey plan. If nothing qualifies, there are no forecasts to test.
