# Fast-cadence survey of 307 bright targets

I finished the latest 20-second visit to each bright target in the [file plan](EMBER.md) and retried three interrupted transfers. The [complete table](ember_bright.csv) contains 4,912 peaks from 27,559,607 samples. On **16 of 307 fields**, 61 dip and 81 brightening clocks met the training thresholds. No additional clock qualified under the [individual-center procedure](EMBERTIME.md). The [locked table](emberlocked_bright.csv) therefore contains exactly the original 142 predictions.

These are predictions for repeatability, including known stellar variability. The neighboring aperture TIC 199574211 is included. Its strong stellar eclipses led to the [separate CM Draconis investigation](CMORBIT.md). That investigation already uses two-minute observations of the binary itself but has kept sector 56 closed. It has its own published prediction for that sector. Its exposure times overlap the sky monitored in the fast survey.

## Reproduce

    python emberaudit.py bright

For full training reruns see [the survey plan](EMBER.md), followed by the next two commands.

    python emberclock.py bright
    python emberaudit.py bright

Once the forecasts are published, use the comparison commands below. The two evaluations are identical in scope when there are no added clocks.

    python embertest.py bright
    python embertest.py bright --both
    python emberaudit.py bright --held

## What repeated in the earlier data

The [142 frozen predictions](emberlocked_bright.csv) produced [45 passing clocks](embertest_bright.csv) on **six fields** in the earlier visits. The [9,987 individual comparisons](embertrace_bright.csv) include both reductions. The second procedure produced identical files because it added no new predictions. The ranking adjusts for 142 forecasts within this band. Several periods describe the same variable stars. A repeat here only tests timing and sign of the local flux changes.

| TIC | Dimming | Brightening | Interpretation to check |
|---|---:|---:|---|
| 199574211 | 4 | 6 | Multiples and fractions of the nearby 1.268-day stellar eclipse clock. Separate from the [much longer CM Dra signal](CMRESERVE.md). |
| 242328781 | 4 | 4 | Both signs cluster at 0.197 days and double that interval. |
| 267166358 | 8 | 8 | Closely spaced harmonics of a much shorter clock in both signs. |
| 321979116 | 1 | 0 | A 5.39-hour period needs a stellar rotation check. |
| 327850379 | 0 | 3 | Three related brightening periods. |
| 404156391 | 0 | 7 | [Known repeating stellar events](BINARY404.md). |

No individual signal establishes an additional planet. In particular, any variable with alternating extrema can produce both signs. A fast search needs pulse shape, localization and tests on the residual light curve. The two runs of the same forecast list count once.

    python emberaudit.py bright --held

To recompute from the earlier TESS data after training, run the next two commands before the audit.

    python embertest.py bright
    python embertest.py bright --both
