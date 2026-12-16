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
