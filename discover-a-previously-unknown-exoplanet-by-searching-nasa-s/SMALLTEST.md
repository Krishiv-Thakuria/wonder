# Comparison data for the 193 small stars

**Neither search produced a qualifying signal.** I tested [1,541 original predictions](SMALLLOCK.md) and [1,544 secondary predictions](SMALLSECOND.md) against 11,835,730 two-minute measurements in [715 earlier visits](latefiles_hold.csv). I retried missing downloads and regenerated the file list from the complete cache, then ran the audits again on the compressed event tables.

| Search | Measured event windows at selected periods | Passes including brightenings |
|---|---:|---:|
| [Original](latehistory.csv) | 62,074 | 0 |
| [After subtracting stellar variability](again_test.csv) | 66,417 | 0 |

The strongest original dimming score on earlier data is 13.07 at about 0.364 days on TIC 170699229. A brightening at practically the same period scores 17.50. After phase shifts, 3,397 of 32,768 trial maxima reach the dimming score even on that single star. It was already flagged as a possible variable when the recent data were analyzed.

The most favorable tail for a dip in either method is on TIC 66493797 at 0.35749 days. There are 320 equal or larger maxima in 32,768 phase shifts. Its score at the original period is negative. All dimmings have adjusted tail estimates of 1. The comparison uses the [original thresholds](SMALLSTARS.md) and the published extra factor of two for the secondary search. The same earlier observations enter both analyses. [Processing log for the second method](again_test_log.csv).

To verify all event counts and thresholds offline, run these commands. The event tables are split into three compressed files each. For a full rerun see the original search instructions and [second method](LATECLEAN.md).

    python lateaudit.py --earlier
    python againaudit.py --earlier
