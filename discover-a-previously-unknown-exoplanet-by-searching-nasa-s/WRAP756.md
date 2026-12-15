# The strongest apparent dips on EPIC 210666756 line up with a prior detection

![Dips separated according to overlap with the pipeline signal](wrap756.png)

In a [TESS search](BACKWARD.md) the best dimming for this star repeats every 1.0468798 days. It scores 11.06. The strongest earlier detection for this field in the [TESS pipeline reports](backcrossings.csv) has period 1.39645 days and epoch BTJD 2448.53. The K2 catalog used to mask known transits includes two slightly different periods, 1.396291 and 1.39657671 days. Small differences in timing accumulate across years.

I replayed the search on the five TESS sectors for this field and tested whether each measured transit window overlaps the pipeline detection. Use half the sum of the durations as the matching tolerance. The 25 overlapping windows account for 93.35% of the signed sum. Remove them and the other 23 windows score just 1.03 in corrected light and 1.09 in raw light. The original score uses the average over the two products and divides the sum by the square root of the number of windows. It is a ranking statistic.

## Why a fixed period comparison missed this

Four trial orbits fall 2.64 minutes short of three pipeline cycles. The strong events in sectors 42–44 occur at trial cycles 1 modulo 4. In sectors 70–71 they occur at cycles 0 modulo 4. Which cycles are measurable changes because the known-transit masks also drift. A comparison that demands a single cycle class across the whole baseline misses the alignment. Check individual windows as well as period ratios.

This removes support for an additional short-period planet in this particular signal. It does not establish the nature of the prior detection. The measurements use TESS alone and leave the prospective K2 forecasts unchanged.

[Trial timing](wrappeak.csv) · [All windows](wrap756.csv) · [Earlier reports](backcrossings.csv) · [Source file hashes](ledger109.csv)

Run the first command to check the scores, event assignments and plot offline. To regenerate from the archive use the next two commands. The final command rebuilds all 376 earlier reports on 103 fields from 134 pipeline files, with a hash check.

    python wrap756.py --offline
    c++ -O3 -std=c++17 twoscan.cpp -o twoscan
    python wrap756.py --fetch
    python reportback.py --fetch
