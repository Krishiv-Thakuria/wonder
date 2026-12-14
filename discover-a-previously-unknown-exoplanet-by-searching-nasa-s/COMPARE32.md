# Comparison across previously selected hosts

The first 32 rows of additional.tsv give 30 fields with enough early and middle coverage and 29 with applicable period ratios. These are overlapping searches, with internal checks only.

* [Wide filter](resonancewide_all.csv) and [short filter](resonance_all.csv). After keeping periods with at least three reserved events, the strongest training dip in both scans belongs to [TOI-1438](TOI1438.md). It is also the highest short-filter check after dropping the largest event. The next short-filter check is at three times the period around the same star. Two longer wide-filter signals pass it on the reserved score. The strongest wide-filter brightening scores 7.31 in training but reverses on withheld sectors.
* [Fast planets](ultralong_all.csv). Scan 0.22–1.25 days on the earliest and latest data, reserving the middle. Only one of 150 dips and four of 150 brightenings reach 2 in both held scores. In a [separate historical check](ultra_old.csv) of six top predictions of each sign from rapid93.csv, none reach 2 in both scores.
* [Broader period search](multi.csv). Of 297 predictions, 146 dips and 142 rises cover at least three withheld windows. Ten in each group reach 2. Three dips and one rise reach 3. [Event remeasurement](multi_checks.csv) shows TIC 199712572 is sensitive to a single 1000 ppm dip, with mean corrected depth falling from 126 to 29 ppm after dropping it. Among four selected fields, only TIC 236817690 yielded additional QLP dates. The 6.575-day prediction gives just 10 ± 13 ppm corrected across [32 extra windows](bridge_epochs.csv), insufficient support.

Run commands from this directory. The full download is several GB. Diagnostic scores are rankings and are not calibrated probabilities.

    python compare32.py fetch
    c++ -O3 -std=c++17 resonant.cpp -o resonant
    python resonant.py 32
    python resonant.py 32 --wide
    c++ -O3 -std=c++17 rapidbox.cpp -o rapidbox
    python rapid_old.py
    python longrapid.py
    python compare32.py ultralong resonance resonancewide
    python broad_hosts.py $(head -32 additional.tsv | cut -f1)
    python multi_report.py
    python bridge.py

## Unrestricted comparison

Run the same wide local-depth procedure at 0.75–25 days, without requiring a ratio to the known periods. Keep all eras together and remove periods very close to selected harmonics of known transits. Across 30 eligible fields, the [720 retained sequences](broadgrid.csv) contain 27 dips and 19 rises scoring at least six. Seven dips and one rise reach 6.5. **Only the TOI-1438 inner dip exceeds seven**, with a score of 7.64. Many high rankings come from the same star at related periods, particularly TIC 229455001 with peaks in both directions. Scores are correlated.

Take the top four per sign and field plus any additional score above six. Refit at original cadence with a local time and pointing baseline and compare [247 sequences with enough usable events](unbinned32.csv). The robustness score takes the lower of the two flux products' mean signed depths after removing the largest depth in each, divided by the corresponding original event-scatter standard error. It is a ranking diagnostic on selected data. Two dips and two rises score above five. The only two above six are TOI-1438 and TIC 198206613 (TOI-1741), at 2.46177 and 21.01247 days respectively. See the separate [TOI-1438 report](TOI1438.md) for improved timing.

    python compare32.py fetch
    c++ -O3 -std=c++17 resonant.cpp -o resonant
    python broadgrid.py
    python unbinned32.py
