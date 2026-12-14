# When the spacecraft sets the apparent period

![K2 scores and alternate time offsets for EPIC 211424769](k2roll.png)

The [two-spacecraft search](TWO.md) uses the K2 exposures first. In the first 31 fields in EPIC order, **all six leading dips scoring at least eight and all three leading brightenings scoring at least eight** have periods within 0.2 percent of an integer multiple of 12 K2 long cadences. This pattern is a warning. Neither a transit shape nor repetition across campaigns rules out the spacecraft itself.

The most extreme example is EPIC 211424769. The search selected 0.980555 days, close to 48 exposures. We counted the [thruster firing flag](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37) in the original light curve files. In campaign 5, 185 of 199 flagged exposures fall at the same remainder after dividing the exposure number by 12. In campaign 18, 94 of 101 fall at one remainder, shifted by three exposure slots. The observed time per 12 exposures after removing the barycentric correction is about 0.245203 days in both campaigns.

Shift the predicted center by six exposures at a time, keeping the period unchanged. The apparent dip returns every 12 exposures and a brightening falls between each pair. This is hard to explain with a single transit every 48 exposures. The same pattern appearing at multiple unrelated stars makes an instrumental origin plausible. This diagnostic alone cannot establish what causes every individual dip.

| Offset in exposures | 0 | 6 | 12 | 18 | 24 | 30 | 36 | 42 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Usable windows | 105 | 112 | 110 | 111 | 101 | 104 | 111 | 89 |
| Signed score | 14.0 | −3.7 | 3.6 | −7.9 | 10.2 | −7.9 | 9.2 | −8.5 |

Of all the leading predictions, 20 of 31 dips and 18 of 31 brightenings meet the proximity rule. The fractional tolerance was chosen after inspecting this subset. For long periods proximity by chance becomes easier. These are descriptive checks before the independent TESS test. Keep all original predictions regardless of this diagnostic.

[Leading periods](roll31.csv) · [Flag counts](roll31meta.csv) · [All timing offsets](roll31offsets.csv)

## Reproduce

Run the first command for the offline audit and figure. Run the following commands to reconstruct the data. A C++17 compiler is required. The final script searches just the first 31 fields if no predictions are cached. See [TWO.md](TWO.md) for the search details.

    python plotroll.py
    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python testk2.py
    python campaigns.py
    python rollk2.py
