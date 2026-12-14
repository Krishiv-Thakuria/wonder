# Searching across separated observing seasons

The [quiet-star search](SWEEP.md) first looked for approximate periods in recent photometry and tested them on earlier data. The [binary in a neighboring aperture](NEIGHBOR.md) showed that even a small error in the period can miss an eclipse years earlier. Here I search both time ranges together, excluding the last recent sector when finding periods. These sectors have already been inspected in other searches. This is a retrospective test of a different search procedure.

I use a logarithmic grid from 0.85 to 32 days with step 0.036 days divided by the observing span in days in log period. I search twenty-minute averages of both signs and check local depths on ten-minute data. I keep up to five trials per sign and require at least two events in each training era. The removed sector is used to score these predictions. The recent light curves have been cleaned of common signals and strong waves. Historical data use a simpler running median.

## First 120 stars

95 have earlier two-minute products. The table counts [trial signals](joint120.csv) with at least two usable events in the reserved sector. The top row for each sign in a star is the highest training rank among peaks with that coverage. Positive scores mean a repetition of the predicted sign.

| Selection | Tested | Score ≥ 2 | Score ≤ −2 | Score ≥ 3 |
|---|---:|---:|---:|---:|
| All dimmings | 140 | 14 | 4 | 3 |
| All brightenings | 149 | 6 | 3 | 1 |
| Top dimming per eligible star | 66 | 5 | 1 | 1 |
| Top brightening per eligible star | 65 | 2 | 2 | 0 |

Several peaks can come from one star. Local noise scores are approximate. I rechecked the [most promising trials](checks120.csv) on two-minute data using aperture flux, position shifts and differences between alternate events. This ranking uses the reserved data. Its strongest dimming is TIC 438695853 at 6.7901 days. An [out-of-event wave](waveschecks120.csv) repeats sixteen times per proposed orbit in six sectors. Removing it and the strongest harmonic in the remaining sector reduces the mean dip from 51 to 28 ppm. The same star also has a strongly repeating brightening.

TIC 187463816 gives the highest reserved-sector score among the dips, 6.14 at 13.003 days. Two events provide that score. Aperture centroids shift during dimming. A second trial near 13.041 days also shows a displacement toward the west. These observations raise a serious blend concern.

```sh
python sweep.py batch.tsv 120
python cohort.py batch.tsv 0 120
mkdir -p prior
(cd prior && python ../retrieve_old.py 0 120)
python joint.py 0 120
python joint_report.py 0 120
python jointcheck.py 0 120
python jointwaves.py checks120.csv
```
