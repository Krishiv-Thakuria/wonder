# Searching behind reported transits

I selected 93 [fields with small planets or candidates](additional.tsv) in TESS sectors 70–96. At selection time a reported object had to have a radius under four Earth radii and a disposition of PC, CP or KP, around a star brighter than TESS magnitude 12. I excluded the earlier host sample and required at least four sectors with two-minute data. The snapshot records the masks and product names. The optional selection script uses an ExoFOP toi.csv snapshot.

I removed observations within 0.9 reported durations on either side of each catalog center, with a minimum half-width of 0.06 days. Each sign was searched separately for periods from 0.8 to 35 days, excluding simple ratios of the reported periods. Ranking uses the weakest of the box score, local depth score and consistency across events, with a penalty for a strong half-cycle signal. The last sector is reserved until five peaks per sign have been selected. I then add the last-sector local score for exploratory prioritization. One event can score highly by chance.

## First ten fields

Of [50 dimming and 50 brightening predictions](companions10.csv), 32 and 27 respectively have a usable check in the last sector. Two dimmings and one brightening reach a holdout score of two. The leading dimming is on TIC 441739020 at 22.95616159 days, BTJD 3296.205564, width 0.165 days. Nine usable training windows have the expected sign, with average depth 158 ppm. One reserved event gives 214 ppm with score 2.40. The next trial is TIC 219776325 at 14.96433837 days, BTJD 3298.124006, width 0.22 days. Its host is variable and other strong peaks have similar periods. Neither is persuasive on this evidence alone. These periods are frozen here for tests before sector 70.

```sh
python companions.py additional.tsv 10
python companion_report.py 10
```

Check for failed downloads before summarizing. The first command resumes by target.

## Independent velocity check on TOI-1670

I applied the frozen 22.95616-day timing to 65 measurements in Table A2 of [Tran et al. (2022)](https://arxiv.org/abs/2203.04334). This test assumes a circular orbit with a negative velocity slope at transit. It fits instrument offsets and adds the authors' estimated jitter in quadrature. The other three catalog periods are nuisance terms, without assuming all three are planets.

| Nuisance model | Trial amplitude in m/s | Fraction of alternate phases scoring at least as well |
|---|---:|---:|
| Circular, catalog timing | 7.46 ± 3.81 | 0.167 |
| Free phase | 8.65 ± 4.04 | 0.139 |
| Free phase plus first harmonics for the two inner reported periods | 10.93 ± 4.30 | 0.045 |

The errors are conditional linear-fit estimates. In the simplest fit, omitting any single observation leaves an amplitude between 5.83 and 8.83 m/s. The Tull series supplies 86% of the signed projection and 59% of the weight after removing nuisance terms. Only 616 of 50,000 independent sign flips of the fitted residuals reach the observed projection, but those tests assume independent symmetric noise and ignore the search over photometric signals. Different velocity models reuse the same measurements. This weak agreement cannot validate the transit or provide a reliable mass.

Run `python tran.py && python tran_controls.py`. The first command reads the published table from the arXiv source archive. The measurements stay local.

## A failed timing test across four years

The [first 32 fields](companions32.csv) now give 114 usable dimming predictions and 100 usable brightening predictions in the reserved final sector. The two original follow-up periods were frozen after the first ten. Neither held up on older data.

For each of the two predictions I measured events in sectors 14–26, then used those observations together with sectors 70–96 to search ±0.012 days around the trial period with epoch and width unchanged. I recorded both sets of times on Wonder before checking the [intervening sectors](host_timing.txt). Data in sectors 27–60 with suitable coverage were the test. Scores are approximate, derived from local noise.

| Field | Trial period | Early depth | Intervening depth | Intervening score |
|---|---:|---:|---:|---:|
| TOI-1670 | 22.956162 d | −27 ppm | 10 ppm | 0.36 |
| TOI-1670 | 22.957062 d | 58 ppm | −3 ppm | −0.04 |
| TOI-1610 | 14.964338 d | −108 ppm | 58 ppm | 1.48 |
| TOI-1610 | 14.971298 d | 160 ppm | −48 ppm | −1.29 |

TOI-1670 had 12 intervening windows with each prediction. The earlier velocity agreement cannot compensate for this failed photometric check. TOI-1610 has stronger brightenings halfway through the cycle and variable photometry. I would not advance either signal.

I separately compared [simultaneous windows](aligned.csv) in other stars at the same spacecraft times in recent data. I used the recorded transit masks and local linear fits to unbinned corrected flux. The procedure differs from the original ranking and can include a different number of events. For TIC 229455001, the average apparent dip was 117 ppm. The mean of same-camera reference medians was 57 ppm over eleven windows. Common signals may explain some of this lead.

```sh
python companions.py additional.tsv 32
python companion_report.py 32
python common_host.py
python early_hosts.py 441739020 219776325
python refine_host.py 441739020 219776325
```

### Three more predictions tested in earlier years

Using the first dimming period per star from companions32.csv, I held period, epoch and duration fixed. Each depth is the mean of usable event depths, with sign positive for dimming. Scores use event scatter. The [full output](earlier_three.txt) also includes an alternative local fit and exploratory timing shifts.

|TIC|Period (days)|Earlier sectors|Positive / usable|Mean (ppm)|Score|
|---|---:|---:|---:|---:|---:|
|229455001|27.258407|26|8/13|28|1.65|
|219857012|9.877297|26|33/54|16|2.17|
|236817690|25.747695|14|4/10|−41|−1.67|

The first signal weakens relative to the recent 117 ppm estimate. The second is modest after multiple targets and competing brightenings. The third reverses sign. None earns a discovery claim. Recompute from the frozen predictions with

```sh
python early_hosts.py 229455001 219857012 236817690
python earlier_test.py 229455001 219857012 236817690
```

## All 93 hosts

The [full ranking](companions93.csv) retains 441 dip trials and 427 brightening trials. Of those, 322 and 305 respectively had usable events in the last sector. Seventeen dimmings and six brightenings scored at least two there. When requiring two or more usable events, ten of 166 dimmings score at least two and ten score below minus two. This symmetry is a warning about the apparent excess.

I tested **all** 23 qualifying predictions using 347 earlier files from those 20 stars. I held the periods, epochs and durations fixed. [None](held93.csv) reached a score of two again. The historical test includes previously checked predictions, so the counts overlap earlier reports.

| Sign | Periods | Earlier windows | Highest score | Median score |
|---|---:|---:|---:|---:|
| Dimming |17|654|1.83|−0.53|
| Brightening |6|324|0.68|−0.05|

TIC 159418353 at 2.54659 days led the recent ranking with a reserved-sector score of 5.83 over four events. Its 110 older windows give a mean of 0.02 ppm. TIC 317597583 had two recent periods at 1.525 and 5.264 days, both with reserved scores above 2.8. Their historical scores are 1.41 and −0.83. Long extrapolation can lose real signals with imperfect periods. These results test the predictions as recorded.

```sh
python companions.py additional.tsv 93
python companion_report.py 93
python held93.py
```

The last command only needs the committed trial table and file list. It retrieves the earlier observations and can run separately.
