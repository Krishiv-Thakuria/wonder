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
