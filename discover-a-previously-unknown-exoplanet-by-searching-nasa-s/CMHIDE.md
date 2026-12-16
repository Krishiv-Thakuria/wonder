# How hard is it to hide the missing CM Draconis transits?

With the projected shapes held fixed, unrelated variability can sometimes hide one visit as badly as the worst real miss. Getting **two such misses** is less common. This weighs against treating the simplest trajectory as an exact description of the data.

## Sector 26 by itself

Start with the [coplanar projection fitted without sector 26](CMQUIET.md) on raw aperture light after subtracting the local behavior at the same binary phases. It predicts a long dip and a shorter dip. Adding them makes the fit worse by 37.46 robust loss units. The first interval contributes 32.68 of this deterioration.

I located 295 other windows on the same binary phases with at least 95% coverage in each interval. I subtracted the predicted loss of light from the real measurements, including their variability and noise. I measured how much the fitted model improved the result over a straight line in each interval. I repeated this without inserting anything.

| Comparison dates | Windows | As poor as sector 26 after insertion | As poor as sector 26 without insertion |
|---|---:|---:|---:|
| Same observing sector | 17 | 0 | 7 |
| Similar point-to-point noise, within 10% | 64 | 2 | 26 |
| All suitable windows | 295 | 5 | 184 |

The original measurements are quite ordinary relative to data without the inserted dips. In the first interval alone only 3 of 295 artificial crossings were as poor. In the second interval the count rises to 25. [All measurements](cmhide.csv) · [Four reductions and separate intervals](cmhideranks.csv)

## Account for all 17 opportunities to miss

For each visit I used its own orbit fitted on the other 16 visits. Sector 16 scores −41.56 and sector 26 scores −37.46. Sector 86 scores −0.49. **The other 14 favor their predictions.** The combined score is +476.93.

I repeated the insertion experiment separately for every visit and drew one comparison window per visit. Among the 225 same-sector comparisons, each visit has 7 to 17 possible windows. In the full comparison pool there are 5,347 choices across the 17 visits, some with overlapping measurements. These are the results with the neighboring-cycle correction.

| Source of real noise | Worst score ≤ −41.56 | Worst ≤ −41.56 and second ≤ −37.46 | Total ≤ +476.93 |
|---|---:|---:|---:|
| Same sector | 18.0% | 1.18% | 13.3% |
| Similar noise | 18.5% | 2.08% | 14.1% |
| All windows | 14.4% | 1.34% | 13.7% |

The first two columns use the empirical fractions directly, assuming independent draws per visit. For the second column subtract the cases with a single value below the lower threshold and all others above the higher threshold. The third column uses 50,000 random sequences. Defining the discrepancy by the **sum** of the worst two scores instead gives 2.0% to 7.8%. Without subtracting adjacent cycles, the fraction meeting both individual thresholds ranges from 1.5% to 2.1% for that reduction's values.

**These are sensitivity checks.** I chose the comparisons after seeing the failures. The predictions share training observations. The fitted shape for each omitted date is treated as the true one for the insertion, so there is no error from learning an orbit or extrapolating it. Each comparison includes the actual sampled TESS variability, some of which can be correlated. Nearby-cycle subtraction, timing masks and the removal of suspected planet dates change the available comparisons. The numbers do not give the probability of a planet.

## Reproduction

Use the two-minute data and [single-visit omissions](CMQUIET.md). Run [cmhide.py](cmhide.py) followed by [cmreplay.py](cmreplay.py). For each date add whole binary periods to the observed times and take the nearest measurements within 1.015 minutes. Exclude stellar eclipses and ±0.66 days around the original conjunctions, including in the reference light. Reject repeated indices. The original transit template is sampled at the original times with seven sub-exposures. Refitting the robust trends allows the noise to affect both sides of the comparison.

[All visit comparisons](cmreplay.csv) · [Per-visit diagnostics](cmreplayvisits.csv) · [Sequence summaries](cmreplaytest.csv)

## Next check fixed before simulation

Use the coplanar path from all 17 visits in the aperture series with cycle correction to generate one consistent injected orbit. Draw one observation sequence from the same sector at the matching binary phases for each of the 17 visits. Fit the three parameters again leaving out each visit, using the same two starting periods as the original analysis. Record the worst and second worst gains and their sum as well as the total. Compare to the unrounded observed thresholds above. Run at least 200 complete sequences if practical and report the number. This still conditions on the selected period family and windows.


### Refitting details

[cmplayfit.py](cmplayfit.py) uses the 225 same-sector windows from the previous calculation, verifies that they reproduce the single-visit insertion scores, and adds a dimming from one common trajectory instead. It first verifies the observed scores by redoing all 17 omission fits on the real data. Each simulated sequence starts with the original observation times retained in the selected comparison windows. It includes no fitted planet signal from the comparison dates by construction of the exclusion mask, although any unrelated changes to the light remain. In each of 17 fits I optimize on the other 16 visits with three exposure samples, then score the excluded visit with seven. Random seeds depend on the run number. The period family and data segments remain fixed. The script saves each sequence separately for resumption.

    python cmplayfit.py 256

## Result after learning the orbit again

**Four of 256 simulated sequences** had a worst gain at or below −41.56 and a second-worst gain at or below −37.46, using the exact values for both comparisons. This result puts pressure on the simple coplanar orbit. The sum over all 17 visits is less unusual.

![Scores of the actual visits and 256 simulated sequences](cmplay.png)

| Comparison | Observed | Median with inserted planet | Simulations at or below observed |
|---|---:|---:|---:|
| Lowest gain | −41.56 | −8.16 | 52 |
| Second lowest | −37.46 | +5.49 | 4 |
| Sum of the two lowest | −79.02 | −3.27 | 9 |
| Total gain | +476.93 | +567.44 | 45 |
| Visits with positive gain | 14 | 16 | 10 |

I ran 4,352 omission fits on these simulations plus 17 on the actual observations, trying two starting periods in each fit. None of the selected optimizations reached the cap of 42 function evaluations. The [calculation was specified before running the simulations](https://github.com/Krishiv-Thakuria/wonder/tree/3eeff9c8c1504d78f32001162be5ca04b1fe3349/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). These experiments were motivated by the observed discrepancies.

### What made those four simulations fail?

The worst two visits in runs 18, 47, 176 and 198 all used combinations of just three dates. They were sector 25 shifted by +11 binary cycles, sector 56 by −17, and sector 82 by +5. There are only 7 to 17 possible noise samples per sector. The real misses are in sectors 16 and 26. In those two sectors and sector 86, every injected score exceeded the respective actual score. This last check was exploratory. Reusing the same few comparisons prevents treating the sequence count as the number of independent observations of those sectors.

The fraction 4/256 (1.6%) describes this particular model and noise experiment. Its exact 95% binomial interval is about 0.4% to 4.0% for further draws from the same fixed pool. It leaves out uncertainty in the pool, variability not represented by the comparison dates, the search for the period and different possible trajectories. It gives no probability that a planet exists.

[Scores for all runs](cmplayfit.csv) · [All 4,369 omitted visits](cmplayparts.csv) · [By sector](cmplayvisits.csv) · [Plot and sector summary](cmplayplot.py)

    python cmplayplot.py
