# Can K2 predict additional transits in TESS years later?

![Known-planet controls and shifted survey maxima](missions.png)

**None of the 3,937 fixed predictions passed the registered TESS test.** We recovered several known planets as controls. The two strongest additional dimmings both have evidence of an eclipsing contaminant. The [opposite-direction search](BACKWARD.md) uses a different set of stars.

The [test design](TWO.md) and [K2 predictions](K2LOCK.md) preceded retrieval of these TESS files. The 126 systems yielded 540 two-minute products containing 8,397,341 usable cadences. A prediction is a period, epoch and duration, with a direction and rank. Distinct predictions can share events. The 35 unmasked known-planet controls are separate.

| Comparison | Dips | Brightenings | TESS windows | Dips clearing basic checks | Rises clearing basic checks | Passes |
|---|---:|---:|---:|---:|---:|---:|
| Original | 1,000 | 1,000 | 81,760 | 1 | 6 | 0 |
| Supplemental | 968 | 969 | 45,011 | 2 | 5 | 0 |

The basic checks require at least four windows, two sectors, three positive contrasts of the requested sign in both products, a weaker score at least three, and at least two after dropping the largest individual contribution per product. Then at most 408 of 8,192 time-shifted survey maxima may match or beat the score. Shared TESS exposures make corrected and raw scores dependent. Use the weaker of the pair.

| Trial family | Shift threshold for the upper 5% | Best observed score of either sign |
|---|---:|---:|
| Original list, rank one of each sign | 7.30 | 5.41, brightening |
| Original list, all ranks | 10.68 | 6.98, brightening |
| Both lists, all ranks | 11.34 | 6.98, brightening |

The last family is used for supplemental predictions. Thresholds are the 409th largest shifted maximum, which the observed score must strictly exceed. These are empirical comparisons under a timing perturbation, not Gaussian significance levels or planet probabilities.

## Four dip predictions scored at least three

| EPIC | Period in days | List and rank | Score | Usable windows | Single-prediction exceedances | Survey exceedances |
|---|---:|---|---:|---:|---:|---:|
| 211490999 | 1.226772 | Original 4 | 3.23 | 68 | 1 | 7,978 |
| 211825866 | 6.331526 | Supplemental 1 | 5.16 | 8 | 20 | 5,531 |
| 211808055 | 8.466457 | Supplemental 7 | 4.19 | 5 | 13 | 7,259 |
| 211516501 | 21.333133 | Supplemental 6 | 3.47 | 2 | 15 | 8,079 |

The first period is close to five repeats of the [K2 pointing cycle](ROLL.md). Its K2 scores differed sharply between the pipeline and pointing-corrected aperture, 0.88 versus 11.54. The second is explained by [a Gaia neighbor](ECLIPSE866.md). The third depends on [two events from a documented false positive](LEAKBOTH.md). The fourth lacks the required number of events.

A diagnostic after finding the two blends removes those fields from the simulated maxima. The original all-rank threshold falls to 4.64. Even then 6,298 shifted surveys match or beat 3.23 at full precision. The [three sets of maxima](omitfields.csv) use zero omissions, then omit EPIC 211808055, then also EPIC 211825866. None of these exclusions affected the registered decisions.

## Controls and sensitivity

Of 35 unmasked benchmark systems, 17 had the first K2 dip match the timing of a known planet across the K2 observations. Seven of those 17 reached a lower TESS score of three. None of the 18 timing misses reached three. For K2-182 b, K2-98 b, K2-330 b, K2-337 b and K2-197 b, every usable TESS window had positive depths in both products. The other two recoveries, K2-180 b and K2-122 b, gave 16 of 21 and 31 of 46 positive windows. These descriptive controls have known signals left in the data and are not screened as discoveries. The incomplete recovery rate makes it unsafe to infer that no additional planets exist.

## Evidence and reproduction

[Source products and hashes](tessepochs.csv) · [Control results](missionknown.csv)

| List | All scores | Per-window scores, gzip | 8,192 maxima |
|---|---|---|---|
| Original | [Table](missiontest.csv) | [Events](missionevents.csv.gz) | [Shifts](missionmax.csv) |
| Supplemental | [Table](extratest.csv) | [Events](extraevents.csv.gz) | [Combined shifts](extramax.csv) |

Use the README dependencies. The first commands reconstruct every observed score and decision from the published event contributions and trial maxima, summarize omissions and rebuild the plot.

    python checkmissions.py
    python omitfields.py --offline
    python plotmissions.py

For a full TESS replay in a clean checkout, repeat --fetch on missing products. The last command reruns both folds for the omission diagnostic and checks the original maxima for exact agreement.

    python tesspredict.py --fetch
    python tesspredict.py
    python tesspredict.py --extra
    python tesspredict.py --controls
    python omitfields.py

A batch replay reproduced all seven prediction, event, shift and control tables byte for byte after decompression.
