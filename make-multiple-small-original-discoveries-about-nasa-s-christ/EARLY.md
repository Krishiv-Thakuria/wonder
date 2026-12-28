# Did the five dips start earlier?

TESS saw five dips at Mon-6975 in December. Looking back one and two cycles from the first clean dip lands near two more apparent fades, on **1 December and 28 November 2026**. Both appear at the right place in the images. We keep them separate because TESS warned of stray light during the entire earlier week.

![Two apparent dips in orange in the flagged week, five clean dips in teal, local sky and two TESS difference images](results/early.png)

## Why keep the warning?

At this position the [primary analysis](PAIR.md) had 4,398 valid exposures in sector 111. The 2,453 earlier measurements inspected here have **QUALITY exactly 2048**. This indicates predicted Earth or Moon stray light in the camera field, per [NASA's TESS data product description, section 9](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf). The local sky reaches about 4,361 electrons per second per pixel, versus a clean maximum around 212. We keep only the 2,046 flagged frames below 250 for the main sensitivity check, after inspecting the background. None enter the clean five-dip result. Large excursions in the first part of the flagged week remain unusable.

## What survives?

Use the [previously examined](PAIR.md#unresolved-observations) clean center at BTJD 4378.63 and the historical 2.8 days from [Stauffer et al. 2015](https://arxiv.org/abs/1501.06609). Step back one and two cycles. At the two extrapolated times use the same ±0.095-day central window and comparison windows 0.55 day to either side. We had seen the earlier curve before computing this check.

| Window center in BTJD | Central pixel loss | Loss with weighted aperture | Central loss before and after fitting detector effects | Largest other peak loss |
| --- | ---: | ---: | ---: | ---: |
| 4373.03 | 26.1% | 19.6% | 9.58 → 9.65 e⁻/s | 0.63% |
| 4375.83 | 16.0% | 12.8% | 5.75 → 5.74 e⁻/s | 0.21% |

The [difference image measurements](results/early_check.csv) have their largest local loss in the pixel nearest the unresolved pair. As in the [main stress tests](README.md#reproduce), the fit uses other pixels to estimate a gain change, a small pointing shift and planar background changes. With sky ceilings of 220, 250, 350 or no ceiling, the first central contrast ranges from 26.1% to 26.7% and the second stays near 16%. The first post-dip reference has just **11 exposures** with the 250 ceiling. Its sky contrast is 6.8 e⁻/s, large compared with the 9.6 e⁻/s signal, so residual background and window placement matter.

Shifting the two windows together in 0.02-day steps across one cycle, [7 of 105 usable offsets](results/early_shifts.csv) have both contrasts at least as large as the weaker observed one. Nearby shifts overlap. This is a sensitivity measure, with no formal false-alarm interpretation. A Sky Patrol V3 cone search returned no catalog entries within 6″ at this location. No independent confirmation of these individual dips was obtained. The resolved Gaia result does not identify which component dimmed here.

## Reproduction

Use the [README environment](README.md#reproduce) and run `python straylight.py`. The plot shows hourly medians. The calculations and sky cut use individual exposures. Light curves use the same faint-pixel sky mask derived from the clean images. The reported times are BJD TDB minus 2457000. See [TESS and ASAS-SN credits](README.md#prior-art-and-credits) and [prior work on Mon-6975](PAIR.md#what-was-already-known).
