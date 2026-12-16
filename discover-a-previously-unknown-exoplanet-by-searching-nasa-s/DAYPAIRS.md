# A closer look at Kepler-196 and Kepler-1387

**Keep the Kepler-196 signal on the watch list.** Its period of 22.916192 days narrowly missed the [three-search test](QUARTERS.md). All the measurements here use the same observations and the originally selected epochs. This cannot undo that miss. I also looked into the 41.029471-day brightening at Kepler-1387 that passed the control test.

I measured unbinned data near each forecast using a local line, quadratic or cubic trend fitted simultaneously with a box integrated over the 29.4-minute exposures. The times and widths were fixed. I downweighted large residuals. I tested four exclusions around the known planets, ranging from none to 1.65 times their full listed duration on either side plus one exposure. The reference exclusion uses a factor of 1.1. A usable fit requires three exposures on each side and some coverage inside. Negative depth means a brightening.

## Kepler-196

With the reference exclusions, 34 of 42 windows dim in both channels and six brighten in both. The rest are mixed. Weighted mean depths with local lines are 87 ppm in corrected and 83 ppm in raw aperture light. Omitting any individual event leaves the corrected estimate between 81 and 94 ppm. Quadratic and cubic baselines give corrected depths of 95 ppm.

| Exclusion around known planets | All quarters, corrected | Comparison only, corrected | Comparison only, raw |
|---|---:|---:|---:|
| None | 72 ppm | 41 ppm | 38 ppm |
| Narrow | 82 ppm | 66 ppm | 64 ppm |
| Reference | 87 ppm | 78 ppm | 76 ppm |
| Wide | 94 ppm | 104 ppm | 100 ppm |

The signal survives even with no exclusion, but the combined comparison depth changes substantially. The reference case has 13 comparison windows. Of these, 11 dim and two brighten in both channels. The local model ignores correlations between windows and does not include a search penalty. Check whether stellar rotation, neighbors, other stars on the same detector and the dynamics of the known system offer simpler explanations.

## Kepler-1387

The candidate period is very close to 18 orbits of the known inner planet. The reference exclusions leave only 44% median coverage of the nominal brightening. With no exclusions the combined corrected estimate is still a brightening of 64 ppm. The reference exclusions give 80 ppm and the widest 84 ppm. A simple mask-only explanation is therefore incomplete. There is no evidence here for a new transit at that period.

[Exposure table](daypairs_data.csv) · [Event-level measurements](daypairs_events.csv) · [Summaries](daypairs.csv)

    python daypairs.py --saved

To extract from the original Kepler files, run the group two training and comparison downloads in [the survey instructions](CURVE.md), then run the command without the flag. Based on NASA Kepler data via MAST.
