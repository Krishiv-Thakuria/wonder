# The two strongest Kepler comparisons overlap known transits

**None of the [1,581 predictions](SUNLOCK.md) passed.** Of the 791 dip predictions, only two scored at least four on the comparison dates. Both come from the original search with narrower masks. The smallest corrected empirical tail for any dip was 0.250, well above the limit of 0.05. Three of 790 brightening predictions also reached four. The smallest corrected tail among those was 0.527.

To check the two apparent repeats I returned to the light curves and measured the same periods, phases and widths after expanding the exclusion intervals around the reported transiting objects. The intervals come from an earlier study of [changes in transit times](BEATS.md). I left the original comparison scores unchanged in the discovery table.

| KIC | Days | Initial search score in time domain | With wider masks | Comparison score | With wider masks |
|---|---:|---:|---:|---:|---:|
| 5446285 | 1.82009 | 19.82 | −0.42 | 7.77 | −1.17 |
| 6185476 | 2.20671 | 4.53 | 0.87 | 4.23 | 1.81 |

The extra masks removed 144 of 531 near-center samples on the comparison dates for KIC 5446285. Those 144 samples averaged **358 ppm dimmer** than the smoothed baseline. The other 387 averaged 8 ppm brighter. For KIC 6185476 the corresponding averages are 778 ppm dimmer on 43 samples and 32 ppm dimmer on the remaining 244. These are simple averages inside the trial boxes. The scores above use paired comparisons on both sides of a modeled transit. The extra masks also change background fits.

Both signals therefore depend on dates affected by previously reported objects. This can generate high scores in more than one observing season. A moving transit can slip past a mask at its mean period and return on a shorter trial period.

[Forecast tests](sunhold.csv) · [Quarter contributions](sunquarters_hold.csv) · [Same timings with larger masks](sunleak.csv)

Run `python sunaudit.py` offline to rebuild the scores from 6,612 quarterly contributions and check the published decision rule. It uses the recorded counts of phase shifts exceeding each score. For the full phase calculation use [the original commands](SUNLOCK.md) followed by `python sunleak.py`.
