# When an extra dip tracks a star's own rhythm

**TIC 209463384 looks much less promising after accounting for a faster brightness variation.** The recent search yielded a 0.512145-day dip with 104 of 134 measurements dimmer than their local comparison times. The strongest variation in the same light curve repeats about twice per proposed orbit. Can we predict the dip by observing those other cycles?

I hid a window extending 1.1 transit durations to either side of each predicted center. I used the rest of the measurements to fit a smoothly changing periodic shape at an integer subdivision of the proposed period. Three sinusoidal harmonics capture much of the asymmetric variation. I then subtracted the prediction from both raw and corrected light without refitting the proposed period or phase.

| TIC | Days between dips | Faster cycles per dip | Original score | After model | Original mean loss, ppm | Predicted, ppm |
|---|---:|---:|---:|---:|---:|---:|
| 209463384 | 0.512145 | 2 | 10.96 | 1.16 | 2,322 | 1,923 |
| 209463384 | 1.024256 | 4 | 10.53 | 0.81 | 3,423 | 3,155 |
| 201467153 | 2.080003 | 8 | 7.91 | 4.06 | 3,039 | 1,497 |
| 201467153 | 3.380105 | 13 | 7.49 | 3.07 | 3,981 | 2,674 |
| 44795539 | 0.988192 | 2 | 6.90 | 5.30 | 1,352 | 140 |
| 44795539 | 1.975898 | 4 | 6.82 | 4.56 | 1,962 | 504 |

The model predicts 83% and 92% of the mean depths for the two clocks on TIC 209463384. It accounts for less of the signal on TIC 44795539. No residual here suffices to identify a planet. Activity, pulsation and even another eclipse repeating on the shorter period are possible explanations. The data in this table are from the same recent observations used to discover and choose the clocks.

### Details and checks

I inspected three red stars with strong recent peaks and faster periods. For each, take the first-ranked dip and the best by the [forecast ranking](SMALLSTARS.md). Round the number of faster cycles in one predicted orbit using approximate dominant frequencies of 3.90, 3.85 and 2.02 cycles per day in table order. This choice used the original light curves. Only the subsequent regression excludes the windows.

Fit a local line and three harmonics in overlapping six-day segments. Blend predictions with a smooth taper and reject large excursions on the training samples. A single sinusoid is insufficient for the first star. Five harmonics or twelve-day segments yield similar results for that star. Inserting 1,000 ppm dips after impulse rejection changes the estimated depth by about 999 ppm for all six clocks. The exact same times remain eligible for the original test on earlier observations.

[Recent peaks](laterotation_input.csv) · [All model choices](laterotation.csv) · [Individual sectors](laterotation_sectors.csv)

### Reproduce

Run from the challenge directory. The script downloads only the recent files of these stars.

```sh
c++ -O3 -std=c++17 planeshape.cpp -o planeshape
python laterotation.py
```
