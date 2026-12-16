# What do the 20-second exposures add?

The fast and ordinary TESS apertures share a large fraction of their noise. I matched **167,687** two-minute samples to groups of six 20-second measurements in thirteen visits. I used the [original forward trajectory](CMORBIT.md) for two retrospective checks. The first supports a real change in measured light. The second is inconclusive.

### Subtract the correlated part

I estimated how much of the change in the fast mean can be predicted by the change in the two-minute aperture measurement, using neighboring pairs more than a day from the predicted visit and away from the stellar eclipses. Call the robust slope b. It ranges from 0.760 to 0.831. The relative scale of real dimming in the two products, estimated from the deep stellar eclipses, is close to one. This distinction matters. The [onboard processing](https://heasarc.gsfc.nasa.gov/docs/tess/TESS-CosmicRayPrimer.html) differs, so the same astrophysical dimming can appear with different noise.

Subtracting b times the two-minute series from the fast mean leaves a smaller predicted signal. I scaled the transit depth by the difference between the eclipse scale and b. Both products use aperture flux. The model predicts the times and shapes without further fitting.

| Change to b | Total gain | Positive paired visits | Minimum gain omitting one visit | Shifted scores at least as high out of 131,072 |
|---|---:|---:|---:|---:|
| 0 | +42.4 | 10 of 13 | +29.6 | 0 |
| +0.03 | +26.9 | 10 of 13 | +17.0 | 4 |
| −0.03 | +61.3 | 10 of 13 | +36.0 | 0 |

For the central slope, the contributions for predicted crossings of stars 1 and 2 are +25.4 and +17.0. Each gain compares robust fits with local lines. I randomly selected one eligible whole-binary-period shift per visit, using **197** eligible paired dates including the originally predicted ones. This preserves the phase of the deep stellar eclipses.

These counts describe a restricted comparison. The slope estimated on adjacent exposures may be inappropriate for hour-long variations. Stellar signals and slow instrument effects can survive subtraction. The fast observations have already been examined, the path used many of the same measurements and a linear subtraction cannot manufacture an independent observation.

### Keep only changes inside each two-minute interval

I removed the mean of each group of six from both the fast observations and the template. This isolates the small brightness gradient expected where a dip begins or ends. I used a clipped dot product with that gradient. **52,647 of 131,072** comparison sums score at least as high. Even under an idealized noise model the expected template norm is only 1.69 in noise units. This check provides little power to distinguish the predicted edges.

[Calibration by sector](cmfinecal.csv) · [Scores per shift and crossing](cmfine.csv)

    python cmfinecheck.py

To regenerate from the observations, use the [two-minute files](CMJOINT.md) and [fast files](CMFAST.md), compile the orbit library, then run the following.

    python cmfine.py
    python cmfinecheck.py
