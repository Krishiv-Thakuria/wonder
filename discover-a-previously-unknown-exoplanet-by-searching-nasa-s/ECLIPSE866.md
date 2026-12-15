# Eight predicted windows near an eclipsing neighbor

![Timing and centroid checks for EPIC 211825866](eclipse866.png)

**Reject the 6.331526-day trial on EPIC 211825866, also known as TIC 186814739.** The top supplemental dip from K2 predicts eight usable TESS windows in sectors 44–46. All eight have positive standardized contrasts in both TESS products. The two scores are 5.16 and 5.22. The score without the largest contribution in each is 4.16. Twenty of 8,192 shifts for this one orbit match or beat the weaker score. Those counts omit the rest of the survey. Inspection shows why even this pattern can mislead.

## A different clock in the same aperture

The [Gaia DR3 eclipsing binary table](https://gaia.aip.de/metadata/gaiadr3/vari_eclipsing_binary/) contains [source 657014173908523776](https://vizier.cds.unistra.fr/viz-bin/VizieR-5?-source=I/358/veb&Source=657014173908523776) 17.17 arcseconds from the target, about 16.8 west and 3.5 north. Its period from Gaia is 0.94986825 days. The K2 catalog period used for masking is 0.95017067 days. The two differ by 26 seconds per orbit. The 6.331526-day prediction lasts 6.66569 binary orbits, very close to 20/3. The default mask left some of the eclipses in view.

The corrected TESS data folded on the Gaia period show a deep dip near phase −0.035 and another near 0.46, relative to the primary eclipse extrapolated from the Gaia model. The offsets can reflect timing errors. Four of the eight trial events lie between phase 0.473 and 0.483, near the shallower eclipse. They are the largest four measured contrasts. The other four lie between 0.142 and 0.152. Using a time mask that removes only the K2 cataloged transits does not remove the companion sequence.

## Subtract only what repeats on other dates

For each sector, predict every exposure from other binary orbits. Exclude the entire orbit group containing the exposure, using orbit number modulo three. Also omit training points within two window widths of every 6.331526-day prediction, even in the other groups. Interpolate medians in 144 phase bins. Use the same sampling and outlier decisions as the registered search. The model alone gives positive standardized contrasts at all eight predictions. Their mean corrected contrast is 4,003 ppm, compared with 4,631 ppm observed. The contrast statistic subtracts a robust sector center before scaling, so a positive score can include a slightly negative individual depth.

| Series at fixed predictions | Corrected score | Raw score |
|---|---:|---:|
| Original | 5.16 | 5.22 |
| After 72-bin subtraction | 1.43 | 1.25 |
| After 144-bin subtraction | 1.14 | 1.03 |
| After 288-bin subtraction | 1.19 | 1.23 |
| 144 bins and an added 2,500 ppm dip | 5.60 | 5.90 |

The added box lies at the trial times and changes no training points in the binary model. The recovered mean corrected increment is 2,438 ppm with the measurement grid and masks held fixed.

## Independent location diagnostic on the same TESS exposures

Use the raw aperture flux and flux-weighted image coordinates converted to arcseconds. Center two windows per cycle at phases −0.035 and 0.465. Measure the middle ±0.020 cycles against a line between the two flanks 0.08–0.135 cycles away. Sum the flux-weighted position differences, then divide by total missing flux. This estimates the location of light removed from inside the TESS aperture.

* For 69 deeper eclipses, the mean depth is 2.92 percent. Missing light lies 10.29 arcseconds west and 2.69 north of the target.
* For 68 shallower eclipses, the mean depth is 0.97 percent. Missing light lies 10.35 arcseconds west and 2.11 north.
* Subtracting the pointing correction from the measured positions gives 9.43 west and 2.49 north for the first group and 9.12 west and 2.20 north for the second.

The position depends on the sector and falls between the catalog stars. Partial aperture coverage and detector response can move these estimates. We have not measured the exact location of the binary. The direction, similar positions of both eclipses, and successful prediction from other dates make the 6.33-day interpretation unpersuasive. This analysis was prompted by seeing the TESS result. The original registered survey scores are untouched.

[Gaia row](gaia866.csv) · [Phase curve](phase866.csv) · [Observed minima](minima866.csv) · [Eight events](events866.csv) · [Eclipse positions](motion866.csv) · [TESS source hashes](files866.csv)

Run the first three commands offline. The last two retrieve the public TESS products using the saved Gaia row. Add --query to subtract866.py to repeat the Gaia lookup via VizieR. If running both full scripts in a fresh checkout, the first retrieves the originals and the second reads those files.

    python subtract866.py --offline
    python motion866.py --offline
    python plot866.py
    python motion866.py
    python subtract866.py
