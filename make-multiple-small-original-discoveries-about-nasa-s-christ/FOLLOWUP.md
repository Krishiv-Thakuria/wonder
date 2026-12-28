# Two very different years in one patch of sky

**GQ Mon lost nearly nine tenths of its green light in four weeks.** That was between 22 December 2025 and 19 January 2026. It was brighter again in February. It was faint on 23 September, then 7.65 times brighter on 19 October. A second network of telescopes saw both swings too. The star in the bottom row had faded years earlier and was still faint in all four pictures.

![Common-scale ZTF g cutouts of both stars and independent light curves for GQ Mon](results/two_swings.png)

These are selected dates in ongoing, irregular variability. Two faint pictures months apart tell us little about what happened between them.

## Same stars, different times

| Star | What changed after the [seven-season survey](OPTICAL.md)? | Independent evidence |
| --- | --- | --- |
| Mon-491 / GQ Mon, seq 5106 | 15.486 to 17.914 mag in g, or 10.7% of the December flux left in January. In the autumn it went from 17.842 to 15.633. | At ASAS-SN, December to January monthly medians fell in all 4 matched cameras by 0.66–1.59 mJy. September to October medians rose in all 3 by 0.70–1.46. All 5 cameras were fainter in September–December 2026 than those months of 2023, by 1.27–1.78 mJy. |
| Mon-349, seq 4877 | Seven later ZTF g frames have median 18.44 mag and nine r frames have median 16.87. This is close to the faint 2024 season at 18.39 and 16.82. The much brighter 2020 season had 16.93 and 15.49. | September–December 2026 was fainter than those months in 2020 in 4 of 4 matched cameras. Median difference −0.28 mJy. Relative to 2023 the signs were mixed and median difference +0.03 mJy. |
| Mon-94, seq 5249 | A bright neighbor complicates the earlier result. | No ASAS-SN visits met the main cut, even after increasing the maximum uncertainty from 0.14 to 0.20 mJy. An unconstrained run gives extreme shifts. We exclude it from this comparison. |

### Why take the changes seriously?

* **Direct imaging.** The [16 frames](results/forecast.csv) were selected for a [different star](RECURRENCE.md) before inspecting these data. The measured [brightness and centers](results/late_images.csv) include all five original targets. Both GQ Mon contrasts persist within 0.03 mag across the four aperture choices. The centroid stays within 0.10 pixel of the expected position in all seven full 2.5-pixel g apertures. The cutouts use that calibration, a consistent smoothing target and a single nonlinear color scale. The circles mark the stars. See [image method](IMAGES.md).
* **Independent cameras.** [Five nearby comparison stars](results/ground_refs.csv) showed absolute changes below 0.17 mJy in all comparable camera pairs for the two one-month contrasts. We sought stars stable in earlier ZTF observations, so this checks for common offsets, without measuring how rare the changes are. Some camera-months have only one visit. Relaxing the error cut to 0.20 or dropping the upper bound preserves all signs for the GQ Mon swings, though one September–October change falls to +0.04. One additional camera reverses the Mon-349 long-term sign when noisier data are included. A star about 19″ away is much brighter than Mon-349. Camera-dependent blending makes its absolute ground flux particularly unreliable.
* **Timing.** For [pairs of measurements](results/ground_pairs.csv) within half a day in the older archive, Spearman correlations of brightness between instruments range from 0.96 to 0.99 within each camera at GQ Mon (111 pairs in total), and 0.90 to 0.96 at Mon-349 (114 pairs). Recent GQ Mon visits lie within two hours of the December, January and October frames. The nearest September visit is over two days earlier. Its slightly negative flux is compatible with zero within two quoted epoch errors. The plot uses nominal AB fluxes for ZTF, without correcting for different passbands or reference flux offsets. Cadence, bandpass and missing exposures prevent precise cross-survey amplitude comparisons.
* **Historical context.** Of [884 older GQ Mon night pairs](results/ground_history.csv) separated by 20–35 days in g, nine brightened and 37 faded by at least two magnitudes. The pairs share nights. This is neither a record claim nor a probability for finding such an event in a large search. The contrast dates were picked after inspection. [Stauffer et al. 2016](https://doi.org/10.3847/0004-6256/151/3/60) already discuss irregularity at Mon-491. Follow-up searches of GQ Mon, Mon-491, Mon-349 and the two [2MASS names](results/optical_ids.csv) with dates and brightness terms did not identify these specific observations. Priority remains open.

## Reproduction

Use the [README environment](README.md#reproduce). Run in order, retaining the frozen forecast table in the repository.

```sh
python seasons.py
python withheld.py
python camera.py
python groundplot.py
```

ASAS-SN Sky Patrol V3 subtraction plus reference, g only, before BJD 2461402.0, native quality 0, good image, positive epoch error below 0.14 mJy, including negative fluxes. [Visits](results/ground_recent.csv) combine at least two exposures within a run of gaps ≤0.03 day on the same camera and reference, weighted by inverse variance. Shared reference errors are omitted. We compare [visit medians separately on each camera and reference](results/ground_cameras.csv). Calendar bins use the date of the mean BJD. For older pairs we compare BJD to heliocentric JD, and for newer ones to image JD, without a small light-time correction. The controls lie within 10′ of GQ Mon and have seven seasonal ZTF g medians with standard deviation <0.025 mag and median 15.4–16.8 on the same channel. Each lies within 0.6″ of a Gaia DR4 source, >25″ from a second source brighter than G=19.8 and >30″ from the candidate member catalog.

ASAS-SN release 545c5a6c6a4598b7, serve ID 323dcb2d955c0a18. The live data layer includes preliminary measurements and may change on rerun. See the [ASAS-SN acknowledgments](README.md#prior-art-and-credits) and [ZTF DR24, Gaia and IRSA credits](OPTICAL.md#data-credits).
