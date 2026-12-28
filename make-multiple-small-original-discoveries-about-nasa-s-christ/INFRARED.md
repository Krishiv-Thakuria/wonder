# When Mon-935 faded, its infrared light grew

In October 2021 we could see only **41% as much red light** from the direction of Mon-935 as in October 2019. At the same time of year, NASA's infrared telescope measured **162% as much light** at 4.6 microns. A separate count of light in the original infrared images gives essentially the same ratio. The extra infrared light falls at the star's position.

![Six years of visible and infrared comparisons and three annotated NEOWISE image panels](results/infrared.png)

This is a change over years. We have no measurement of how one band responds to the other from hour to hour. The visible observations cover windows around the infrared visits. A change in illumination of nearby dust is one possible explanation. No cause or energy budget follows from these two bands. The star is in the NGC 2264 field and appears in the cluster census, though its Gaia DR4 parallax of 1.01 ± 0.08 mas warrants a closer membership check.

## What changed?

| Visit | Nights in red | Red magnitude | W1, 3.4 μm | W2, 4.6 μm | Clean infrared exposures |
| --- | ---: | ---: | ---: | ---: | ---: |
| October 2019 | 16 | 17.244 | 12.020 | 11.314 | 6 |
| October 2020 | 12 | 17.778 | 11.973 | 11.287 | 8 |
| March 2021 | 16 | 18.124 | 11.599 | 10.849 | 8 |
| October 2021 | 16 | 18.206 | 11.567 | 10.788 | 8 |
| March 2022 | 6 | 18.533 | 11.775 | 10.935 | 8 |
| March 2024 | 7 | 18.084 | 11.939 | 11.170 | 8 |

In each band, a smaller number means more light. The entire [infrared visit history](results/ir_visits.csv) includes eight earlier usable visits from 2014 through March 2018, with W2 medians from 11.416 to 11.488. The large infrared jump is between October 2020 and March 2021. Red light had already fallen by October 2020. By March 2024 some of the infrared rise had reversed.

## Could the pattern be accidental?

1. I inspected a [convenience sample of 13 stars](results/ir_screen.csv) from the optical exploration, including the five in the [seasonal study](OPTICAL.md). Four have complete comparisons in red for all 12 infrared visits from October 2018 to March 2024, two have shorter sequences, and seven lack a usable visit. A blank is missing coverage under the cuts. Rejected examples include the close bright neighbor case Mon-94 and poor fits or flagged detections at V366 Mon and GQ Mon.
2. For each NEOWISE detection within 1″ of a census position, require clean artifact flags, no moon mask, good frame quality, image quality factor ≥0.5, South Atlantic Anomaly separation >5°, one fitted source without active deblending, signal-to-noise ≥10 and reduced fit statistic <4 in both filters. Group by gaps longer than 25 days and keep groups with at least five exposures. Compare medians to ZTF nights within ±28 days. Use ≥5 nights for each optical comparison. The [matched table](results/ir_matched.csv) reports counts, nearest time gap and median absolute deviations. Those spreads describe scatter, not uncertainty of the median. Magnitudes from different bands have different zero points. Ratios compare dates in the same band.
3. At Mon-935 the [Spearman rank correlations](results/ir_tests.csv) are −0.886 between red and W2 and −0.825 between red and W1. Dropping each visit in turn gives −0.916 to −0.864 for red against W2. Spring and fall separately each give −0.886. At ±14 days there are only six visits with five red nights but the sign remains, as it does with [stricter flags and several window widths](results/ir_sensitivity.csv).
4. The true pairing has the strongest absolute r–W2 association of all 720 rearrangements of six whole October–March infrared pairs. This assumes exchangeable years and is a post-selection diagnostic. Preserving year order with circular shifts gives only six alignments and a tail of 1/6. Correlation between year-on-year changes is weaker (−0.47). Smooth, unrelated trends and the search over targets and bands complicate inference. The dated reversal is the observation. A general law or a significant physical coupling would require independent monitoring.

## Counting photons a second way

I selected [four W2 images per visit](results/w2manifest.csv) by time among common exposures at Mon-935 and Mon-349, irrespective of measured brightness. This uses different measurements of the same photons. Fixed-position apertures use 2.2 native pixels and local sky in a 5–8 pixel annulus. Each image is calibrated against other sources within 225″ selected by AllWISE brightness, isolation, profile, W2 quality and artifact flags, without cutting on observed variability. The [20 comparisons around Mon-935](results/w2_controls.csv) include young variables. Median offsets limit the influence of any one star.

* The original AllWISE source has a W2 halo warning. The reactivation profile measurements used here have clear flags. [Direct image measurements](results/w2_frames.csv) recover a 0.522 mag W2 brightening between October 2019 and October 2021, versus 0.527 mag in the catalog. Every later image is brighter than every earlier one. The two nearest comparison stars change by only +0.034 and −0.044 mag. The largest absolute change among 20 comparison stars is 0.403 mag in the opposite direction. In March 2019 versus March 2021 that same comparison changes by slightly more than the target, again in the opposite direction.
* Masked detector pixels are common. For [configurations 0–3](results/w2_contrasts.csv) compensate lost signal with a circular Gaussian core template, requiring ≥70% coverage. Vary aperture radius to 3.4 pixels, move the sky annulus to 7–11 pixels or vary template width from 1.05 to 1.4 pixels. The October flux ratio stays between 1.60 and 1.65. Even using only the image header calibration gives a 0.54 mag increase. Requiring every pixel to be present (configuration 4) leaves just nine usable frames at Mon-935 and cannot test both Octobers. It does retain one March 2019 versus March 2021 pair with the same sign. The [12 aperture medians](results/w2_repeat.csv) correlate +0.967 with the catalog and −0.825 with visible light.
* The figure uses north-up, twice-sampled 1.375″ pixels with local sky subtraction and median stacking. The [brightest positive residual](results/w2_positions.csv) within 15″ is within 1.375″ of Mon-935 on three same-season comparisons. A 6″ positive-flux centroid is near the catalog position. These checks cannot rule out a source unresolved by WISE.
* Mon-349 gives a useful counterexample. There is an October 2020 to October 2022 W2 gain of 0.47 mag (0.50 from apertures), but only weak red versus W2 anticorrelation over the full sequence (−0.43) and a weak positive r–W1 correlation (+0.17). A single contrasting pair is insufficient.

## A shorter optical check

I also chose [one high-quality r exposure within 10 days](results/red_manifest.csv) of each visit where available, using seeing, depth and airmass. Eleven dates qualify. Mon-935 lies off the detector on 27 September 2018 and only eight pixels from its edge on 28 September 2020. I rejected both because a full sky patch is required. An explicit image-boundary check prevents negative array indices from sampling the opposite edge. The separate 28-frame seasonal study reproduced unchanged with that check.

The [nine usable aperture pairs](results/nearby_frames.csv) preserve the October 2019 to 2021 reversal. Red fades by 1.00 mag while W2 gains 0.52 mag. The individual red frames are 0.76 days before and 9.71 days after the respective infrared visits. Across nine visits the [single-frame correlation](results/nearby_tests.csv) is only −0.38 (−0.43 with the larger aperture), weaker than the window medians. This is a reason to focus on the sustained change rather than assume tight tracking on shorter time scales. Mon-349 gives only −0.13 over eleven visits.

## Prior work and catalogs

[The crossmatch](results/ir_catalogs.csv) identifies Mon-935 as 2MASS J06410171+0942429, NSV 17069, Spitzer source 38366 in [Rapson et al. 2014](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/794/124), and VarWISE J064101.70+094242.8 in [Paz et al. 2026](https://doi.org/10.3847/1538-4365/ae562f). The optical/2MASS link is in the [identity table](results/optical_ids.csv). **Infrared variability was already reported.** VarWISE lists W2 amplitude 0.434 with its own estimator. Its predicted `cv` class explicitly includes young-star outbursts in the authors' taxonomy. The row also records a T Tauri classification. It cannot establish a compact binary or an outburst mechanism. Mon-349 also appears in VarWISE and as Rapson source 34708.

I checked the [Zhang et al. unTimely table](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/281/64) by position, the scope of [Park et al. 2021](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/920/132), [Cody et al. 2014](https://arxiv.org/abs/1401.6582) on simultaneous optical and infrared variability in NGC 2264, and searched by catalog aliases. No matching report of this particular opposite change in 2019–21 surfaced. That comparison is the proposed contribution. Different wavelengths varying differently in young stars is an established phenomenon. The literature search is incomplete and SIMBAD's bibliography service was unavailable.

## Reproduce

In the [README environment](README.md#reproduce), run

```sh
python colors.py
python ircatalogs.py
python w2phot.py
python irfigure.py
python counterpart.py
```

On first run this needs the ZTF DR24 tile (about 1.2 GiB), the small IRSA source queries, and about 190 MiB for the 48 W2 frames, plus 390 MiB for the optional single-night ZTF test in the last command. Calls are paced and cached. `w2phot.py` downloads missing images through the public AWS mirror. The initial search also used the equivalent IRSA IBE paths. `w2phot.py --partial` can diagnose an interrupted download.

## Credits

This work uses [NEOWISE Reactivation data on AWS](https://registry.opendata.aws/wise-neowiser/) accessed 28 December 2026 UTC, [single-exposure images](https://doi.org/10.26131/IRSA147), [source measurements](https://doi.org/10.26131/IRSA144), [AllWISE](https://doi.org/10.26131/IRSA1), and the [quality guidance](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html). NASA funds NEOWISE, a joint project of JPL/Caltech and UCLA, and the NASA/IPAC Infrared Science Archive operated by Caltech. WISE is a UCLA and JPL/Caltech project supported by NASA. [VarWISE](https://irsa.ipac.caltech.edu/data/WISE/VarWISE/overview.html) data products include [IRSA656](https://doi.org/10.26131/IRSA656), [IRSA657](https://doi.org/10.26131/IRSA657) and [IRSA658](https://doi.org/10.26131/IRSA658). Also see [ZTF and VizieR credits](OPTICAL.md#data-credits).
