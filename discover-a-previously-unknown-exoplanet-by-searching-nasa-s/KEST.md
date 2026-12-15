# A star too close for the Gaia comparison

Kepler-271 has a companion just 0.755 arcseconds away. At the 4.09018-day period, **the pixels do not identify which star dims**. The nearest separate Gaia DR3 source (9.71 arcseconds away) is a poor fit. A comparison limited to Gaia would miss the relevant alternative.

![Four sky maps with fitted locations and high-resolution companions](kestmap.png)

The colors show how much a dip at each position improves the fit over zero loss, relative to each panel's maximum. These are maps of a fitted statistic, not sky photographs or confidence contours. The calibration star is fitted to the time-median image in each quarter. The white stars use relative coordinates from follow-up imaging. The small zero-point offset in a blended median is addressed in the two-star fit below.

## What the original pixels show

I used Pink's [four fixed predictions](kepleads.csv) from Wonder R12, R17, R6 and R58. They stay fixed throughout. For each of 72 [Kepler pixel files](kestfiles.csv), I fit a baseline and a box integrated over each exposure in every usable pixel. I mask the other [catalog times](kestkoi.csv), require data on both sides, and use out-of-transit adjacent differences to estimate interpixel covariance, shrinking it 10% toward its diagonal. The primary version includes two pointing coordinates. The comparison uses a straight line alone.

| Field | Period (days) | Windows | Depth (ppm) | East, north (arcsec) | Depth dropping one quarter (ppm) |
|---|---:|---:|---:|---:|---:|
| [Kepler-271](K271.md) | 4.09018 | 212 | 36.45 | −0.2, +0.4 | 32.91–38.78 |
| [Kepler-334](K334.md) | 3.14587 | 305 | 41.35 | +0.2, +0.2 | 39.40–44.18 |
| [Kepler-378](KEPLER.md) | 41.01299 | 28 | 64.01 | +0.4, +0.4 | 58.46–68.85 |
| [Kepler-484](K484.md) | 108.06609 | 8 | 106.76 | −0.4, −0.8 | 85.51–123.86 |

The depths assume loss at the reference. Positions maximize the fit separately on a 0.2 arcsecond grid using [MAST pixel response functions](https://archive.stsci.edu/missions/kepler/fpc/prf/) interpolated from five locations per channel. Removing the pointing terms gives depths of 36.98, 40.35, 65.63 and 113.42 ppm. Counts differ from earlier extractions because the coverage rules, masking and baselines differ. A window need not show a detectable dip on its own.

I tested all resolved Gaia DR3 sources within 14 arcseconds of each reference at the Kepler epoch. [Simulations](kestconfusion.csv) use 96 shifts per quarter away from the signals and 10,000 random combinations per neighbor. I add synthetic missing light to the linear projections at either position at equal expected filter strength. Each of the wide alternatives at Kepler-271 and Kepler-334 wins all 10,000 times when injected there and loses all 10,000 times when injected at the target. The observations favor the targets over these alternatives. This is conditional on the response model and the available sources.

* The Kepler-334 peak lies close to the three catalog fits. R17's original reserved score was below threshold. The short duration still requires explanation.
* At Kepler-378 the known [DR25 trigger](kepleadtce.csv) at 41.0136 days predicts BKJD 876.0698, within four minutes. Treat it as a prior detection. Removing pointing terms moves the peak to (+1.6, +1.0).
* Kepler-484 has no other source inside the 14 arcsecond Gaia comparison and only eight contributing windows. The peak moves by over an arcsecond in some fits.

## Kepler-271 has two plausible hosts

[Furlan et al. 2017](https://doi.org/10.3847/1538-3881/153/2/71) report KOI-1151 B at position angle 307° and contrast 3.49 mag in i′. [Table 8](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/153/71/table8) also lists KOI-2287 B near the closest Gaia source in the Kepler-378 field. Only two [matching records](kestao.csv) were extracted from the 2,297 rows. Absence from that table is no exclusion of other companions.

I refit each median image with a pair at the measured relative offset (−0.603, +0.454 arcseconds). I approximate the companion's light fraction by its i′ value of 3.86% and repeat with 1.5% and 9%. The main fit adds the residual median image to both normalized templates to allow a common shape error. I also use the calibration templates alone. Neither assumes that i′ equals the Kepler band exactly.

* With pointing correction, primary minus secondary fit improvement is **+0.48**, ranging from −0.40 to +1.72 on deleting a quarter. Without it the difference is **−2.02**. For comparison the same main model gives +17.91 and +12.35 for the two strongest catalog signals, and −2.56 for the weaker third.
* [Injected dips](kestpairsim.csv) at the individually fitted amplitudes favor the primary in 37,044 of 50,000 primary trials and 7,885 of 50,000 companion trials. Both distributions cover the actual result. These are conditional performance tests, not the odds that a star hosts a planet.
* A loss of 35.76 ppm of the combined flux would require a roughly 0.093% dip on the companion at the assumed contrast. Size estimates made with the primary's radius alone can be misleading.

These tests reuse discovery exposures. They provide spatial diagnostics, neither an independent transit discovery nor a survey-wide false alarm estimate.

## Reproduction

From the challenge folder with the README dependencies, replay the [event](kestwindows.csv), [location](kestsources.csv) and noise projections offline.

```sh
python kestpack.py && python kestinject.py && python kestclose.py
```

For the full pixel analysis run the following in a clean checkout. The first command retrieves MAST files, Gaia DR3 and NASA Exoplanet Archive data. The second retrieves the imaging table and can be skipped if using its published two-row extract. If the VizieR mirror is unavailable, use the extract. The table body SHA-256 is 7551f7e990c579df822aac44ae5783f05d458185cabac3609427e333ae079e06 with blank lines and metadata removed.

```sh
python kestfetch.py
python kestcompanions.py
python kestloss.py && python kestinject.py --measure
python kestpack.py --pack && python kestinject.py
python kestclose.py --measure
```
