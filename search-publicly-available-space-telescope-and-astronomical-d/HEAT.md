# A red dwarf that lost three quarters of its light

We went looking for stars giving off more mid-infrared light than their peers. One of them, **TIC 387516106**, faded by about 74% in two ground-based exposures on September 24, 2022. On November 9, 2023 it faded by more than 70% again. NASA's TESS telescope watched that second event unfold over several hours.

**The fading is real. The cause is unresolved.** A changing disk of dusty material around an active star is a plausible explanation. We found no evidence for alien technology. The harder question is why the star can look very different in blue and red light even when its overall brightness barely changes.

![TESS light curve, near-simultaneous ground measurements, and Gaia colors of the red dwarf](findings/heat/fades.png)

## What makes this star interesting

The target is [Gaia DR3 21174364863552000](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=Gaia+DR3+21174364863552000), also called AllWISE J025259.75+094411.9 and 2MASS J02525974+0944121. We use J025259 below. Its Gaia DR4 parallax places it roughly 90 parsecs, or 294 light-years, away. Its catalog temperature is about 2,970 K.

This star was already an infrared outlier in [Sgro & Song (2021), secondary list](https://academic.oup.com/mnras/article/508/2/3084/6356979). They flagged a possible nearby source or crowded field and suspect 22 micron emission. We take those concerns seriously. We reselected the star from the nearby-star catalog, checked the images and compared its behavior across four surveys. We make no claim of first discovery of this object, its excess or its variability.

### Two observatories caught the same event

The [Zwicky Transient Facility](https://irsa.ipac.caltech.edu/Missions/ztf.html) recorded each deep dip in two overlapping survey fields, 41 seconds apart. We removed the median shift of nearby comparison stars measured on each exposure. The table gives the loss of light relative to each field's own median for the star in the red optical i band.

| UTC date and time | Field | Loss of light | Comparison stars | Median shift of comparisons |
| --- | ---: | ---: | ---: | ---: |
| 2022-09-24 08:28:32 | 1499 | 74.4% | 13 | +0.008 mag |
| 2022-09-24 08:29:13 | 505 | 74.0% | 7 | −0.007 mag |
| 2023-11-09 07:56:19 | 505 | 72.3% | 8 | +0.004 mag |
| 2023-11-09 07:57:00 | 1499 | 71.1% | 13 | +0.011 mag |

The pairs give two nights of evidence. Two images 41 seconds apart do not establish four separate dips. On those four exposures the target was at least 1.34 magnitudes fainter than its median. The largest dimming of any retained comparison star was under 0.06 magnitude.

We then checked [TESS full-frame observations from MAST](https://mast.stsci.edu/tesscut/). At the November event, three apertures gave losses of 66%, 65% and 60%, comparing the central ±48 minutes with the local baseline 10–20 hours on either side. The depth changes with aperture because neighboring light dilutes the signal. TESS and ZTF have different filters, sampling and baselines. Their agreement on timing is the important part.

The TESS half-hour bin with the least light in sector 71 occurred about **50 minutes before** the ground exposures. The image of the lost light was centered 0.19 TESS pixel from the predicted position. Across all seven sectors, comparing faint and bright frames put the center within 0.26 pixel. The next distinct [TESS catalog position](findings/heat/tic.csv) is 34.6 arcseconds away. The four deep ZTF detections are within 0.2 arcseconds of the predicted moving star position. A blend closer than these data can resolve is still possible.

[221 ZTF measurements with controls](findings/heat/optical.csv) · [Simultaneous observations](findings/heat/overlap.csv) · [Difference-image positions](findings/heat/localization.csv) · [TESS half-hour series](findings/heat/half_hours.csv)

### A rhythm that comes and goes

There are 29,691 usable TESS frames in seven sectors between 2018 and 2023. The strongest sinusoidal timescale was near 1.49 days in sectors 4, 43 and 44. In the other four it ranged from 2.13 to 4.86 days. For each sector we withheld it, selected the frequency giving the highest average Lomb–Scargle power in the other six, and tested that frequency in the withheld data. The 1.49-day signal explained very little in sector 71, when the deep 2023 dip occurred. A single unchanging sinusoid fits poorly. This does not rule out orbital motion, evolving dust clumps, rotation or a nonsinusoidal eclipse pattern.

[Sector statistics](findings/heat/sectors.csv) · [Withheld-sector tests](findings/heat/cycles.csv)

### A color change at almost fixed brightness

In [Gaia DR4](https://gaia.aip.de/metadata/gaiadr4/epoch_photometry/) we verified the identifier by matching the coordinates and proper motion. Of 70 observations, 51 had all three magnitudes and 44 passed our quality cuts. The star's middle 80% brightness range was 0.598 magnitude in G. The largest range among 57 comparison stars was 0.074. Its BP − RP color range by the same measure was 0.727 magnitude, compared with 0.467 at most among the comparisons.

Gaia records overall brightness in G and splits the light into blue (BP) and red (RP) measurements. Two visits about 302 days apart illustrate the puzzle.

| Barycentric Julian date (TCB) | G magnitude | BP − RP color | Estimated color error |
| --- | ---: | ---: | ---: |
| 2457994.9572 | 17.0915 | 3.3802 | 0.0633 |
| 2458297.0443 | 17.0953 | 2.5977 | 0.0456 |

G differed by less than 0.004 magnitude, but the blue-to-red flux ratio changed by **2.06 times**. We chose this pair after inspecting the data. It illustrates the range of behavior and is not a formal discovery test. A check on total BP plus RP flux relative to G removed two suspect visits. The remaining 42 still spanned 0.676 magnitude in color between the 10th and 90th percentiles. Both highlighted visits passed. The brightness–color rank correlation was −0.05 for the 44 visits, −0.02 for the stricter set, and +0.06 for medians on 28 observing days. A weak rank correlation can hide a nonlinear relationship.

These observations predate the 2022 and 2023 dips. **We do not know the color of the star during those two deep events.** The earlier observations challenge a simple model in which only the amount of one kind of absorbing dust varies in front of an otherwise constant star. A constant-color eclipse alone also cannot account for the full range of colors. Partial covering, scattered light, activity and changing hot spots can all complicate that picture. [Observations of dusty stars](https://iopscience.iop.org/article/10.3847/1538-3881/acd7e8) give good natural reasons for caution.

[Gaia visits with flags](findings/heat/gaia_epochs.csv) · [Comparison population](findings/heat/gaia_comparison.csv) · [Source match](findings/heat/gaia_source.csv) · [Spectral measurements](findings/heat/spectrum.csv)

### How much can dust explain?

Gaia's variability classifier favors a young stellar object. Its separate spectral youth index is zero, typical of the main sequence on that measure. The two models use different evidence and neither directly measures age. Gaia's low-resolution spectrum gives an H-alpha pseudo-equivalent width of −2.57 ± 0.75 nm, against a photospheric model of −1.01 nm. Its H-alpha classifier gives a score of 0.87 for emission. These are [Gaia pipeline outputs](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html), with no separate entry for this star in the ApEmission file. They are insufficient to establish that gas is falling onto the star.

Other [M dwarfs with dusty disks](https://arxiv.org/abs/2204.14163) can fade irregularly. A particularly useful observation would combine rapid multicolor photometry with spectra during a deep fade and again at normal brightness. It could distinguish extinction and scattered light from changes in the star's emission. Higher-resolution mid-infrared imaging would separately test whether the longest-wavelength light belongs to this star.

## How we picked the star

The initial search used the less familiar part of the WISE data for these stars, the 12 and 22 micron bands. A star partly surrounded by material that absorbs light and reradiates heat could have more emission there than a star of the same optical color. Warm dust does this naturally. A red background galaxy can also land in the same telescope beam.

![Mid-infrared offsets for 62 fields and field-corrected short-wavelength infrared measurements for J025259](findings/heat/infrared_check.png)

| Step | Objects remaining |
| --- | ---: |
| [Gaia Catalogue of Nearby Stars](https://doi.org/10.26093/cds/vizier.36490006) with reported 22 micron uncertainties from 0.001 to 0.25 mag | 33,695 |
| Quality, brightness, distance and optical color cuts | 22,726 |
| Excess score of at least 3 in both bands | 412 |
| Consistent, apparently single, well-positioned [AllWISE](https://irsa.ipac.caltech.edu/Missions/wise.html) match | 142 |
| More than 10° from the Galactic plane | 65 |
| No close Gaia neighbor and adequate color comparisons | 38 |
| Ordinary optical luminosity and near-infrared color relative to peers | 31 |

We compared each star's K minus W3 and K minus W4 colors with the medians of 100 other stars nearest in Gaia BP − RP. The score in each band divides the excess by the quadrature sum of catalog errors, local robust scatter and a 0.03 mag floor. We ranked by the weaker of the two scores. These are exploratory rankings. The W4 requirement favors bright sources and can bias comparisons for faint stars. Different survey dates and variable starlight can also mimic an excess. The search cannot measure how common warm material is.

For J025259 the excesses were 1.48 and 3.28 magnitudes. In [unWISE](https://unwise.me/) images, fitting each band separately put the 12 micron peak **0.29 arcseconds** from the 3.4 micron peak. The 22 micron peak was **2.51 arcseconds** away. With the Gaussian width changed by ±15%, that second offset ranged from 2.24 to 2.74 arcseconds. The 22 micron image is noisy. A separate object could still account for that light.

For context we chose 31 other stars with ordinary infrared colors, similar W4 magnitude and uncertainty, and additional matching on W3 brightness and Galactic latitude. Median offsets in the 31 outliers were 0.76 and 4.03 arcseconds, compared with 0.35 and 1.34 in the comparison group. The images use the same underlying WISE survey as the initial selection. Some fits hit the edge of the allowed search area or land on a brighter neighbor. Use those large values only as warnings. We used the position measurements for inspection, with no statistical claim about any individual offset.

**What prompted the optical work.** J025259 showed the largest 10th-to-90th percentile brightness change at both 3.4 and 4.6 microns among the 62 stars. In a check using 24 local comparison stars, its field-corrected ranges were 0.237 and 0.326 magnitude. The largest comparison ranges were 0.039 and 0.077. The two bands tracked one another with Pearson correlation 0.94. This made the source worth investigating even if its 22 micron excess ultimately belongs to a neighbor.

[Ranking and matching](findings/heat/ranking.csv) · [Position checks](findings/heat/positions.csv) · [Paired infrared visits](findings/heat/infrared.csv) · [Local correction](findings/heat/local_infrared.csv) · [Comparison stars](findings/heat/comparison.csv)

## Methods and reproducibility

Run the following commands in this directory. Python 3.14.5 and DuckDB 2.0.1 were used for this analysis. The tests can run from the committed tables without downloading any survey files. The last command performs a full rebuild.

```sh
python -m pip install -r requirements-tested.txt
python -m unittest -v test_heat
python heat_run.py
```

The rebuild stores source files in `cache/heat`, intermediate measurements in `out/heat` and report files in `findings/heat`. Allow about 1 GB of local space, plus the environment. The [pipeline](heat_run.py) runs each stage separately. We replayed it in a separate directory using the cached archive downloads and regenerated all tables and plots. Public archives may change. The record numbers refer to this particular VizieR result order. The stable identifier for the target is 21174364863552000. Keep 64-bit source identifiers as integers or text when importing the tables.

* [Selection](heat_select.py) uses nominal parallax ≥10 mas, parallax signal-to-noise above 25, RUWE below 1.4, at most 2% multi-peak detections and the brightness, uncertainty and color windows specified in the code. [Matching](heat_fields.py) propagates Gaia positions from 2016 to 2010.5, checks the AllWISE match within 1 arcsecond and requires individual W3/W4 magnitude agreement within 0.01 mag. [Neighbor screening](heat_isolate.py) checks other Gaia positions within 8 arcseconds, extending to 14 arcseconds for stars within five magnitudes of the target or brighter.
* [Image fitting](heat_position.py) uses the world coordinate system of each 61-pixel [unWISE cutout](heat_stamps.py). The detection peak divided by the sky scatter is a diagnostic, with no correction for correlated pixels. [SIMBAD](https://simbad.cds.unistra.fr/) identifier and reference checks help distinguish published targets. An absent entry never establishes novelty.
* [Infrared visits](heat_epochs.py) require valid quality, Moon and artifact flags, an A or B measurement in both bands, a propagated separation below 1.5 arcseconds and at least five exposures per visit. The 18 paired visits for J025259 differ from the [local control calculation](irvisits.py), which accepts bands independently through quality C, requires ten comparison stars and yields 20 visits per band. The controls use the same data and test the calibration. They are not independent detections.
* [Optical photometry](heat_photometry.py) retains ZTF observations with zero catalog flags and errors under 0.1 mag. Comparison objects must be present on at least 40% of the target exposures in that field and lie within 2.5 mag of the target. At least four are required per exposure. Relative light loss is one minus ten raised to −0.4 times the change in magnitude. We take the reported time plus half an exposure as the approximate midpoint.
* [TESS extraction](heat_curves.py) uses 13-by-13 pixel [TESScut](https://mast.stsci.edu/tesscut/) stamps with quality zero and a sky cut at six scaled median absolute deviations above the sector median. The nominal radius is 1.65 pixels, with 1.15 and 2.2 pixel checks. We subtract the median beyond four pixels. We remove the time correction and convert to approximate UTC for [comparisons with ZTF](heat_recurrence.py) within 0.03 days. We retain barycentric timing for the 0.13–6 cycles per day period search.
* [Gaia analysis](heat_gaia.py) uses four [DR4 bulk files](https://cdn.gea.esac.esa.int/Gaia/gdr4/) for region 000. The code verifies their archive checksums. See the [epoch flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) and the exact bit mask in the code. Comparison stars come from the same epoch file, matched in brightness and color. Of 60 selected, 57 had at least 15 usable visits. We estimate color error by propagating the two band errors without covariance. The additional flux check requires (BP + RP) / G in flux units within 5% of its median for this star. Tighter 3% agreement still leaves 35 visits and a 0.54 mag color range.

This work uses data from the European Space Agency mission Gaia processed by the Gaia Data Processing and Analysis Consortium, NASA's TESS mission via MAST, WISE and NEOWISE via NASA/IPAC IRSA, unWISE, 2MASS, the Zwicky Transient Facility, and the CDS VizieR and SIMBAD services.
