# Six bright nights and six faint ones

A second telescope network picked twelve nights when Mon-21 ought to look especially bright or faint. **In ZTF images from November 2025 to March 2026, every predicted bright night was brighter than every predicted faint night.** The change was about five times as large as in our 2023–24 image sample. The rhythm was already known. The dated change in its strength is the finding to check.

![Mon-21 in three observing seasons with predicted bright and faint nights, subtractions and all individual measurements](results/phase_groups.png)

## The test and the result

I [published the 36 selected images and scoring rule](https://github.com/Krishiv-Thakuria/wonder/blob/24d11d189f85b15b4191a01c3071ce35aff1f8b1/make-multiple-small-original-discoveries-about-nasa-s-christ/PHASE_TEST.md) before downloading or measuring these images. Each season's 3.15-day model used only its own ASAS-SN g measurements and per-reference zero points. The seasonal amplitude pattern motivated the test. I had inspected overlapping ZTF catalog data and knew the ASAS-SN record. The latest 12 images are beyond the last DR24 g point at this position on 20 October 2025. This tests transfer between instruments on selected dates within the same season. It does not predict the exact phase years in advance.

| Season starts | Predicted difference (mJy) | Measured (2.5 pixels) | Measured (3.5 pixels) | High brighter than low, 2.5 pixels | Leave one image out |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2019 | 0.396 | 0.478 | 0.472 | 36/36 | 0.474–0.481 |
| 2023 | 0.117 | 0.049 | 0.057 | 32/36 | 0.037–0.061 |
| 2025 | 0.291 | 0.235 | 0.225 | 36/36 | 0.208–0.263 |

Each difference is the median of the six predicted high nights minus the median of the six predicted low nights. The [fixed rule](PHASE_TEST.md) passed with all frames retained and at both radii. The 36 comparisons within a season reuse 12 nights. The 2023 wave remains discernible in rank even though its measured size is small. The model overestimates that contrast by more than a factor of two. The numerical predictions do not have uniformly high accuracy.

## Checks against other explanations

* **Independent reductions.** The DR24 catalog has a halo warning at this position on every detection used. We measured directly on unflagged science frames with the [earlier aperture technique](IMAGES.md), recalibrating with 731–753 stable field stars on channel 22 per frame and radius. In the [measurements](results/phase_photometry.csv), the median absolute deviations of the calibration offsets are at most 0.012 mag to the quoted precision. The target's peak is <7% of the header saturation level. The measured centers are within 0.063 pixel of the adopted position. Difference images use median stacks with a common stretch.
* **Neighbor check.** [Gaia DR4 comparisons](results/phase_peers.csv) within 12′ of Mon-21 have G=13.9–16.1, lie >0.5′ from the target and are isolated by >6″ in the G<19.8 catalog. Keep stars measured on at least five dates on each side, without a variability cut. No absolute shift was as large in 2019 (76 comparisons) or 2025 (64 comparisons). Two of 61 exceeded the 2023 contrast. This is a check on calibration and local conditions, not a population significance test. Some comparison stars may also enter the calibration ensemble.
* **A similar distance from the bright star.** The brightest local Gaia source, G=4.59, is about six arcminutes from Mon-21. Five to eight of the comparisons are 5–7′ from it. In the primary aperture their median shifts are below 0.002 mJy in absolute value. One has a larger absolute change in 2023. This reduces concern about a common halo effect but cannot remove all position-dependent artifacts.
* **Overlap and seeing.** The [post-score audit](results/phase_audit.csv) drops ground visits within up to three days of any selected frame and refits the ground wave on the remaining visits. The original high and low groups stay separated in the new predictions. In the late sample that removes 12 of 31 visits, leaving a modeled difference of 0.297 mJy. In a separate regression of ZTF flux on group with additive seeing and airmass terms, the estimated mean contrasts are 0.465, 0.056 and 0.231 mJy. Only 12 dates per season support these fits.
* **Attribution.** The 1.18″ companion is unresolved. All results apply to the combined source. These brightness differences describe the broader modulation and cannot establish what caused the [December double dip](DOUBLETS.md). See [prior work and seasonal fits](RHYTHMS.md).

## Measuring only against nearby stars

In an additional post-score extraction I skipped the magnitude calibration. At each position I fit a plane to the surrounding sky at radii 5–10 pixels, rejecting large deviations in three rounds. I then weighted pixels inside five pixels with a Gaussian. The width follows the image seeing in one version and is fixed at 1.5 pixels in the other. For the 61 Gaia neighbors with adequate coverage in all three seasons I divided each series by its own seasonal median and took the median across stars at each date. That supplies one correction per image. The only inputs from the previous control table are identity, coverage and aperture label.

[High compared with low medians](results/relative_check.csv) gained **34.2%, 3.5% and 16.7%** in the three seasons with seeing-dependent weights. Fixed weights gave 33.7%, 3.4% and 15.9%. In 2019 and 2025 the sign persisted using each of the 61 comparisons separately. All six high nights still beat all six low nights in both seasons in both ensemble versions. [Night-by-night values](results/relative_photometry.csv) allow a direct check. This is a second extraction by the same author using the same frames. Calibration changes are less persuasive as an explanation. Blending and the original season selection remain.

## Reproduce

Use the [README environment](README.md#reproduce) and the committed [date list](results/phase_frames.csv). The images add about 1.3 GiB to the cache. The audit uses the published ASAS-SN visit table, regenerated by `python rhythms.py`.

```sh
python phasecheck.py
python phaseaudit.py
python relative.py
```

[Results for both apertures](results/phase_scores.csv). Data from [ZTF, Gaia DR4, IRSA](OPTICAL.md#data-credits) and [ASAS-SN Sky Patrol V3](README.md#prior-art-and-credits).
