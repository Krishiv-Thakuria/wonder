# The return of V366 Mon

The star was faint in the seasons beginning in 2018, 2021 and 2024. We predicted a return to a bright state in 2026 and checked the prediction on images we had set aside. **The star did brighten.** The late 2026 red measurements are about three times as bright as the typical value in the season that began in July 2024. The detailed curve is much less certain.

![V366 Mon in red and green light, showing all training nights, a two-cycle fit and 16 withheld image measurements](results/wave.png)

## A retrospective test with a fixed rule

The data already existed. I [published the model, test nights, numerical predictions and scoring rule](https://github.com/Krishiv-Thakuria/wonder/blob/c36dd2acaa1f75da251e320d517766bb64d1455b/make-multiple-small-original-discoveries-about-nasa-s-christ/FORECAST.md) before downloading or measuring these 16 exposures. Earlier data and image metadata were known. Each later image was selected using atmospheric and instrument information. No test measurement was discarded, and the curve was left unchanged.

| Filter | Withheld nights | Fixed wave error | Training median error | Continuing 2024 error | Wave error, larger aperture |
| --- | ---: | ---: | ---: | ---: | ---: |
| Red | 9 | 0.260 | 0.591 | 1.374 | 0.256 |
| Green | 7 | 0.343 | 0.835 | 1.649 | 0.345 |

Errors are mean absolute differences in magnitudes. The wave beat both baselines in both filters and met the 0.50 mag tolerance. The August–October 2026 red median was **16.71**, versus about **16.4 predicted** and **17.97** in the 2024 season. See [nightly scores](results/withheld.csv) and [the pass rule results](results/loss.csv).

**A simpler explanation survives.** After scoring I tried [stronger benchmarks](results/other_baselines.csv). Predicting the bright quartile of the training bins on every date does slightly better, with errors 0.240 and 0.309. Repeating the brightness from three years earlier within ±35 days works well in red (0.238) and less well in green (0.439). The model gets the bright state right. The detailed timing of its peak gets little support. This comparison includes only one later bright interval.

## How unusual is the long wave?

* Separate fits give 1,152 and 1,154 days, using 73 red and 69 green time bins. The red series spans 2,405 days, only about 2.1 fitted cycles. Among [529 targets](results/period_screen.csv) this is second by the smaller of the two peak powers. The top-ranked star peaks at the upper limit of the search. Other stars can have similar apparent timescales, including nearby V585 Mon. The two bands share sampling and astrophysical variability.
* [Changing the bin width and leaving out a season](results/wave_sensitivity.csv) gives peaks from 1,063 to 1,274 days in red, 1,074 to 1,286 days in green. Under a fixed repeating wave, 10,000 [circular block resamples of the residuals](results/wave_uncertainty.csv) with eight-bin blocks give central 95% ranges of 1,086–1,234 days in red and 1,085–1,230 days in green. These are conditional on the model.
* In [noise simulations](results/wave_noise.csv) at the real bin times I ran 50,000 trials per band at each of seven correlation times. I used independent Gaussian noise or a stationary Gaussian process whose correlation decays exponentially, then scanned a four-day grid across 500–1,600 days. In red, 0/50,000 independent-noise trials match the observed maximum, compared with 1,761/50,000 at a one-year memory and 2,106/50,000 at two years. Such curves can arise in irregularly varying stars, especially after looking at many stars. These single-star comparisons are sensitivity tests, not false-alarm probabilities for this entire project.

## Earlier surveys agree only in part

The Gaia G visits in October 2014–May 2018 show a broad fade and recovery in line with the backward projection of the red fit. For 12 visits (16 good transits), the rank correlation is +0.86. After removing a median from each series, the mean absolute residual is 0.37 mag, against 0.83 for constant light. Of 1,152 possible one-day phase shifts, 108 fit at least as well. Six later visits overlap the training interval and are evaluated separately. Gaia was inspected during exploration. Only the late ZTF image test had frozen scoring.

In earlier Pan-STARRS observations in 2010–14, a constant within each of the five filters beats the same fixed-amplitude projection. Pooling 32 visits centered by filter gives 0.46 mag error, versus 0.24 for the constants. The filters differ from ZTF, times are sparse and fixing the same amplitude is restrictive. A stable waveform across the entire history is unsupported.

The [external visit table](results/prior_visits.csv) and [scores](results/prior_test.csv) use the [Gaia transit cuts](PAIR.md#resolved-photometry) and PS1 photometry within 0.75″, positive flux and error, signal-to-noise >20, PSF-weighted unmasked fraction >0.95 and fit statistic between 0.1 and 4. Within-band visits group detections separated by less than one day. Different survey time standards differ at the minute scale, negligible for this test.

## Identity, literature and reproducibility

V366 Mon = Mon-423 = 2MASS J06411485+0925550 = CoRoT 602079850 = Gaia DR4 3326685404658300672. The [catalog crossmatch](results/optical_ids.csv) gives VSX 19194, an irregular variable without a listed period, and [Spitzer source 25346](results/ir_catalogs.csv). [Cody et al. 2014](https://arxiv.org/abs/1401.6582) already label the light curve aperiodic in their observing window. Short irregular changes and multi-year recurrences can coexist. Searches under those identifiers did not locate this specific three-season sequence or the 2026 test. No assertion of a first period measurement, companion, or specific obscuring structure is warranted.

In the [README environment](README.md#reproduce), run

```sh
python seasons.py
python withheld.py
python wavecheck.py
python older.py
python extrapolation.py
```

Use the committed [forecast](results/forecast.csv) for scoring. To regenerate the predictions separately run `python forecast.py`. Further image downloads take about 570 MiB. [All five targets on the same later frames](results/late_images.csv) are provided for follow-up. The other targets did not have predictions.

Data credits include [ZTF and IRSA](OPTICAL.md#data-credits), [ESA Gaia and DPAC](PAIR.md), and the [Pan-STARRS1 DR2 detection table](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812394/PS1%2BDatabase%2Bobject%2Band%2Bdetection%2Btables) hosted by MAST at STScI. See [Chambers et al. 2016](https://arxiv.org/abs/1612.05560) for the PS1 Surveys and partnerships.
