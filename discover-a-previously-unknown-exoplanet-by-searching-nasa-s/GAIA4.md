# Can Gaia see the neighbors eclipse?

**Brightness update.** [Red-band measurements](REDLIGHT.md) suggest the neighbor could mimic the signal with a substantially shallower eclipse than the original catalog estimate used below.

Gaia recorded [individual visits](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html) of both brighter stars, both faint neighbors and a known eclipsing source previously seen beside [L 98-59](L98.md). I downloaded the five DR4 light curves and used only the visit times to plan this comparison. It is a test of where the light comes from. Gaia's visits are too sparse to establish a roughly 100 to 200 parts-per-million transit on the bright stars here.

## Predictions and a timing correction

**Correction to R183.** The earlier text conflated the closest approach to the planet midpoint with the largest predicted loss in the alternate binary model. They are different visits. The [original per-visit predictions](dr4times.csv) already give both values on the correct dates. The table below counts planet windows. No predictions or flux thresholds were changed.

The [input files](dr4files.csv) give [359 visits](dr4times.csv). Convert Gaia's barycentric TCB timestamps to TDB before subtracting the TESS epoch. Keep every finite G-band measurement without any outlier clipping. A Gaia transit here means a passage through the telescope's field of view.

| Object | Visits | In predicted transit | In middle half | Closest to predicted midpoint |
|---|---:|---:|---:|---:|
| TOI-1438 faint neighbor | 45 | 5 | 2 | 7 minutes |
| TOI-1438 bright star | 77 | 6 | 2 | 7 minutes |
| TOI-6257 faint neighbor | 68 | 1 | 1 | 52 minutes |
| TOI-6257 bright star | 83 | 1 | 1 | 52 minutes |
| Eclipsing control | 86 | 6 | 4 | 16 minutes |

For [TOI-1438](TOI1438.md), use the original stellar-neighbor alternative of a 79% loss at mid-transit and width 1.92 hours. For [TOI-6257](PAIR6257.md) the best binary model fitted to corrected flux predicts a **13.26%** loss on September 21, 2015, while the raw fit predicts zero. This disagreement limits the interpretation even for perfect data. The [control](L98.md) is partly informed by earlier Gaia data, so the control cannot be counted as an independent discovery.

Compare each G-band flux with the median outside the windows. Report all in-window depths, quoted error, robust scatter of the comparison visits and rank among all visits. For TOI-6257 exclude visits where either binary model predicts dimming from the comparison set as well. Examine the red photometer separately to assess color and contamination when available. The G and red passbands differ from TESS. Require both central TOI-1438 visits to be among the faintest 10% and at least 40% down before treating them as support for a deep eclipse. For TOI-6257 flag a loss of at least 10% in the bottom 5% for follow-up. Single-visit discrepancies require inspection of flags, individual readings and comparison stars. These are screening criteria, not planet validation.

    python dr4photo.py
    python dr4times.py

Data credit goes to ESA's [Gaia](https://www.cosmos.esa.int/gaia) mission and the Gaia Data Processing and Analysis Consortium (DPAC), funded by national institutions participating in the Gaia Multilateral Agreement. The archive is operated by ESA. See the [Gaia acknowledgments and citations](https://www.cosmos.esa.int/web/gaia-users/credits).

## Measured light

The eclipsing control's six predicted passages are the **six faintest of 86**, down 18–33%. Neither neighbor meets its screening criterion. [Full results](dr4result.csv) report the ranks of every visit, including the two bright sources. Positive values mean fainter. Times are dates at the Solar System barycenter on the TDB scale.

| Star | Offset from planet midpoint | G-band drop | Rank, faintest first |
|---|---:|---:|---:|
| TOI-1438 faint | −56 minutes | 1.1 ± 4.5% | 23 / 45 |
| TOI-1438 faint | −11 minutes | 12.3 ± 4.9% | 3 / 45 |
| TOI-1438 faint | +7 minutes | 1.7 ± 9.6% | 19 / 45 |
| TOI-1438 faint | +37 minutes | 6.3 ± 3.4% | 12 / 45 |
| TOI-1438 faint | +40 minutes | −1.3 ± 1.3% | 27 / 45 |
| TOI-6257 faint | +52 minutes | −4.93 ± 0.88% | 66 / 68 |
| TOI-6257 bright | +52 minutes | 0.46 ± 0.18% | 1 / 83 |

Uncertainties in the table are quoted flux errors scaled by the comparison median. They omit baseline uncertainty, scatter from geometry or variability, and contamination. Robust G-band scatter outside the windows is 9.85% for the TOI-1438 neighbor and 2.37% for the TOI-6257 neighbor. RP is unreliable for both neighbors, with extreme excursions including flux over five times the comparison median. An eclipse that prevents a faint star from being recorded would be missed by a test on recorded visits.

The November 9, 2014 dip on the brighter TOI-6257 star is about 21 times the TESS depth of 215 ppm. Only one Gaia visit is inside this window. The rank alone is inadequate evidence for a new planet. The neighbor is unusually bright at that time. Neither doubled-period fit predicts an eclipse then.

Three other visits fall in predicted eclipses of the faint TOI-6257 star for the corrected binary model. On January 7, 2015 the predicted loss is 0.52% and the measured loss is 1.24%. On September 21 the model predicts 13.26% then 4.06% and the data give **0.63% then 0.65%**. The raw binary model predicts no loss at these times. The first September reading puts pressure on one fitted timing, subject to the color, light contamination and timing caveats. It cannot exclude the binary family.

To reproduce without a network connection, start with the [per-visit data](dr4flux.csv), then run

    python dr4times.py
    python dr4test.py

## Can a few readings dominate a visit?

![Two proposed transits and a known eclipsing control](dr4plot.png)

Gaia recorded both stars within 90 seconds at all four relevant TOI-6257 visits and five of six TOI-1438 visits. Outside the test windows the corresponding [matching rates](dr4matches.csv) are 65/79 and 41/71. The [DR4 positions](dr4source.csv) confirm the same two pairs. A missing visit by itself does not indicate an eclipse.

For each source, normalize each of the nine astrometric detectors by its own median outside the windows. Then take the median within each crossing and compare with other visit medians. Repeat after excluding entries with photometric processing bits 6 or 7 set. These [flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html) can exclude measurements from the accumulated source average even when the visit still includes them.

* **TOI-6257 bright star.** The largest individual drops are 1.04% and 1.52% on detectors four and five. Both have bit 7 set. The overall visit changes from a reported 0.46% drop to 0.20% with either median estimate. That is about twice the robust scatter of 0.09% and still about nine times the proposed transit depth. A flag alone cannot identify the cause.
* **TOI-1438 neighbor.** Median estimates of the two central drops are 10.4% and 9.9%. Removing flagged readings gives 10.2% and 21.9%. The latter estimate uses only five readings. These values warrant checking the images. They remain much shallower than the nominal required loss.
* **Control star.** Filtering the flags removes every usable detector on three of the six real eclipses. All three surviving eclipses rank in the faintest three. This is why the primary test retains the full visits.

[Detector measurements](dr4ccdraw.csv) · [Files and hashes](dr4ccdfiles.csv) · [All visit estimates](dr4ccdtest.csv)

To reproduce the detector test and figure offline run

    python dr4ccd.py
    python dr4plot.py

For the optional archive rebuild, run dr4source.py for the astrometry and dr4ccd.py --fetch for the individual readings.

## What do the underlying images show?

I extracted independent brightness estimates from the same visits, using [Gaia's image samples](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html). The image files have 388 records. I used only the 359 visits previously matched to published flux. AF2 to AF8 are present consistently. AF1 has a different format and AF9 is missing in some rows. For bright stars I summed across each two-dimensional scan. Faint stars already have one-dimensional scans. The [profiles](dr4pixels.csv) retain those sample values.

Aperture one takes the central six samples for faint stars, ten for bright stars, subtracting the mean at the outer two samples on each side. Aperture two uses four and eight respectively, with three samples at each end for the background. Normalize each detector and exposure gate to its median on at least four comparison visits and take the median over at least four detectors. Neither extraction uses the photometric rejection flags.

| Faint source | Central measurement | Wider drop | Narrower drop | Wider scatter |
|---|---|---:|---:|---:|
| TOI-1438 neighbor | 11 minutes before center | 15.9% | 25.7% | 13.6% |
| TOI-1438 neighbor | 7 minutes after center | 14.8% | 7.8% | 13.6% |
| TOI-6257 neighbor | November 2014 planet window | −7.1% | −11.6% | 4.2% |
| TOI-6257 neighbor | September 2015 largest predicted eclipse | −1.4% | −0.4% | 4.2% |
| Eclipsing control | Six windows | 17.6–37.8% | 16.7–36.8% | 3.5% |

The wider measurement again recovers the six faintest control visits. The faint TOI-1438 source does have two moderately low measurements. Each is only about one robust scatter below baseline. Its nominal 79% eclipse requirement depends on the faint star's TESS magnitude. [Red-band survey data](ps1checks.csv) motivate a fresh estimate before interpreting these values. For the bright TOI-6257 star the November visit is the *brightest* of 78 usable images. Scatter around 2% prevents using this extraction to test a transit of 0.0215%. Calibrated and image estimates reuse the same photons.

The [catalog query](dr4known.csv) returned no planetary transit, eclipsing binary or two-body orbit entry in these three DR4 tables for any of the five IDs, even the control. That absence provides little reassurance.

[Input products](dr4imagefiles.csv) · [All measurements](dr4imagestest.csv)

    python dr4images.py

The optional downloads use dr4images.py --fetch and dr4known.py.
