# Would the signal follow the star?

**No credible evidence of extraterrestrial technology emerged.** One line toward AF Lep matched the predicted frequency drift and looked isolated in a survey of nearby stars. In the original plots a weaker version of the track is visible even when the telescope looks away. A second lead toward interstellar comet 3I/ATLAS matched its predicted motion for three scans. Deliberately shifting the prediction in time often worked just as well.

This is a reanalysis of public Breakthrough Listen detections and plots. The original teams already reported [no convincing technosignatures in the stellar survey](https://arxiv.org/abs/1906.07750) or [toward 3I/ATLAS](https://seti.berkeley.edu/atlas/). Our question was whether a different search for motion and repetition would uncover something worth revisiting. We did not acquire observations or run the original detection software on raw voltages.

## AF Lep and the signal that followed the telescope

A transmitter emitting one steady radio tone would appear to change pitch as Earth rotates and goes around the Sun. For a transmitter with negligible acceleration relative to the solar system's center of mass, we can predict that drift from sky position, time and observatory location. An orbiting or rotating transmitter can have its own, much larger drift.

We unpacked 14,146 individual events in 6,154 groups from the three [Price et al. survey tables](https://seti.berkeley.edu/listen2019/opendata.html) and matched unambiguous HIP identifiers to the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/). The match yielded **1,257 events in 579 groups toward 87 planet hosts**. Eight entries lacked a full start time in the file name, leaving 1,249 events in 132 files toward 86 hosts for the motion test. A catalog match identifies the observing direction. It cannot localize a signal to a particular planet.

![Two filters and five harmonically related frequencies](findings/radio/host_test.png)

* **Motion.** Astropy supplied Earth's barycentric velocity and the rotation of the observatory. Projecting their sum toward the star at the start and 300 seconds later gives a predicted drift of frequency times the change in projected velocity divided by 300 seconds and the speed of light. Within 0.010 Hz/s of that prediction, 31 events remained in 15 groups toward six stars.
* **Isolation.** We checked all released events in the same receiver for a different field within 125 kHz on either side. Only **Green Bank L-band group 1368**, toward AF Lep (HIP 25486), survived both filters. Reducing the exclusion radius to 600 Hz leaves 17 matches. Neither radius guarantees the signal came from the target.
* **The match.** The line began at 1,495.983314 MHz with reported signal-to-noise 17.99. It drifted at −0.118236 Hz/s against a prediction of −0.121635 Hz/s. In 5,723 of 20,000 seeded trials (28.6%), at least one event passed both filters after we shuffled predicted accelerations among visits in the same receiver. The shuffle kept all events in a visit together. This checks the selection method. It cannot give the probability that the signal was extraterrestrial.

**What changed the interpretation.** Four other lines in that same file fit a common spacing with the candidate. All five fall within 3.31 Hz of integer multiples of 999,988.846 Hz. The integers are 1496, 1504, 1628, 1629 and 1725. Seven other sources have groups of at least three lines with analogous patterns. This exploratory test rounded frequencies to integer MHz and allowed inferred spacings within 80 Hz of 1 MHz and a total spread of 0.006 Hz per group. Those choices followed inspection of AF Lep.

**Looking away.** The [original event plots](https://zenodo.org/records/7600403) alternate three on-target scans with three off-target scans. We fit a quadratic curve through the bright track in the three on-target panels only. We then measured average display brightness in a three-pixel strip along the predicted path and 46 copies shifted sideways by 8–30 pixels in either direction.

In **both intervening off-target panels**, the predicted path was brighter than every comparison strip for **all five frequencies**. For group 1368 the two values were 117.9 and 113.2 on a 0–255 scale. The brightest displaced strips reached 100.5 and 100.3. The final off-target panel requires extrapolation and gave only a small margin for this line. These are measurements of rendered previews. The strips overlap, the panels were inspected first and the brightness scale is not calibrated radio power. The off-target tracks and harmonic relationship favor interference. They do not identify the emitter.

[Host events](findings/radio/planet_hosts.csv) · [Shuffle tests](findings/radio/host_controls.csv) · [Frequency families](findings/radio/clock_families.csv) · [Off-target checks](findings/radio/off_source.csv)

**A second check on repetition.** Seven host and receiver combinations had multiple timed files. For GJ 536 the closest pair differed by 3,850 Hz before correcting for Earth’s motion and only 0.94 Hz afterward. Both reported drifts were positive while the two predicted drifts were negative, with discrepancies of 0.159 and 0.154 Hz/s. Picking the closest pair among 190 events also allows many chances for a coincidence. [All repeat checks](findings/radio/host_repeats.csv)

## The comet test

We asked what a steady, narrow radio tone traveling with 3I/ATLAS would look like from MeerKAT in South Africa. It would drift within individual scans and return at a predictable frequency in later ones. There is no evidence that the comet carries a transmitter. This is a way to test a hypothesis against data with a well measured trajectory.

![Brightness between AF Lep observations and the closest frequency in each of 64 MeerKAT beams](findings/radio/away.png)

### One apparent match in 64 directions

In the 15 November scans with 64 reported beams, 114 detections in the Atlas beam passed the drift test. Of those, 110 had a detection at the same frequency in another beam to within 0.001 Hz. A three-channel exclusion window left **just one** line on November 5 at 04:14 UTC, at 1,536.474910 MHz. Even that match sat 1.99 grid steps from the prediction, just inside the two-step limit. Twenty-seven of the other 63 beam indices had at least one such apparent match that day.

The closest other detections were seven channels away (11.16 Hz). Every beam had a detection within 47 Hz. Nine had higher signal-to-noise ratios than the line in the Atlas beam. A [separate SETI survey by Margot et al., Table 2](https://arxiv.org/pdf/2011.05265#page=8) flagged the enclosing 1,525–1,559 MHz band for satellite downlinks. We cannot identify a particular transmitter from this. At 04:44 UTC the closest hit across all beams was 4,761 Hz away from the predicted frequency, and the closest in the Atlas beam was 12,844 Hz away. That rules out a steady repeat in these hit lists.

[Nearest hit in each beam for both scans](findings/radio/nov5_followup.csv) · [Checks using 3, 10 and 100 channels](findings/radio/beam_tests.csv)

### A promising stretch of three scans

On November 27 only a single beam was available in the public file. Of 87,647 hits, 225 passed the drift test. Three in scans 20, 21 and 25 near 984 MHz agreed to within **6.46 Hz** after correcting for the comet’s motion. The surrounding observations show why it is risky to select only the matching scans.

![Drift changes sign while shifted predictions often yield matches of three scans or more](findings/radio/motion_test.png)

* In a 1,500 Hz interval near 983.977 MHz, measured drifts turned positive while the predicted drift stayed negative. There is no guarantee that all these detections belong to the same source.
* In seven of the 14 scans with a detection in that interval, we found companion lines near other multiples of 12 MHz. They were within 6 Hz of the scaled frequency and 0.03 Hz/s of the scaled drift. This is an exploratory pattern seen after examining the data.
* We shifted the entire predicted motion by 1 to 12 hours in either direction in one-minute steps, leaving the archive unchanged. In **593 of 1,322** such trials the best match anywhere in the band covered at least three scans within 8 Hz. These shifted models are correlated. The trial fraction illustrates how easily this selection can be fooled.
* At the actual times, the best match covered two scans within 4 Hz, three within 8 or 16 Hz and four within 32 Hz. No two drift matches from different calendar dates anywhere in this search fell within 80 Hz after correction. The available frequencies varied by date.

[Repeats including overlapping windows](findings/radio/repeat.csv) · [Local lines](findings/radio/neighbors.csv) · [Time shift results](findings/radio/time_shifts.csv)

### Why December is separate

![The December 19 metadata labels and the comet’s sky position differ by more than ten degrees](findings/radio/pointing.png)

For all seven scans labeled December 19, 2025, the Atlas position in the archive is **10.60° to 10.74°** from the [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) direction at the scan midpoint. Even the closest other archived label was at least 10.24° away. The Atlas label comes within 2.41 arcseconds of the December 10 position at about 03:41 UTC. The November 21 label also fits the previous day better than the recorded date.

This could reflect a stale catalog coordinate in the hit file. **The labels cannot establish where MeerKAT actually pointed.** Checking the recorded pointing and beamforming delays against the ephemeris would resolve that question. We did not use these results to estimate any limit on emission by the comet.

In December, 29 hits passed the drift and three-channel tests, 22 from the final scan alone. Two other beam indices had at least as many passes. None of the 2,307 drift matches repeated within 32 Hz across December scans. The comparison indices can correspond to different stars in different scans, so their counts are diagnostic only.

[Pointing check](findings/radio/pointing.csv) · [Scan and orbit data](findings/radio/scans.csv)

## What went into the comet search

The four [public MeerKAT files](https://bldata.berkeley.edu/ATLAS/MeerKAT/) overlap. We checked equality on frequency, drift, signal-to-noise (stored as float32), start time, beam number and drift steps. The November file marked `dups` has 339,280 repeated rows. Removing these recovers the clean monthly file. The undated file contains the November 5 scans over a wider band. All 228,131 rows from those scans in the monthly file were present. Using the wider file adds 1,289,163 unique hits at 1,070 MHz and above without adding observing time.

After excluding two calibrator scans with 442,627 hits, **6,866,899 hits** remained in 38 scans. A hit is an entry in a detection table. Many come from the same source of interference. There were **193,710** in beam zero, labeled Atlas. We used the remaining beams as simultaneous comparisons where available.

| Observations | Scans | Atlas hits | Motion matches | Also isolated within 3 channels |
| --- | ---: | ---: | ---: | ---: |
| November 5 | 2 | 23,689 | 24 | 1 |
| November 18 | 6 | 9,360 | 51 | 0 |
| November 19 | 3 | 4,964 | 10 | 0 |
| November 21 | 4 | 216 | 29 | 0 |
| November 27 | 16 | 87,647 | 225 | No control beams |
| December 19 | 7 | 67,834 | 2,307 | 29 |

We grouped nearly simultaneous worker timestamps, separating scans at gaps over 30 seconds. Each scan's target timestamps span less than 15 seconds. We used monthly median start times per scan as references, adjusting range rate to each individual hit time. For the observatory we used 21.443° E, 30.713° S and 1.06 km altitude. The range rate from Horizons is positive for recession. We calculated acceleration from the endpoints of each scan. Predicted drift is −frequency × acceleration / speed of light. The inferred emitted frequency is observed frequency divided by (1 − range rate / speed of light). These are first-order Doppler estimates.

The tolerance is two measured drift-grid spacings, inferred from the nonzero drift rates and step counts. We compare frequencies across other beams in that scan regardless of slope. The 8 Hz repetition window is a total span and counts distinct scans. For the coordinate audit, a spline through half-day samples locates the nearest point on the track. A separate Horizons request at the estimated date verifies the separation. The scans table includes an approximate small-angle offset, while the pointing table uses the full spherical distance.

**Positive controls.** We placed 2,000 simulated tones at random rest frequencies from 865 to 1,025 MHz into copies of four November 18 hit lists. All were recovered in at least three scans, 1,999 in all four. Reversing the drift rejected every simulated line. Adding copies to another beam also rejected every one. The test assumes the line was already reported in the catalog and is an ideal match to our model. It measures neither raw sensitivity nor a detection probability for real transmitters.

[Counts per scan](findings/radio/counts.csv) · [Filtered hits and single-beam matches](findings/radio/motion_hits.csv) · [Injection results](findings/radio/injections.csv)

## Reproduce the analysis

Use Python 3.11 or newer in this directory. For an offline check of the committed tables and synthetic tests, install the dependencies and run the first two commands. The full rebuild uses the public endpoints linked above and writes downloads to `cache/radio`, temporary arrays to `out/radio` and report files to `findings/radio`. The optional orjson package accelerates parsing.

```sh
python -m pip install -r requirements.txt
python -m unittest -v test_radio
python radio_data.py 2025_11 2025_12 2025_11_dups undated
python radio_orbit.py
python radio_pointing.py
python radio_search.py
python radio_beams.py
python radio_repeat.py
python radio_null.py
python radio_follow.py
python radio_inject.py
python radio_stars.py
python radio_controls.py
python radio_preview.py
python radio_audit.py
python radio_figures.py
python radio_plot_checks.py
python -m unittest -v test_radio
```

The four gzip tables total about 452 MB. The preview script streams part of the [Zenodo plot archive](https://zenodo.org/records/7600403) until it finds the five higher-resolution L-band thumbnails. In this release their archive names end with `.png~`. It saves only the five selected images locally. No original thumbnails are redistributed. The preview geometry is specific to this release.

See [input fingerprints](findings/radio/input_versions.csv) for the downloads and the data portions of JPL replies. The host catalog, ephemeris and time standards may evolve. Use a fresh working directory when updating inputs. The regression tests check this published snapshot. Our replay used the cached source files, regenerated the arrays and compared all report tables and figures byte for byte.

The run used Python 3.14, NumPy 2.6.0, SciPy 1.18.1, pandas 3.1.2, Astropy 8.0.3, Matplotlib 3.11.2, Pillow 13.0.0, requests 2.34.2 and orjson 3.13.0. The code uses Astropy's bundled Earth rotation data. The Hipparcos cross-match and thresholds are deliberately limited. Signals that were intermittent, outside the released detections, spread across many frequencies or accelerated by their own motion could all escape these tests.
