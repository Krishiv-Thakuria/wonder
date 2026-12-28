# December in the Christmas Tree Cluster

An independent search in public observations of NGC 2264 for the [Wonder challenge](https://wonder-pied.vercel.app/q/make-multiple-small-original-discoveries-about-nasa-s-christ). These are observations of known variables. The potentially new part is **which features appeared at specific recent dates**. A changing light curve alone cannot identify a planet, dust structure, companion or rotation change.

Also see [which star varies at Mon-6975, a four-window signal at Mon-1165 and five ambiguous cases](PAIR.md).

[Seven observing seasons for 529 stars](OPTICAL.md) trace five large changes, including two stars that faded to less than half their former red brightness. [Compare the stars in the original images](IMAGES.md).

[V366 Mon returned to a bright state](RECURRENCE.md). The [prediction](FORECAST.md) was fixed before measuring 16 later exposures.

[Mon-935 faded in red while it brightened in infrared](INFRARED.md). NASA images show where the extra infrared light appeared. [A wider sample and Gaia19ave](FIELD.md) reveal another case and important distance uncertainties for both stars.

[GQ Mon lost nearly nine tenths of its green light in four weeks](FOLLOWUP.md). A second telescope network recorded the same swing.

## Two returning blinkers

[How much did the regular rhythm change?](RHYTHMS.md) Eight years of ground monitoring show strong and weak seasons at both stars.

**Mon-21 / V602 Mon / TIC 220322209.** Around 9–10 December 2026, light at this position dipped twice about **19 hours apart**. The intervening recovery is resolved. Earlier double dips are well known. In [Stauffer et al. 2015, Table 3](https://arxiv.org/abs/1501.06609) the 2008 A and E pairs are separated by 18.24 and 20.88 hours. This is a new epoch with comparable spacing. There is no evidence here for an unchanged orbit over 18 years.

![Brightness and difference images at Mon-21](results/mon21.png)

In fits with two Gaussians to the central pixel, separation is 18.35 hours with a linear baseline and 19.69 hours with a quadratic one. Conditional 95% ranges from 2,000 circular two-hour residual-block resamples are 17.64–19.27 and 19.29–20.13 hours. The baseline choice matters more than the formal uncertainty. The 5.6% and 8.5% labels measure local contrast, a different quantity from fitted amplitude. Gaia resolves a G=17.69 source just 1.18 arcseconds from the G=14.81 star. TESS cannot decide which component faded. Only the system-level observation is claimed. ASAS-SN missed both minima. [A search of every TESS window](DOUBLETS.md) finds this pair stands out, but a similar match occurs in 45% of simulated searches.

**Mon-56 / TIC 231147085 / ASASSN-V J064153.16+095047.4.** In the December 2026 window, two broad fades roughly six days apart bracket a distinct smaller dip. The final broad fade is also sampled by three ground visits. Light at this location still dips, but two broad fades cannot establish a new period. The VSX period is 5.7957 days. An isolated 2021 feature is included in the tables for comparison.

![Brightness and difference images at Mon-56](results/mon56.png)

The center of the final dip has one three-exposure ASAS-SN visit. Two more fall on its shoulder. The three visits are 0.086, 0.195 and 0.211 mJy below each camera's own comparison median. Only 7, 4 and 3 baseline visits are available. The observations are preliminary and support the direction of change weakly. The width and depth of the individual dips depend on the aperture and placement of the reference windows.

## Reproduce

Start in this directory on Python 3.11 or newer. These scripts fetch public data without credentials. Allow several minutes for the archive requests. Set `NGC_DATA` to reuse a different local cache.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python blink.py
python checks.py
python figures.py
python ground.py
```

* [Cross-identifications](results/identities.csv) match the Mon numbers in sample c of [Flaccomio et al. 2023](https://doi.org/10.1051/0004-6361/202244872) to [Gaia DR3](https://doi.org/10.1051/0004-6361/202243940), TIC 8.2 and the AAVSO International Variable Star Index via [VizieR](https://vizier.cfa.harvard.edu/). The Gaia matches are within 0.05″.
* [Sector audit](results/sectors.csv) uses [MAST TESScut](https://mast.stsci.edu/tesscut/) 13 × 13 pixel full-frame image cutouts with finite fluxes and QUALITY=0, in sectors 6, 33, 87 and 111. Sector 111 is restricted to BTJD 4377.920–4390.352 (BJD TDB minus 2457000). Sector 87 has no useful central signal for Mon-56. Half-hour medians give descriptive Lomb–Scargle peaks between 0.5 and 12 days. The strongest Mon-21 sector 33 peak is near 3.15 days. Short windows, harmonics and gaps preclude a period-change claim.
* [Windows and localizations](results/events.csv) give inspected time windows A–F. After subtracting sky from the faintest 30% of the time-median image beyond 2.3 pixels, we linearly interpolate between two flanking median images and subtract the in-event median. Each loss peaks locally at the nearest pixel. The centroid uses positive losses inside 1.7 pixels and is conditional on that aperture. Inspect the maps too. Flux from a brighter source also moves near C. The images display native detector orientation with independent color stretches.
* [Fit sensitivity](results/pair.csv) varies aperture and baseline. [Stress tests](results/stress.csv) split alternating cadences, change window widths and reference times, and model common gain, first-order image motion and sky gradients using other pixels. Each test preserves the dips. The largest simultaneous loss among comparison peaks is below 1.8%. All times were chosen visually. These tests address instrumental alternatives, and the bootstrap measures timing precision only. There is no blind-search significance or estimate of how often similar spacing happens by chance.
* [Ground visits](results/ground.csv) use [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/api.html) g-band difference-plus-reference photometry. Keep good images with native quality zero and epoch uncertainty below 0.14 mJy. Combine exposures less than 0.03 days apart within camera and reference, require at least two, and compare to the same camera and reference outside the TESS interval within BTJD 4250–4400. Errors omit the shared reference contribution. The unpinned endpoint supplies preliminary live data that can change or disappear upon reprocessing. TESS results do not depend on it.

### Prior art and credits

Search date 2026-12-28 UTC. Lookups included Mon numbers, VSX aliases, 2MASS IDs, TIC IDs, CoRoT 223980412 and 223994760, combinations with TESS, NGC 2264, sector 111, variability and dips. [Stauffer et al.](https://doi.org/10.1088/0004-6256/149/4/130) already describe pairs and changes in 2008 and 2011. [Sousa et al.](https://doi.org/10.1051/0004-6361/201526599) list periods from older campaigns. The [TESS dipper census](https://doi.org/10.3847/1538-4365/ac9125) predates this sector. I found no indexed report of these exact December events. Catalog labels vary, including an RS CVn label in [SIMBAD](https://simbad.u-strasbg.fr/simbad/sim-id?Ident=V%2A+V602+Mon) for V602 Mon. Search indexes can miss recent papers, observer reports and unindexed material. Priority remains unverified.

NASA's TESS mission is funded by the NASA Science Mission Directorate. Data were retrieved from MAST at STScI using [TESScut, Brasseur et al. 2019](https://www.aspbooks.org/publications/523/397.pdf). This work used Gaia data processed by DPAC, VizieR at CDS, TIC and the AAVSO VSX. ASAS-SN Sky Patrol V3, Shappee et al. in preparation, [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48), subtraction release 545c5a6c6a4598b7, serve ID 323dcb2d955c0a18 plus live rows. See the archive CSV headers for full acknowledgements.
