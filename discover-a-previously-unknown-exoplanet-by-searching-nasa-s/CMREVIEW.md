# CM Draconis · 27.93-day signal for independent review

[Three-page report](CM-Draconis-review.pdf) · [Download the review kit](https://github.com/Krishiv-Thakuria/wonder/raw/refs/heads/main/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CM-Draconis-kit.zip) · [Full research guide](CMGUIDE.md)

**Unconfirmed.** The question is whether one orbit around both stars of TIC 199574208 can explain the paired dimmings without moving the individual transit times. Please start with the contradictory observations in TESS Sectors 56 and 26. All compelling photometry so far comes from the same telescope. The analysis was performed with AI assistance and has not had independent scientific review.

## Reproduce the key measurements

Extract the ZIP in a fresh directory. With Python, NumPy and SciPy installed, the first command is offline. The second is an offline numerical check. The archive option fetches two TESS files, checks their SHA-256 hashes and verifies all 829 selected times and aperture measurements. The final command uses a separate median estimator on ten sectors.

    python cmreview.py
    python cmrevieworbit.py
    python -m pip install astropy
    python cmreview.py --archive
    python cmquick.py

* [Sector 56](CMRESERVE.md) is the cleanest follow-up to the [published physical forecast](https://github.com/Krishiv-Thakuria/wonder/blob/04f898b725f1dad7ae17e217b8854ad124d0023e/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMORBIT.md). The dips in the aperture light average 1,275 and 1,010 ppm where the model predicts more than 800 ppm. A separate median estimator gives 1,564 and 1,461 ppm over wider windows. The same observations underlie both.
* [Sector 26](CMELLIPTIC.md) was in the original training set. Six later trajectories fitted without it predict two observable intervals that give negative gains. These are retrospective omission checks. The forward fit, the six omissions, and the initial reverse-motion search template have different purposes. See the [direction label correction](CMORIENTATION.md).
* The [table](cmreviewdata.csv) contains observation times in BTJD, aperture flux deviation from the sector median in ppm and predicted positive losses in ppm. The first six prediction columns are for Sector 26, the last for Sector 56. The [exporter](cmreviewexport.py) requires the full [orbit and noise analysis](CMNOISE.md). The kit checks fixed predictions and does not refit the gravitational orbit.

### Independent implementation of the Sector 56 forecast

[The orbital replay](cmrevieworbit.py) starts from the [original fitted state](cmshape.csv), the forward solution with aperture photometry. The initial epoch is BTJD 2877.356978671593. The length unit is the relative semimajor axis of the binary and the time unit is a day. I treat the orbiting body as massless under Newtonian gravity from two stars on a prescribed eccentric orbit, as in the original forecast.

I used SciPy DOP853 instead of the original fixed-step RK4 and integrated the eclipsed light in parallel strips instead of annuli. The crossing search uses the state and stellar parameters before loading observed times. The closest projected approaches occur at BTJD 2849.255080 and 2849.614732. These agree with the original minute-grid peaks to within five seconds. All 246 exposure predictions agree to within 0.32 ppm and select the same 21 and 26 in-window samples. This checks the arithmetic of a prediction from a fixed state. It does not show that this is the true orbit.

## What can produce a false alarm?

### Stellar activity

The [Seli et al. flare catalog](https://doi.org/10.5281/zenodo.14179313) includes 131 events for this TIC, 123 with extracted profiles and eight additional entries. A flare peaks at BTJD 2011.697766 during the later predicted crossing. None peaks within the earlier long window or either Sector 56 window. A missing entry cannot exclude activity. This catalog analyzes the same TESS photons.

The two-minute measurements and [earlier noise model](CMNOISE.md) are held fixed. For the later interval, omitting samples within 5, 10 or 20 minutes of the catalog peak still leaves negative gains in every trajectory. A 40-minute cut leaves only six to eight high-loss samples and favors all six. The early miss remains. [Catalog matches](cmreviewhits.csv) · [All masks](cmreviewmask.csv)

An independent team identified the flare, but the following fit is mine. I estimated a typical flare from 20 other short catalog events on CM Dra outside Sector 26. Their catalog timescales are at most twice that of this flare. I required uninterrupted, centered samples outside stellar eclipses and at least 3,000 ppm of peak excess above a local line. I median-combined the normalized profiles. I held the flare time fixed and allowed a nonnegative amplitude in both the transit and baseline hypotheses. Only two of six later gains become positive, with the range spanning −2.91 to +1.99. [Median pulse](cmreviewpulse.csv) · [Fits](cmreviewpulsefit.csv) · [More flexible pulse alternatives](CMFLARETRIAL.md)

### Timing and selection

The 27.93-day period is near 22 binary orbits. [Matching the stellar phases on different days](CMPHASE.md) and [comparing moving-star predictions with two fixed clocks](CMRACE.md) favor the proposed schedule. The [inverse test](CMINVERSE.md) cannot uniquely recover the stellar period from the small dips. The two stars have similar radii and can trade places in timing fits.

I replayed all [216 comparison predictions](cmdra_held.csv). In each draw I shifted the trial epochs by a common fraction of each trial period within each group, independently across groups. Each draw competes with the maximum over all paths, signs and period offsets. The nine sectors in order are 76, 77, 78, 79, 80, 82, 83, 84, 85. The groups are individual sectors, consecutive triples, or 76–80 versus 82–85. Each grouping had zero of 131,072 random maxima reach 14.31087. These are conditional controls for the specified bank. They do not simulate a complete new target search. The schedules are correlated and their tail fractions cannot be multiplied.

I also scanned all 16,384 common phase bins, including zero, with no relative shift between sectors. Sixty-one reached the score. Each used at least 64% of its samples from the 283 original measurements. The highest used 242 of 297. This identifies an ambiguous family of timings for the same dips. It gives no calibrated probability of a planet. [Summary](cmreviewnull.csv) · [Running maxima](cmreviewchecks.csv) · [High-scoring common shifts](cmreviewphase.csv)

### Exhaustive timing counts

The initial random trials sampled too few schedules to show the rare successes. I therefore counted all schedules for two and three groups, including the unshifted one. These are the results used on page 3. A match means reaching the original 14.31087194 score to within 0.000001, taking the maximum across the original 216 predictions. The test uses the score alone, without additional pass criteria. Individual sectors within each group move by a common fraction of each trial period.

* With two groups there are 1,607 matches among 268,435,456 schedules. Every match uses at least 63% of its selected samples from the original windows. [All matching shifts](cmreviewexact.csv) · [Counts before combining templates](cmreviewexactaudit.csv)
* With three groups there are 689,727 matches among 4,398,046,511,104 schedules. The winning template for 221,643 is a dimming. A brightening wins the other 468,084. This shows that even a high score can result from lining up stellar or instrumental changes. [Winning counts and strongest offsets](cmreviewthree.csv) · [Per-template counts](cmreviewthreeaudit.csv)

These totals count arrangements of the **same nine sectors**, not independent experiments. Grouping preserves different amounts of temporal structure and changes the answer substantially. The shifted cases can also reuse the real signal. None of these fractions is the false-positive probability of a planetary interpretation.

To avoid evaluating every schedule individually, I used an upper bound. For a block with signed deficit U and information I, form the positive part of U divided by the square root of I, taking zero for empty blocks. By Cauchy-Schwarz, the squared pooled positive score cannot exceed the sum of these squared block scores. I reject combinations that cannot reach the required score in either flux product. The three-group search also checks this bound after omitting each sector with the same allowance of 1.4 as the original statistic. Groups of phase bins are bounded using their largest numerator and smallest information. Every surviving schedule is scored with the original function. The programs check against direct enumeration on small examples and verify that exactly 61 equal shifts survive. The three-group code checks reduced grids from the real data as well.

### Detector and nearby stars

I used detector counts from nine TESS pixel files, estimated the source image from the deep stellar eclipses and fitted the source, two image gradients and a sky plane. I calibrated the scale with the stellar eclipse depths in the pipeline aperture and corrected pointing using other dates. This shares the telescope, quality flags, timing and brightness calibration with the main analysis.

A separate median check finds dimming in 14 of 15 covered windows in both extractions. Both Sector 56 dips remain when excluding the pixel with the strongest eclipse signal. The pair ranks first among 17 dates with or without that pixel. In Sector 26 both intervals still disfavor all six templates, using the original covariance as a common weighting. This weakens a single-pixel explanation. [Pixel file list](cmreviewpixels.csv) · [Median checks](cmreviewraw.csv) · [Sector 26 checks](cmreviewraw26.csv) · [Localization](CMPIXEL.md) · [Earlier sky images](CMBACK.md)

### Prior reports

I found no matching 27.93-day report in the [catalog checks](CMCATALOG.md). The [listed CM Dra (AB)b candidate](https://exoplanet.eu/catalog/cm_dra_ab_b--8203/) has a 20,440-day period. The searches do not establish priority. For the stars see [Martin et al.](https://doi.org/10.1093/mnras/stae015) and [the binary timing study](https://arxiv.org/abs/2507.17035).

## Optional replays

These commands run from the extracted kit. Use a working copy since reruns write output tables. The first two require public Zenodo files and the second downloads TESS light curves. The timing tests use the nine TESS comparison sectors. The detector test downloads larger target pixel files. The report generator uses only the supplied data.

    python -m pip install numpy scipy astropy requests reportlab
    python cmreviewcatalog.py
    python cmreviewpulse.py
    python cmreviewnull.py
    python cmreviewphase.py
    python cmreviewexact.py
    python cmreviewthree.py
    python cmreviewcounts.py
    python cmreviewpdf.py

Use the [January and June ephemerides](CMNEXT.md) for possible observations. Models including the missed visit disagree on whether there will be a January transit. A null observation alone would not eliminate every solution.

