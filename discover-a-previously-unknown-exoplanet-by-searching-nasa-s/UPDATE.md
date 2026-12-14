# TOI-4298 field • twelve events survive an overlap check

![Revised fit](clean-fold.png)

**Correction to the first search.** The [ExoFOP record](https://exofop.ipac.caltech.edu/tess/target.php?id=146282666) lists a 722.26-day TOI but a [December 2 timing analysis by basayodelcastillo](https://exofop.ipac.caltech.edu/tess/get_file.php?id=1130824) links six events over a 28.896302-day period, reference BTJD 1398.33255. This matters. The final event in our preliminary fold lies only 0.076 days from their prediction. We exclude that entire window, as well as ±0.37 days around the long-period sequence.

**Timing erratum to R5.** The initial version added fit offsets to the default parameters in follow.py instead of the seed used in cleanfit.py. Using the same seed throughout moves the reference time forward 25 minutes. The values and plot here use the corrected fit.

The resulting [12 fitted depths](clean.csv) average 266 ± 20 parts per million (ppm) in corrected photometry. Odd/even averages are 267 and 265 ppm. The half-phase mean is 26 ± 28 ppm. A linear baseline returns 263 ± 19 ppm and the uncorrected aperture series gives 201 ± 48 ppm with a linear baseline. These are standard errors across events. The same local dip statistic at 4,414 overlapping control phases away from transit never matched the central value. Those trials reuse data. They do not correct for searching many periods and stars.

| Conditional fit | Estimate |
|---|---:|
| Period | 9.9949895 days |
| Reference centre | BTJD 4187.93096 |
| Total duration | 5.54 h |
| Radius if on target | ~2.2 Earth radii |
| Orbital scale | ~0.095 au |
| Equilibrium temperature | ~1,050 K |

Radius assumes a dark body, negligible dilution and a uniform stellar disk. Temperature assumes zero Bond albedo and full redistribution. We use the SPOC header radius 1.22059 solar, effective temperature 6090 K and log g 4.322. **Duration is a concern.** The longest central circular transit under those assumptions is about 4.65 h. Eccentricity, an incorrect stellar density, a different source or poor shape modelling could explain the discrepancy. No physical planet fit or validation follows from the trapezoid alone.

## Pixel test

Using TESS target pixels, subtract a per-cadence sky estimate and fit the dimming in each pixel alongside local quadratic and optional pointing terms. Fit a translated median stellar image to each event deficit. The mean position relative to the target is about 4.6″ west and 6.0″ south with pointing terms, versus 2.7″ west and 4.3″ north without. Individual fits scatter substantially. The pointing-corrected mean template amplitude is 286 ± 48 ppm. The smallest apertures are unstable. A Gaia DR3 neighbor (4967249906843757568, G 15.73) lies roughly 5″ west, well within a pixel. **These fits cannot identify the host.** Test the blend with higher resolution data. The script uses the preliminary shape, excluding cycle 10. Pixel fits are sensitivity checks on the same data.

## Provenance

Single-sector SPOC triggers for this TIC include 9.0772 d, 18.3425 d, 13.3718 d and 22.1285 d. The 9.0772 d trigger begins near BTJD 1389.33 and the 13.3718 d trigger near 4187.93. These individual dips were therefore already detected. The question is whether the 9.995 d linkage has been reported and whether its source is planetary. The ExoFOP planet table and selected public SPOC tables checked here do not establish novelty.

Run from a fresh checkout after installing dependencies from README.md.

```sh
python products.py lead.txt
python cleanfit.py
python pixels.py
python localize.py
python history.py
```

The pixel test needs roughly 300 MB. The optional history script queries selected MAST TCE tables for older data. The six new-segment and historical light curves are listed individually in lead.txt. The earlier [13-event result](LEAD.md) remains available for comparison. No additional planet has been confirmed.

## How surprising is the older alignment?

The first discovery timing failed when projected back several years. To measure the effect of retuning the period, I fixed the original recent epoch and 3.77-hour width and repeated the whole 9.94–10.04 day scan on the two historical sectors alone. The statistic sums local depths divided by the square root of event count, requiring at least two usable windows in each sector. I shifted the assumed epoch independently by up to five days in each historical sector, leaving all flux, gaps, long-transit masks and real dips in place. Each of 10,000 trials takes its own best period.

The corrected series peaks at 9.99515 days, with historical sector averages 236 and 293 ppm. Only 97 shifted trials reach its score. Raw aperture averages at this period are 245 and 234 ppm, but an alternative at 10.01905 days marginally beats it and 3,579 trials reach the raw maximum. The corrected series supports the alignment more strongly. The trial fractions describe a retrospective phase comparison with true signals potentially present. They cannot measure the false alarm probability of the complete multi-star search.

Run `python oldnull.py` after retrieving lead.txt products. See also the [excluded overlap](OVERLAP.md) and [neighbor tests](BLEND.md).

## Searching a wider range of periods

After masking the revised 28.896302-day signal, I searched the six sectors together using twenty-minute averages, a running median and six box durations. Of 176,046 trial periods from 0.72 to 18 days, the highest-scoring dimming was at 9.994852 days (score 13.22, fitted box depth 224 ppm). The half-period scored 10.64. The best brightening scored 7.31. The scores assume white noise and are useful for ranking only.

I then repeated the entire period and duration scan on each of [512 control series](broad_controls.csv). Half randomly flip the sign of two-day blocks. Half shift the flux by an independent random number of samples in each sector, wrapping the ends. The first preserves the observing gaps and the second retains many of the original dips but can distort their timing across gaps. Neither control preserves every property of the data.

None reached the observed peak. The highest scores were 11.02 for sign flips and 9.31 for shifts. This supports a coherent dimming in this field. The field was chosen after a wider search. These controls cannot establish survey-wide significance, distinguish an eclipse from a transit, or provide independent confirmation.

Run `python products.py lead.txt && python broad.py && python blind_null.py 512`. The last step can take tens of minutes and resumes from blind_trials.csv.

## Predicting one sector at a time

![Omission predictions](omitted.png)

I removed each sector in turn and repeated the full 0.72–18 day period search on the remaining five, without specifying the short period. In all six folds the highest-scoring period fell between 9.99451 and 9.99529 days. I used each fold's timing to fit local linear baselines and depths in the excluded data. Positive depths mean dimming.

* [Initial scan](omitted.csv) gives 11 of 12 corrected depths positive, mean 203 ± 34 ppm. In particular, the first two predictions are late, with fitted depths of 2 and −35 ppm.
* [Refined timing](refined.csv) gives 12 of 12 positive, mean 254 ± 20 ppm. Raw aperture photometry gives 11 of 12 positive, mean 198 ± 45 ppm. The discrepant event at BTJD 4197.92 also produced an unusually large centroid displacement in the [neighbor check](BLEND.md).

After seeing the initial results, I tested a timing refinement using two rounds of local linear detrending and a shared trapezoid in the five training sectors of each fold. The earliest two predictions shift by about three hours and yield 255 and 196 ppm. Reported errors summarize event scatter. The training sets overlap and this field was chosen after examining the measurements. The test measures consistency under omission, with no new observations or independent discovery claim.

Run `python products.py lead.txt && python omit_sector.py && python fine_sectors.py && python omit_plot.py`.

[Can the shorter sequence explain the long sequence’s timing changes?](TIMING.md)

[How often does the period search recover simulated transits?](RECOVERY.md)

## Could this be an eclipsing pair?

I removed points within 0.20 days of the short sequence and 0.37 days of the long sequence, then searched for a second eclipse at 500 orbital phases and widths 0.10, 0.16, 0.23 and 0.30 days. Each score compares the mean in a box to two symmetric side regions, uses at least eight eligible events, and is scaled by the scatter across phases. I shifted each sector's phase profile independently, moving all durations and coverage counts together. Each control is searched over the full grid.

The [largest dimming score](secondary4298.csv) occurs at phase 0.150 and width 0.23 days, 89 ppm over eight windows. In 2,576 of 10,000 controls the maximum is at least this large. Half a cycle from the main dip, the 0.23-day box gives 38 ppm with a phase scatter scale of 23 ppm. I find no convincing second eclipse. This leaves binaries with weak or absent secondary eclipses possible.

## Which independent velocities would help?

I searched [ESO archive observation metadata](https://archive.eso.org/tap_obs/) near the star. The [records](eso146282666.csv) identify HD 14989 on four HARPS nights and three NIRPS nights. The spectra have release dates in October and December 2027. Only metadata were used. No velocity from these exposures is claimed.

I calculated [orbital phases](rv_phase.csv) at exposure midpoints, including approximate barycentric light-time correction for La Silla. The columns for short and long velocity give the predicted radial velocity in units of each orbit's unknown semi-amplitude under a circular model. Between the first and last December nights the short sequence goes from −0.97 to −0.07, while the longer stays close to −0.98. This contrast could help separate the signals if the velocities become public and the precision is sufficient. Stellar variability, eccentricity and independent instrument offsets are additional uncertainties. The DACE velocity query by HD identifier returned no series. The CHEOPS queries were unavailable, so their coverage is unknown.

```sh
python products.py lead.txt
python secondary4298.py
python phase4298.py
```

The phase script uses the archived metadata snapshot. Run `python spectra.py` to refresh the available records, which may change. The optional `python dace4298.py` checks the public DACE services.
