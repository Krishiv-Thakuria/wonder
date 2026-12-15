# Independent infrared check of the two TESS leads

**No reliable infrared detection.** I tested [TOI-1438](TOI1438.md) and [TOI-6257](TOI6257.md) at their existing TESS timings without fitting a period to the infrared observations. The typical scatter across alternative timings is about twenty times the proposed visible-light depth. These data can neither confirm nor exclude the proposed transits.

![Where each measurement falls among controls](ircheck.png)

## What the other telescope saw

The [NEOWISE single-exposure database](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) returned 818 detections around TOI-1438 and 850 around TOI-6257 in 18 arcsecond searches. Of these, 611 and 336 remain after position, quality and known transit cuts. Group observations separated by more than ten days into different visits. Correct the reported times by the small release-specific midpoint offsets and convert to BJD TDB using the position of Earth. For this hours-long comparison the spacecraft's displacement from the geocenter is negligible.

| TESS timing model | Inside / visits represented | W1 (ppm) | W2 (ppm) | Average (ppm) | Scatter on shifted dates (ppm) |
|---|---:|---:|---:|---:|---:|
| TOI-1438 | 22 / 17 | −3,073 | +154 | −1,459 | 2,194 |
| TOI-6257 | 7 / 5 | +2,104 | −6,347 | −2,121 | 4,905 |
| TOI-6257, alternative neighbor timing | 9 / 5 | +1,842 | −5,393 | −1,775 | 4,225 |

Positive means dimmer. The last two rows reuse the same unresolved measurements with different windows. The third row does not isolate the nearby star. The analysis averages both bands without assuming they have independent errors. Compare in-transit flux with the visit median more than a full duration from every predicted center, requiring eight reference exposures. Include all qualifying in-window exposures with equal weights. The comparison shifts the entire schedule through 2,047 other phases, keeping counts within 30% of the actual coverage. The scatter is half the 16th-to-84th percentile range. Nearby schedules overlap, so the counts are descriptive.

## Could a cool neighbor still be responsible?

Yes. For scale only, take the [reference stellar radii](TOI6257.md) of 1.319 and 0.231 solar radii. Suppose a 3,000–3,500 K unresolved companion loses 20% of its own light, equally in both bands. Against a 6,353 K primary, monochromatic blackbody ratios at 3.4 and 4.6 microns predict roughly 1,900–2,700 ppm combined-light losses. Even that is smaller than the scatter here. The true colors, eclipse depths, dilution and sampling could differ.

## Other public coverage

* [ExoFOP](https://exofop.ipac.caltech.edu/tess/Introduction_to_ExoFOP_php_functions.php) lists one 203-minute KeplerCam time series for TOI-1438 on May 15, 2021 and none for TOI-6257. Even allowing any start time on the reported UTC date, an extra ten minutes for time conversion and the fitted TESS timing uncertainty, the predicted TOI-1438 transit misses that visit by over 12 hours.
* The [NASA archive](https://exoplanetarchive.ipac.caltech.edu/docs/program_interfaces.html) KELT and SuperWASP tables gave no nearby time series. Neither target nor its nearest tested neighbor has individual brightness measurements flagged as available in [Gaia DR3](https://gea.esac.esa.int/archive/). Among 9,062 [public CHEOPS visits](CHEOPS.md), the minimum separations were 22.85 and 19.54 degrees. Missing coverage provides no evidence against a transit.

[Coverage](otherdates.csv) · [Source checksums](irfields.csv) · [Individual observations](irevents.csv) · [Summary](irsummary.csv) · [All phase offsets](irrot.csv)

To verify the figures offline, run

    python otherdates.py
    python ircheck.py

To query the public services and remeasure

    python otherdates.py --fetch
    python infrared.py
    python ircheck.py

NEOWISE is a project of the Jet Propulsion Laboratory and California Institute of Technology funded by NASA. This work uses NASA/IPAC Infrared Science Archive data. The CHEOPS and ExoFOP coverage snapshots may change.
