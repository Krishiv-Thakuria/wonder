# Does the extra Kepler-196 signal come from the star?

The detector response is consistent with a dimming close to Kepler-196. Its location is sensitive to how I account for the telescope’s pointing. **The 22.916-day signal is still an exploratory lead.** The pixel test cannot resolve an unseen companion or exclude stellar variability, instrumental changes or a statistical fluctuation in the [original search](DAYPAIRS.md).

![Location estimates for the three known planets and the trial period](k196maps.png)

## Where the camera would put a dimming

I fitted the [Kepler pixel response](https://archive.stsci.edu/missions/kepler/fpc/prf/) to the median image in each of thirteen quarters. Starting at that position, I tested the deficit expected if the dimming occurred at each point of a 0.2 arcsecond grid. For comparison I processed the three known planets in the same way. This uses the earlier [response model](kestimage.py) and [noise calculation](kestloss.py), with all three known clocks masked when testing the extra period.

With a local straight line, the best position is 0.2 arcseconds west and 1.0 south. Adding both pointing coordinates brings it to 0.2 west and 0.2 north. That second fit barely improves when allowed to shift away from the target. The response is broader and less symmetric than the panels for the three known planets. The grid step is not a measure of precision.

| Trend | Target depth in training | Target depth in comparison | Combined depth |
|---|---:|---:|---:|
| Local line | 85 ppm | 86 ppm | 86 ppm |
| Line and pointing | 82 ppm | 88 ppm | 84 ppm |

The [39 fitted windows](k196events.csv) for the trial use stricter coverage cuts than the [simple aperture measurement](K196PIXELS.md). The fixed-target score exceeds all 80 usable offset schedules in both fits. Selection from many periods and targets is still relevant. These are the same observations used to find the period.

## Nearby sources

The [Gaia DR3 query](k196gaia.csv) contains nine entries within 32.4 arcseconds of the Kepler catalog coordinates. The target is 0.29 arcseconds from the listed position. The nearest other entry is 22.6 arcseconds away. KOI 612 has no entry among the 2,297 rows read from [Furlan et al. companion table 8](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/153/71/table8&-out.max=5000). A missing entry cannot establish whether the system was observed deeply enough to rule out a close blend.

[Grid values](k196maps.csv) · [Comparison scores](k196location.csv) · [Calibration files](k196prf.csv) · [Quarterly fits](k196centers.csv)

## Reproduce

    python k196maps.py

From the NASA Kepler archive and published catalogs, run the following first.

    python k196fetch.py
    python k196field.py
    python k196locate.py
