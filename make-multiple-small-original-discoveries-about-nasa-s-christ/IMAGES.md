# Do the five stars change in the original images?

**Yes, in both colors at all five positions.** In the first row a much brighter star almost hides Mon-94. The difference image puts a compact gain of light inside the small circle marking Mon-94 in the earlier and later views. If we only count light in the northern half of each aperture, the brightening remains.

![Four-night stacks and signed differences from 28 Zwicky Transient Facility science images](results/exposures.png)

Each date range runs from July through the following two observing seasons. For instance 2020–22 ends in June 2022. These are remeasurements of the same survey used for [selection](OPTICAL.md). The original exposures, independent choice of nights, calibration ensemble and fixed apertures allow checks on the catalog's source extraction and missing faint detections. They are not new independent epochs.

| Target | Red change, mag | Green change, mag | Red pairs | Green pairs | Red change from northern half, mag |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mon-94 | −1.072 | −0.881 | 16/16 | 16/16 | −1.104 |
| Mon-423 | −1.718 | −1.801 | 16/16 | 16/16 | −1.745 |
| Mon-935 | +0.567 | +0.600 | 16/16 | 15/16 | +0.544 |
| Mon-349 | +0.776 | +0.713 | 16/16 | 16/16 | +0.761 |
| Mon-491 | −0.527 | −0.649 | 14/16 | 14/16 | −0.455 |

Changes are later minus earlier median magnitude on four nights per side. Negative means brighter. The pair counts compare each earlier measurement with each later one and count how often the direction agrees with the seven-season analysis. Each side uses only four nights, so the 16 comparisons are dependent. Estimates differ from the full seasonal sample, particularly at the rapidly varying Mon-491. All 40 contrasts keep their signs across five targets, two bands, two aperture sizes and the full or northern aperture.

## Method and caveats

* The [28 exposures](results/exposures.csv) are paired g and r nights chosen by metadata alone. For each July–December and January–June half, take the best joint score from seeing, limiting magnitude and airmass. Require unflagged 30-second images, seeing below 3″ and limiting magnitude deeper than 19.8. The program uses the pinned dates. Run `python -c 'from exposures import choose; print(choose())'` to repeat the selection against the current archive.
* Use fixed sample-c positions and radii of 2.5 and 3.5 detector pixels. Apply a linear taper across the edge pixel and subtract median sky at 6–10 pixels. Recalibrate each measurement method against stable stars in the same channel, using a median aperture offset. References are >8″ from all sample-c candidates and have 15–17.25 typical magnitude, <0.04 mag standard deviation of seven seasonal medians and estimated signal-to-noise >30. Each image and aperture has 794–1,721 calibrators. Noise estimates are approximate, for diagnostics.
* The [measurements](results/apertures.csv) include four g cases where the main nightly catalog cuts supply no value. [The contrasts](results/image_check.csv) therefore include a separate comparison with catalog medians wherever present. In red they agree within 0.04 mag on the same nights. Mon-94's green contrast ranges from −0.76 to −1.02 mag with different apertures. Avoid reading precise color changes from that source.
* Reproject to north up and east left at 1″ per output pixel. Smooth red images toward a common 3.2″ Gaussian width, rescale to common flux units and median-stack four images per state. Within 3.5″ of each position, the [centroid of positive change in the expected direction](results/image_offsets.csv) is within 0.10″ of the target. These are internal centering diagnostics with a small search region. The optical resolution is several arcseconds. Unresolved companions, structured backgrounds and residuals around bright neighbors remain possible. In particular the largest residual at the right edge of the first row belongs to the bright neighbor.

## Reproduce

From the [README environment](README.md#reproduce), run `python seasons.py && python remeasure.py`. The first command builds the comparison sample, the second downloads about 1 GiB of [ZTF science images via IRSA](https://irsa.ipac.caltech.edu/ibe/docs/ztf/products/sci/), measures them and produces the figure and tables. See the [ZTF and IRSA credits](OPTICAL.md#data-credits).
