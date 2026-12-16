# Two flashes near WD 2153−512

The single-sector search found an apparent 6.32384-day sequence of 11-minute dips near [TIC 140045537](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=Gl+841B). In the two strongest events, the main change in brightness happens **after** the supposed dimming. The search compares the middle with both sides, so a burst in the later reference window can masquerade as an earlier dip.

![Brightness changes and locations in the strongest two events](glint.png)

## Why this lead is weak

* **20-second light curves.** Three events have usable central and comparison windows. Their individual dip scores are 7.72, 1.89 and 7.83. The center is fainter than both comparisons for just one of the three in corrected light and two in raw light. All three are below a longer local median, so there is some baseline dependence. In the known WD 1856+534 b control, all 13 centers were fainter than both comparisons in both reductions.
* **Two-minute images.** Compare with 24–7 minutes before the predicted centers. During the three windows, the rates across the full 11 by 11 pixel stamp change by +420, −5 and +85 electrons per second. From 6 to 21 minutes afterward the changes are +3,991, −4 and +3,093. The small nine-pixel aperture also gets brighter during all three central windows under this baseline.
* **Where the extra light lands.** The sector 105 fast data assign only 1.8% of aperture light to the white dwarf. The [catalog](glint_stars.json) places TIC 140045538, a 3466 K star about 253 times brighter in total TESS light, just 28 arcseconds away. I measured the centers of the two large excesses relative to the pre-event light in a 6 by 6 box, corrected for recorded motion and anchored the baseline to that bright star. The excesses lie 0.24 and 0.27 pixel from the bright star and 1.61 and 1.64 pixels from the white dwarf. This is a relative location estimate, sensitive to the assumed origin and asymmetric image shape.

Both events are consistent with contaminating flashes. There is no convincing transit here. The original frozen selection rules still apply when testing the earlier sector. These images are coarser integrations of the same observing dates.

[Search output](glint2153_input.csv) · [20-second events](glint2153_events.csv) · [Pixel results](glint_positions.csv) · [Image values](glint_stamp.csv)

    python glintplot.py

To remeasure from NASA TESS files at MAST on AWS, run the following. The pixel file has SHA-256 a4a19db37234b240f667e34d4cada920b474b0069fa52f9b95d7b6e8f31bd031.

    python glint2153.py
    python glintmap.py
    python glintplot.py
