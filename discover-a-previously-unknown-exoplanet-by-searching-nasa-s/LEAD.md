> **Preliminary result superseded.** Use the [overlap exclusion and corrected timing](UPDATE.md).

# A second transit signal toward TOI-4298?

![Timing comparison](fold.png)

TIC 146282666 has a catalogued candidate TOI-4298.01 with listed period 722.2619756368 days. A **different 9.995025-day signal** fits 13 dips in public NASA TESS observations. Its planetary nature, host and novelty are open. Please check independent data and prior reports.

Reproduce from this folder with the dependencies in README.md.

```sh
python products.py lead.txt
python follow.py
```

The initial [blind period search](https://github.com/Krishiv-Thakuria/wonder/tree/f02c503dd735f700d0cd9de86d2cb6c33a127605/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) used sectors 104–106, masking the nominal TOI events. The signal also appeared in sector 107, used to prioritize leads. **The original extrapolation failed** in sectors 3 and 30 (22 ± 40 ppm at the predicted times). Searching 9.94–10.04 days separately in these older data showed a peak near 9.9948 days. A revised timing model links the dips over 280 cycles. The earlier data therefore contribute to this fit. They are not a blind validation. Sector 97 returned a detector margin with no visible target (TESSCut first physical column 2107, see ffi.py).

We fit a trapezoid after subtracting quadratic trends on individual 0.88-day windows, excluding the central ±0.135 days from trend estimation. Joint mid-transit BTJD 4187.93656, duration 5.46 hours. Mean fitted depth across events 282 ± 21 ppm. Older events 278 ± 12 ppm and newer 284 ± 30 ppm. Odd and even depths 270 ± 27 and 297 ± 35 ppm. No strong half-phase counterpart (32 ± 27 ppm). Aperture photometry gives 214 ± 71 ppm overall. Errors are standard errors across events conditional on the fitted shape. See [corrected](events2.csv) and [aperture](events3.csv) measurements. No trials correction or population-level false positive rate is implied.

The nominal TOI dips at BTJD 1398.40 and 2120.66 are separate from this sequence. A Gaia star lies roughly 5 arcseconds away, inside one TESS pixel. An eclipsing neighbor remains possible. Please independently localize the missing light, check for multi-sector automated triggers and search previous literature under all host identifiers.
