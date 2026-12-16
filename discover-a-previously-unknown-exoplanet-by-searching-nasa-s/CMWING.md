# The extra CM Draconis eclipse check narrowly passes

Seven TESS measurements immediately after the primary eclipse favor a small dip under the [previously recorded rule](https://github.com/Krishiv-Thakuria/wonder/blob/761440f90268de6321bcabcb93eb3f55a32186a1/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMJOINT.md). The time ranks **second of 17** usable primary eclipses. The strongest comparison occurs six binary periods later. The measured losses are smaller than predicted.

| Quantity | Aperture | Corrected |
|---|---:|---:|
| Expected mean loss in ppm | 1,012 | 1,012 |
| Measured mean loss in ppm | 330 | 602 |
| Gain at fixed prediction | +2.05 | +4.25 |

The decision uses robust improvement with the timing and amplitude fixed, then takes the smaller gain. The mean is sensitive to a bright exposure 49.9 minutes after the center. All seven in-window exposures are included. These two reductions use the same photons. Stellar variability, noise and residuals around the deep stellar eclipse remain plausible. The modest rank among so few dates is weak evidence. These times were masked from trajectory fitting but the visit contributed other measurements.

[Ranked dates](cmwing.csv) · [Recorded points](cmwing_points.csv)

    python cmwingcheck.py

For the full test from the original photometry use the [orbit instructions](CMJOINT.md) and the following command.

    python cmwing.py
