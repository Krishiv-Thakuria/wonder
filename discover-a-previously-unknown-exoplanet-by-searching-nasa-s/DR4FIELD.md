# Did the angle of Gaia's scan make one star look brighter?

**The brightening on the faint TOI-6257 companion persists with similar scan directions.** This is a sensitivity check after noticing the unusual visit. It cannot correct all effects of the bright star's light.

For each visit use the AF5 direction from the [Gaia DR4 image product](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html). Exclude all [registered windows](GAIA4.md) from comparisons. Express loss relative to the median G-band light in the ten closest remaining scans with angles. The second calculation treats opposite directions as equivalent.

| Event | Same direction | Either direction | Span to tenth nearest, either direction |
|---|---:|---:|---:|
| TOI-6257 faint, November 2014 | −4.94% | −5.95% | 12.2° |
| TOI-6257 bright, November 2014 | 0.46% | 0.50% | 12.2° |
| TOI-6257 faint, September 2015 | 1.30% | 2.05% | 17.2° |
| TOI-1438 faint, 11 minutes before center | 19.29% | 11.89% | 27.6° |
| TOI-1438 faint, 7 minutes after center | 6.18% | 2.04% | 31.0° |

November remains the brightest neighbor measurement and the faintest primary measurement among each set of eleven. The TOI-6257 positions project to about 4.77 arcsec across scan and 3.26 arcsec along scan that day. The September separation across scan is just 0.71 arcsec. These geometric offsets cannot quantify contaminating light.

## Comparison stars selected independently of visit flux

For five [target visits](dr4geometry.csv) select 18 [comparison stars per event](dr4controls.csv), 72 distinct sources, from [the DR4 field query](dr4field.csv). Minimize the sum of squared differences scaled by 0.035° across scan, 0.095° along scan for faint stars or 0.70° for bright stars, and 0.54 magnitude in G. Require a catalog magnitude within 0.51 or 0.78 respectively. These choices test for shared instrumental excursions. Field stars do not necessarily have a close neighbor. Similar projected coordinates do not guarantee a matching visit.

[Angle comparisons for five, ten and twenty visits](dr4rotate.csv)

    python dr4angle.py
    python dr4rotate.py

To repeat the initial archive query use dr4field.py. Data from ESA/Gaia/DPAC.
