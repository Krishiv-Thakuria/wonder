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

## What did nearby stars do at the same time?

[The 72 field stars](dr4fieldfiles.csv) yielded [4,813 Gaia visits](dr4fieldflux.csv). I chose the closest in the same field of view within 150 seconds of the target using the onboard clock encoded in each transit identifier. Compare each with its own median outside this interval and divide the target flux ratio by the median comparison ratio. A rank of one means the target dropped more than every comparison. Positive values denote fading.

| Event | Matched | Rank including target | Original | Relative to field | Relative to same detector row |
|---|---:|---:|---:|---:|---:|
| TOI-6257 faint, November 2014 | 17 | 18 / 18 | −4.93% | −4.77% | −4.77% |
| TOI-6257 bright, November 2014 | 15 | 2 / 16 | 0.46% | 0.46% | 0.33% |
| TOI-6257 faint, September 2015 | 17 | 12 / 18 | 0.63% | −0.31% | −0.51% |
| TOI-1438 faint, 11 minutes before center | 15 | 1 / 16 | 12.29% | 13.39% | 13.39% |
| TOI-1438 faint, 7 minutes after center | 9 | 5 / 10 | 1.73% | 5.97% | 6.30% |

The faint TOI-6257 source brightened more than any of the comparison stars. I find no evidence of the whole field brightening to this extent. Light from its particular bright neighbor could still affect the reading. For the TOI-1438 neighbor, only the first central reading stands out. Even that drop is below the [red-light estimate](REDLIGHT.md).

For the November 2014 bright TOI-6257 star I also compared [individual detector measurements](dr4same.csv). One nearby star dipped 0.56%, more than the target. That star had a median drop of 0.62% outside detectors four and five and losses of 0.47% and 0.52% on them. On the target those numbers are 0.19%, 1.04% and 1.52%. None of the 15 comparisons has a drop over 1% on either detector. This leaves an unusual target-specific reading, much too deep to interpret as a direct measurement of a 215 ppm transit. The checks on a single visit share data and were chosen after noticing its rank.

[Matched stars](dr4neighbors.csv) · [All comparisons](dr4fieldtest.csv) · [Detector products](dr4samefiles.csv) · [Detector fluxes](dr4sameraw.csv)

    python dr4fieldtest.py
    python dr4same.py

For an archive rebuild first run dr4fieldload.py and then dr4fieldtest.py. Use dr4same.py --fetch before the final comparison. Data from ESA/Gaia/DPAC.
