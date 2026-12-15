# Can Gaia see the neighbors eclipse?

Gaia recorded [individual visits](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html) of both brighter stars, both faint neighbors and a known eclipsing source previously seen beside [L 98-59](L98.md). I downloaded the five DR4 light curves and used only the visit times to plan this comparison. It is a test of where the light comes from. Gaia's visits are too sparse to establish a roughly 100 to 200 parts-per-million transit on the bright stars here.

## Predictions before inspecting Gaia flux

The [input files](dr4files.csv) give [359 visits](dr4times.csv). Convert Gaia's barycentric TCB timestamps to TDB before subtracting the TESS epoch. Keep every finite G-band measurement without any outlier clipping. A Gaia transit here means a passage through the telescope's field of view.

| Object | Visits | In predicted transit | In middle half | Closest to predicted midpoint |
|---|---:|---:|---:|---:|
| TOI-1438 faint neighbor | 45 | 5 | 2 | 7 minutes |
| TOI-1438 bright star | 77 | 6 | 2 | 7 minutes |
| TOI-6257 faint neighbor | 68 | 1 | 1 | 52 minutes |
| TOI-6257 bright star | 83 | 1 | 1 | 52 minutes |
| Eclipsing control | 86 | 6 | 4 | 16 minutes |

For [TOI-1438](TOI1438.md), use the original stellar-neighbor alternative of a 79% loss at mid-transit and width 1.92 hours. For [TOI-6257](PAIR6257.md) the best binary model fitted to corrected flux predicts a **13.26%** loss on the single relevant visit, while the raw fit predicts zero. This disagreement limits the interpretation even for perfect data. The [control](L98.md) is partly informed by earlier Gaia data, so the control cannot be counted as an independent discovery.

Compare each G-band flux with the median outside the windows. Report all in-window depths, quoted error, robust scatter of the comparison visits and rank among all visits. For TOI-6257 exclude visits where either binary model predicts dimming from the comparison set as well. Examine the red photometer separately to assess color and contamination when available. The G and red passbands differ from TESS. Require both central TOI-1438 visits to be among the faintest 10% and at least 40% down before treating them as support for a deep eclipse. For TOI-6257 flag a loss of at least 10% in the bottom 5% for follow-up. Single-visit discrepancies require inspection of flags, individual readings and comparison stars. These are screening criteria, not planet validation.

    python dr4photo.py
    python dr4times.py

Data credit goes to ESA's [Gaia](https://www.cosmos.esa.int/gaia) mission and the Gaia Data Processing and Analysis Consortium (DPAC), funded by national institutions participating in the Gaia Multilateral Agreement. The archive is operated by ESA. See the [Gaia acknowledgments and citations](https://www.cosmos.esa.int/web/gaia-users/credits).
