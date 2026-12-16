# Which stars produced these apparent white dwarf eclipses?

Four broad periodic changes in the [20-second survey](EMBERMEDIUM.md) point away from the white dwarf positions. In three cases the light falls twice in a cycle and both losses occur in the same offset direction. The fourth looks like a single wave. I would reject these as transiting planet candidates at the nominated white dwarfs.

![Difference images and phase curves from two-minute TESS pixels](emberwhere.png)

The images show telescope measurements. Each pixel is the median difference between a bright reference and the first trough over many cycles. The aperture sums below are normalized to their 95th percentiles. The horizontal axis uses the [selected 20-second periods](emberwhereinput.csv) with phase zero at the predicted dip. The plus marks indicate possible sources. They do not identify which individual star is responsible in an unresolved blend.

| Target TIC | Period in days | Cycles measured | First loss from target, pixels | Second loss from target, pixels | Brighter neighbor marked |
|---|---:|---:|---:|---:|---:|
| 52104043 | 0.200107 | 97 | 1.67 | — | 52104042 |
| 61965938 | 0.284060 | 69 | 0.90 | 0.89 | 61965932 |
| 389926045 | 0.650804 | 36 and 37 | 0.95 | 0.96 | 389926062 |
| 194436160 | 0.300131 | 75 | 1.57 | 1.57 | 194436153 |

For each trough, compare the median flux within 0.055 cycles with the average of medians one quarter of a cycle before and after. For the single wave, use half a cycle on each side. Compute the signed light centroid from the difference image within 2.6 pixels of the target. Repeat at 1.9 and 3.3 pixels. Only the target coordinates and the time series set these measurements. I matched nearby stars afterward using [TIC catalog](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) positions advanced with proper motions when available.

The offsets from TIC 52104043 range from 0.87 to 1.98 pixels. The wide estimate lies 0.06 pixel from TIC 52104042. At intermediate radius another star, TIC 875757772, is closer. The field is WD 1009−184 and a [previous study, figure 1](https://academic.oup.com/mnras/article/528/4/6056/7595799), also identified a likely neighboring source of variability. In the other fields the first and second positions agree better than the different radii agree. The radius effect is large compared with the cycle bootstrap scatter. The scatter columns omit calibration errors and incomplete sampling of the pixel response. Catalog queries returned at most 300 stars each, and the position tables retain only entries at T magnitude 17.8 or brighter.

[Pixel values](emberwherepix.csv) · [Phase curves](emberwherecurve.csv) · [Stars](emberwherestars.csv) · [Centroids including file checksums](emberwherefit.csv)

Run [emberwhere.py](emberwhere.py) and [emberwhereplot.py](emberwhereplot.py) with the input table in the working directory and the scripts on the Python path. The plot alone needs the pixel, curve and star tables. The two-minute and 20-second products come from the same TESS sectors.
