# How long is the Cork rise?

An independent implementation found one feature matching [Wonder R23's published 5 m measurements](https://github.com/byrohan/wonder/blob/d625f7942d109d8ea17b997fb665392aa1abc3d6/discover-a-lost-shipwreck/CORK.md) across four sheets and 40,063,035 valid cells. The outline is stable across six estimates of the surrounding seabed. It varies sharply with the height used to trace it. **The 88 m dimension describes a low contour. Treating it as a hull length could misdirect a search of loss records.**

| Height above fitted seabed | Length across fits (m) | Width across fits (m) | Connected cells | R23 raw-line length × width (m) |
|---|---:|---:|---:|---:|
| 1 m | 87.25–89.30 | 30.31–30.38 | 57–60 | 88.0 × 31.2 |
| 1.5 m | 76.31–76.32 | 26.84–26.85 | 41–42 | 84.9 × 30.8 |
| 2 m | 40.79 | 20.73 | 22 | 44.8 × 24.1 |
| 3 m | 23.03–27.35 | 14.64–16.18 | 8–10 | 27.1 × 17.9 |

The final column comes from R23. The other columns use the 5 m public mosaic. The largest difference in length is about 8.6 m at the 1.5 m cut. Grid spacing, preprocessing and sampling differ. The decimals show computational repeatability only. These ranges are sensitivity checks, not confidence intervals.

## Reproduce

Tested with CPython 3.14.5 on macOS arm64. Run from this folder. The script downloads about 125 MB once, verifies SHA-256 and reads TIFFs one at a time in memory. Keep the cache private. The report omits coordinates and line identifiers. Do not use for navigation.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --no-cache-dir -r requirements.txt
.venv/bin/python audit.py
```

Compare the console summary and regenerated [audit.json](audit.json) with the committed version. Expect four sheets, 40,063,035 valid cells, one match and 24 measurements. Small floating point differences can occur across platforms.

## What was tested

1. I read the prior search and wrote a separate NumPy/SciPy implementation. I used the published attributes as a lookup key. This is a targeted replication and deliberately conditions on the coarse dimensions, depth and peak. It cannot measure the rarity of the feature or independently validate its original ranking.
2. On each 5 m raster, retain elevations between −500 and −0.2 m. Subtract a normalized 9 × 9 box mean. Label eight-connected cells exceeding 0.32 m, requiring over 72% local coverage and at least 78% in a 3 × 3 window. For patches with 10–120 cells, match peak 3.33 ± 0.01 m and median depth 53.3 ± 0.1 m. Minimize rectangle area over cell-pair directions and add one pixel per span. Require both dimensions within 0.15 m of 88.8 × 28.7 m. Observed 88.800 × 28.717 m, peak 3.330 m, depth 53.305 m.
3. Starting again with the original elevations and the nearest pixel to that rectangle's center, fit a plane to each of three rings (60–100, 90–150 and 120–200 m). Compare least squares to four fits with residual clipping at three scaled median absolute deviations. Trace the largest eight-connected patch within 70 m at each height. Measure its spans along principal axes plus one cell. None reached the boundary buffer. The same 22-cell count and spans recur at 2 m in all six fits.

## Limits and next evidence

This checks the shape with another data product from the same survey. It leaves sonar-head agreement, backscatter ranking, inventory distances, geological origin and identity unverified. The backscatter download was incomplete. There is no independent crossing in this analysis. No new wreck is claimed.

The [CV13_02 cruise report](https://gsi.geodata.gov.ie/downloads/Marine/SurveyReports/CV/CV13_02_Report.pdf), §3.3.4 and table 13, records magnetic data on 180 survey lines and deployment gaps. Check coverage and towfish positioning before testing for a magnetic anomaly. Absence of coverage would say nothing about the target. A separate crossing or side-scan image would be more diagnostic.

Source data courtesy of Geological Survey Ireland and the Marine Institute, [INFOMAR](https://www.infomar.ie/data), [2013 Cork bathymetry](https://gsi.geodata.gov.ie/downloads/Marine/Data/Downloads/2013/CV13_02/BY_CV13_02_Cork_5m_U29N_LAT_TIFF_Inshore_Ireland.zip). Source archive SHA-256 is pinned in `audit.py`. All measurements here are derived. No source rasters are redistributed.
