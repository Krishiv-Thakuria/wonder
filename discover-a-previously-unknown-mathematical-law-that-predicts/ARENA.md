# Does the rule transfer to a completely different tracking system?

The earlier evidence is mainly GPS. A trajectory extracted from video can have very different digitization error, smoothing, boundaries and degrees of motion persistence. Apply the two primary comparisons without fitting new population coefficients. Evaluate the first recording (A) of 16 black neon tetras at one-second sampling. Also try 0.2, 0.5, 2, 4 and 8 seconds as a resolution check. Recording A was chosen alphabetically to limit downloads and reserve the other recordings. Use the [release](https://doi.org/10.5281/zenodo.17141691) conversion of 50 frames per second. Treat this as a **single school**, even though individual trajectories are available.

The five groups of gliding diatoms from a [separate microscopy study](https://doi.org/10.5281/zenodo.14751417) are an outgroup. Diatoms are single-celled algae, outside the animal kingdom. Evaluate at the native interval and every 2, 4, 8 and 16 observations. Omit orientation and behavioral labels. Consider results in the context of [the accompanying study](https://pubmed.ncbi.nlm.nih.gov/40100624/). High persistence or non-animal gliding might suffice to break transfer. The choice of these tests was made after looking at the archive descriptions and the header and two example rows of one cell file. No prediction errors were used.

Use the original calibration, eligibility and temporal tolerance, restarting calibration after subsampling. Report the no-direction, correlated-walk, two-state, local, field, strong and extended error on identical cases. Map centered planar coordinates to a tiny equatorial patch with the same arbitrary linear scale along both axes. All direction features and relative lengths are invariant to the common scale in a plane. This avoids changing the established geographical implementation for these data. There are no absolute length screens or daily terms. Report means across tracks within each source, with no significance claim from repeated frames.

## What happened

At the one-second interval, adding the original eight bearings helped all 16 tetras compared with both local and strong models. Its advantage over the strong comparator was small. Simply changing the sampling interval reversed the result.

| Seconds | Cases | Mean prefix turn cosine | Field over local | Stack over strong |
|---:|---:|---:|---:|---:|
| 0.2 | 383,200 | +0.941 | +0.00050 | −0.00054 |
| 0.5 | 153,248 | +0.824 | +0.00237 | −0.00201 |
| 1 | 76,592 | +0.603 | +0.02278 | +0.00088 |
| 2 | 38,272 | +0.124 | +0.15309 | +0.03515 |
| 4 | 19,104 | −0.642 | −0.02309 | −0.05251 |
| 8 | 9,536 | −0.190 | +0.15521 | +0.00354 |

When the sampled tracks already have strongly negative persistence, the gate (1−m)² can overweight historical directions. Circling in a bounded space could explain the strong sampling dependence. Dense video of one group yields no independent species-level test.

For **2,402 gliding-cell trajectories** contributing 600,095 cases at their native interval, the corresponding mean improvements across the five groups were just 0.00040 and 0.00063. Each comparison improved for three of five groups. At four times the interval the estimates rose to 0.00718 and 0.00329. Only 1,136 trajectories remained. At factors eight and sixteen none had the required 90 sampled positions. These organisms provide an outgroup comparison only.

We used [Puy et al., black neon tetras](https://doi.org/10.5281/zenodo.17141691) and [Bondoc-Naumovitz et al., diatoms](https://doi.org/10.5281/zenodo.14751417), both CC BY 4.0. We subsampled, removed invalid positions, translated coordinates relative to the first point and calculated aggregate directional losses. The coordinates are not distributed here. The [design](https://github.com/Krishiv-Thakuria/wonder/commit/1f5b52e) was fixed before scoring.

[All tetra estimates](results/optical_fish_stats.csv) · [All diatom estimates](results/optical_cells_stats.csv)

```sh
python arena_fetch.py
python arena.py
```
