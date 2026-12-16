# Kepler forecasts before opening comparison data

The original [short-period](DAWN.md), [longer-period](RAY.md) and [slope-sensitive](CURVE.md) searches all predict up to four dips and four brightenings per star. The raw and corrected light curves share the same observations. The comparison data are different observing quarters. All forecasts are preserved. The counts below apply only the training thresholds, before any test or rejection of artifacts. The same physical signal can show up in multiple lists.

An [independent audit script](dawnreview.py) checks the membership of each split, uniqueness of file hashes, forecast coverage and the links to the [catalog comparison](RAYCAT.md). After testing it independently reconstructs the scores, quarter coverage, threshold cuts and three-search correction from contributions and null counts. It does not rerun the random rotations. For a full rerun see [the command sequence](CURVE.md).

## Group 1

All 64 fields qualify. There are 2,248,960 training timestamps in 687 files. The 359 comparison files have not been opened at the time of this forecast.

| Search | Dip predictions meeting training cuts | Brightenings meeting training cuts |
|---|---:|---:|
| [Short periods](dawn01_pred.csv) | 42 | 53 |
| [Longer periods](ray01_pred.csv) | 123 | 184 |
| [Longer with local cubic](curve01_pred.csv) | 66 | 144 |

[Fields](dawn01_fields.csv) · [File split](dawn01_index.csv) · [Training hashes](dawn01_train.csv) · [All 1,536 catalog comparisons](ray01_cross.csv)

None has a direct period match within 0.1% among the checked records. Some are already known to be [sensitive to gaps](CURVE.md) or near [ratios with known periods](RAYCAT.md). The large number of brightenings reinforces the need for out-of-sample testing.

    python dawnreview.py 1
