# Follow-up timing for two unresolved TESS signals

These are conditional predictions for testing whether the dimming repeats. Neither signal identifies a confirmed planet. No observations have been scheduled.

| Field | Fitted period in days | Duration in hours | First predicted center in table (UTC) |
|---|---:|---:|---|
| [TOI-4298 field](146282666-times.csv) | 9.99499390 | 5.21 | 2026-12-23 07:51 |
| [HIP 82633](447536804-times.csv) | 8.02827077 | 3.01 | 2026-12-21 17:50 |

I fitted a constant period and shared trapezoid after subtracting local linear trends. The [TOI-4298](UPDATE.md) fit excludes the overlapping window and the revised longer events. The [HIP 82633](HIP.md) fit requires central coverage and uses the original six two-minute sectors. Those conditions leave 12 and 16 windows respectively. These separate model fits leave the previously recorded test predictions unchanged.

The tables include barycentric dynamical arrival time (BJD TDB) and an approximate UTC time at Earth's center using the Earth's barycentric position. The low and high columns are minute offsets to the 2.5th and 97.5th percentiles of midtimes from 500 bootstrap fits. Each fit resamples whole events separately in the early and recent data. Two further columns show changes in minutes under quadratic detrending and raw aperture photometry. Times assume the selected cycle count, constant period and target direction. The ranges omit orbital aliases, transit timing variations, baseline uncertainty and the transit duration itself. Actual observability depends on site and season.

```sh
python products.py lead.txt
python products.py hip.txt
python predict.py
```
