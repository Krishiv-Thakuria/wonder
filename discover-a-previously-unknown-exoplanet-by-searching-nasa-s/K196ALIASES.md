# The missing transits at Kepler-196

A shorter orbit could place this object farther from the [known inner planet](K196GRAVITY.md). But it would also predict extra dips between the [22.916-day events](DAYPAIRS.md). Those dips are missing. At the halfway points I measure just 11 ± 16 ppm in corrected photometry. At the original times I measure 88 ± 17 ppm. This weakens the simple half-period explanation. It does not resolve the dynamical concern about the longer period.

| Divide 22.916 d by | Windows | Dips in both | Corrected loss, ppm | Raw loss, ppm |
|---|---:|---:|---:|---:|
| 1, original dates | 40 | 33 | 88 ± 17 | 84 ± 15 |
| 2 | 40 | 21 | 11 ± 16 | 11 ± 15 |
| 3 | 86 | 40 | 0 ± 10 | 0 ± 10 |
| 4 | 119 | 50 | −3 ± 9 | −7 ± 9 |
| 5 | 161 | 71 | 2 ± 7 | 8 ± 9 |
| 6 | 201 | 99 | 8 ± 7 | 8 ± 7 |

Rows 2–6 use only the additional predicted windows. Each test uses the same reference epoch, masks around known transits and exposure-integrated box fit. I required at least 55% coverage, with at least three unmasked measurements on each side. The table uses a linear baseline and the original width. Errors estimate scatter of the weighted means across windows, assuming independence. The two reductions share photons and several rows share windows. The original dates were selected by a search. This is a diagnostic, not a new significance estimate.

Combining both reductions, widths of 65%, 100% and 130% and linear or quadratic baselines, the mean loss ranges from 74 to 97 ppm on the original dates. None of the averages for the additional dates exceeds 16 ppm. This test assumes a simple repeating transit. It would miss large timing variations or intermittent transits.

[Window measurements](k196extra.csv) · [All summaries](k196alias.csv)

Run `python k196aliases.py` to reproduce the table, or `python k196aliases.py --full` to regenerate the measurements after retrieving the second [Kepler group](QUARTERS.md).
