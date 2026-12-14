# Testing period multiples against the public pipeline

The [L 98-59 case](L98.md) demonstrates how several high-ranked transit predictions can arise from a single eclipse clock. This retrospective screen asks which predictions overlap previously recorded threshold crossings on the same TIC identifier. A threshold crossing is a pipeline alert. It need not be a planet or a published candidate.

We parsed [134 files](sources109.txt) from the [MAST threshold-crossing bulk data](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html). The [ledger](ledger109.csv) contains checksums and row counts. Of 343,215 entries including repeated reports of individual signals, [2,476](triggers109.csv) are on one of our 84 earlier fields or the 60 newly selected fields. Every field has at least one record. The exercise uses pipeline metadata for vetting, never to revise the locked 60-field training predictions.

Compare each predicted period with i/j times each reported period on the same TIC. Allow coprime i up to 16 and j up to four. Over BTJD 1300 to 4080, require at least one sequence of every j-th predicted window to overlap the reported windows, following exactly i catalog cycles per step. Use half the sum of the two widths, capped at 15% of the reported period, as maximum center distance. Checking the first and last centers suffices because the timing difference varies linearly for fixed cycle assignment. Prefer the match accounting for the most dates, then the smallest worst relative offset. Short reported arcs, uncertain timing and missing objects limit completeness.

## Prior 84 fields

The [original 30-field](broadgrid.csv) and [54-field](grid54.csv) scans provide 1,008 dip and 1,008 brightening predictions. The [14 matches](aliases84.csv) are all dips. Eleven are consistent on every cycle and three on some cycles. The table counts distinct predictions. Multiple rows can refer to one underlying source.

| TIC | Matching pipeline period in days | Matches on every predicted cycle | Further partial matches |
|---|---:|---:|---:|
| 317597583 | 4.57378 | 4 | 1 |
| 364186197 | 2.3813 | 4 | 1 |
| 167303382 | 5.66994 | 2 | 0 |
| 278862750 | 7.2761 | 1 | 0 |
| 229455001 | 0.273935 | 0 | 1 |

The 23 reports on TIC 229650439 do not account for the [2.4618-day signal](TOI1438.md). The five reports on TIC 237204346 do not account for the [11.6677-day signal](TOI6257.md). This is a check of one public pipeline under a defined tolerance. Neither signal is established as new or planetary by this comparison.

## Development example

The [six L 98-59 dip predictions](aliases175.csv) all match on every cycle. In order of training strength they pick out multiples 5, 6, 9, 7, 8 and 10 of 1.04918 days. Their individual maximum timing errors are smaller than half the pipeline duration. That source led to this check and is therefore an illustration of the rule, with no independent estimate of performance.

## Reproduce

The first two commands run offline. To fetch all public files again run the last command first, retrying any failed transfers until the final output reports 134 tables. The live NASA archive can change.

    python identify109.py 84
    python identify109.py 175
    python triggers109.py
