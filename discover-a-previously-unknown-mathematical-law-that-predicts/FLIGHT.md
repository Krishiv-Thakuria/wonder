# A separate test at the scale of seconds

Does a bird's ground speed help predict how its next turn continues? The [Keskin et al. data](https://doi.org/10.5281/zenodo.12607008) cover thermal soaring. Their [study](https://pubmed.ncbi.nlm.nih.gov/40144634/) concerns flight strategies. Our outcome is the sine of a signed turn between adjacent displacements at approximately four-second intervals. This measures lateral turning, with zero for both straight flight and a complete reversal. It is different from the hourly heading-vector target.

## Candidate selected on eagles

Development used only the three Aquila files. One had no usable continuous runs under the flag filter, leaving 433,866 rows from three identifiers spanning two species. This is a very small development set at the biological level. From the two-species screen in flight.py, a speed interaction helped one-step prediction. A rounded version gave similar development error.

    predicted sine of next turn = a v / (v + 8 m/s)

Here a is the most recent signed turn sine, v the latest ground speed in meters per second. At 8 m/s this gives half continuation. The reference speed was selected to simplify a fitted curve. Its units matter. This is neither a universal constant nor an aerodynamic deduction.

Use all qualifying non-Aquila species in the same public release for the primary transfer check. Compare against no turn, a repeated turn, a half turn and the fitted linear regression on the previous three turn sines a,b,c. As a secondary test forecast a later turn using entirely separate positions, starting one full interval after issue, with the development fit 0.0833 a + 0.3986 m |m| where m = (a+b+c)/3. Compare it to a separate three-term linear autoregression trained for that delay. Use the signed-sine squared errors per identifier, then average within file and across files for each species. Also test the same equations at two and eight seconds and on the previously used pigeon flights. These are sensitivity checks.

Use recorded metric coordinates without moving-average columns. Drop flags marked for discarding or imputation where present. Split at individual and period, backwards or repeated time and gaps over 20 seconds. Take nearest samples within 26% of target and require each interval to be within 30% of nominal. Use four previous steps and require three future steps to score the immediate and separated turns on identical cases. Nonzero recorded displacements and at least 100 cases per identifier are required. This conditions on future availability and motion. Dense overlapping samples are not independent. Some files may come from the same sources as the earlier GPS benchmark, so these are held-out files within a separate task, not necessarily new animals.

## What transferred

At four seconds the nine non-Aquila species contributed **4,347,685 overlapping cases from 96 file-specific identifiers**. These figures count identifiers within files, not guaranteed distinct birds. The species mean squared error was 0.27128 for the speed rule, 0.39205 for zero, 0.28893 for a half turn, 0.38167 for the last turn and 0.27810 for the three-turn autoregression. The speed rule beat the half-turn reference in all nine species but beat the fitted autoregression in just six. The latter comparison has sign p = 0.508. The interval for the mean improvement includes zero.

| Seconds | Immediate gain vs zero | Immediate gain vs autoregression [95% interval] | Separated gain vs zero | Separated gain vs autoregression [95% interval] |
|---:|---:|---:|---:|---:|
| 2 | +0.14176 | +0.00697 [0.00070, 0.01415] | +0.07064 | +0.00334 [0.00072, 0.00605] |
| 4 | +0.12077 | +0.00682 [−0.00039, 0.01483] | +0.05243 | +0.00429 [0.00259, 0.00596] |
| 8 | −0.05380 | −0.00088 [−0.01454, 0.01369] | −0.00607 | +0.00483 [0.00343, 0.00642] |

A separate nonlinear formula for a later turn beat the fitted autoregression for 8/9 species at four seconds, with nominal sign p = 0.039. These are descriptive comparisons using a 20,000-resample species bootstrap, without multiple-test corrections. Three species had just one qualifying identifier. Samples at different scales share observations, and the soaring species were selected for this type of movement.

**The eight-second failure matters.** Even the simple zero forecast beat both candidate rules on average then. At four seconds in 40 homing pigeons the immediate rule beat the three-lag regression (0.25983 vs 0.29148) but lost to zero (0.24987). At two seconds the pigeon result against zero was favorable. None of this identifies a fixed biological speed threshold.

The [development decision](https://github.com/Krishiv-Thakuria/wonder/commit/c770d2f) preceded the transfer test. We transformed the credited [Keskin et al. data](https://doi.org/10.5281/zenodo.12607008) (CC BY 4.0) to within-segment turns, then aggregated errors. See [pigeon attribution](MIXTURE.md). In the soaring files the supplied metric coordinates are used as provided. Their original preprocessing can affect these predictions. We ignore the explicit moving-average columns. In long sequences, disjoint 40,000-row blocks omit the few cases requiring a neighbor across each block boundary.

[All estimates](results/turn_summary.csv) · [Individual species](results/turn_by_species.csv) · [Transfer coefficients](results/turn_coefficients.json)

```sh
python fine_fetch.py pigeons soaring
python flight.py
python flight_test.py
```
