# A separate test at the scale of seconds

Does a bird's ground speed help predict how its next turn continues? The [Keskin et al. data](https://doi.org/10.5281/zenodo.12607008) cover thermal soaring. Their [study](https://pubmed.ncbi.nlm.nih.gov/40144634/) concerns flight strategies. Our outcome is the sine of a signed turn between adjacent displacements at approximately four-second intervals. This measures lateral turning, with zero for both straight flight and a complete reversal. It is different from the hourly heading-vector target.

## Candidate selected on eagles

Development used only the three Aquila files. One had no usable continuous runs under the flag filter, leaving 433,866 rows from three identifiers spanning two species. This is a very small development set at the biological level. From the two-species screen in flight.py, a speed interaction helped one-step prediction. A rounded version gave similar development error.

    predicted sine of next turn = a v / (v + 8 m/s)

Here a is the most recent signed turn sine, v the latest ground speed in meters per second. At 8 m/s this gives half continuation. The reference speed was selected to simplify a fitted curve. Its units matter. This is neither a universal constant nor an aerodynamic deduction.

Use all qualifying non-Aquila species in the same public release for the primary transfer check. Compare against no turn, a repeated turn, a half turn and the fitted linear regression on the previous three turn sines a,b,c. As a secondary test forecast a later turn using entirely separate positions, starting one full interval after issue, with the development fit 0.0833 a + 0.3986 m |m| where m = (a+b+c)/3. Compare it to a separate three-term linear autoregression trained for that delay. Use the signed-sine squared errors per identifier, then average within file and across files for each species. Also test the same equations at two and eight seconds and on the previously used pigeon flights. These are sensitivity checks.

Use recorded metric coordinates without moving-average columns. Drop flags marked for discarding or imputation where present. Split at individual and period, backwards or repeated time and gaps over 20 seconds. Take nearest samples within 26% of target and require each interval to be within 30% of nominal. Use four previous steps and require three future steps to score the immediate and separated turns on identical cases. Nonzero recorded displacements and at least 100 cases per identifier are required. This conditions on future availability and motion. Dense overlapping samples are not independent. Some files may come from the same sources as the earlier GPS benchmark, so these are held-out files within a separate task, not necessarily new animals.
