# Can an explicit one-day rule beat a flexible forecast?

The strong comparator sometimes fails to beat a zero vector a day ahead. A simpler predictor can shrink the average past direction toward zero. This is a follow-up on the existing sites, with one new deposit of dabbling ducks. Before scoring it, exclude mallards and Eurasian wigeon because those taxa are represented in MoveBench. The source shares a research group with MoveBench, so this is a taxon-level check. Use the original 0.8–1.2 hour and 24-hour separation criteria for the benchmark and carnivore groups. For the duck study allow nominal intervals from 0.8 to 2.2 hours because the capture protocol can also operate every two hours. Also report the original interval subset.

For the seven days before issue, collect the n nonzero past headings at the same time of day as the forecast target. Call their sum S. Exclude any pair outside the timing tolerance. An exchangeable model with unit headings, pairwise dot-product expectation ρ and the same correlation with the future target gives expected squared loss for prediction a S of

    1 − 2 a n ρ + a² n (1 + (n−1)ρ).

For positive ρ the minimizing prediction is S divided by n + κ, with κ = (1−ρ)/ρ. This is an elementary shrinkage identity under assumptions, not a new biological law. Its adequacy for real animals is testable.

Estimate one common ρ in development from the mean dot products between targets and matched headings, averaging within tracks, tables and clusters. Also estimate ρ from the prefix of each individual, using displacements with the same phase at lags one to seven days, constrained to [0,1]. Use a common-rate fallback for fewer than 20 observed pairs. Compare the two estimators to zero, the unshrunk mean direction vector and a shifted time control. Evaluate a third alternative in which the individual estimate receives 50 pairs of prior weight at the common rate. Compare to the earlier boosted estimates only on identical rows. No coefficient will be fitted to duck outcomes.

The prediction is zero when no earlier headings are available. These are observations at least one day before issue, predicting a step one day after issue. Missing pairs never borrow the next observation after issue. The shifted control uses the same rule at offsets ±6 hours averaged in loss. Separate the evidence for daily recurrence from performance due to persistent routes regardless of clock time.
