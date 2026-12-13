# A second hypothesis with no trained cross-species coefficients

This follow-up is motivated by the order-insensitive control. It is exploratory for all previously analyzed sources. I am reserving a separate anonymized carnivore deposit, wild boar and homing pigeon data for the first evaluation of the new rule. Only source metadata and file schemas have been inspected. Some contributors and animals may overlap other archives, so this is a new file-level check, not guaranteed biological independence.

At each forecast origin form a probability distribution over old sites. Use all actual recordings from 2 to 256 nominal intervals back, with a small timing tolerance at the edges. A site at distance r has weight

    w(r) = 1 / (1 + sqrt(r / (4s)))

where s is the median displacement in the first third of the track. Let F be the weighted mean of the unit directions from now to those sites. F is zero without available sites. Repeated positions contribute a zero direction. This simple distance curve approximates the decrease of the previously fitted unordered spatial weights. Its exact shape is a choice, not a discovered exponent.

Consider an animal that either continues along its current direction u with probability p or takes a heading toward a draw from the site distribution. The conditional first moment would be p u + (1 − p) F. Taking a dot product with u for nonzero steps and averaging suggests a transparent calibration equation:

    p = clip to [0,1] of (m − q)/(1 − q)
    m = prefix mean cosine of the next turn
    q = prefix mean of dot(u,F)

Use the same regular two-step pairs for m and q, with the older-site history computed at each prefix position. Require nonzero u and at least 20 pairs. For p=1 use pure continuation. This moment equation is not a validation statistic. All scored turns occur later. The model describes conditional means, not literal choices between two discrete behaviors.

Compare this static mixture to a speed-dependent variant where the odds of continuing are multiplied by the ratio d/s of latest to typical step length. Also compute a uniform-site mixture, a pure correlated walk, the locked two-state HMM and the fitted seven-term field. Report losses for all variants. The new comparisons of interest are static vs correlated and speed-dependent vs static, and whether either catches the HMM. Use equal weight per track within source and report heterogeneity. For multiple flights per pigeon average flights within bird first. No significance claim across these few deposits.

Use the original timing rules where feasible. Pigeon files count as individual flights, with a separate calibration prefix per flight. For the large carnivore deposit process all usable sequences under the same rules. Geographic anonymization may affect distances or bearings. Do not attempt to recover any actual locations.
