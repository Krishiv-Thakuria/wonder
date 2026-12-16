# Can correlated variability hide the missed crossing?

**The early miss remains.** In seven comparison visits in 2024, all 14 intervals favor the predicted dips when I allow the errors of nearby measurements to be correlated. Two intervals in sector 56 and two in sector 86 also favor them. But the same comparison in sector 26 disfavors both predicted intervals for all six models fitted without that visit.

![Scores comparing the two individual crossings in the raw TESS aperture light](cmnoise.png)

These are repeat analyses of TESS, using the [earlier eight-visit forward solution](CMRACE.md) for the top rows and the [six sector 26 omission fits](CMELLIPTIC.md) below. The figure compares different fits on purpose. The top orbit used sector 26 in training so I would not treat its own fit there as a forecast. The lower models use the other visits and test exactly the one they missed. The two-minute exposure times match the original comparison blocks. The predictions retain their fitted depths, shapes and times. No neighboring-orbit brightness correction was applied.

## What the errors do to the evidence

I estimated how much the raw aperture flux typically changes between measurements 2 to 420 minutes apart. This step used the same observing sector, excluding stellar eclipses and the entire interval within 0.72 days of the predicted conjunction. I fitted those squared changes with a mixture of independent noise and Matérn 3/2 covariances on scales of 4, 20, 90 and 360 minutes. See [the observed and fitted variations](cmnoisevariogram.csv). A model with these correlations can attribute some of a broad dip to stellar or instrumental drift.

I fit a separate local line in each block using generalized least squares, with and without a fixed positive model for light loss. Let I be the squared norm of the model after removal of the line and weighting by the inverse covariance. Let U be its corresponding inner product with the measured deficit. The improvement shown is 2U − I. The best scale factor for the model is U/I. A negative scale means the fitted change has the opposite sign.

| Sample | Gain with correlations | Scale factor |
|---|---:|---:|
| Seven later comparisons | +170.45 | 1.04 |
| Sector 56 | +29.20 | 1.10 |
| Sector 86 | +6.47 | 0.70 |
| Sector 26, six alternatives | −35.08 to −26.40 | −0.38 to −0.24 |

Treating points as independent instead increases the seven-visit gain to +472.17. The nominal uncertainty on the scale rises from 0.052 to 0.080 after accounting for the correlations. Neither number is a calibrated error on a planet radius.

## Test the noise model against other dates

I shifted each pair of predictions by whole stellar periods within its own sector, keeping dates with combined I between 90% and 115% of that of the original pair. Both blocks must retain at least 35 measurements. For sector 26 the observed pair ranked between 15th and 18th out of 18 dates by U/√I. Inserting each predicted profile at each of the 17 alternate dates increases U by I. **No injected date was as unfavorable as the actual observation** for any of the six models. These trials reuse the same 17 noise samples. A rare flare or a poorly modeled trajectory might still matter.

For the seven later visits the predicted pairs ranked first or second in every sector. I also counted every combination of the eligible paired dates, including the original dates. With correlations, 90,717 of 124,750,080 combinations reach the observed total improvement. Replacing points over five short-term scatter units from a 15-exposure median with that median reduces the count to 885. This large change reflects outliers in the comparison dates. For example, one alternative in sector 84 gains about 155 units despite a negative contribution in one of its two intervals. Even after the median check that alternative still has a positive total score.

This sensitivity is a warning against interpreting the fitted scores as a discovery significance. The date combinations share observations, some comparison dates have strong non-Gaussian fluctuations, and the tests follow earlier selection of this field and these windows. The repetition is interesting, but a single exact orbit has yet to explain all the visits.

[Individual intervals](cmnoiserows.csv) · [Visits and ranks](cmnoisevisits.csv) · [Seven-visit comparisons](cmnoisepooled.csv)

## Reproduce

Use the working files for [the earlier forward solution](CMRACE.md) and [photon-delay models](CMELLIPTIC.md). Run [cmnoise.py](cmnoise.py), [cmnoisetest.py](cmnoisetest.py) and [cmnoisefig.py](cmnoisefig.py). The figure only requires cmnoisevisits.csv. The analysis caches per-sector calculations in noiseblocks. The pooled file includes exact counts for the gain and 131,072 draws per treatment for the different U/√I statistic.
