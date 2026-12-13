# Can turning toward a neighbor generalize from pairs to a school?

A separate exploratory test uses a **different target**. Predict the sine of the next signed turn at one-second steps. Use paired-release flights from the first pigeon site to estimate coefficients and the second site for a transfer check. Pigeons can occur at both sites. Apply the same coefficients to the nearest visible tracked neighbor of each fish in the first tetra recording. The fish form one group. Repeat at two-second steps, and additionally 0.2 and 0.5 seconds for fish.

For a focal animal with last displacement u and a neighbor with displacement v, write r and R for neighbor positions relative to the focal animal one step ago and now. A regularized angular change of their line of sight is

    L = 2 cross(r, R) / (|r|² + |R|² + |u|² + |v|²).

This is dimensionless, signed and bounded by one. If separation greatly exceeds step size and changes little, L approximates the sine of the angle swept by the line of sight. At close range this shrinks uncertain bearings. Its numerator is also twice cross(r, v−u) by geometry. The hypothesis concerns the **next** turn response to L. The formula for the observed signal itself is an identity.

Fit nested models with equal weight per pair, flights within pair and directions within flight. Use least squares with a small ridge of 0.0001. Compare (i) zero, (ii) local turn history, (iii) local motion plus attraction and alignment and their interaction with the neighbor's forward position, and (iv) adding L with and without that forward interaction. Test a speed-weighted alignment alternative and an unregularized bearing-change control too. Clip predictions at ±1. Use no input from the future. Use current nearest neighbors with valid displacements, and require a positive separation within six times the mean of the animals' current step lengths. Report how results change without this distance screen. The previous studies of [pigeon interactions](https://pubmed.ncbi.nlm.nih.gov/24068173/), [fish interactions](https://pmc.ncbi.nlm.nih.gov/articles/PMC3219116/) and [tetra habituation](https://doi.org/10.1038/s42003-026-10861-1) already establish strong precedents. A positive transfer would be a lead to investigate.

## Result

We matched reciprocal tracker filenames and release numbers. Files with ambiguous or unmatched identifiers were excluded. At one second, 79 flights from seven pigeon pairs trained the social rules. The second site supplied 118 flights from ten pairs. Initial paired samples required current and previous partner positions and three valid focal steps. We excluded zero focal outcomes for this signed-turn target. Use of a later partner position is unnecessary. All columns in the following table are mean squared errors except the last two, which are absolute reductions relative to the social model in that row.

| Near pairs, one second | Cases | Zero | Local | Attraction + alignment | Further gain from L | Further gain from relative speed |
|---|---:|---:|---:|---:|---:|---:|
| Site 1 training | 59,747 | 0.05211 | 0.04130 | 0.04085 | +0.000005 | +0.000139 |
| Site 2 | 109,193 | 0.06193 | 0.05196 | 0.05125 | +0.000027 | +0.000009 |
| Tetra recording A | 113,225 | 0.36310 | 0.34947 | 0.34485 | +0.000018 | +0.001492 |

**Little evidence for the proposed sweep rule.** Adding its interaction with forward position slightly worsened the one-second tetra estimates. The unregularized control often did better. Removing the distance screen changed the fitted pigeon coefficients and the tetra social forecast then lost to zero at one second. The speed-dependent alignment control was more promising at shorter intervals in fish, but its one-second improvement was tiny in the other pigeon site. The two-second result in the fish was negative relative to the basic social model.

The local model uses the last two turn sines plus the latest sine multiplied by its cosine and by the symmetric speed change between the last two steps. The additional speed term above instead uses the neighbor's most recent speed relative to the focal speed, multiplied by the alignment sine. The neighbor in fish is the nearest one with a nonzero valid displacement at that step. Pigeon steps at two seconds use all start phases, fish are subsampled from frame zero. Dependence within a pair and common routes or tank boundaries can account for apparent interaction.

[Specification](https://github.com/Krishiv-Thakuria/wonder/commit/1f5b52e) · [Coefficients](results/social_coefficients.json) · [All scores](results/social_stats.csv) · [Pigeon source](MIXTURE.md) · [Fish source](ARENA.md)

```sh
python fine_fetch.py pigeons pigeon_notes
python arena_fetch.py shoal
python social.py
```
