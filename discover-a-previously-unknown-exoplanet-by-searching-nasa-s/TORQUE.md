# Can gravity explain the widening transit of TOI-1438 c?

**It could explain part of it.** The known planets can tilt one another's orbits. With one crossing above the stellar center and the other below, both transits can lengthen at the same time. A hypothetical inner planet of one Earth mass would have a relatively weak direct influence on c. These data do not establish an additional planet.

## How unusual is the change?

I repeated the [duration fit](DURATION.md) on 999 copies of the corrected light curve of c. Each copy starts with a constant transit path and the fitted changes in transit time and amplitude. I added back the residuals with a random sign shared by every point within a sector. This preserves correlations within each sector. I refit both models including all fitted timing and amplitude terms. I compared their improvement in weighted squared residuals in either direction.

**Six of 999** [trials](chordnull2.csv) exceeded the actual improvement of 8.18. The median improvement was 0.67 and the 99th percentile was 7.49. Including the observation gives 7/1,000. Three artificial fits reached a bound and are included. Draw zero is the real observation.

This is a conditional check against a constant transit path. It assumes independent sectors and approximately symmetric noise about the fitted null. A systematic shared across the first year could easily break that assumption. It also ignores prior exploration of other targets, transit shapes and both planets. It does not measure how likely it is that another planet exists.

## What do the two transits imply together?

If b and c exchange angular momentum, a change in the tilt of one requires a corresponding change in the other. The transit shape alone does not tell us which side of the star each planet crosses. I tried both choices. I took the [published circular approximation](https://arxiv.org/html/2508.21533v1) and calculated the torque averaged over both orbital phases. This makes a simple prediction for how quickly each planet's path across the sky changes.

For each planet I [refit the light curve](torqueprofile.csv) on a grid of changes in projected impact parameter (−0.015 to +0.015 stellar radii per year, step 0.0005). I kept the transit time, period, initial impact parameter, amplitude and amplitude slope free. For each pair of physical slopes I interpolated both costs, excluding slopes outside the grid.

| Model of b and c | Improvement over two constant paths |
|---|---:|
| Independent slopes for the two transits | 8.58 |
| Same side, nominal masses | 1.07 |
| Opposite sides, nominal masses | 4.17 |
| Same side, b 20% heavier and c 20% lighter | 2.44 |
| Opposite sides, b 20% heavier and c 20% lighter | 5.75 |

The [opposite-side solutions](torquebest.csv) include a mutual inclination of about 6.3°. The data allow other geometries as well. At nominal masses the fitted rates of change of the two impact parameters are −0.00250 and −0.00270 per year. The two-planet constraint costs about 4.4 units versus independent slopes, falling to 2.8 with the alternate mass choice. Multiple orientations, mass uncertainty, the unknown eccentricities and the limited time baseline all matter here.

## Could the proposed inner orbit cause this by itself?

A [scan over orientations](torquemax.csv) gives an approximate maximum **direct** change of 26 seconds per year for c from an Earth mass at 2.462 days. The measured local slope of c alone is about 164 seconds per year, with substantial uncertainty. The same mass can have more influence on b, up to 91 seconds per year. I also tested a circular 7.6-year object with mass set to the reported minimum of 2.1 Jupiter masses. Its largest direct effect on c in this calculation is about 1.1 seconds per year. These are separate illustrative calculations. The outer mass and orbit could differ from the assumed ones.

### Calculation

Let x be the dot product of the two orbital normals, α the ratio of smaller to larger radius, and A the larger radius. For two circular rings, expand the dimensionless double average of A divided by their separation as a sum of α^l P_l(0)² P_l(x), where P_l denotes a Legendre polynomial. Differentiate with respect to x. Multiply by G times the perturber mass divided by A and the specific angular momentum of the affected orbit. Multiplying this frequency by the line-of-sight component of the cross product of the normals gives the time derivative of cos(i).

The code checks this series through degree 112 against direct two-angle integration and checks conservation of projected orbital angular momentum. It scans relative nodes in steps of 0.05° with the published absolute impact parameters. The comparison uses instantaneous rates, extrapolated linearly. It ignores short-period interactions, changes in eccentricity, stellar oblateness and changes of the torque over the data span. For context on the ambiguity of transit duration changes see [Shahaf et al.](https://academic.oup.com/mnras/article/505/1/1293/6274678).

### Reproduce

Run in the challenge directory with the packages listed in the README. The resampling takes several minutes.

```sh
python torque1438.py
python chordnull.py 2 999
```
