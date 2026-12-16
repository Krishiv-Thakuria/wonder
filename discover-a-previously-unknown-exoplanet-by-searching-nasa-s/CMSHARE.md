# Does one dip tell us when to expect the other?

Two predicted crossings by an object orbiting CM Draconis can occur hours apart. If the planet is ahead of or behind schedule, a measurement during one crossing might improve the prediction for the other. Moving the times of both dips by the same amount would neglect the stars' motion. I shift the planet along the trial trajectory while keeping the stellar orbit on its own clock.

I start with a [simple coplanar orbit](CMQUIET.md) fitted with the entire visit removed, using aperture photometry corrected by neighboring binary cycles. I test 121 offsets between −120 and +120 minutes, keeping size and speed fixed. For each interval, fit a line with and without the corresponding prediction, as in the earlier work. Use the first interval to weight offsets and test them on the second. Reverse the roles and add both predictive scores. There are 15 visits with two intervals. Sectors 24 and 25 have only one apiece.

For an offset d, weights are proportional to exp(−0.5 × (d / 30 minutes)²) times exp(G / 2), where G is the improvement in robust loss on the interval used to learn the offset. On the partner interval take twice the log of the weighted mean of exp(G_partner / 2), with weights normalized to one. Subtract the partner's fixed-time score. These are descriptive scores. The same observations play both roles and the two contributions are dependent.

In the real data the sum of improvements over the fixed predictions is **170.68**. Sectors 16 and 26 contribute roughly 67 and 75 respectively. One other visit, sector 86, contributes about 24. Stronger predictions in these visits could also be the result of imperfect orbit fits to noisy data.

## Comparison to be run

I will apply [the identical calculation](cmshare.py) to every one of the [256 previous insertion tests](CMHIDE.md). They use the same orbital trajectory for all visits before fitting and the actual noise from alternate dates. They repeat the orbit fitting with each sector omitted. Compare the total improvement as the primary statistic, and also report the sum excluding sector 26 and both early pairs. As a sensitivity check, replace the weighted prediction by the single best offset in the other interval. This is motivated by already known difficulties of the model, especially sector 26.

    python cmshare.py 0
    python cmshare.py 256

Use the same files and compiled library as [cmplayfit.py](cmplayfit.py) and the saved [omitted-visit solutions](cmplayparts.csv). The program regenerates each comparison date from the archived light curves and checks the zero-delay gain against the original integral to within 0.16 units.

## Result

**A timing adjustment inferred from one dip helps predict the other much more in the real observations than in these simulations.** Three visits account for nearly all the net improvement. This is evidence that the simplest trajectory plus the sampled noise misses something. It does not establish that the cause is physical transit timing variation.

| Summed change in predictive score | Observed | Median simulation | Highest simulation |
|---|---:|---:|---:|
| All 15 paired visits | +170.68 | −35.05 | +26.49 |
| Omit sector 26 | +95.37 | −33.77 | +15.29 |
| Omit sectors 16 and 26 | +28.61 | −31.80 | +16.70 |
| Use single best offsets in all 15 | +83.33 | −139.89 | −14.00 |
| Omit 16, 26 and 86, exploratory | +4.38 | −28.82 | +24.00 |

I [specified the first four comparisons](https://github.com/Krishiv-Thakuria/wonder/tree/e408579bffae8aa6382a35521674a6078d5f9ca9/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) after seeing the real results and before calculating the simulation scores. None of 256 simulated sequences reached the observed total in those comparisons. Ten reached it after excluding all three influential visits. The simulated sequences reuse a limited number of comparison dates. These counts cannot be read as independent probabilities or significance for a planet.

### What changes on each date?

| Sector | Best offset using first part | Best offset using second part | Fixed score | First predicted from second | Second predicted from first |
|---|---:|---:|---:|---:|---:|
| 16 | −66 min | −40 min | −41.6 | +10.7 | +14.5 |
| 26 | +36 min | +78 min | −37.5 | +21.7 | +16.2 |
| 86 | −18 min | −30 min | −0.5 | +18.3 | +5.4 |

Offsets apply to the planet along the path relative to an orbit fitted without that visit. They are not shifts in measured transit midpoints. The last two columns average over the weights from the opposite interval. The fixed score includes both intervals. A negative value means the model does worse than the local lines alone. The gain at sector 26 still relies on a delay that has no physical explanation in the fitted orbit.

[Sixteen combinations](cmsharetypes.csv) of light curve processing and trajectory all improve in each of these three visits. The total improvements range from 87 to 180. Leaving out the three visits gives changes from −24 to +26. In sector 26 the best delay from the second interval is always positive while the first interval can favor the edge of the grid in the other direction. Flare contamination, correlated stellar variability and uncertainties in stellar geometry could matter. The simulated reference above is for the main coplanar comparison only.

[All simulation scores](cmshare.csv) · [All 3,855 visit comparisons](cmsharevisits.csv) · [Sensitivity calculation](cmsharetypes.py)

    python cmsharetypes.py
