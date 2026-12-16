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
