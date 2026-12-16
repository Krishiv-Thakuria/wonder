# Do both dips arrive when the moving stars predict?

**Yes in the later comparison visits.** A single forward orbit fitted on eight earlier visits follows the changing times of the two dips. Two dips on their own fixed periods make worse predictions than simple local trends alone. The moving-star interpretation deserves further tests. It still [misses sector 26](CM26.md) and has no independent confirmation.

![Observed light compared with a forward orbit and two periodic dips on later dates](cmrace.png)

[Underlying ten-minute bins](cmracebins.csv) · [Chart code](cmraceplot.py)

The dots show measurements after a neighboring-cycle correction and subtraction of a robust line in each block, without subtracting a planet. The green and orange lines show model losses at the sampled times. The plot uses the narrower period range for the two regular dips. Bright flares and some unusually low points lie outside the plotting limits. The scores below use the full two-minute measurements.

## Which information entered the fits?

I used the [original search clock](CMDRA.md) to identify broad windows. All model parameters in this comparison come from sectors **16, 24, 25, 26, 52, 57, 58 and 59**. I left out the original nine comparison sectors, the separately [reserved sector 56](CMRESERVE.md) and the additional sector 86. There are seven visits with coverage of the proposed crossings in the nine comparison sectors. The individual depths, widths and centers are frozen for the excluded data. Every model can refit a separate line per continuous block.

This is retrospective. I knew the favored period, later measurements and which models had worked in previous analyses when designing the test. Only [the earlier forecast experiment](CMTEST.md) made the original comparison before retrieving those sectors.

## Competing explanations

* The forward and reverse models use [numerical orbits in the binary plane](CMQUIET.md). Each varies only the orbital phase, the period parameter and the radius, using three starting values. The forward solution gives 1.30–1.38 Earth radii across reductions, conditional on this interpretation.
* The two periodic dips each have an adjustable time, width from 16 to 300 minutes, and central loss up to 4,000 ppm. They share a period in one model and move on independent periods in another. Each profile has a rounded center with linear edges. I first allowed the periods to differ from 27.9332 days by up to nine minutes each. This restriction could prevent following a rapid shift.
* In a further check I increased the limit to **40 minutes per orbit** and expanded the permitted starting offsets to 1,000 minutes either side of conjunction. Each fit tries many seeds with different slopes. Wide fits include the earlier solutions among the seeds. Some new predictions move outside the original windows, so the main comparison below uses all suitable measurements within three days either side of each reference time. Both light curves cover the same exposures.

## How well did they extrapolate?

Numbers are the decrease in robust loss relative to a straight trend within segments separated by the deep stellar eclipses. Positive means improvement. I used 23,824 samples per reduction across the nine comparison sectors. The comparison includes sectors 77 and 80, which have no samples of the proposed forward transits. I made no adjustment to the fitted parameters for the wider evaluation. Scores are descriptive and are not measured in standard deviations.

| Model | Aperture, cycle correction | Corrected, cycle correction | Aperture, line | Corrected, line |
|---|---:|---:|---:|---:|
| Forward orbit | +282 | +278 | +233 | +236 |
| Reverse orbit | −12 | +12 | +28 | +56 |
| Common period | −269 | −300 | −161 | −100 |
| Separate periods | −217 | −236 | −317 | −227 |
| Common period, wider range | −515 | −484 | −209 | −44 |
| Separate periods, wider range | −550 | −490 | −143 | −104 |

The forward orbit improves predictions in all seven covered visits under each reduction. In the original windows it also improves sector 56 across all four reductions. Sector 86 favors it only with the neighboring-cycle correction. The same model fails sector 26 **even in the fitting data**. The clock comparisons cover only two families of alternatives and use local optimization. They cannot rule out coherent stellar variability, other changing light sources or systematic errors.

[Extended comparison by visit](cmracefull.csv) · [Fit code](cmrace.py) · [Extended comparison code](cmracefull.py)

| Light curve | Original fits | By visit | Wider fits | By visit |
|---|---|---|---|---|
| Aperture with cycle correction | [Fits](cmrace_sap6.csv) | [Gains](cmraceparts_sap6.csv) | [Fits](cmwide_sap6.csv) | [Gains](cmwideparts_sap6.csv) |
| Corrected with cycle correction | [Fits](cmrace_pdc6.csv) | [Gains](cmraceparts_pdc6.csv) | [Fits](cmwide_pdc6.csv) | [Gains](cmwideparts_pdc6.csv) |
| Aperture with line | [Fits](cmrace_sap0.csv) | [Gains](cmraceparts_sap0.csv) | [Fits](cmwide_sap0.csv) | [Gains](cmwideparts_sap0.csv) |
| Corrected with line | [Fits](cmrace_pdc0.csv) | [Gains](cmraceparts_pdc0.csv) | [Fits](cmwide_pdc0.csv) | [Gains](cmwideparts_pdc0.csv) |

For the two periodic dips, the columns x0 through x7 give two groups of four parameters in order of reference time offset in minutes, period offset in minutes, width in minutes and depth in ppm. For the trajectories, x0 through x6 are the [shape fit parameters](cmshape.py).

## Rerun

Follow the file retrieval and compilation steps in [the joint analysis](CMJOINT.md). Use the saved tables to redraw the comparison or refit in this order.

    for k in sap pdc
    do
        for w in 6 0
        do
            python cmrace.py "$k" "$w"
            python cmrace.py "$k" "$w" --wide
        done
    done
    python cmracefull.py
    python cmraceplot.py
