# Can a star's motion predict what a second telescope measures?

The [California Legacy Survey](https://authors.library.caltech.edu/records/xchq8-ac416) observed stars from Keck and the Automated Planet Finder (APF). I used post-upgrade Keck/HIRES spectra to predict the radial component of the star's motion for **77 stars**. The [308 predictions](legpred.csv) were frozen before examining the selected APF velocities. This experiment tests an independent instrument. Both instruments are in one public release and its published companion catalog can draw on both.

## Sample and known planets

The [published data](https://doi.org/10.3847/1538-4365/abe23c) are Tables 2 and 6 of Rosenthal et al. (2021). The [authors' catalog](https://github.com/leerosenthalj/CLSI/blob/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables/planet_list.csv) supplies [121 previously reported periods](legprior.csv), including nonplanetary signals. Files are pinned by SHA-256 in [the parser](legdata.py). The full table contains both instruments. The selection reads APF identifiers, observation times and formal uncertainties only. The example at the top of the table is from the earlier Keck configuration.

I grouped exposures by the nearest integer BJD, required individual formal errors between zero and 20 m/s, and combined velocities and times by inverse variance. Each [selected star](legstars.csv) has at least 60 usable nights in post-upgrade HIRES and 35 in APF after removing the same and adjacent nights. Across these stars I used 21,339 Keck exposures on 9,605 nights, reserved 11,435 APF nights and excluded 781 overlapping or adjacent APF nights.

[The search](legorbit.py) fits a circular velocity wave with time in BJD minus 2455000. A quadratic trend, known frequencies, a second harmonic for selected companion classes above ten days and a calcium activity term are nuisance variables. Periods longer than three data spans are handled by the trend. I add a 1.5 m/s floor in quadrature and downweight outliers in three iterations before the period search. Each trial projects both quadratures away from the nuisance model. Search 1.45–80 days at eight samples per inverse observing span and refine near local maxima. Suppress listed frequencies and their half, double and triple frequencies within the larger of 0.2% or one inverse span. Retain four peaks per star separated by at least two inverse spans and 0.2% in frequency.

To check recovery, remove the short-period K entries from both the nuisance fit and veto list and repeat on their 20 stars. [These controls](legctrlpred.csv) rank a known period within 0.2% first on 18 stars, second on one and outside the four predictions on one. The ordinary 308 have no such matches. Later discoveries, stellar activity, aliases and eccentric orbits remain important alternatives.

## Locked APF comparison

Keep the Keck amplitude, period and phase. Estimate separate nuisance coefficients with the APF dates, using a 2 m/s floor and no calcium column. Project the fixed predictions away from these same nuisance variables. For each 28-day block sum the products of weighted velocity residuals and predicted motion. The score is the sum of block contributions divided by their Euclidean norm.

Use 65,536 random sets of signs for the block sums, shared across stars at matching dates. For each draw take the largest score across all 308 predictions. Require a plus-one corrected upper-tail fraction at most 0.05 against those maxima, positive contribution in both chronological halves and after dropping the strongest block, a positive reduction in squared error at the original amplitude and a fitted amplitude factor from one third to three. Repeat separately for all 80 control predictions. Random signs do not model long-lived stellar signals, so passing would justify closer inspection only. A velocity signal alone cannot meet Wonder's requested transit evidence.

SHA-256 of legpred.csv

    58f505e03ec8935ce718ac0159d81c90a20f952475f9b532eb014ca426ae4a81

## Reproduction

Run `python legtest.py` from this folder for the offline check of the fixed waves against the released nightly Keck measurements. To repeat from the journal tables use a clean working directory and point SRC at this folder. Re-optimization can give tiny platform-dependent differences. Retain the published predictions for the locked comparison.

    python "$SRC/legdata.py"
    python "$SRC/legorbit.py"
    python "$SRC/legorbit.py" --controls
