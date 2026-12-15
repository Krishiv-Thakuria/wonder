# Searching for planets that orbit in hours or days

**All eleven known short-period planets ranked first when their own catalog timings were withheld.** I also checked their predictions on observations excluded from period selection. The test uses Kepler observations previously assembled for two different experiments on [transit timing](BEATS.md) and [orbital gaps](CHAINS.md). It is a retrospective software test. No new planet is claimed.

A short transit leaves a distinctive pattern of frequencies. Many of those frequencies can be weak on their own. Combining them at the right phase should add the losses of light together, even for a transit shorter than the 29.42-minute sampling interval.

## Test on known planets

The [catalog snapshot](sunmasks.csv) comes from the [Lissauer et al. table](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt). Take the named planets with positive periods between 0.22 and 2.4 days in 127 fields. This gives 11 controls in 159 quarter files. For each one, mask the other reported events. Give the search the stellar density and the remaining light curve. Keep the control planet's period, epoch, duration and depth out of the search. Take every fourth available quarter in time order starting with the second for a separate test.

* Estimate the slowly varying background in each quarter using iterative Gaussian smoothing over the unmasked measurements. Combine the standardized corrected and raw residuals with weights of 80% and 20%. Limit the influence of a single extreme observation.
* Spread the irregularly timed data onto a grid with cubic interpolation weights. Use a Fourier transform to evaluate 225,404 trial frequencies. Ignore the fundamental and second harmonic. Use harmonics three through 31 up to 46 cycles per day, capping each complex amplitude so one powerful sine wave has less leverage. Weight each by the product of the Fourier responses of an estimated transit width and a long exposure. Evaluate 64 transit phases.
* At each winning period I repeated the Fourier sum directly at the actual observation times. The largest difference in score was 0.071. The scores rank signals and are not Gaussian significances.
* On the excluded quarters compare each predicted transit with two equal-width intervals alongside it. Average a box model over the exposure. Use the weaker of two brightness series, limited by the weakest result after leaving out one quarter plus 1.6. Check the fast computation with a direct time-domain calculation on the same 2,048-bin phase grid. Keep the predicted period, phase and duration unchanged.

The [results](suncheck.csv) include all eleven first-place predictions. At the midpoint of each reserved quarter the largest discrepancy from the catalog time was 31 minutes. All eleven test scores exceeded five, including Kepler-312 b with a catalog depth of 78.7 ppm. A fixed width can substantially underestimate depth. For example, the 23-minute crossing of Kepler-32 f is shorter than one exposure and returned a much smaller depth than catalogued.

[Quarter measurements](sunquarters.csv) · [Timing sample](beatfiles_train.csv) · [Timing comparison dates](beatfiles_test.csv) · [Gap sample](chainfiles_train.csv) · [Gap comparison dates](chainfiles_test.csv)

Run in a clean working copy. The first command retrieves the original public Kepler files and checks their hashes. The full control run needs 159 products.

    python sunrise.py --fetch
    python suncheck.py

## Additional search

For a separate analysis I masked all listed positive-period signals on the 123 fields with at least eight available quarters. This uses 1,513 search products and sets aside 511 for the new comparison. The older studies have used these observations for other purposes. I will publish the recent method's predictions before evaluating them on the 511 comparison files.

    python sunrise.py --fetch --all
    python sunpredict.py
