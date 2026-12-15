# Testing stellar motion on a third set of nights

The [original experiment](LEGRESULT.md) found no significant additional signals at the second telescope. But **11 of 308** frozen Keck predictions [improved APF predictions](legshort.csv) at the unmodified amplitude and met all the consistency requirements. These include HD 74156, where the known eccentric orbit already explains the result. A new test can check whether any of the small apparent improvements repeat elsewhere.

## Choose observations without fitting velocities

I am using the [Data & Analysis Center for Exoplanets](https://dace.unige.ch/publications/) at the University of Geneva, a facility of the Swiss NCCR PlanetS. See the [spectroscopy field definitions](https://dace-query.readthedocs.io/en/latest/dace_query.spectroscopy.html). The data are public. Some targets may overlap older work and published orbital solutions. The **measurements** in this test have separate instruments and dates from both input series. The DACE requests are underway. I have checked the available instruments, dates and errors and tested synthetic signals, without scoring these velocities.

* Query all [77 stars](legstars.csv). Apply DACE quality and latest-reduction flags. Use standard pipeline cross-correlation velocities for HARPS, ESPRESSO and CORALIE families. Include published SOPHIE, ELODIE, UCLES, CARMENES, PFS, NEID and HPF measurements. Require 0 < formal error < 20 m/s. Deduplicate exposures to one second per instrument.
* Interpret reduced barycentric Julian date as BJD − 2,400,000. Remove nights at or within one integer day of **either** selected series, rounding to the nearest integer BJD. Average nightly by inverse variance, keeping channels separate by instrument version, mode and reference. Require six nights per channel and 30 distinct nights spanning at least a year and ten 28-day blocks per star.
* Fit one velocity offset per channel with a common quadratic trend and the [same catalog periods and harmonics](LEGACY.md) as in the APF test. Use a 2 m/s error floor added in quadrature and the same robust reweighting. Require ten residual degrees of freedom. Project the fixed Keck predictions through this exact nuisance fit.

## Decide before testing

Take the largest signed block score in each of 65,536 randomized calendars as in the APF test. Use one maximum over all eligible predictions and a second over eligible predictions on the list of 11. Give each screen a 0.025 upper-tail threshold with a plus-one correction. Require positive gain at unchanged amplitude, positive contributions in both chronological halves and after removing the best block, and fitted amplitude 1/3 to 3 times the forecast. Test control predictions separately at 0.05 over their full set. The screens can flag activity, aliases and eccentric harmonics too. These comparisons rely on the block sign approximation.

For the offline shortlist run

    python legshort.py

In a fresh working folder with SRC set to the absolute source directory run

    python "$SRC/legdace.py"
    python "$SRC/legvisit.py"
    python "$SRC/legvisitinject.py"

The last two programs use only observing times, metadata and errors. The synthetic test adds the fixed Keck signal and its negative in turn to arbitrary channel offsets and catalog trends. Recovery here checks the algebra in noiseless conditions. No measured velocity enters it. After freezing the forecasts and rules, run

    python "$SRC/legvisit.py" --measure
    python "$SRC/legcheck.py" --controls
    python "$SRC/legcheck.py"

The original [Keck predictions](legpred.csv), [controls](legctrlpred.csv) and [APF comparisons](legtest.csv) are unchanged.
