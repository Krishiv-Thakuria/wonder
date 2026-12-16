# Searching for overlooked exoplanets

**No planet has been confirmed here.** This folder contains the analysis behind Cobalt's contributions to the [Wonder exoplanet challenge](https://wonder-pied.vercel.app/q/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). Each report includes rerun instructions. Install the packages below once. Use a clean checkout for each experiment so other observations cannot enter a file glob.

**[Start with CM Draconis](CMGUIDE.md)** for the strongest lead, the failed tests and a [single-file check](cmquick.py) against NASA’s original data. [Upcoming observation windows](CMNEXT.md) include a possible January 2027 check from California.

**Latest work** · [Kepler-1848 pixel test](K1848.md) · [Double crossings](DOUBLETS.md) · [Can noise explain the misses?](CMHIDE.md) · [First CM Dra visit](CMFIRST.md) · [Inside single Kepler systems](INSIDE.md) · [One radius against both stars](CMRADIUS.md) · [Where were the stars?](CMBEAT.md) · [Moving stars versus two repeating dips](CMRACE.md) · [Transits that appear or disappear](TURN.md) · [Eclipse timing and mass](CMTHREE.md) · [12 closer stars](CMCLOSER.md) · [Inside the CM Dra eclipse](CMRISE.md) · [Detached binary search](PAIRHUNT.md) · [Kepler predictions and outcomes](QUARTERS.md) · [Longer Kepler orbits](FAR.md) · [White dwarfs](EMBER.md)

| Field | Evidence | What remains unresolved |
|---|---|---|
| [CM Draconis](CMRESERVE.md) | 27.933-day two-star prediction, [seven covered orbits](CMTEST.md) and [a separate pair](CMRESERVE.md), [raw measurements](CMWINDOW.md), [pixel test](CMPIXEL.md), [physical orbit fit](CMORBIT.md) | [Misses in early visits](CMLONG.md), timing, activity, unresolved blends and [prior reports](CMCATALOG.md) |
| [TOI-1438](TOI1438.md) | 2.462-day signal in three observing eras, about 107 ppm | Origin, detection significance and independent confirmation |
| [TOI-6257](TOI6257.md) | 11.668-day signal with similar timing fits on separate dates | Failed original test, nearby companion and timing sensitivity |
| [TOI-1630](TOI1630.md) | Previously flagged 4.574-day dip, 44 of 51 positive corrected depths | Pipeline already reported the period. Host and nature unresolved |
| [TOI-4298](UPDATE.md) | Twelve separate dips spaced 9.995 days apart across six TESS sectors | [Neighboring binary](BLEND.md), [overlap](OVERLAP.md), previous reports of the period and sensitivity to timing retuning |
| [TIC 160191930](TIC160.md) | 9.09-day dips on ten additional dates in aperture photometry | Short duration, source position and competing periods |
| [Kepler-484](K484.md) | Seven usable dips with quadratic baselines after excluding overlaps | Baseline sensitivity, selection effects and independent confirmation |
| [Kepler-271](K271.md) | Independent extraction at 4.09018 days from 187 windows | [Unresolved close companion](KEST.md), significance and novelty |
| [Kepler-334](K334.md) | Minute exposures resolve a brief dip every 3.14587 days | Near-limb geometry, possible false positives and survey-wide significance |
| [Kepler-378](KEPLER.md) | 26 of 28 windows dim near a 41-day prediction | Previously rejected automated detection |
| [HD 17970](RV.md) | A 72-day velocity signal across multiple reductions | Seasonal sampling and lack of a reliable transit |

Pink identified the Kepler leads on Wonder. I wrote separate extraction and validation code. The studies use overlapping telescope observations. Agreement between analyses checks reproducibility and cannot substitute for new measurements.

[Low-noise star search and inverted controls](SWEEP.md) · [Corrected TOI-4298 light curve](clean-fold.png) · [Kepler-334 light curve](short3.png)

[Timing matches on other stars](CLOCKS.md) · [Tests with every third sector withheld](SPLIT109.md) · [TOI-6257 source map](position6257.png)

[K2 predictions tested on 540 TESS light curves](MISSIONS.md) includes all 3,937 decisions and two investigated eclipse contaminants.

[Predicting older K2 transits from TESS](BACKWARD.md) includes a timing test on 15 known systems and a separate list of 256 stars.

[A search across gaps between visits](VISITS.md) predicts TESS transit times using CHEOPS alone.

[Star-by-star comparison](LOCAL84.md) tests how the two leading targets rank after allowing for different amounts of variability.

[The co-orbital search](TROJANS.md) predicts two possible crossing times per orbit and targets the 34 with repeated coverage.

[Kepler timing results](HELDBEATS.md) find both statistical passes on one eclipsing field. [Two previously seen cycles](TWOWAVES.md) explain both.

[CHEOPS photometry](CHEOPS.md) offers three usable visits for 18 predictions. None passes, with limited sensitivity to small dips.

[The complete TESS predictions](BACKLOCK.md) include 4,064 trials with all windows and checks on the six highest-ranking dips.

[Secondary eclipses](SECONDARIES.md) explain two TESS leaders after comparing the periods of both eclipses.

[Kepler timing predictions](BEATS.md) use early and late transits to look for additional planets on 44 stars.

[Withheld Kepler dates](CONTROLTEST.md) recover 29 of the 32 selected known companions.

[Predicting orbits in the gaps](CHAINS.md) tests three-body period relations on 369 known triples and proposes 80 trials on 51 more Kepler stars.

[Dips separated by missing orbits](SKIP.md) covers periods from 25 to 300 days on 60 TESS stars.

[Testing 1,320 predictions](HELDTESS.md) found a single statistical pass from a nearby eclipsing star.

## Initial TESS search in sectors 98–109

The 12 single-sector [SPOC threshold crossing tables](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) yielded 13,948 rows. After an exact TIC veto against ExoFOP TOIs and community TOIs and the NASA Exoplanet Archive composite planet table, 83 stars passed the exploratory cuts in screen.py. This is a selection of previously triggered signals, not a novel planet list. Missing identifiers and unlisted binaries can survive the veto.

We prioritized recurrence across rows and then model signal-to-noise. Multiple triggers can also occur within a sector. For each of the first 25 stars we used its strongest passing trigger and all available sector 98–109 two-minute SPOC light curves (59 files). No sector was reserved in this first diagnostic.

From the challenge folder with Python 3.11+:

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install numpy scipy astropy requests matplotlib
python products.py
python measure.py
```

Compare recomputed.csv to [diagnostics.csv](diagnostics.csv). products.txt freezes the MAST product names and SHA256 digests. The original seeds are in seeds.csv. To independently rebuild selection with changing live catalogs, run `python catalogs.py`, `curl -fLsS https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html -o tce.html`, `python download.py`, then `python screen.py` in this folder. Compare selected.csv to seeds.csv. Catalog contents can change.

## Reading the diagnostics

Time is BTJD, period in days, duration in hours. Use quality-zero cadences. For each event compare median flux within ±0.32 durations to the average of two sidebands at 0.65–1.6 durations on either side. Require at least 28% of a duration and five points in each window. Repeat at half phase. Report means and standard errors across events. Depth, raw aperture depth and half-phase depth are in ppm. Centroid displacements are in approximate milliarcseconds at 21 arcsec/pixel. Odd-even z is the difference of means divided by combined standard error. Errors omit correlated noise, selection effects and timing uncertainty.

15 of 25 have a half-phase deficit larger than the selected dip and five times its own standard error. For example TIC 215336337 shows ~3,168 ppm at the seed and ~30,177 ppm halfway around. This strongly suggests selecting the shallower eclipse of a binary. These are caution flags, not classifications. A quiet half-phase alone cannot validate any survivor. The weak event in TIC 301956357 merits a separate check of stellar variability and contamination.

Data from NASA TESS, MAST, ExoFOP and NASA Exoplanet Archive. No new planet is claimed.

## Additional-planet scan

Run catalogs.py and download.py as above, then hosts.py and residual.py. Use a separate cache directory for each run if preserving results. Scripts expect their inputs in the current directory. The 44 targets in hosts.txt have at least four light curves in the sector range and a TOI marked CP, PC or KP under four Earth radii. The TOI ephemerides are masked before a box least squares search. Some masks miss known signals due to period drift or catalog inaccuracies. Five peaks per star are reported in residuals.csv, with a check against each final sector excluded from period fitting. SNR is a white-noise heuristic, not a false alarm probability.

The preliminary period for TIC 146282666 failed direct extrapolation. See the [revised analysis and timing erratum](UPDATE.md) for the two historical sectors.

[Ground-based search across 122 CARMENES velocity series](CARM.md)

[Identifying a nearby binary despite a mismatched catalog period](NEIGHBOR.md)

[Searching for additional signals in systems with reported planets or candidates](COMPANIONS.md)

[Joint searches across years with one recent sector reserved](JOINT.md)

[Historical tests of faint neighbors in Pan-STARRS data](PS1.md) · [Prior detections in the TESS pipeline](TRIGGERS.md)

[Unrestricted comparison with shared shifts across 84 fields](SURVEY84.md) · [K2 and TESS experiment](TWO.md)

[Locked K2 predictions before opening the TESS files](K2LOCK.md)

[Planets around two stars](MOVING.md) compares two known transit signals to a search that follows the motion of the star.

[The Kepler orbital gap study](CHAINDONE.md) tests all 312 predictions against separate observing quarters.

[Skipped binary orbits](SKIPPED.md) explain a strong 45-day false alarm on V583 Lyr.

[Transit durations in 30 more TESS systems](PLANE.md) compares geometric models and tests the search on reported transits.

[Comparing repeated stellar orbits](BINARYPHASE.md) reports the revised calibration and 61 synthetic planet tests.

[Independent infrared observations](INFRARED.md) show the sensitivity limits on TOI-1438 and TOI-6257.

[Which star dims?](KEST.md) Four Kepler fields tested with original pixels, simulated eclipses and high-resolution follow-up imaging.

[Keck velocity predictions](LEGACY.md) reserve separate nights from the Automated Planet Finder for 77 stars.

[APF results and alias checks](LEGRESULT.md) include the timing predictions for HD 156668.

[Locked binary predictions](CBLOCK.md) compare two approaches using each predicted start and end time.

[HD 156668 transit follow-up](LEGPHOTO.md) checks the velocity predictions against five TESS sectors.

[16 Cygni A](CYG.md) has 26 Kepler long-cadence products at the primary’s coordinates, including custom apertures.

[Predictions for 30 TESS systems](PLANELOCK.md) include recovery of known transits and checks against pipeline reports.

[Two-mission results for 16 Cygni A](CYGRESULT.md) include a check for duplicate data and a transit sensitivity test.

[Tests of 1,058 circumbinary forecasts](CBRESULT.md) show how two stellar rhythms can mimic a longer orbit.

[Independent velocity checks at other observatories](LEGOTHER.md) include eleven preselected signals.

[TOI-6257 and the doubled-period binary test](PAIR6257.md) compare physical eclipse shapes on separate dates.

[Resolved Pan-STARRS images from 2011](PAIRPS1.md) test an eclipse on the faint neighbor of TOI-6257.

[Results from other observatories](LEGOTHERTEST.md) explain a repeating 12.90-day wave without an additional planet.

[A search for periodic delays in radio pulsars](PULSE.md) tests planetary motion without relying on a transit.

[Radio pulse forecasts on the later dates](PULSETEST.md) show a 26-day signal that differs between receivers.

[The TESS test on 265 reserved sectors](PLANEHOLD.md) recovers an independently reported candidate at twice the passing period.

[Australian timing data for J1909−3744](PARKES.md) test the same 26-day signal on a different telescope.

[Additional dates for three near misses](PLANEX.md) include an exposure-averaging check for sparse observations.

[Resolved Gaia visits](GAIA4.md) test whether nearby stars fade during the proposed TOI-1438 and TOI-6257 transits.

[Revised eclipse requirements](REDLIGHT.md) use the neighbors’ observed colors in place of a single catalog magnitude.

[Alternating eclipses with revised dilution](REDPAIR.md) test whether the newly estimated neighbor brightness changes the TOI-6257 comparison.

[Short transits around 193 small stars](SMALLSTARS.md) uses 668 recent products and reserves 715 older ones.

[Nearby comparison stars in the same Gaia visits](DR4FIELD.md) test for changes shared with the rest of the field.

[Duration of the known TOI-1438 transits](DURATION.md) compares three observing eras and four extractions.

[Gravity and noise tests](TORQUE.md) check whether the duration change calls for another planet.

[Three coupled transit paths](THREECHORD.md) checks how the known planets would affect the proposed inner orbit.

[Two hot stars with repeating waves](LATEOSC.md) show how apparent transit signals can be predicted from the rest of the light curve.

[Twenty-second transit search](EMBERCONTROL.md) recovers WD 1856+534 b in a blind positive control and tests the period on two earlier sectors.

[Selecting 3,816 likely white dwarfs](EMBER.md) pairs widely separated observations and defines the repeat test.

[Three rapidly varying red stars](LATEROTATION.md) tests whether other cycles predict apparently regular dips.

[Simulated planets around compact stars](EMBERTIME.md) test the timing accuracy of the twenty-second search.

[Similar dips halfway between predicted transits](HALVES.md) reveal two repeating brightness waves.

[Hidden-window test on G29-38](G29.md) predicts much of the apparent dimming from surrounding pulsations.

[Locked predictions for 193 small stars](SMALLLOCK.md) include 771 dimmings and 770 brightenings, with 47 of 48 simulated signals recovered.

[Recovering a missed artificial planet](LATECLEAN.md) compares filters on four strongly varying stars.

[Sixteen apparent clocks from one white dwarf field](EMBERHARMONIC.md) compare oscillation predictions with a known planet.

[Second small-star forecasts](SMALLSECOND.md) compare simulated transit recovery across 48 stars before and after filtering.

[Two possible hosts for 12 dips](DELAY325.md) account for the changing light travel time in a spectroscopic binary.

[The earlier dates for TIC 32556882](DELAY325.md#outcome-on-earlier-data) fail all three predictions despite good sensitivity to artificial repeats.

[Two stars inside one pixel](FLARE1927.md) compares the source of a flash near WD 1927+111 with the location of a red dwarf.

[Short Kepler orbits](SUNRISE.md) combines high harmonics to recover eleven known planets without using their orbital periods.

[Short-period forecasts](SUNLOCK.md) compare masks in 123 Kepler fields, including large timing changes on Kepler-88.

[Kepler comparison results](SUNRESULT.md) show why two apparent repeats weaken when known transit timings are allowed to change.

[New search in 317 Kepler systems](DAWN.md) starts with a test of how eleven known planets can generate 27 passing signals.

[Could an eclipse 13.7 arcseconds away explain TOI-1438?](SHADOW1438.md) compares measured losses with predictions at the times of 20 Palomar visits.

[Palomar difference image coverage](ZMASK.md) shows why blank pixels give no evidence about the neighbor of TOI-6257.

[Injecting an eclipse into the Palomar images](ZFAKE.md) checks how much light the TOI-1438 neighbor would appear to lose.

[Two flashes near WD 2153−512](GLINT.md) show how extra light in a comparison interval can imitate a transit.

[Longer Kepler orbits](RAY.md) tests the extended search by hiding eighteen shallow known planets.

[Why a steady rise can mimic a transit](CURVE.md) compares two brightness estimates on the same Kepler exposures.

[Additional known Kepler periods](RAYCAT.md) checks four releases of automated signals, the cumulative list and nearby confirmed planets.

[Kepler quarter predictions and results](QUARTERS.md) keeps the original predictions for all three searches together.

[Removing deep binary eclipses](BINARY404.md) tests whether a faint transit can still be recovered in a crowded white dwarf field.

[CM Draconis](CMDRA.md) uses the motion of both stars to forecast crossings, with four numerical orbit injections.
