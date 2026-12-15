# A search for satellites of distant minor planets

**Main result** · [Evidence for a candidate companion to (444030) 2004 NT33](NT33.md). Two Webb programs show a co-moving source on different sides of the primary. The linked report includes the images, a short reproduction procedure, archive checks and the remaining uncertainty about binding and priority.

[Webb commands](#2004-nt33) · [Gemini comparison](#independent-gemini-north-test-for-nt33) · [CFHT comparison](#september-2022-at-the-canadafrancehawaii-telescope)

## Hubble satellite search

Run from this directory with Python 3, curl, NumPy and SciPy. Tested with Python 3.14, NumPy 2.5.5 and SciPy 1.18.1 on Apple silicon.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy scipy
python inventory.py
python fetch.py 2015RR245
python frames.py 2015RR245
python recovery.py
```

The inventory queries the MAST CAOM service by exact target name. Counts include repeat observations, derived products and failed pointings. The fetcher restricts that list to likely exposure roots with positive integration times and compatible filters. It requests byte ranges from public STScI HST files on Amazon S3, caching the header and a strip of the first calibrated science plane. The files are big-endian float32. If an exposure fails, repeat the fetch command. No data are tracked here.

## 2015 RR245

HST program 16167 has two visits separated by 14.23 days, each with three F606W and three F814W frames. Use this as a sensitivity test given earlier reports of possible binarity. The analysis covers resolved sources only.

The code fits a Moffat profile near the header prediction and translates each frame to the fitted center. A difference of Gaussians suppresses smooth light, followed by annular median subtraction and robust radial scaling. The score caps positive outliers at two units above the lower median across exposures before summing and dividing by the square root of the frame count. These are empirical scores, without a Gaussian significance interpretation. In the 7–35 pixel annulus require a local maximum scoring at least 6 overall and at least 3 in each filter. This does not establish orbital motion.

Recovery rows give radius in pixels, magnitude difference, successes and trials. Each trial adds a shifted scaled copy of the measured primary out to five pixels, at one of 32 rounded azimuthal positions. Success requires recovery within 1.5 pixels. These grid tests omit extra shot noise, subpixel phase changes, color differences and orbital smearing. They measure conditional recovery, not a population exclusion. No data-quality plane is used, so residual cosmic rays, hot pixels and diffraction structure require follow-up.

## Makemake positive control

Run `python fetch.py MAKEMAKE/13668 && python makemake.py` after inventory. Use the two groups of six 725 s exposures. Subtract the opposite visit's median in detector coordinates, blank the saturated inner 12 pixels before filtering, and rank the residual median between radii 13 and 55 pixels. Columns are empirical score, detector offset, approximate separation from the header CD matrix and individual residual pixels in electrons. The primary is saturated, so centering and the separation are approximate. Differencing can erase stationary sources. See [Parker et al.](https://arxiv.org/abs/1604.07461) for the previously reported satellite at 0.57 arcsec in the first visit. This check uses the separation and visit, without an absolute position angle constraint.

## Quaoar short arc

Run the following after inventory.

```sh
python fetch.py 17827
python quaoar.py
python qtrials.py null 3500 11000
python qtrials.py 4096 3500 11000 > trials.txt
```

Use the first six visits of program 17827 (24 frames over 8.38 days). The seventh has a guide-star failure in its first exposure and poor registration. Median four frames per visit, subtract the six-visit median in detector coordinates and suppress the inner four pixels. Rank projected circular tracks with a sum of clipped empirical scores (−4 to 5), dropping the largest contribution. Bilinear interpolation uses the local CD matrix. The result can saturate for bright objects, so the 12,000–14,500 km Weywot control is a sensitivity check only. The known satellite remains in the frames.

Assume a fixed ring pole of 259.5°, +55.0° ([Proudfoot et al.](https://arxiv.org/abs/2506.07898)), approximate GM 80.5 km³/s² ([orbit fits](https://arxiv.org/abs/2511.07351)), sky position 280.2°, −14.9° and distance 41.64 au ([JPL Horizons](https://ssd.jpl.nasa.gov/horizons/), target 50000, geocenter, July 2025). The radius grid spans 3500–11000 km in 5 km steps, with 128 phases per radius in one orbital sense. The time null repeats the same search over all 720 orderings, preserving sky orientation per frame. Visit-specific artifacts and the known satellite make this a diagnostic rather than an exact probability. A previously reported [occultation feature](https://arxiv.org/abs/2606.23850) lies within the search range. No prior identification is assumed.

The slower injection command draws 4096 continuous radius and phase pairs with a fixed seed. At each of five contrasts, shift a tapered copy of the primary into every registered frame, recompute the reference and repeat the full search. Output fields are trial index, radius, magnitude difference, best score and RMS distance of that track from the injection in detector pixels. No new photon noise is drawn. Near conjunction and at small radii the central mask strongly limits sensitivity.

## Outer Quaoar search

With the same 17827 files run `python wide.py 19` and `python eccentric.py 26`. The first draws 2^19 circular tracks, uniform in radius (18,000 to 48,000 km), cosine of inclination, node and phase. The second draws 2^26 tracks with two more dimensions for eccentricity (0–0.45) and argument of periapsis. Both use deterministic scrambled Sobol sequences and require projected separation above 0.54 arcsec at every visit. Ellipses additionally require periapsis above 16,000 km and projected separation below 1.68 arcsec throughout the sampled visits. The log reports the normalized Sobol coordinates, offsets in east and north arcsec and clipped scores. The empirical null maximizes over the same bank for each time ordering. It does not account for other searches or claim long-term dynamical stability.

## Gonggong

Run after inventory with `python fetch.py 2007OR10/15207 2007OR10/15500 && python exterior.py 26 && python splits.py`. Confirm frame counts 16, 12, 16, 16, 16, 12, 16. Register each visit on the repeated primary using dither offsets, divide by aperture flux, median-stack and subtract the median of the other visits. The strongest peak in each visit lies inside the region set aside for Xiangliu. The outer search tests 2^26 deterministic Sobol samples, rejecting those with periapsis ≤39,000 km or apparent separation outside 0.62–2.10 arcsec in any visit. Adopt nominal GM 116.8 km³/s² and distance 87.4 au, uniform semimajor axis 45,000–124,000 km and eccentricity 0–0.35. The sky projection is fixed over both seasons, an approximation that can shift predicted peaks. As for Quaoar, drop the highest clipped score before summing. Reassign all seven visit times in 5040 ways and maximize separately each time. No light-time variation, perturbations, or stability test is included. The split script remeasures the selected coordinates in white-light versus other filters, early versus late exposures and trimmed mean stacks. This is a diagnostic on reused data, not independent validation.

Summarize the full Quaoar injection run with `python summary.py trials.txt`. Columns are radial bounds (km), contrast, total count, recoveries meeting score and position cuts, and position-only recoveries. Require score above 4.750 (rounded 95th percentile of the permutation maxima) and track RMS error ≤1.5 pixels. The clipped statistic can tie over many bright tracks and select the first instead of the closest, so localization need not improve monotonically with brightness. These are algorithm recovery rates under this simulation.

## Makemake and Haumea wide searches

For Makemake run `python fetch.py MAKEMAKE/15207 MAKEMAKE/15500 MAKEMAKE/18006 && python mkouter.py 28`. Use the first 11 visits for discovery, four later visits for a fixed-track diagnostic. The search uses 2^28 Sobol draws, uniform semimajor axes 34,000–85,000 km, periapsis above 32,000 km, 0.72–2.10 arcsec separation and 1023 random time permutations plus the original. Nominal GM 180 km³/s² uses the [preliminary mass estimate](https://arxiv.org/abs/2509.05880). The model holds distance at 52 au and the sky plane fixed. Over years, phase and projection errors make the extrapolation a check of this one nominal track only.

For Haumea run `python fetch.py 13873 18002 && python haumea.py 28`. The search uses 150 exposures over six visits, larger stamps, a 3D projection and one-way light-time correction. Geocentric directions and distances are from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) for 136108 at the listed epochs. Draw 2^28 samples with semimajor axes 78,000–134,000 km, eccentricities 0–0.2, GM 267.1 km³/s² ±1% and periapsis above 75,000 km. Retain only tracks that stay in the 1.62–3.33 arcsec annulus at every sampled time under all six viewing geometries. This strongly favors face-on orbits. All 720 time permutations use the same bank. These are two-body models. Stability, precession, detector distortions beyond the CD matrix, residual PSF structure and abundance of possible alternative tracks limit interpretation. See also [Burkhart et al.](https://arxiv.org/abs/1605.03941) for an earlier search with a separate 2010 sequence.

## Hubble GO 18010

Run `python survey.py && python snapshot.py && python close.py && python pairtests.py split`. The original inventory is not needed for this section. The program query yielded 38 targets with four F350LP images apiece. Rerun survey.py to retry failed files. The 2014 UM33 headers flag guide star failures, and registration failed the automatic quality cut. The snapshot screen uses the other targets to build a reference, suppresses the central three pixels and reports residual peaks. Require all four single-frame scores above 3 at the same peak for a convincing repeat. The four strongest such wide detections are catalogued. For the compact screen fit a single empirical template and a pair of copies at 36 starting points in a 19×19 region. The robust loss reduction is a ranking statistic only. Columns are target, catalog status, loss reduction, flux ratio, detector dx, dy, separation, single cost and pair cost. Initial fits may have ratios above one. The split test excludes the target from the template and normalizes to the brighter fitted component. Subset labels are zero-based chronological indices. See the [reported companion compilation](https://www.johnstonsarchive.net/astro/asteroidmoonsall.html) for the seven comparison binaries. The template excludes these known binaries, so this is not a fully blinded performance estimate. Single-visit data cannot establish a bound orbit.

## Haumea inner track and follow-up

```sh
python fetch.py 12243 13873 18002
python deep.py
python drift.py 21 4096
python verify.py
python follow.py 26
```

The first operation in deep.py retains 264 of 270 program 12243 frames by primary position, width and brightness. In ten bins separated by HST orbit gaps, take a pixel median of aperture-normalized, interpolated frames. Subtract the median of the ten bins before scoring. This suppresses stationary sources and can also attenuate slowly moving moons. We use a distance of 50.8514 au, nominal GM 267.1 km³/s², circular radii 9500–21000 km and 2^21 Sobol samples. Require a projected radius between 7.5 and 15 pixels throughout and motion over two pixels. Rank tracks by clipped (±4) sum dropping the strongest contribution, divided by three. Compare the maximum against random permutations, then cyclic shifts and reversals. The latter preserve temporal correlations better. The split test reuses the originally selected track, so its angles and odd/even scores are diagnostics only.

The later-visit test samples a local box around the best normalized Sobol coordinates, allowing ±1% variation in GM. Keep tracks within 0.65 pixel RMS of the 2010 prediction. Propagate circular orbits in three dimensions with updated line of sight and light time, then search the six 2014–2026 visits. Require radii over five pixels and distance above 3.5 pixels from each adopted inner peak. Masking causes some variation in the number tested by time assignment. Long-term precession and perturbations are omitted. The weak result cannot establish a satellite.

For a sensitivity experiment run `python drift_inject.py 2048 > drift_trials.txt`. Randomly rotate tracks from a reduced bank (2^17 initial samples) in detector coordinates and shift scaled primary cores into the binned medians. Recompute the temporal reference for each simulated track. Output fields after the trial index are contrast, original radius (km), mean apparent radius (pixels), nearest bank RMS, winning RMS and winning score. This approximates a circular orbit given the small detector-axis skew and ignores additional photon noise.

## 2004 NT33

Install Astropy with `python -m pip install astropy`. Run `python nt_fetch.py && python nt_second.py && python nt.py`. The fetch scripts request public MAST NIRSpec s3d files by byte range, retaining science data, wavelength grid, science header and the DO_NOT_USE flag. Repeat a fetch script if any products fail. The two association products are jw02418-o124_t042_nirspec_prism-clear and jw04627-o002_t001_nirspec_g395m-f290lp. The first is from 2022, the second from 2024. The NIRSpec output spatial sampling is 0.1 arcsec per pixel.

The fit compares an elliptical Gaussian plus constant to a pair sharing a shape, trying 12 initial directions. Per wavelength band the columns are central x and y, approximate secondary-to-primary amplitude ratio, dx and dy in cube pixels, separation in pixels and robust single and double fit costs. The association cubes have east toward decreasing x, north toward increasing y. Gaussian fits are approximate because the PSF is undersampled and wavelength dependent. Wavelength bands from a single cube are correlated, and reduced loss alone does not prove a satellite. Use independent visits and check for processing artifacts.

## Recovery summaries

After the compact and drift preparations respectively, run

```sh
python pairtests.py 4 > pairs.txt
python calibrate.py pairs.txt
python calibrate.py drift_trials.txt
```

Compact trials inject shifted, tapered primary cores into each of four registered frames for 30 targets outside the catalogued set. Per radius and flux ratio the output gives recoveries and number tried. A recovery must improve robust cost by more than 65 and localize within 0.75 pixel. The threshold was chosen after inspecting the unmodified fits, so it is descriptive. Drift trials require score above 2.3865 (approximately the 95th percentile of maxima in the larger bank) and RMS track error ≤1.5 pixels. Both tests neglect extra photon noise. At high flux the clipped drift score can tie, degrading localization.

### Quick two-epoch check

From a clean checkout with NumPy, SciPy, Astropy and curl run `python epochs.py`. This only downloads the two association cubes, not the full survey. For offsets at the same wavelengths use 3.4–4.1 µm in both visits. Reported position angle is east of north. The 2022 secondary is south, the 2024 secondary north. The two associations have PA_APER 202.96° and 225.78°. A fixed one-sided detector offset would rotate by 22.83°, unlike the observed change of about 166°. This alone does not exclude symmetric PSF features. Individual cubes can be examined with `python nt_fetch.py && python nt_second.py && python dithers.py`. Unconstrained two-core fits can collapse onto the primary in an undersampled exposure.

### Orbit feasibility and backgrounds

Run `python nt_motion.py` after fetching both sets of individual exposures. It tries 16 starting directions and ranks only fits ending 1.65–4 pixels from the primary. The outputs are east and north offset (mas), amplitude ratio, brightness at 2.8 pixels along and opposite the fit normalized to the image peak, robust fit cost, and an alternate Moffat fit. Compare relative motion with the negative change in moving-target coordinates from the FITS headers. These fits test a resolved feature and are conditioned on separation. They are not blind discovery statistics. Run `python -m pip install matplotlib && python skyplot.py` after epochs.py for the pixel plot.

Run `python orbits.py 26` to sample two-body models. Adopt [Horizons](https://ssd.jpl.nasa.gov/horizons/) target 444030, center 500@-170 (JWST), approximate distances 39.72424 and 39.50388 au, and the two header directions. Transform between the sky bases and correct for differential light time. Perturb the first common-band position ±20 mas per coordinate, draw depth uniformly between ±15,000 km, uniform tangent direction and log-uniform system mass 10^19–10^20 kg. This bracket is illustrative for a [roughly 423 km object](https://astro.kretlow.de/ppcat/444030/), not a mass determination. Run both circular and eccentric cases with uniform initial eccentric anomaly and eccentricity up to 0.4. Retain predictions within 25 mas of the second offset. These tolerances are sensitivity choices reflecting undersampling, not measured error bars. The solver checks the starting state, Kepler residual and conserved energy. Examples print offset error, mass in 10^19 kg, semimajor axis in km, eccentricity, period in days, first state in km and km/s (east, north, away), second offset and predicted 2024 visit drift in mas. The accepted sample is conditional on binding, so its size gives no odds for binding. No unique orbit follows from two epochs.

![Matched-band comparison](nt33.png)

### Independent instrument controls

Run `python grating_refs.py` for the other two GO 4627 association cubes (2002 XV93 and 2013 LU28). After fetching these and NT33, run `python asymmetry.py`. Its grating rows measure the largest median difference in surface brightness between opposite directions at radii 2.3–3.3 pixels across four bands after fitting a single central peak. Values are fractions of the brightest pixel after local background subtraction. The first number is the maximizing position angle in degrees. This avoids assuming a second Gaussian. The complete prism comparison additionally needs `python webb.py && python prism.py`. For calibration run `python nt_inject.py 2048 > control_trials.txt` after fetching the six overlapping Webb cubes and both grating references. Synthetic companions are shifted copies of the control source with random position angle, separation 1.95–2.85 pixels and flux ratio 0.07–0.22. These simulations test recovery, not astrophysical prevalence.

## Independent Gemini North test for NT33

Run `python gemini.py && python ground.py && python gemtest.py && python gemsplit.py && python twin.py`. The archive query by object name retrieves public compressed FITS files, checking the compressed-file MD5. Use the J-band exposures of GN-2009A-Q-6 and GN-2009B-Q-30 for the two-source test. There are 12 per date. The 2011 short J-band sequence showed a stronger stationary source near the expected field, so it is not used as an orbital constraint. The additional-filter diagnostic is `python ice.py`.

Divide by a normalized median dither sky and remove row and column medians. Align on a field star and identify motion using RA and declination tracking rates, verified in target stacks. The coordinates in groundfit.py are approximate peak locations from the search. Field stars have typical widths around 0.4–0.5 arcsec, larger than the putative separation. gemtest.py profiles out the single-source flux, x/y shifts, background and gradients in a linearized model. It fits a grid of shifted empirical PSFs (1.25–3.5 pixels at 10° angular intervals). For each of five template omissions use the omitted star as a synthetic primary with noise from 1024 translated blank tracks. Repeated reference choices share noise. The nonlinear twin.py fits the native pixels and allows per-frame centers and fluxes, with a common pair offset and flux ratio. Its loss improvement is descriptive. These diagnostics are correlated and cannot turn a marginal elongation into a resolved detection.

After `python orbits.py 26`, run `python historical.py`. This propagates each retained orbit to 2009 with an independent eccentric-anomaly increment formula, first checking agreement at the second Webb time. Adopt approximate JPL Horizons observer 568 coordinates and distance for the two dates. The June constraint (−90, −278) mas uses the nonlinear fit and a 60 mas exploratory radius. The direction test rotates that position in 5° steps. Compatibility with this fitted location is not a blind prediction. The August sequence supplies no position constraint. These simple models omit precession over a long baseline.

### Checks on the Gemini identification

Run `python gaia.py && python astrometry.py`. Gaia DR3 proper motions are applied approximately (missing motions are zero). Fit an affine map to detections in the first J frame per date, then check the moving source at the JPL Horizons 568@399 coordinates. The plate scale is about 0.116 arcsec/pixel. East points left in 2009 but right in 2011. The corrected 2011 moving stack has a weak peak near (−3,+6), distinct from a brighter stationary star, and does not constrain a pair.

After gemini.py run `python icefit.py && python ice_native.py`. The first script measures at the June J offset, comparing 512 translated blank tracks per omitted field star. The other fits the pair with free position separately on each of the 18-frame narrowband sequences in June and August. In June all three bands favor the south but their best-fit separations differ. The three Y images do not corroborate them. These fits share a telescope, sky and reduction choices. No independent p-values should be multiplied.

After orbits.py run `python profile09.py` for sensitivity to the mean of the three June offsets. The August 150 mas cut is illustrative only. It is not a derived upper limit. The example orbits were chosen for compatibility and are not predictions of a measured period.

### Wavelength dependence

Run `python epochs.py && python spectrum.py && python colorplot.py` with astropy and matplotlib installed. The latter two commands use fixed Gaussian-weighted apertures (σ = 0.65 spaxels, truncated at 2), at the center and at radius 2.6 spaxels along and opposite the fitted direction, plus the two perpendicular locations. Subtract the mirror aperture and divide by the central signal in each wavelength bin. The plot shows the ratio of medians. These measurements include light from the primary and cannot supply component reflectances.

![Directional contrast](contrast.png)

After `python nt_fetch.py && python nt_second.py && python webb.py && python grating_refs.py`, run `python colors.py`. Refit the center, elliptical profile, background and amplitudes in two windows selected after inspecting the spectra, with the offset fixed from the 3.4–4.1 μm fit. Each row lists the two amplitude ratios, difference, two values at right angles, then freely fitted offsets and ratios subject to the separation window. For each control, inject an achromatic copy with amplitude ratio 0.16 at 36 directions, and report min/median/max changes. Direction trials on one cube are correlated. The comparison is a diagnostic of color dependence, with no formal statistical significance or mineral identification inferred.

### Recovery and blank-track calibration

With the comparison cubes fetched as above, run `python nt_inject.py 2048 > control_trials.txt && python stats_report.py webb control_trials.txt`. Each line of the summary gives recoveries within 30 mas divided by all trials, median/90th/95th percentile position error among finite fits, and median amplitude-ratio bias. Failed fits count as misses.

Run `python gemini.py && python gemstats.py 1024 > recentered.txt && python stats_report.py gem recentered.txt` with astropy installed. Recenter simulated and observed stamps before evaluating the best directional response. Report the measured score, number of translated blank tracks equaling or exceeding it, recoveries of a companion added at (+0.8, −2.4) pixels with ratio 0.10, and trial count per reference choice. Recovery requires a fitted position within a pixel and a score above the 95th percentile of that control. The location was chosen with knowledge of the June data. Background translations and held-out stars share information. Counts for different template omissions cannot be combined as independent trials.

### A counterexample and its independent August test

Run `python flyby.py && python alternatives.py 11 > solutions.txt && python alternatives.py report solutions.txt`. The example fits both Webb positions and the tentative June 2009 mean with a distant object. Use a primary orbit initiated from JPL Horizons and integrate the Sun's differential gravity plus point-mass mutual attraction, using DOP853. The local axes are east, north and away at the first Webb visit. Time offsets use primary light times. Ignore differential light time within the pair, planets, finite exposure lengths and aberration. The input directions and dates are rounded. Numerical agreement to far below a milliarcsecond only shows that the optimizer converged.

The two-body diagnostic uses the [parabolic transfer time in Lambert's problem](https://www.esa.int/gsp/ACT/doc/MAD/pub/ACT-RPR-MAD-2014-RevisitingLambertProblem.pdf). With chord c and semiperimeter s, an unbound transfer has flight time at most √2 [s^(3/2) + (s−c)^(3/2)] / (3√GM). The sum in brackets is bounded by (r₁+r₂)^(3/2). Thus a two-body unbound passage lasting the Webb interval requires at least one large true radius even when the two projected separations are small. Solar tides matter at sufficiently large distances.

The numerical sensitivity run uses 2,048 Sobol draws with independent coordinate perturbations up to 20, 25 and 60 mas for Webb 2022, Webb 2024 and Gemini June respectively. Use log-uniform mass over 10¹⁹–10²⁰ kg. A single distant initial guess probes one branch. Columns are index, GM, initial depth in million km, three relative velocities in m/s, residual norm in mas, osculating two-body energy in m²/s² at the first Webb visit, then predicted August east and north offsets in mas. With solar tides, this energy can change.

Run `python gemini.py && python augtest.py solutions.txt` to check the central example and solutions with positive initial energy against 12 J frames on 6 August 2009. Force photometry at the specified locations. Project out the primary, its gradients and a background plane. Select five comparison stars without a peak over 10% of their central height at radii 6–16 pixels. An initial run with no isolation cut exposed a brighter neighbor 16 pixels from the fifth star, which broke the simulated background fit. For each held-out star add companions to scaled copies of it, using 1,024 translated non-bright sky tracks as noise. Report how many simulated amplitudes fall at or below the measured value. Tests across positions and templates are highly correlated. This probes one alternative assuming the June signal is real and the J-band contrast is stable. No exhaustive rejection of unbound trajectories follows.

### Dither-dependent motion and the larger color control sample

Run `python nt_second.py && python ref_exposures.py && python dither_bias.py 768 > bias.txt && python dither_bias.py report bias.txt`. At each of two other GO 4627 targets, draw 768 static companions near the 2024 candidate position. Fit them through the four independent detector placements with the same procedure used on NT33. Keep cases localized within 100 mas in all four images, report the median error by exposure and compare the fitted first-to-last shift with NT33. The references have different subpixel phases. Subtracting the mean error as if it were universal would be unjustified.

Run `python webb.py && python prism.py && python color_controls.py 360` to check constant-contrast injections on all usable prism cubes other than NT33. Require each window's brightest smoothed peak within six pixels of center, finite data through radius four, and robust outer scatter ≤2.5% of peak. Output lists the fitted short-wave ratio before injection, minimum/median/maximum change of the injected ratio, count at or above 0.158 and direction count. The input set includes binaries and contaminated fields. A contrast change can be mimicked by overlapping sources.

### Search for more NT33 dates by sky coordinates

Run `python matching.py` to request a daily topocentric ICRF track from JPL Horizons for observatory 568 (Mauna Kea) and search annual boxes around it in MAST. Compare positions at catalog start times, using generous 0.16° HST and 0.19° JWST radii to accommodate field extent and parallax. This covers 2001 onward for HST and 2022 onward for Webb. It depends on catalog coordinates, time metadata and indexed collections. It does not inspect every detector footprint.

To check Keck NIRC2 use the public [replication table](https://koa.ipac.caltech.edu/UserGuide/data_replication.html) and the same daily track. This is a large download (about 700 MB) and the table changes. The December 2026 copy had 1,465,583 lines including the header. The code skips invalid dates and nonnumeric positions.

```sh
curl -fSL https://koa.ipac.caltech.edu/UserGuide/nirc2.csv -o data/nirc2.csv
python track.py data/nirc2.csv
```

This research has made use of the Keck Observatory Archive (KOA), which is operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute (NExScI), under contract with the National Aeronautics and Space Administration.

### Wide transfer search and the limits of the June evidence

Run `python gemini.py && python june_joint.py` to stack the 12 J, 18 water-filter and 18 methane-filter June images. Use the same six field stars and translated sky coordinates for all three filters. Compare the best common location with a scaled single star from the omitted reference plus real noise, and inject a pair with ratio 0.12 and offset (+0.5,−2) pixels for sensitivity. Recenter every stack. The plain method projects out the primary, position derivatives and a background plane. The shape variant removes second spatial derivatives too. The odd variant uses only differences across the center. Joint scores use relative noise weights without a pixel covariance model. Read empirical ranks, not Gaussian significances. The shape and odd tests weaken the June case and also recover substantially fewer injected sources.

Run the following for the two-body search and solar refit. The large run produces several hundred MB of compressed local arrays and can take tens of minutes.

```sh
python lambert.py 28
python solar_refit.py 100 > refit.txt
python solar_refit.py report refit.txt
python gemini.py
python aug_wide.py refit.txt
```

For each of 2²⁸ Sobol draws try both transfer directions, using [Izzo's formulation of Lambert's problem](https://doi.org/10.1007/s10569-014-9587-y). Vary the Webb positions and mass as before. Draw first depth uniformly within ±3 million km. For half the draws use the same range independently for the second depth, otherwise put it within ±200,000 km of the first. Solve only positive-energy two-body transfers, requiring periapsis over 300 km. Check the first block's second endpoint by hyperbolic propagation. Save states within 3″ of the tentative June mean, with their predictions in August. This is a screen with finite coverage, no astrophysical prior and no probability interpretation.

Starting from each model within 100 mas of that June mean, include differential solar acceleration and fit the two Webb positions and the particular June position predicted in the screen. Keep converged cases with positive initial energy and residual norm <0.1 mas. Guard the numerical integrator against impacts or excessive evaluations. The initial filter ignores the Sun, so solutions can be missed. August is held out of these fits. The output gives sign, index, June discrepancy, GM, initial depth in million km, relative velocity in m/s, residual, initial energy, August pair position, then Webb and June inputs. Offsets are in mas.

At each August prediction use a local matched filter with a plane projected out. The four brightest reference stars below the star selection ceiling in each band take turns supplying a scaled primary and synthetic secondary. Subtract the expected contribution of primary light to the local filter, then compare with 4,096 noise tracks shifted across the images. Report the largest lower-tail count at each contrast and the number of positions with a tail fraction of at least 5%. Sky sampling omits fields with very bright contaminants. Nearby directions are correlated, the secondary contrast is assumed and some templates in the narrow filters have neighbors. Inspect the results separately by star and band.

### Other GO 2418 peaks

Run `python webb.py && python prism.py && python spectral.py && python asymmetry.py`. The spectral screen accepts 59 of 62 cubes with sufficiently bright central data in four bands. It subtracts a median of the other objects and measures locally normalized peaks between three and nine pixels. A large score can result from a crossing background source or the algorithm centering on a field star. The scores have no calibrated Gaussian meaning. Objects lost to cuts are listed in the output.

Follow up with `python leads.py && python tb.py && python vet.py && python so20.py`. The 24 additional NIRSpec dither products show which peaks change relative position. Compare the listed peaks to the moving target near its nominal position, allowing for the acquisition offset. The brightest source can be unrelated. The independent HST test for 2005 TB190 uses the four F606W/F814W images. The fitted 2015 SO20 peak shows an RMS scatter of 0.051 pixels per coordinate about a stationary background model versus 0.257 for constant relative offset. The screen also finds established binaries including Huya and 2002 UX25. See [Johnston's name crosswalk](https://www.johnstonsarchive.net/astro/binastnames.html) for the designations of known companions.

### September 2022 at the Canada–France–Hawaii Telescope

Run `python megacam.py && python cfht.py && python cfht_pair.py && python cfht_inject.py 1024 > cfht_trials.txt`. [CADC SSOIS](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/) supplied candidate pointings. Retrieve headers, identify the detector and request bounded image sections with [CADC's direct data service](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/doc/data/). The initial cutout center adds half an exposure to the catalog MJD. Comparison with FITS start times shows that the catalog times are already near mid-exposure. The actual astrometry uses the second query at the catalog MJD. Both cutouts and the correct time are reproducible. Use Horizons 568 and correct the local WCS offset using Gaia DR3 stars with approximate proper motions.

Three 1 September images (2780628p–2780630p) have strong elongation shared by the stars. Only the four 18 September r exposures (2783753p–2783755p and 2783758p) enter the comparison. Convolve each empirical reference with the estimated target trail, accounting for opposite detector orientations. Fit a common sky offset and amplitude ratio with free primary centers, amplitudes and backgrounds. Check consistency across individual exposures and star omissions. Pixel response, interpolation and spatial variation of the stellar profile limit this test.

For a sensitivity check use 72 directions, 12 separations and four assumed ratios. At each location project out the primary, center derivatives and a background plane before measuring the secondary. Take turns using each of six reference stars visible in all four images as a synthetic pair, with 1,024 non-bright translated sky tracks and approximate Gaussian primary shot noise. Reference stars already contain noise. Additional shot noise from the companion is omitted. Use a linear statistic at fixed position and fixed primary phase, without re-estimating the center of a simulated pair. Each numerical row gives star, ratio, separation in arcsec, largest measured coefficient, largest count of simulations as low as observed across the directions, number of directions with at least 5% as low, and number of noise samples. These are conditional comparisons at the trial positions, not a completeness curve or formal confidence limits.

After the corresponding runs above, use `python september.py refit.txt` for the solar models, `python september.py bound` for the ellipse examples and `python september.py screen` for a comparison using only projected separation in Gemini images. The last comparison uses the saved two-body states selected near the tentative June location. All models within 2.5″ of the primary in June are inside the 3″ search radius around the proposed location. Cuts are illustrative, especially the August 150 mas criterion for choosing example ellipses. The small span of four MegaCam exposures is treated as one date.

This analysis uses observations obtained at CFHT with MegaPrime/MegaCam, a joint project of CFHT and CEA/IRFU, via the Canadian Astronomy Data Centre. It also uses [ESA Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3), processed by the Gaia Data Processing and Analysis Consortium.

### Does the conclusion require a positional detection in June?

Run `python epochs.py && python shortwave.py && python gemini.py && python gem_rings.py 4096`. The fitted Webb ratios at 0.6–0.9 μm are near 0.09 and the 1.1–1.4 μm ratio is near 0.10. These motivate the optical and J sensitivity trials but cannot fix the actual band-integrated contrast years earlier. In each 2009 J sequence, measure at 72 directions per radius using the same translated blank tracks and local background projection approach as the wide test. Output gives date, omitted star, assumed ratio, radius in arcsec, maximum measured coefficient, largest lower-tail count, number of directions reaching a 5% tail, and number of blank tracks. At 10% ratio, for grid radii 0.4–3.0″, the largest count is 68/4096. At 8% some locations survive. No coverage outside that search region is implied.

For a numerical challenge to the binding interpretation, start from the Lambert screen and solar refits above, then run the following with a C compiler available.

```sh
cc -O3 -fPIC -shared tides.c -o data/tides.so -lm
python fast_tides.py refit.txt
python optimize_pass.py 24 1 500
python pass_grid.py 48 > mass_grid.txt
```

The accelerated integrator implements adaptive Dormand–Prince 5(4) in C and is checked against the separate SciPy DOP853 propagation. Use SLSQP to minimize the predicted 18 September 2022 separation subject to nonnegative relative energy at the first Webb visit, the same Webb coordinate windows as before, initial depth within ±3 million km, each velocity component within ±100 m/s, and an upper limit on separation at both 2009 dates. No Gemini position angle enters the optimization. The optional starting adjustment minimizes Webb and ground-based discrepancies with least squares. The starting points come from both directions of the earlier screen and have both 2009 two-body projected radii under 1.5″, so this is a local search. The screen selection, finite number of seeds and unsuccessful starts prevent a global bound.

Each pass_grid row lists mass floor (10¹⁹ kg), Gemini radius limit (mas), successful starts, total starts and maximum cross-check difference (mas), then the winning optimizer row. That row contains seed direction and index, solver status, worst constraint slack, September separation in mas, mass, initial depth (million km), relative velocity in m/s, initial east/north divided by 100 mas, energy in m²/s², then offsets in mas at Webb 2024, June 2009, August 2009 and September 2022. Minima near zero energy are limiting parabolic cases. Mass and brightness are assumed, and there is no absolute lower mass measurement.

### Forward and backward integration of illustrative compact orbits

After `python orbits.py 26`, run `python bound_check.py`. This starts the circular and eccentric examples selected by september.py in Cartesian coordinates and integrates differential solar acceleration and mutual attraction directly over the ground and space baseline. The printed energy uses the instantaneous relative velocity and mutual potential. A negative value characterizes each assumed orbit. It does not measure the energy of the actual system. The check omits other bodies and nonspherical gravity.

### Center-of-light comparison

With astropy and matplotlib installed, run `python webb.py && python prism.py && python grating_refs.py && python nt_fetch.py && python nt_second.py && python photocenter.py > shifts.txt && python photoplot.py shifts.txt`. The two windows are 2.91–3.05 and 3.40–3.65 μm. Require a central smoothed peak in both windows, finite coverage to five pixels and a peak over 40 times the robust local scatter. Measure weighted centroids in a common circular window positioned using the longer-wavelength image. Output is east and north shift in mas at Gaussian widths of 1.5, 2.5 and 4 pixels, followed by the middle result's magnitude. The direction plotted for comparison comes from the 3.4–4.1 μm double-source fit. The last individual 2022 cube fails the cuts. The grating program supplies only two comparison targets.

I also repeated the main two-position measurement from a fresh sparse checkout of revision `b37e812` with an empty data cache and the same installed Python packages. The nominal offsets and the two original figures reproduced exactly. This is a local reproducibility check by the original author.

### Regression check and wider June tolerance

Run `python verify_nt.py` for both association measurements. Add `--exposures` to check the eight dithers and reproduce [measurements.json](measurements.json). The tolerances in the script are for detecting changed products or fits. They do not represent measured uncertainties.

For a looser June screen after lambert.py run `python solar_refit.py 300 100 > loose.txt && python solar_refit.py report loose.txt && python september.py loose.txt`. This uses an additional annulus from 100 to 300 mas around the working June position. It evaluates the wider model set against the September 2022 images. Models that do not converge are counted separately.

### Refit the primary center in the September sensitivity tests

With the CFHT inputs above and `mass_grid.txt` from pass_grid.py, run the following. The rings test takes longer and can run independently of the orbit search.

```sh
python cfht_profile.py mass_grid.txt 256 > path_tests.txt
python profile_summary.py path_tests.txt
python cfht_profile.py rings 128 > ring_tests.txt
python profile_summary.py ring_tests.txt
```

The path test uses the 28 winning optimizer states. The ring test uses 36 directions at each of six separations. For each position and reference omission, inject 6% and 9% secondary light into copies of the omitted trailed star. Perturb the primary location independently in each exposure by up to 0.4 pixel per coordinate. Use the same set of translated background tracks across positions with independent approximate shot noise for the sum of both components. Reference stars contain their own residuals. For the actual images and for every trial, refit center, amplitude and background separately under both single and fixed-pair hypotheses. Six Gauss–Newton steps are used, with displacement updates limited to 0.4 pixel per coordinate. Compare the reduction in weighted squared error on adding a secondary. The numerical columns are reference, mass floor and Gemini limit (or radius and position angle), ratio, separation in arcsec, measured improvement, median simulated improvement, lower-tail count and sample size. Counts repeated across templates, offsets and ratios are dependent.

### Additional DECam cross-checks

The public [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/) has processed Dark Energy Camera images identified through the SSOIS query. Run the following with astropy, after generating `mass_grid.txt` as above. Six full focal-plane images require about 1.9 GB. Each download is checked against its archive MD5. Repeating the first command picks up completed files from the cache.

```sh
python decam_nt.py 6
python decam_check.py 6
python decam_trials.py 6 mass_grid.txt > decam_tests.txt
python decam_summary.py decam_tests.txt
```

The file selection includes examples from DECaLS and DELVE at different epochs. A catalog pointing can fall in a detector gap. Use topocentric Horizons coordinates and rates for W84, transform to each detector, and compare with local Gaia DR3 stars. The 2017 field has a bright star about 9″ away. Its background gradient skewed the initial fit. After diagnosing this problem I added a rejection rule for centroid residual above one pixel or widths differing from the stellar medians by over 40%.

At the remaining positions, project out the empirical trailed profile, two position derivatives and a background plane. For each of four omitted reference stars, compare the result with a shifted copy at the limiting path's predicted offset. Use noise from up to 2,048 local blank positions. Each test row gives exposure index (order in decam_nt.py), star index, assumed ratio, mass floor, 2009 radius limit, east and north in arcsec, measured coefficient, standard deviation on blank sky, lower-tail count and number of samples. The flux normalization, stellar interpolation, omitted source shot noise and low signal limit this comparison. Multiple models predict almost the same position in an image. These are checks of particular paths and provide no direct satellite astrometry.

### Direction of excess light

Run `python nt_fetch.py && python nt_second.py && python skew.py` with the same dependencies as verify_nt.py. To include comparison images, run `python webb.py && python prism.py && python grating_refs.py && python skew.py --controls` after the target commands. The three output pairs give position angle in degrees east of north and magnitude in pixels cubed for Gaussian widths 1.5, 2 and 2.5 pixels respectively.

Use the median 3.4–4.1 μm image. Find the peak after smoothing with a 0.6 pixel Gaussian. Require a central peak within six pixels, full coverage through five pixels and peak signal above 40 robust sky deviations. Subtract the median sky at radii 6–9 pixels. In a fixed five-pixel disc around the peak, iterate the Gaussian-weighted center and require convergence within 0.0001 pixel by step 100. Average each displacement vector times its squared length using the same normalized weights. Opposite points cancel in a symmetric image. This vector has no assumed position angle or binary separation. The outer pixels have considerable leverage, so compare the widths and inspect the controls before interpreting it.
