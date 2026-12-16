# Gravity makes the extra Kepler-196 clock harder to explain

I would give this lead less weight. The [22.916-day dip](K196FIELD.md) appears close to Kepler-196 in the camera. But the [known inner planet](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-196%20b) takes about 20.74 days to orbit the star. An object on the proposed orbit would pass it every 218 days. In the examples below, the predicted changes to their transit times make the measured light curves fit worse than separate regular schedules.

![Simulated timing changes for two close orbits](k196gravity.png)

## Circular starting states

I simulated the host, b and one proposed object. Each pair starts with circular two-body velocities relative to the star at BKJD 842. I adjusted four parameters to reproduce both mean periods and transit epochs after integration. The calculation adopts 0.84 solar masses for the star from the [input catalog](dawnmasks.csv). The planet masses are illustrative. An independent calculation in inertial coordinates reproduces all 132 simulated times in the plotted case within 0.012 minutes. The plot uses the RMS shift at epochs represented in [the pixel analysis](k196events.csv).

The example assigns three Earth masses to b and half an Earth mass to the proposed object. It gives RMS deviations of 7.2 and 40.3 minutes. I compared these simulated timings to regular schedules with the same transit widths. The test fits one depth per object and an independent local trend in each window. I used aperture and corrected light, with straight and quadratic trends. Each comparison uses 44 windows around transits of b and 38 around the proposed object. The reference timings for the trial were picked in a search for periodic dimming. This favors a regular pattern by construction.

| Comparison with regular schedules | Change in fit score for b | Change for trial |
|---|---:|---:|
| Fixed mean periods and epochs | −31.5 to −29.6 | −11.0 to −9.0 |
| Also adjust a linear timing trend | −30.6 to −28.5 | −14.7 to −11.9 |

Higher scores indicate better fits. Scores are squared weighted template responses. Separate results use correlated data. They are not likelihood ratios for planetary origin. The second test allows a small extra linear correction to each predicted time series without reintegrating the orbits.

The [grid](k196timing.csv) includes 123 mass pairs. The solver converged at 83, including all 63 with mass of b up to five Earth masses. I used those 63 for the light-curve comparisons. Zero mass is a timing control. Failure of this solver at higher masses does not establish instability. [Simulated centers](k196centers_model.csv) · [Fixed comparisons](k196compare.csv) · [Sensitivity to timing adjustment](k196adjust.csv)

## Slightly eccentric starting states

For each of two choices for b I included the circular solution and sampled 1,024 additional eccentricity and orientation pairs. Each starting eccentricity ranges up to 0.03. The proposed mass remains half an Earth mass. I again matched mean periods and epochs, using fixed duration templates in the photometry.

| Assumed b mass in Earth masses | Solver failed | Timing exceeded analyzed window | Compared | Best combined change across reductions |
|---|---:|---:|---:|---:|
| 3 | 568 | 110 | 347 | −15.5 |
| 5 | 780 | 79 | 166 | −22.0 |

None of the **513 compared models** improves the combined score of the two regular schedules. This comparison sums the two individual scores as a diagnostic. The individual windows can overlap. Many starts failed the numerical fit or the timing window limit of 375 minutes. Neither outcome counts as evidence against a planet. [Model parameters](k196ecc.csv) · [Individual scores](k196eccscore.csv)

## Limits and reproduction

The simulations leave out the other known planets, allow no mutual inclination, fix the observed transit widths and do not address long-term stability. Additional eccentric configurations, other phases and lower masses remain possible. The signal also missed the original [search threshold](QUARTERS.md). The results warrant caution and leave the physical question open.

    python k196gravity.py
    python k196ecccheck.py

For the direct comparison after downloading the Kepler group two training and comparison data in [the survey](CURVE.md), run the following. Use the published table of pixel event times.

    c++ -O3 -std=c++17 -shared -fPIC k196force.cpp -o k196force.so
    python k196timing.py
    python k196verify.py
    python k196compare.py
    python k196adjust.py
    python k196ecc.py
    python k196gravity.py
    python k196ecccheck.py
