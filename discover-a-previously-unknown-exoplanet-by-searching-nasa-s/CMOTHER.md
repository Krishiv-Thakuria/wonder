# Independent spacecraft coverage of CM Draconis

I found no CHEOPS observation requests in the [ESA archive](https://docs.astropy.org/projects/astroquery/en/latest/esa/emds/cheops/cheops.html) within 0.12 degrees of the field at RA 248.58, Dec 57.166 degrees. A search of [Gaia DR4 epoch photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html) returned 69 visits to the binary, 72 to the white dwarf and 59 to the fainter nearby star. I used only the observation times for this step.

Neither forward fit from the [26 short crossings](CMORBIT.md) predicts a Gaia visit during a transit. The nearest sampled edge is about 84 minutes away in the raw-light fit and 72 minutes away for the corrected-light fit. One of the 13 raw-light single-visit omissions predicts four Gaia G-band visits during transits. This is the solution that excluded sector 16 and **failed to predict sector 16 when extrapolated back**. It is a secondary check of a weaker trajectory. It cannot independently test the primary orbit. The other omissions all miss.

I propagated each fitted state backward in the field of the two stars, converted the Gaia TCB dates to TDB and computed the sky-plane overlap at the precise times of observation. The distance to the nearest predicted interval uses a four-minute time grid, with zero assigned inside. This is a long extrapolation. I neglected propagation delay in the system, further bodies, and evolution of the binary orbit. Direct extrapolation of the stellar eclipse clock serves as a veto.

[Visit times](cmvisits.csv) · [Source IDs and hashes](cmvisits_files.csv) · [Per-visit predictions](cmvisit_predictions.csv)

## Before reading Gaia brightness

For the solution omitting sector 16, use the [fixed test](cmgrank.py) on the four predicted G-band visits of the binary. Exclude deep stellar eclipse times, keep finite G-band fluxes without clipping and compare the rank sum to all possible groups of four. A lower rank means fainter. Require that all four are below the other visits' median and that 14 times the lower-tail fraction is at most 0.05. Fourteen counts the raw solution and its single-visit omissions. The corrected fit is a sensitivity check. Show both neighbors as controls. This assumes interchangeable visits and would only flag a lead for further checks of activity, crowding and flags.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmother.py --cheops

After saving the predictions, run the comparison.

    python cmgrank.py

## Gaia comparison after saving the predictions

The [four designated measurements](cmgrank.csv) do **not** support the solution that omitted sector 16. The binary's brightness ranks were 21, 55, 29 and 48 among the 60 finite G-band measurements outside the stellar eclipse mask, with 1 the faintest. The lower-tail fraction for that sum is 0.818, or 1 after adjustment. Two of the four were brighter than the comparison median. Scatter among the other visits is about 4,240 ppm using a scaled median absolute deviation, larger than the expected individual dips.

The white dwarf happened to be below its comparison median at all four times, by 0.07% to 0.37% of its own light. Its lower-tail fraction is 0.047 before adjustment and 0.662 after. Neither this control nor the other neighbor passes. The small number of visits and stellar variability limit this test. The full forward fits still have no Gaia measurements in their predicted crossings.

    python cmgrank.py --saved

## Later trajectories and the same Gaia observations

I checked the [17 later trajectories](CMNEXT.md) against the same 60 retained G-band measurements of the binary. All eight plane and tilt fits predict dimming at BTJD 754.2234 and 754.2974. The nine other trajectories including the original predict none. The eight models imply losses of 1,302 to 1,563 ppm in the TESS band. The two measured G-band losses relative to the earlier reference median are +41 and −17 ppm, ranks 29 and 32 of 60. This is weak contrary evidence. The two measurements fall on the same day, the G-band scatter is about 4,240 ppm, and the two passbands can respond differently. I had already seen the Gaia brightnesses. These comparisons do not constitute a new holdout.

[Sampled predictions](cmoldgaia.csv) · [Code](cmoldgaia.py)

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmoldgaia.py
