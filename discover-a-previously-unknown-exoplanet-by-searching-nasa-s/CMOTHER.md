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
