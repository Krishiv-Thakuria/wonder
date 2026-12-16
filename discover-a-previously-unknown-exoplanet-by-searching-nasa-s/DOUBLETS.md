# Using the delay between two dips to predict another transit

A planet can cross one star and then its companion during a single passage. At each crossing we can estimate where the planet was on the sky from where that star was. The separation between those positions divided by the time between dips estimates the projected speed. A circular orbit relates that speed to the orbital period. This gives a way to look for the next pair, even when the interval between the two dips changes radically from one orbit to the next. See [Kostov et al. on multiple transits in one conjunction](https://arxiv.org/abs/2008.02756) and [TIC 172900988](https://arxiv.org/abs/2105.08614).

## Data split

Using [Oddo et al.](https://doi.org/10.3847/1538-4357/ae0c0f) with the [corrected table of identifiers and coordinates](https://doi.org/10.3847/1538-4357/ae82f4), I applied the [earlier double red dwarf cuts](TWINS.md) to stars brighter than TESS magnitude 13.5, excluding CM Dra and systems in the fast, twin and detached binary searches. I computed nominal camera coverage with tess-point. Between sectors 27 and 109, 43 more binaries have at least four nominal visits after requiring a five-pixel margin. This sample is based on the existing stellar catalog. I have not checked every target for a previously reported signal. An [earlier search of red dwarf binaries](https://arxiv.org/abs/2610.22625) included a single-transit search in the same catalog.

[The observing plan](doubletlist.csv) assigns 158 visits to learning the binary clocks and looking for pairs. I set aside the last two nominal visits for each target, 86 in total. The [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) may lack files for some of these. A missing visit stays missing. I use its revised timestamps for sectors 74–79. The archive reports a separate timing problem in sectors 99–104. Flag these sectors and check the mutual stellar eclipse times before attributing a small offset to the outer orbit. The cuts and assignments use no flux from the reserved visits in this analysis. Photometry used by the published stellar catalog can overlap either set.

## Reproduce

Use the scripts and input lists in this directory with NumPy, SciPy, Astropy, requests and tess-point. The [selection and retrieval code](doubletlist.py) downloads and checks the three stellar tables and saves a small local cache for the public QLP light curves. Use the deposited list for exact sector assignments.

    python doubletlist.py plan
    python doubletlist.py train

Initial work uses only the listed training sectors. Predictions and comparison criteria will be recorded before retrieving the reserved observations.

