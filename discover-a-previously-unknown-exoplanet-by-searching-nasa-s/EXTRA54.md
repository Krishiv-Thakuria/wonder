# A prospective test within the remaining host sample

Use the remaining 61 host rows from additional.tsv. We admit all 54 with at least ten available sectors in the [archive manifest](more61.txt). For each star hold back the earliest quarter rounded down. The [split](split54.csv) records how many held files were absent from the search cache before retrieval of those sectors. In 36 fields every held light curve was absent. This is not a claim that nobody has seen those photons before.

The training program reads only later sectors. Search 0.75 to 25 days with the same broad grid, using both signs and retaining five sequences each. The held program opens the recorded predictions from the repository and measures the earlier data at those exact centers. Use nearby local depth relative to robust scatter within each held sector, capped at four per event. Sum signed scores divided by square root of event count. The control uses the same sign convention for increases in light. Recompute after dropping the best held event.

The test rule posted before examining these held observations requires a training score of at least 5.5, five or more held events, a held score of at least 3 and a score after dropping one of at least 2. A pass will flag a lead for investigation. This rule is not a statistical validation.

    python extended.py
    c++ -O3 -std=c++17 resonant.cpp -o resonant
    python prescreen54.py

The held script needs the full predictions54.csv produced by the training program.

## Separate full-frame measurements

Before a separate check, archived the three predictions in [extras54.csv](extras54.csv). These sectors are outside both training and held two-minute file sets. [QLP measurements](extra54events.csv) give two positive depths toward TIC 317597583 at 4.57377 days in sector 19. The raw mean is 196 ppm and corrected mean 200 ppm. However, the period appears in both the sector 14–78 and 14–86 TESS pipeline lists. Do not call it an overlooked period. TIC 278683844 at 17.9799 days gives −13 ± 37 ppm raw and 19 ± 31 ppm corrected in 14 extra windows. No QLP product was retrieved for TIC 293954617 in sector 74. The [catalog extract](notices54.csv) is limited to available TCE files in this check and is not exhaustive, particularly for southern stars.

    python extras54.py
    python catalogs.py
    python archive1438.py
    python notices54.py

## Frozen evaluation

The [540 predictions](predictions54.csv) were committed in [fbd2517](https://github.com/Krishiv-Thakuria/wonder/commit/fbd2517407b195193a5b462bb83dfd2947011582) and posted as R85 before the held evaluation. The earlier sectors give [three passing dips and six passing rises](held54.csv). Of 270 predictions in each direction, 151 dips and 168 rises met both the training and held-count requirements.

All passing dips are on TIC 293954617. Their periods are multiples of 1.4068 days. The corresponding increases in light are stronger, including 22 positive rises in 22 windows at 2.8137 days. That pattern requires an explanation beyond a simple planetary transit. The other passing rise is on TIC 391903064. None of the 36 fields with fully uncached held files passed in the dip direction.

TIC 317597583 reached 2.80 on eight held windows at 4.57377 days, below the predetermined threshold of 3. Its separate FFI measurements are interesting but do not modify the rule. The pipeline had already flagged this period, and the existing TOI has another period. No new candidate qualifies from this screen.

    python held54.py

## Search with all dates available

This exploratory search reuses the earlier observations. It cannot verify the predictions independently. Use a fresh working directory for this group of stars, especially for the per-target folders broadgrid and retest.

    python extended.py
    c++ -O3 -std=c++17 resonant.cpp -o resonant
    python full54.py

The [full grid](grid54.csv) retains twelve distinct peaks per sign per target. At a score of six, 75 of 648 dips and 68 of 648 rises passed. Recheck the first four and all peaks scoring six or higher using the two-minute cadences. Drop the strongest individual event in each flux series, divide each new mean by its original standard error and take the weaker result. The [resulting ranking](retest54.csv) has two of 247 dips and five of 240 rises above six. These are ranking statistics after selecting the periods, with no correction for the number of trials.

* TIC 293954617 has a dip at 1.40685 days scoring 8.50, with a rise scoring 11.94 at the same period about 2.8 hours later.
* TIC 317597583 shows a 9.14764-day peak scoring 6.96 with 24 of 25 corrected depths positive and mean depth 203 ppm. This picks out alternate dates of the 4.5738-day pipeline signal in the earlier analysis. The shorter period ranks higher in the original grid, 8.65 versus 6.60.

Neither supplies an independent new candidate.

## Which signals follow the background?

![Effect of local background subtraction on two apparent signals](outer54.png)

In all 23 target pixel files, take the mean flux per pixel within three pixels of the target. For a comparison take the median of the fainter half of the pixels outside that circle at each time. The selection of faint pixels uses the time median of each pixel. Fit local baselines and pointing terms to the original aperture and then to the aperture minus this comparison. The TESS pipeline has already applied a background estimate. This is a test for residuals.

* **TIC 293954617 (TOI-1430).** At the apparent 2.81366-day dips the inner region loses 0.27 ± 0.04 electrons per second per pixel. The faint pixels lose 0.28 ± 0.03. The proposed dip drops from 113 ± 15 to −4 ± 12 ppm in 92 windows. The dip halfway between drops from 68 ± 11 to 3 ± 12 ppm, covering the 1.4068-day repetition. A much larger brightening about 2.9 hours later shrinks from 372 ± 34 to 28 ± 20 ppm. Meanwhile the known 7.434-day transit remains at 651 ± 25 ppm. Reject the extra signal as a target transit. The precise cause of the common variation remains unknown.
* **TIC 317597583 (TOI-1630).** The 4.57377-day dip remains at 133 ± 25 ppm over 51 windows after subtraction. The known transit also remains. In the separate [light-curve fit](extras_source.csv) the alternating corrected depths are 129 ± 36 and 191 ± 25 ppm. The test displaced by 2.9 hours overlaps a flank of the main window and can show opposite-sign leakage. These results justify examining the pipeline detection but do not establish a new planet or a host.

The quoted uncertainties are event-scatter standard errors. See [summary](outer54.csv), [individual fits](aperture54.csv), [TOI-1430 aperture sizes](pixels293954617.csv), [TOI-1630 aperture sizes](pixels317597583.csv) and [S3 checksums](stamps54.txt).

    python extras_source.py
    python retry54.py
    python pixels54.py
    python aperture54.py
    python plot54.py

The downloader checks the hash of each file against its S3 object tag. Rerun after an interrupted connection. Python 3.11 or newer is required for the file digest helper.
