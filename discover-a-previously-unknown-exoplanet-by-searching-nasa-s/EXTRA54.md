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
