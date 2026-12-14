# A prospective test within the remaining host sample

Use the remaining 61 host rows from additional.tsv. We admit all 54 with at least ten available sectors in the [archive manifest](more61.txt). For each star hold back the earliest quarter rounded down. The [split](split54.csv) records how many held files were absent from the search cache before retrieval of those sectors. In 36 fields every held light curve was absent. This is not a claim that nobody has seen those photons before.

The training program reads only later sectors. Search 0.75 to 25 days with the same broad grid, using both signs and retaining five sequences each. The held program opens the recorded predictions from the repository and measures the earlier data at those exact centers. Use nearby local depth relative to robust scatter within each held sector, capped at four per event. Sum signed scores divided by square root of event count. The control uses the same sign convention for increases in light. Recompute after dropping the best held event.

The test rule posted before examining these held observations requires a training score of at least 5.5, five or more held events, a held score of at least 3 and a score after dropping one of at least 2. A pass will flag a lead for investigation. This rule is not a statistical validation.

    python extended.py
    c++ -O3 -std=c++17 resonant.cpp -o resonant
    python prescreen54.py

The held script needs the full predictions54.csv produced by the training program.
