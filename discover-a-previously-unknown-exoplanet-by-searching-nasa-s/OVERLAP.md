# Do the two sequences explain the same window?

![Overlap with one common baseline](overlap.png)

The main [TOI-4298 analysis](UPDATE.md) excludes the joint window. Here I trained one shared trapezoid on the 12 separated short events and a second on the five separated long events. Long events have individual time offsets. The final long center is extrapolated from the last three separated long times. The short sequence uses one linear ephemeris. The forecast places the short event about two hours before the long one. This is a retrospective check because the data appeared in the preliminary search.

The plot uses a shared local baseline fitted with both predictions. Formal comparisons refit the baseline separately for each hypothesis. The first corrected-flux fit gives predicted depths 267 and 451 ppm. With both centers fixed, fitting depths on the overlap yields 259 and 421 ppm. [All eight fits](overlap.txt) across two baseline widths, two polynomial degrees and two flux products give 227–278 ppm for the short sequence.

A more permissive single event can absorb much of the extra dimming by starting earlier and going deeper. When long center and depth float in both models, the improvement from including the fixed short prediction drops to 2.0–4.5 units of white-noise chi-square. That modest preference is sensitive to correlated noise and shape uncertainty. I keep the overlap out of the primary evidence.

```sh
python products.py lead.txt
python overlap.py
```
