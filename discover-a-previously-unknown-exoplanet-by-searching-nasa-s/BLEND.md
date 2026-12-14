# Which star dims in the TOI-4298 field?

The 9.995-day sequence favors the bright target **when accounting for pointing motion**. The dependence on that correction prevents a secure assignment. See the [measurements](blend.txt) and [timing correction](UPDATE.md).

I compared the nominal target with Gaia DR3 4967249906843757568 at (35.98641205914, −34.10913237214) degrees, using a fixed neighbor position and the target WCS for each sector. The prediction for a displaced source adds the difference between two [MAST response models](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) to the empirical median image. This approximates the neighboring star's image assuming that the bright target dominates the central pixels. The two templates share a free constant background per image. Depth is fitted jointly across sectors for each position.

| Pointing terms | Short sequence target / neighbor score | Long sequence target / neighbor score |
|---|---:|---:|
| Linear | 34.59 / 24.88 | 36.61 / 21.14 |
| Quadratic | 41.56 / 30.32 | 38.62 / 21.72 |
| None | 6.54 / 13.41 | 13.38 / 13.96 |

Scores measure improvement over zero deficit in a weighted least-squares fit. The weights use local off-event covariance with 20% diagonal shrinkage. Both periods exclude the overlapping event. Both corrected fits favor the target after dropping any single sector. The uncorrected short preference flips when sector 104 is dropped. The long sequence provides a comparison with the same instrument, with no assumption about its origin.

I also added ideal template signals to resampled off-event difference images. With linear pointing correction the short sequence's observed target advantage of 9.7 falls within the central 90% of target simulations (2.7 to 19.3). The simulated neighbor range was −24.1 to −5.0. Overlapping controls, model uncertainty and the absence of injection into raw pixels limit interpretation. These are neither formal odds nor an exclusion of blends. The test cannot separate a close unresolved companion. A spatially resolved transit would help.

Run after installing README dependencies.

```sh
python products.py lead.txt
python pixels.py
python responses.py
python blend.py
```
