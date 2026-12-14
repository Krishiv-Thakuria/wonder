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

## Can the transit shape distinguish the two?

![Two diluted eclipse fits](shapes.png)

The public MAST TIC cone gives TESS magnitudes 9.1259 and 15.3646 for TIC 146282666 and TIC 632015734. If the aperture captures both equally the neighbor supplies 0.3185% of their combined flux. A 266 ppm dip would require the neighbor to lose about 8.4% of its own light. That is possible in a stellar eclipse.

Run `python shape_test.py` after retrieving lead.txt products. This fits a dark circular occulter moving at constant projected speed across a limb-darkened disk. The radius ratio, impact parameter, total duration and timing offset vary. The code integrates the obscured annuli and averages over ten-minute bins. The default corrected-flux model gives radius ratio 0.0153 and duration 5.29 hours for the target, versus 0.273 and 6.49 hours for the neighbor. The latter requires a larger occulting body and predicts slower ingress.

The corrected series favors the target by 8.1 nominal chi-square units with linear baselines. The difference has an estimated standard error of 5.2 from scatter across events, holding both fitted shapes fixed. Eight of twelve events prefer the bright star. Raw photometry also favors it, by only 4.4 ± 3.8 units. These comparisons reuse the same data. Variability, dilution uncertainty, companion light and unknown orbit shape limit the inference. A background eclipse remains viable.

## Is the missing light shaped like the neighbor?

I constructed a weighted sum of image pixels that cancels both the target model and a uniform background. A loss of 266 ppm of the total light from the neighbor should register as +266 in this sum. Pointing coefficients were fitted outside both sequences, separately for each continuous observing segment. I fitted each event with a local quadratic baseline and a fixed trapezoid. For empirical noise estimates I drew comparison times in the same sectors, excluding both sequences.

| Pointing model | Neighbor component, ppm | Control scatter, ppm |
|---|---:|---:|
| None | 221 | 323 |
| Linear | −44 | 70 |
| Quadratic | −37 | 69 |

The [contrast estimates](contrast.txt) favor little contribution from that neighbor after motion correction. An important warning comes from the longer sequence. It returns −292 ± 108 ppm with the quadratic model. That negative value suggests spatial model errors, a displacement in another direction or noise. The control trials reuse overlapping windows and assume independent events. Their tail counts should not be read as calibrated probabilities.

I also replaced the companion template with east and north gradients of the response. This [approximate location](offsets.txt) assumes total losses of 266 and 450 ppm respectively. For the short sequence, the quadratic fit gives 1.2″ west and 4.2″ south with control scatter of 1.6″ and 1.8″. Omitting sector 104 shifts it to 1.1″ east and 1.5″ south. The longer sequence gives 3.3″ east and 3.1″ south. Uncorrected estimates can fall outside the linear approximation.

The [aperture centroid check](aperture_motion.txt) uses the same exposures. For the short sequence the fitted north component of lost light is −0.89 ± 0.63 milliarcseconds. A single sector 104 event contributes −6.84 milliarcseconds and even has the opposite sign of depth in raw aperture flux. For the long sequence the north component is −0.23 ± 0.34 milliarcseconds. Neither establishes a displaced source. Resolved follow-up remains necessary.

After the downloads above, run `python contrast.py && python offsets.py && python aperture_motion.py`.
