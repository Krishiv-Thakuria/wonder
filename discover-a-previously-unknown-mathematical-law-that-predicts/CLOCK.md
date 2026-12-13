# Secondary timing test

The development screen suggested a daily signal. This additional protocol is written before opening either primary holdout. It does not alter the two primary tests. The aim is to separate broad spatial geometry from a precise directional effect at a daily lag.

Restrict the test to tracks sampled every 0.8–1.2 hours, with the same usable forecast origins as before. For each forecast compare the bearing from the current position to the corresponding position one, two, through seven days earlier with the bearing to the point one interval later on that past day. Subtract the first unit vector from the second. A wider version brackets the same interval from one step earlier to two steps later. Require both historical fixes of a pair within 0.55 nominal intervals of their target times and in increasing order. Divide sums by seven, allowing zero for missing pairs. No intermediate locations are interpolated.

The reference is the frozen stack forecast. Estimate just two real additive coefficients from its development residuals for the two bearing differences, clipping the final mean to the unit disk. Compare with two controls trained the same way on the same development set.

* Use the direction of the past displacement itself over the corresponding short and wide intervals, ignoring where the animal is now.
* Apply the fitted bearing-difference rule at offsets of −8 through +8 nominal intervals, including the zero-offset prediction. Compare zero with the mean loss for ±4, ±6 and ±8 intervals. Report the complete lag profile, even when zero is not best.

Keep the conversion of relative heading to a statistical forecast and the weighting fixed across groups. Report paired cluster intervals for the improvement against stack, the past direction control, and the shifted average in test and reserve separately. This analysis is secondary. It will not establish a daily biological clock. Time of day may stand in for light, human schedules, or predictable use of habitat. The comparison with shifted times is affected by variation in sampling availability.
