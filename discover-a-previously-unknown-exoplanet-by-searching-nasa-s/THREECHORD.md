# Would the inner dip itself change duration?

**The shallow TOI-1438 dips do not favor a change.** The system has two known transiting planets. We have been testing a possible additional object inside them. If that object tilts the known orbits, their pull should also move its transit path across the star. This provides a consistency test conditional on the dips occurring on this star.

### Test on the shallow signal

Start at the [previously fitted](TOI1438.md) period, center, radius and impact parameter. Use the [same 285 clean local windows](chordinner.csv.gz), with 39,903 two-minute measurements within 0.098 day of the original predictions. Model the loss with the ring integration from the [duration test](DURATION.md), quadratic limb darkening with coefficients 0.4 and 0.2, and six samples per exposure. Only the impact parameter is allowed to move with time. In a second version also fit an overall scale. Weights for both products come from corrected out-of-transit scatter.

On a [grid](innerprofile.csv) from −0.120 to +0.120 stellar radii per year with step 0.002, all four variants prefer zero drift. This profile conditions on the timing and shape selected using these same dips. It is a sensitivity check, with no independent discovery significance. The column named windows counts individual two-minute samples and n counts distinct transits.

### Three coupled paths

I added a hypothetical body on this path to the [two-planet torque model](TORQUE.md). The gravity calculation now includes both directions of all three interactions and checks conservation of angular momentum projected along our line of sight. I kept pairwise inclinations within 12° and scanned the orientation of the inner orbit in steps of 0.1° and c in steps of 0.025° relative to b. Both signs of the impact parameter of the proposed object and of c are included.

These are [best improvements](threechord.csv) in weighted squared error over three constant paths, at nominal b and c masses. The inner dip is included in every row, even when treated as a massless tracer. Only its dynamical effect changes. Its light loss scale can vary between models.

| Trial Earth masses | Gain on b and c | Gain on shallow signal | Total gain | Largest pairwise angle |
|---|---:|---:|---:|---:|
| 0 | 4.17 | 0.00 | 4.17 | 6.6° |
| 0.5 | 6.05 | −1.04 | 5.01 | 12.0° |
| 1 | 7.38 | −1.04 | 6.34 | 12.0° |
| 2 | 8.46 | −0.91 | 7.55 | 10.7° |

The Earth-mass trial moves the inner impact parameter by about +0.021 per year and gains only 2.17 units overall relative to the tracer. The best geometry lies near the imposed inclination limit. Changing the assumed masses of b and c by 20% in opposite directions shrinks that gain to about 1.43. The scores are too sensitive to the chosen geometry, stellar properties and noise assumptions to infer a mass. No timing or velocity likelihood is included here.

For comparison with the earlier test of c, [284 of 499 sector resamples](chordnull1.csv) produce a larger improvement than the 0.40 measured for b alone. The 285/500 value includes the observation. There is little evidence that the duration of b has changed.

### Reproduce

Run these in the challenge directory after installing the README packages.

```sh
python chordinner.py
python chordnull.py 1 499
```

To rebuild the inner windows from the archive first, run `python transit1438.py` and then `python chordinner.py --save`. The torque profile for b and c can be regenerated with `python torque1438.py`.
