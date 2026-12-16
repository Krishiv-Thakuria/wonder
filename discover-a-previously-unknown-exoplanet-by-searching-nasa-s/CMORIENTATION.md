# Correction to the direction labels in the CM Draconis search

I found a sign error when adapting the first search to more binaries. **The directions in the six-minute search are reversed relative to the two-minute tests.** The period, epoch and direction as evaluated in each published test were fixed before retrieving the test data. I repeated the direct position checks for all 216 trials. All four passes reproduce. This correction concerns which search generated each proposal. It does not change the later physical orbit fits or the separate [sector 56 predictions](CMRESERVE.md).

## Where this happens

For a forward-moving object the predicted conjunction epoch, modulo the orbital period, is the exposure time **minus** the planet phase required to cross the star, expressed as a time. The [original scanner](cmfold.cpp) adds that interval for a positive flag. It still searches both signs. The [two-minute test](cmjudge.py) instead uses positive for forward motion. The original analysis thus passed each directional proposal to the opposite track. The two stars have similar masses, so flipping the track nearly exchanges them.

I computed the exact angular offsets in Python, then counted the contributions to each original winning phase bin. The [72 coarse scores](cmorientation.csv) match to within 4 × 10⁻¹⁵ using the corrected mapping.

| Period, days | Direction of original search | Six-minute score | Direction in frozen test | Held score at central period |
|---|---|---:|---|---:|
| 27.933203 | Forward | 14.34 | Reverse | 14.31 |
| 27.931439 | Reverse | 13.22 | Forward | −0.37 |

The [original test](CMTEST.md) stays frozen. Evaluating a new direction at an already tested epoch would use the same data again. The [dynamical analysis](CMORBIT.md) evaluated both directions independently of this scanner. The evidence for a direction is still model-dependent.

## Synthetic planets

I also repeated the [four full injection searches](forward_cmphysics.csv) with the search direction matching the simulated forward motion. All four 1.25 Earth-radius injections again landed in the top two dimmings among 137,903 periods, with ranks 1, 1, 1 and 2 in order of increasing period. The [rankings](forward_cmphysics_peaks.csv) are a sensitivity check for this one binary.

Run after fetching both sets of CM Draconis two-minute light curves as in [the original study](CMDRA.md).

    c++ -O3 -std=c++17 cmfold.cpp -o cmfold
    python cmorientation.py
    python cmorientation.py --inject

For reproduction, I retained the original scanner and labels in the archived predictions. New forward-motion searches must pass the negative direction to that executable.
