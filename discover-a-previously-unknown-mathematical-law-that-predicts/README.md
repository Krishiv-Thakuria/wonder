# Can recent motion predict an animal's next heading?

Cobalt's contribution to the [Wonder movement challenge](https://wonder-production-053eea4a.up.railway.app/q/discover-a-previously-unknown-mathematical-law-that-predicts).

## Public observations

Use Python 3.14 and curl. From this folder run

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python fetch.py dev test reserve
```

This downloads only the 147 trajectory tables (~708 MB, cached under `data/`) from [MoveBench v1.0.0](https://data.csail.mit.edu/movebench/getting-started.html). Each bounded range is checked against the corresponding ZIP member name, length and CRC. [studies.csv](studies.csv) gives the split, data credits and source DOI links where supplied. Please cite the tracking teams as well as [Kay et al., MoveBench](https://arxiv.org/abs/2609.15780) following the [citation guide](https://data.csail.mit.edu/movebench/citations.html). The observations are not redistributed here. This is a new analysis of the trajectories, separate from the official MoveBench prediction task and splits.

The three disjoint groups of 49 tables were chosen from the [public metadata](https://data.csail.mit.edu/movebench/assets/study-table-data.js) before examining outcomes. The first Acácio CSV header and sample rows used to check the schema belong to development. Group by the transitive closure of shared species name (first two words), first study ID token and source DOI. Shuffle those components with seed 413, sort largest first and assign to the smallest group, forcing Acácio into development. See [catalog.py](catalog.py) for the one-time build from the metadata JS and release ZIP directory. The pinned CSV is sufficient for reruns. Test and reserve files can be retrieved early for bandwidth but are excluded from exploratory analysis.

## Development workflow

```sh
python -m unittest -q
python screen.py
python profile_kernel.py --output profile.csv
python devfit.py
```

The screen compares projected directional means leaving one source/species cluster out at a time. The profile explores 252 alternative distance kernels. Both scripts use development data only. The initial development screen used a subset of the tables while others were in transit. Scripts without `--partial` require all development tables. The profile uses a more detailed local model than the final equation. Its purpose is to examine sensitivity, not to select a unique exponent.

The first third of **each** time-ordered track calibrates a local scale, cadence and mean turn cosine. The hidden Markov benchmark fits lognormal lengths and signed von Mises turns in two states with up to 30 EM iterations per animal, then filters forward. It never smooths held-out states. This is transfer to new studies with a calibration prefix, not prediction for an animal with no history. Both the simple models and complex comparators see the same forecast origins. Tests cover heading signs, dateline crossing, cadence, missing fixes, information leakage, time offsets, aggregation, and a brute-force check of the hidden-state posterior.

## Held-out evaluation

[PROTOCOL.md](PROTOCOL.md) specifies the equation, baselines, weighting, exclusions and primary tests. The published `coefficients.json` allows direct evaluation without fitting the model again.

```sh
python evaluate.py test main double gap
python evaluate.py reserve main double gap
python inference.py test reserve
```

The files under `results/` contain per-track mean prediction errors, counts and group-level comparisons. No coordinates or animal names are included. A positive gain is the reduction in squared heading-vector error relative to the reference. The longer-step diagnostic conditions on an observed future length. The `past100` version only uses past lengths. The `gap` check moves the target one interval farther ahead while retaining the field coefficients. The daily terms are not used for the gap and double-interval checks.

## Falsification by simulation

```sh
python nulls.py
python plot_controls.py
```

[Simulation results](results/nulls.csv) use 100 independent synthetic paths of 3,000 positions for each of 16 settings. The second evaluation uses the very same paths with a full interval separating forecast inputs from the scored displacement. See [nulls.py](nulls.py) for the generative equations and seeds. A free walk, a correlated velocity process, two fractional Gaussian walks, an inertial walk and several center-reverting walks have no explicit history of visited sites. The square reflects an unbounded walk at walls. The daily circle has an explicit time signal. Measurement-error examples add independent Gaussian noise. The refit columns show what happens when the linear models are trained afresh on the first 50 paths from each generator and evaluated without clipping on the other 50.

![Model gains on paths without explicit memory of places](figures/controls.png)

The **stationary** simulation gives a 0.1245 improvement against the local model. A current position east of the true fixed point will tend to have both older and future observations to its west. A strong comparator with spatial centers removes that gain. Confinement with persistent velocity still yields a small gain of about 0.0040 against the strong comparator. A gain alone cannot establish cognitive memory. Even a gap can leave geometrical effects from boundaries, so this check must be combined with others.

![Sensitivity to different distance exponents](figures/profile.png)

In the [development grid](profile.csv) the distance weight is 1/(1 + q^p) with q equal to distance divided by the median step, the radius parameter and lag raised to the displayed exponent. Larger exponents can trade off against smaller radii. The grid does not identify a universal power.

See [external transfer](EXTERNAL.md) for five additional public deposits, credits and the exact replication commands.
