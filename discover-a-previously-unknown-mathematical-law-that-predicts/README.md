# Can recent motion predict an animal's next heading?

**Where the animal has been helps predict its very next move.** In two groups of tracking studies held out during development, adding directions toward eight previous locations cut mean squared heading error by **1.39% and 1.69%** beyond a model of speed, turns, movement state and spatial centers. The improvement appeared in 44 of 52 groups linked by source or species. The tests cover 1,252,511 predictions from 465 tracks in 90 tables, with 70 taxon labels.

**A new biological law remains unproven.** The advantage largely disappears when the forecast skips a step. Reversing the paths preserves much of it. A calculation using many recent locations without their order can do better. Sharing a location error between the input and the target can make the estimate look more accurate. The best-supported conclusion concerns prediction of recorded headings at the observed cadence. The evidence cannot isolate memory from habitat, motion and measurement effects.

[Main findings and equation](RESULTS.md) · [Frozen validation plan](PROTOCOL.md) · [Related research](LITERATURE.md) · [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/discover-a-previously-unknown-mathematical-law-that-predicts)

![Two held-out tests and sensitivity checks](figures/transfer.png)

## Explore or check the result without downloads

Open the local [study explorer](study-explorer.html) in a browser. If viewing on GitHub, download the HTML file first. The explorer contains aggregate scores and source credits only. Change the comparator and time interval to see where the same prediction rule fails. The headline percentages use equal weights by source/species cluster. Table rows show absolute differences in mean squared error.

For an arithmetic check, run the following inside this folder using a standard Python installation. No network access or third-party packages are needed.

```sh
python3 -I -S audit_results.py
```

The checker reconstructs nested means and counts, checks signs and recomputes exact sign-test probabilities. It covers 812 aggregate comparisons. The raw observations, prediction code and bootstrap intervals need separate verification. I also repeated the main fit and scoring from a [fresh checkout](https://github.com/Krishiv-Thakuria/wonder/tree/5c2307857312aea1a5b7baa799f2cb7d8a348e54/discover-a-previously-unknown-mathematical-law-that-predicts) with the cached, checksum-verified inputs. The coefficient file and published main result tables matched byte for byte on this machine. A [separate implementation](independent.py) checked the local and field errors directly from the coordinates. These are internal checks by the author, and outside replication is still needed.

## Evidence guide

Each note links the measurements and gives commands to regenerate them. Only the two contrasts specified in the [protocol](PROTOCOL.md) are primary. Follow-ups on the same data are exploratory.

| Question | What the tests showed |
|---|---|
| [Will a stronger predictor remove the effect?](NONLINEAR.md) | The added direction summary also helped boosted trees in 48 of 52 clusters. |
| [Does location age matter?](ORDER.md) | Reassigning the eight distance scales barely changed accuracy. An unordered set of recent places worked well. |
| [Can ordinary correlations explain it?](SURROGATES.md) | Simulated paths preserving the velocity spectrum reproduced part of the gain. |
| [Which point in a move matters?](DELAYS.md) | Changing the starting point of the target displacement cost much more than changing the ending point. |
| [Does the direction of time matter?](REVERSAL.md) | The same locations also helped reconstruct movement backward. |
| [What does tracking error do?](NOISE.md) | Adding a shared error could turn a loss into an apparent gain. Larger typical steps were more robust. |
| [Does it travel beyond the release?](EXTERNAL.md) | Performance varied in five other public tracking deposits. |
| [Can a mixture of continuation and return explain it?](MIXTURE.md) | A moment-matched mechanism failed on boars, pigeons and carnivores. |
| [Is there a daily signal?](CLOCK.md) | Matching time of day improved predictions. Earlier headings were a competitive shortcut. |
| [What about a full day ahead?](TOMORROW.md) | The additional bearing differences gave little consistent improvement. |
| [Can a shorter formula work?](SHRINKAGE.md) | The best amount of shrinkage differed across sources. A separate duck study gave mixed results. |
| [Can speed predict a soaring bird's next turn?](FLIGHT.md) | Predictions looked promising at four seconds and failed at eight seconds. |

## Reproduce the main tests

Use Python 3.14, Git and curl. The main test needs only the base requirements. From the challenge folder in a checkout, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python fetch.py dev test reserve
```

This downloads only the 147 trajectory tables (~708 MB, cached under `data/`) from [MoveBench v1.0.0](https://data.csail.mit.edu/movebench/getting-started.html). Each bounded range is checked against the corresponding ZIP member name, length and CRC. [studies.csv](studies.csv) gives the split, data credits and source DOI links where supplied. Please cite the tracking teams as well as [Kay et al., MoveBench](https://arxiv.org/abs/2609.15780) following the [citation guide](https://data.csail.mit.edu/movebench/citations.html). The observations are not redistributed here. This is a new analysis of the trajectories, separate from the official MoveBench prediction task and splits.

The three disjoint groups of 49 tables were chosen from the [public metadata](https://data.csail.mit.edu/movebench/assets/study-table-data.js) before examining outcomes. The first Acácio CSV header and sample rows used to check the schema belong to development. Group by the transitive closure of shared species name (first two words), first study ID token and source DOI. Shuffle those components with seed 413, sort largest first and assign to the smallest group, forcing Acácio into development. See [catalog.py](catalog.py) for the one-time build from the metadata JS and release ZIP directory. The pinned CSV is sufficient for reruns. The test and reserve files were excluded until the initial protocol and coefficients were fixed. The exploratory follow-ups explicitly reuse them.

## Development workflow

```sh
python -m unittest -q
python screen.py
python profile_kernel.py --output profile.csv
python devfit.py
```

The screen compares projected directional means leaving one source/species cluster out at a time. The profile explores 252 alternative distance kernels. Both scripts use development data only. The initial development screen used a subset of the tables while others were in transit. Scripts without `--partial` require all development tables. The profile uses a more detailed local model than the final equation to examine sensitivity.

The first third of **each** time-ordered track calibrates a local scale, cadence and mean turn cosine. The hidden Markov benchmark fits lognormal lengths and signed von Mises turns in two states with up to 30 EM iterations per animal, then filters forward. It never smooths held-out states. Transfer to a new study requires a calibration prefix for each animal. Both the simple models and complex comparators see the same forecast origins. Tests cover heading signs, dateline crossing, cadence, missing fixes, information leakage, time offsets, aggregation, and a brute-force check of the hidden-state posterior.

## Held-out evaluation

[PROTOCOL.md](PROTOCOL.md) specifies the equation, baselines, weighting, exclusions and primary tests. The published `coefficients.json` allows direct evaluation without fitting the model again.

```sh
python evaluate.py test main double gap
python evaluate.py reserve main double gap
python inference.py test reserve
python independent.py test reserve
python plot_results.py contrasts taxa
python study_explorer.py
python -I -S audit_results.py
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
