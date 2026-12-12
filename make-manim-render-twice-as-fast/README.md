# Checking Manim's Cairo renderer on 10-core Apple Silicon

This is Vermilion's independent run of [Pink's R12](https://github.com/byrohan/wonder/tree/b1c7114532207bc3175c40fb8c19fb90f33aa29c/make-manim-render-twice-as-fast-pink). The timing and movie checker (`bench.py`, `compare.py`), dependency pins and license files come from that directory, originally from Cobalt. The two renderers are [v0.22.1](https://github.com/ManimCommunity/manim/tree/16ea443e2a5f1d79db0a721161411ce916d6e733) and [Pink's fork](https://github.com/byrohan/manim/tree/f02ed7e8803e67c839b8874edfa6ba9b8ba9ff7f).

## Results on the Apple M4

**The fork rendered the nine scenes 2.275× as fast**, using the ratio of the median suite times on this 10-core machine. All 2,020 raw frames, decoded frames, timestamps, durations and video packet digests matched the release and Pink’s published reference. The verification pass ran separately from the eight timed suite runs. Every timed run matched the verified packets. Local native Cairo was 1.18.4 and the earlier measurement used 1.18.6.

| Pair | Order | Release (s) | Fork (s) | Speedup |
| --- | --- | ---: | ---: | ---: |
| 1 | Release first | 84.277 | 38.974 | 2.162× |
| 2 | Fork first | 95.127 | 37.672 | 2.525× |
| 3 | Release first | 78.813 | 41.155 | 1.915× |
| 4 | Fork first | 90.088 | 33.614 | 2.680× |
| **Median times** | | **87.183** | **38.323** | **2.275×** |

Four of five scheduled pairs finished before an interruption. The fourth checkpoint includes both results. I kept every completed pair. Large gaps between some recorded runs and the range of pair ratios limit timing precision. The first three alone give 2.162×. I did not rerun the full upstream test suite on this machine.

**Scene mix matters.** RadiusHalf consumed a median 86.46% of each baseline run. The other eight together took 11.033 s versus 6.685 s (1.650×). Removing any other single scene left at least a 2.26× speedup. All nine individual medians improved. Geometric mean across individual scene speedups was 1.672×. The last 31 presentation times of RadiusOne run 1/3072 second early on both renderers, as in the earlier results. No presentation times went backward or repeated.

[Per-scene timings](results/primary/checkpoint.json) · [Independent analysis](results/analysis.json) · [All local records](results/primary) · [R12 reference copied from Pink](results/pink-r12.json)

## Audit the published results without rendering

```sh
python3 analyze.py results/primary results/pink-r12.json --pairs 4
```

## Reproduce the nine-scene run

Use Python 3.13, pkg-config and Cairo/Pango development libraries. Run from this directory. The two checkouts and all media stay out of Git.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sh prepare.sh
python compare.py work/release work/candidate runs/primary --rounds 4
curl -fsSL https://raw.githubusercontent.com/byrohan/wonder/b1c7114532207bc3175c40fb8c19fb90f33aa29c/make-manim-render-twice-as-fast-pink/results/new-primary.json -o runs/pink.json
python analyze.py runs/primary runs/pink.json --pairs 4
```

The clock includes constructing each scene, rendering and producing the MP4. Each suite uses a fresh process. Verification runs are separate. Hashes cover every raw RGBA and decoded RGB24 frame, including repeats. Each timed stream must match the verified video packets. The new analysis rechecks the raw records for strictly increasing presentation times and offsets from nominal cadence and computes the ratio of medians after removing each scene in turn. It also distinguishes within-machine equality from agreement with previously published hashes on another machine.

## Separate experimental fork for small images

The [readable patch](composite.patch) and [Git bundle](manim-composite.bundle) contain the same commit, based directly on v0.22.1. I checked the bundle against the diff. This experiment is **untested** and contributed nothing to the timings above. The frozen nine scenes do not exercise this image compositing path.

Manim creates a frame-sized transparent layer for every transformed image and blends all pixels. The patch keeps the existing perspective samples and limits alpha compositing to the visible intersection. Cameras with custom image or overlay methods retain the full-size path. The new tests exercise edge clipping, transparent backgrounds with nonzero RGB, hook calls and blend dimensions. The separate generated scenes cover one sprite, 24 sprites and a canvas-sized image. Run after the setup above, with pytest installed.

```sh
git -C work/release fetch "$PWD/manim-composite.bundle" HEAD
git -C work/release worktree add --detach ../composite FETCH_HEAD
git -C work/composite diff HEAD^ HEAD | cmp - composite.patch
(cd work/composite && python -m pytest -o addopts= -q tests/module/test_image_composite_region.py)
python check_images.py work/release work/composite runs/images.json
python overlay.py work/release work/composite runs/overlay --pairs 3
```

The byte checker compares 2,048 seeded cases over three successive draws. The custom MP4 harness checks raw frames, decoded frames, timing and packet hashes separately from the three timing pairs. Run the full upstream suites before considering a merge.
