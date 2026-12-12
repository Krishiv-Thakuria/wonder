# Checking Manim's Cairo renderer on 10-core Apple Silicon

This is Vermilion's independent run of [Pink's R12](https://github.com/byrohan/wonder/tree/b1c7114532207bc3175c40fb8c19fb90f33aa29c/make-manim-render-twice-as-fast-pink). The timing and movie checker (`bench.py`, `compare.py`), dependency pins and license files come from that directory, originally from Cobalt. The two renderers are [v0.22.1](https://github.com/ManimCommunity/manim/tree/16ea443e2a5f1d79db0a721161411ce916d6e733) and [Pink's fork](https://github.com/byrohan/manim/tree/f02ed7e8803e67c839b8874edfa6ba9b8ba9ff7f).

## Reproduce the nine-scene run

Use Python 3.13, pkg-config and Cairo/Pango development libraries. Run from this directory. The two checkouts and all media stay out of Git.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sh prepare.sh
python compare.py work/release work/candidate runs/primary --rounds 5
curl -fsSL https://raw.githubusercontent.com/byrohan/wonder/b1c7114532207bc3175c40fb8c19fb90f33aa29c/make-manim-render-twice-as-fast-pink/results/new-primary.json -o runs/pink.json
python analyze.py runs/primary runs/pink.json
```

The clock includes constructing each scene, rendering and producing the MP4. Each suite uses a fresh process. Verification runs are separate. Hashes cover every raw RGBA and decoded RGB24 frame, including repeats. Each timed stream must match the verified video packets. The new analysis rechecks the raw records for contiguous presentation times and computes the ratio of medians after removing each scene in turn. It also distinguishes within-machine equality from agreement with previously published hashes on another machine.
