"""One fresh process per suite. Use the SAME pinned scene sources for both trees."""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import platform
import re
import runpy
import sys
import tempfile
import textwrap
import time
from pathlib import Path
from unittest.mock import patch

REV = "16ea443e2a5f1d79db0a721161411ce916d6e733"
BASIC = ("SquareToCircle", "WarpSquare")
GALLERY = (
    "MovingDots",
    "PointWithTrace",
    "FollowingGraphCamera",
    "ThreeDCameraRotation",
    "ThreeDCameraIllusionRotation",
)
LISSAJOUS = ("RadiusOne", "RadiusHalf")
SCENES = BASIC + GALLERY + LISSAJOUS
EXTRA_BASIC = ("OpeningManim", "WriteStuff", "UpdatersExample", "SpiralInExample")
EXTRA_GALLERY = (
    "PointMovingOnShapes",
    "MovingAround",
    "MovingAngle",
    "MovingGroupToDestination",
    "MovingFrameBox",
    "RotationUpdater",
    "ArgMinExample",
    "PolygonOnAxes",
    "MovingZoomedSceneAround",
    "SineCurveUnitCircle",
)
EXTRA_BENCH = ("RadiusThreeFourths",)
HOLDOUT = EXTRA_BASIC + EXTRA_GALLERY + EXTRA_BENCH
SOURCES = {
    "example_scenes/basic.py": "7d249b0e3441f01a4866d1fc3ca56d278f97c92e2e4eaa89ab40591f22f1189f",
    "docs/source/examples.rst": "0605e53c8c44dda386fa92e923a85fcad8150a0c8690eaa24138f84d081b3e0c",
    "benchmarks/bench_lissajous.py": "fed308eb0976973d3cb41b804a92ce48272516eb0765ab48cede1a0264d9ebb8",
}


def load_scenes(source):
    for name, sha in SOURCES.items():
        if hashlib.sha256((source / name).read_bytes()).hexdigest() != sha:
            raise ValueError(
                f"Unexpected source for {name}. Use v0.22.1 with LF endings."
            )
    basic, docs, bench = [source / name for name in SOURCES]
    namespace = runpy.run_path(str(basic))
    result = {name: namespace[name] for name in BASIC + EXTRA_BASIC}
    gallery = docs.read_text(encoding="utf8")
    for name in GALLERY + EXTRA_GALLERY:
        match = re.search(rf"(?m)^ +class {name}\(", gallery)
        if match is None:
            raise ValueError(f"Missing upstream example {name}")
        start = match.start()
        block = re.split(r"\n(?=\S)", gallery[start:], maxsplit=1)[0]
        namespace = {"__name__": "gallery"}
        exec(  # noqa: S102 - exact gallery source digest checked above
            compile(
                "from manim import *\n" + textwrap.dedent(block), str(docs), "exec"
            ),
            namespace,
        )
        result[name] = namespace[name]
    namespace = runpy.run_path(str(bench))
    result.update({name: namespace[name] for name in LISSAJOUS + EXTRA_BENCH})
    return result


def video_digest(path):
    """Fingerprint encoded packets outside the timer. Ignore container metadata."""
    import av

    h = hashlib.sha256()
    with av.open(str(path)) as container:
        video = container.streams.video[0]
        h.update(video.codec_context.extradata or b"")
        h.update(str(video.time_base).encode())
        for packet in container.demux(video):
            if packet.size:
                h.update(
                    f"{packet.pts},{packet.dts},{packet.duration},{packet.size}|".encode()
                )
                h.update(bytes(packet))
    return h.hexdigest()


def check_movie(path, raw, width, height, fps):
    import av

    decoded = []
    with av.open(str(path)) as container:
        stream = container.streams.video[0]
        if (stream.width, stream.height, stream.base_rate) != (width, height, fps):
            raise ValueError("Unexpected dimensions or nominal frame rate")
        timing = [str(stream.average_rate), str(stream.duration * stream.time_base)]
        for frame in container.decode(stream):
            rgb = frame.to_ndarray(format="rgb24")
            decoded.append(
                [
                    str(frame.pts * frame.time_base),
                    hashlib.sha256(rgb.tobytes()).hexdigest(),
                ]
            )
    if not raw or len(raw) != len(decoded):
        raise ValueError(f"Captured {len(raw)} raw and {len(decoded)} decoded frames")
    return {"raw": raw, "decoded": decoded, "timing": timing}


def render(cls, verify, width, height, fps):
    import manim as m
    from manim.scene.scene_file_writer import SceneFileWriter

    original = SceneFileWriter.write_frame
    raw = []

    def tap(writer, pixels, *, repeat=1):
        if pixels.shape != (height, width, 4) or pixels.dtype.name != "uint8":
            raise ValueError("Expected uint8 RGBA")
        raw.extend([hashlib.sha256(pixels).hexdigest()] * repeat)
        original(writer, pixels, repeat=repeat)

    hook = (
        patch.object(SceneFileWriter, "write_frame", tap)
        if verify
        else contextlib.nullcontext()
    )
    with (
        tempfile.TemporaryDirectory() as media,
        hook,
        m.tempconfig(
            {
                "media_dir": media,
                "pixel_width": width,
                "pixel_height": height,
                "frame_rate": fps,
                "format": "mp4",
                "disable_caching": True,
                "dry_run": False,
                "renderer": "cairo",
                "progress_bar": "none",
                "verbosity": "ERROR",
                "seed": 0,
                "preview": False,
                "output_file": cls.__name__,
            }
        ),
    ):
        start = time.perf_counter()
        scene = cls()
        scene.render()
        elapsed = time.perf_counter() - start
        movie = Path(scene.renderer.file_writer.movie_file_path)
        if not movie.is_file() or movie.stat().st_size == 0:
            raise ValueError("No movie produced")
        result = check_movie(movie, raw, width, height, fps) if verify else elapsed
        return result, video_digest(movie)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--scenes", nargs="+", choices=SCENES + HOLDOUT, default=SCENES)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument(
        "--size",
        nargs=3,
        type=int,
        default=(854, 480, 15),
        metavar=("WIDTH", "HEIGHT", "FPS"),
    )
    args = parser.parse_args()
    tree = args.tree.resolve()
    sys.path.insert(0, str(tree))
    import av
    import cairo
    import manim as m
    import numpy

    if Path(m.__file__).resolve() != tree / "manim" / "__init__.py":
        raise RuntimeError("Imported wrong Manim")
    scenes = load_scenes(args.source.resolve())
    data = {
        "versions": {
            "python": platform.python_version(),
            "platform": sys.platform,
            "machine": platform.machine(),
            "numpy": numpy.__version__,
            "cairo": cairo.cairo_version_string(),
            "pycairo": cairo.version,
            "av": av.__version__,
        },
        "size": args.size,
        "mode": "verify" if args.verify else "seconds",
        "scenes": {},
        "packets": {},
    }
    for name in args.scenes:
        result, data["packets"][name] = render(scenes[name], args.verify, *args.size)
        data["scenes"][name] = result
        print(
            name,
            f"{len(result['raw'])} frames" if args.verify else f"{result:.4f}s",
            flush=True,
        )
    if not args.verify:
        data["total"] = sum(data["scenes"].values())
        print(f"Total {data['total']:.4f}s")
    args.output.write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
