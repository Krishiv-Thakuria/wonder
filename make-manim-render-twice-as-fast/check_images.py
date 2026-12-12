"""Independently compare full destination bytes on the release and a patched tree."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def generate(tree, out, count, seed):
    sys.path.insert(0, str(tree))
    import manim as m
    import numpy as np
    from PIL import Image

    if Path(m.__file__).resolve() != tree / "manim/__init__.py":
        raise RuntimeError("Wrong tree")
    rng = np.random.default_rng(seed)

    def rgba(h, w):
        a = rng.integers(0, 256, (h, w, 4), dtype=np.uint8)
        a[::2, ::3, 3] = 0
        a[1::2, 1::3, 3] = 255
        return a

    sizes = [(31, 19), (48, 32), (65, 17), (20, 71)]
    cameras = [m.Camera(pixel_width=w, pixel_height=h) for w, h in sizes]
    filters = [Image.Resampling.NEAREST, Image.Resampling.BILINEAR,
               Image.Resampling.BICUBIC]
    with out.open("wb") as stream:
        for i in range(count):
            w, h = sizes[i % len(sizes)]
            cam = cameras[i % len(sizes)]
            image = m.ImageMobject(rgba(*rng.integers(1, 24, 2)))
            image.set_resampling_algorithm(filters[i % len(filters)])
            background = rgba(h, w)
            if i % 7 == 0:
                background = background[:, ::-1]
            if i % 11 == 0:
                background[..., 3] = 0
            # Vary scale, rotation, flips, distortion and fractional offsets.
            theta = rng.uniform(-np.pi, np.pi)
            c, s = np.cos(theta), np.sin(theta)
            coords = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]]) - 0.5
            coords += rng.uniform(-0.15, 0.15, coords.shape)
            coords *= rng.uniform([0.5, 0.5], [2.5 * w, 2.5 * h])
            coords = coords @ [[c, s], [-s, c]]
            if i % 2:
                coords[:, 0] *= -1
            coords += rng.uniform([-w * 0.6, -h * 0.6], [w * 1.6, h * 1.6])
            cam.points_to_subpixel_coords = lambda *args: coords.copy()
            for layer in range(3):
                if layer == 1:
                    image.pixel_array[::2, :, :] ^= 0xFF
                if layer == 2:
                    coords += [w / 3, -h / 4]
                cam.display_image_mobject(image, background)
                stream.write(background.tobytes())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release", type=Path)
    p.add_argument("fork", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--count", type=int, default=2048)
    p.add_argument("--seed", type=int, default=44221)
    args = p.parse_args()
    if args.count < 1:
        p.error("Positive case count required")
    with tempfile.TemporaryDirectory() as td:
        paths = [Path(td) / n for n in ("a", "b")]
        revisions = []
        for tree, path in zip([args.release, args.fork], paths, strict=True):
            revisions.append(subprocess.check_output(
                ["git", "-C", tree, "rev-parse", "HEAD"], text=True
            ).strip())
            subprocess.run([sys.executable, Path(__file__).resolve(), "_generate",
                            tree.resolve(), path, str(args.count), str(args.seed)],
                           cwd=td, check=True,
                           env=dict(os.environ, PYTHONHASHSEED="0", OPENBLAS_NUM_THREADS="1"))
        digest = hashlib.sha256()
        compared = 0
        with paths[0].open("rb") as a, paths[1].open("rb") as b:
            for i in range(args.count):
                w, h = [(31, 19), (48, 32), (65, 17), (20, 71)][i % 4]
                for layer in range(3):
                    size = w * h * 4
                    x, y = a.read(size), b.read(size)
                    if len(x) != size or len(y) != size:
                        raise ValueError("Truncated capture")
                    if x != y:
                        first = next(j for j in range(size) if x[j] != y[j])
                        raise ValueError(f"Case {i}, layer {layer}, byte {first}: {x[first]} vs {y[first]}")
                    compared += size
                    digest.update(x)
            if a.read(1) or b.read(1):
                raise ValueError("Unexpected extra frames")
        data = dict(revisions=revisions, seed=args.seed, cases=args.count,
                    buffers=3 * args.count, bytes_compared=compared,
                    identical=True, sha256=digest.hexdigest())
        args.output.write_text(json.dumps(data, indent=2) + "\n")
        print(data)


if __name__ == "__main__":
    if sys.argv[1:2] == ["_generate"]:
        generate(Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    else:
        main()
