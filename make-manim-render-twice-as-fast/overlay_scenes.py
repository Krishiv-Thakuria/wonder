"""Deterministic image workloads. One object, a stack of sprites and a full frame."""

from __future__ import annotations

import numpy as np
from manim import ImageMobject, Scene, config
from PIL import Image


def texture(i):
    y, x = np.mgrid[-16:16, -16:16]
    rgba = np.empty((32, 32, 4), dtype=np.uint8)
    rgba[..., 0] = (x * 7 + i * 83) % 256
    rgba[..., 1] = (y * 7 + i * 53) % 256
    rgba[..., 2] = ((x + y) * 9 - i * 37) % 256
    rgba[..., 3] = np.clip(276 - x * x - y * y, 0, 255)
    return rgba


class SingleSprite(Scene):
    count = 1

    def construct(self):
        for index in range(self.count):
            sprite = ImageMobject(texture(index))
            sprite.height = 0.8
            sprite.set_resampling_algorithm(
                [Image.Resampling.NEAREST, Image.Resampling.BILINEAR,
                 Image.Resampling.BICUBIC][index % 3]
            )
            sprite.phase = index * (np.pi * 2 / self.count)
            sprite.elapsed = 0.0

            def move(obj, dt):
                obj.elapsed += dt
                t = obj.elapsed + obj.phase
                obj.move_to([7.3 * np.sin(2 * t), 4.3 * np.sin(3 * t), 0])

            sprite.add_updater(move)
            self.add(sprite)
        self.wait(3, frozen_frame=False)


class SpriteField(SingleSprite):
    count = 24


class FullCanvas(Scene):
    def construct(self):
        sprite = ImageMobject(texture(3))
        sprite.stretch_to_fit_height(config.frame_height)
        sprite.stretch_to_fit_width(config.frame_width)
        sprite.set_resampling_algorithm(Image.Resampling.BILINEAR)

        def scroll(obj, dt):
            if dt:
                obj.pixel_array[:] = np.roll(obj.pixel_array, 1, axis=1)

        sprite.add_updater(scroll)
        self.add(sprite)
        self.wait(3, frozen_frame=False)


CLASSES = (SingleSprite, SpriteField, FullCanvas)
