"""``Cavity spheres``: a see-through sphere at each cavity's widest point, from the Cavities step."""
from __future__ import annotations

import numpy as np

from ewald.plugins import visual
from ewald.scene import Spheres, VisualElement

#: one color per cavity kind: pockets blue, channels orange
KIND_COLORS = {"pocket": (0.30, 0.55, 0.95), "channel": (0.95, 0.55, 0.20)}


@visual(category="Analysis")
class CavitySpheres(VisualElement):
    """The largest sphere that fits in each cavity (radius = its widest clearance), at its widest
    point, ``opacity`` see-through; pockets blue and channels orange unless ``color`` is given.
    Needs a ``Cavities`` step before it (ewald-cavitas)."""

    name = "Cavity spheres"

    def __init__(self, opacity: float = 0.35, color: tuple | None = None, scale: float = 1.0):
        self.opacity = opacity
        self.color = color
        self.scale = scale

    def applies(self, data):
        return "cavities" in data.tables

    def build(self, data, ctx):
        if "cavities" not in data.tables:
            return None
        table = data.tables["cavities"]
        centers = np.asarray(table["Widest Point"], float).reshape(-1, 3)
        if not len(centers):
            return None
        radii = np.asarray(table["Widest Clearance"], float) * float(self.scale)
        if self.color is not None:
            from ewald.colors import to_rgb

            rgb = np.tile(np.asarray(to_rgb(self.color), float), (len(centers), 1))
        else:
            rgb = np.array([KIND_COLORS.get(str(k), KIND_COLORS["pocket"]) for k in table["Kind"]], float)
        return Spheres(centers, radii, rgb, np.full(len(centers), float(self.opacity)))
