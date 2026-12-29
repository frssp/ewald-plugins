"""EWALD plugin: cavities of porous frameworks, found by cavitas's cavity engine.

``Cavities`` (a step) maps the empty space of the periodic cell and cuts it into cavities for a
guest of radius ``probe``: tables ``cavities`` and ``cavity-windows`` and ``Cavities.*``
attributes. ``Cavity spheres`` (a display) draws the largest sphere that fits in each cavity.
The engine is cavitas (https://github.com/deng-group/cavitas, Apache-2.0), installed as a
dependency, not copied.
"""
from .modifiers import Cavities
from .visuals import CavitySpheres

__all__ = ["Cavities", "CavitySpheres"]
