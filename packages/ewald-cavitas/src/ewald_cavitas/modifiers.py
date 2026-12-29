"""The ``Cavities`` step: cavities of a porous framework, found by cavitas's cavity engine.

cavitas (https://github.com/deng-group/cavitas, Apache-2.0) maps the empty space of a periodic
structure from atom contact spheres with Alvarez van der Waals radii and cuts it into cavities for
a guest of a given size (``cavitas.cavity``, docs/cavity-component.md there). This step hands it the
frame and writes what it finds into the data collection, so tables, attributes, plots and Ask AI
see it like any other step's output.
"""
from __future__ import annotations

import numpy as np

from ewald.pipeline import Modifier

#: probe radius of the step's default (A): the clearance a guest centre needs. 1.26 A is about half
#: the kinetic diameter of N2/CO2 less the overlap the contact radii allow, cavitas's own example.
DEFAULT_PROBE = 1.26


def _cavity_module():
    try:
        from cavitas import cavity
    except ImportError as exc:  # pragma: no cover - the package depends on cavitas
        raise ImportError("the Cavities step needs cavitas: pip install 'cavitas>=0.4.3'") from exc
    return cavity


class Cavities(Modifier):
    """Cavities of a porous framework (MOF, zeolite, cage) that a guest of radius ``probe`` fits in.

    The empty space of the periodic cell is mapped once from van der Waals contact spheres
    (Alvarez radii) and cut into cavities by cavitas's cavity engine: a space is a cavity of its own
    when its widest clearance rises at least the fraction ``depth`` (cavitas's 1/3 when None) above
    the window leading out of it; windows at least ``separation`` A wide always join the spaces on
    either side (off when None). ``probe`` is the clearance in A a guest centre needs (1.26 A by
    default; about the kinetic radius of N2 or CO2). With ``exclude_selected``, selected atoms
    (guest molecules already in the pores) are left out of the framework.

    Writes table ``cavities`` (one row per cavity: Label, Class, Kind = pocket or channel, Periodic
    Dimensions, Volume in A^3, Widest Clearance in A, Widest Point in A, Multiplicity), table
    ``cavity-windows`` (one row per window: the two cavities it joins, its clearance and position)
    and the attributes ``Cavities.count``, ``Cavities.channels``, ``Cavities.volume`` (A^3, all
    cavities), ``Cavities.void_fraction`` (that volume over the cell volume),
    ``Cavities.largest_clearance`` (A) and ``Cavities.space_group``. The ``Cavity spheres`` display
    draws a see-through sphere at each widest point. Needs a periodic cell and element names as
    types (LAMMPS numeric types: load with ``type_map``). The map takes about 0.5 s for a 104-atom
    MOF cell on 4 cores; an MD trajectory is mapped frame by frame.
    """

    category = "Analysis"
    outputs = (
        {"kind": "table", "name": "cavities", "doc": "one row per cavity",
         "columns": ("Label", "Class", "Kind", "Periodic Dimensions", "Volume", "Widest Clearance",
                     "Widest Point", "Multiplicity")},
        {"kind": "table", "name": "cavity-windows", "doc": "one row per window between two cavities",
         "columns": ("From", "To", "Clearance", "Position")},
        ("attribute", "Cavities.count", "number of cavities"),
        ("attribute", "Cavities.channels", "number of cavities that run through the cell (kind channel)"),
        ("attribute", "Cavities.volume", "volume of all cavities, A^3"),
        ("attribute", "Cavities.void_fraction", "cavity volume over cell volume"),
        ("attribute", "Cavities.largest_clearance", "widest clearance of any cavity, A (largest included sphere)"),
        ("attribute", "Cavities.space_group", "space group the cavities were named by"),
    )

    def __init__(self, probe: float = DEFAULT_PROBE, depth: float | None = None,
                 separation: float | None = None, exclude_selected: bool = False, spacing: float = 0.3):
        self.probe = probe
        self.depth = depth
        self.separation = separation
        self.exclude_selected = exclude_selected
        self.spacing = spacing

    def modify(self, data, ctx=None):
        cell = data.cell
        if cell is None or not cell.is_valid or not all(cell.pbc):
            raise ValueError("Cavities needs a periodic cell in all three directions")
        from ase import Atoms
        from ase.data import chemical_symbols

        names = [str(t) for t in np.unique(np.asarray(data.types))]
        if not all(n in chemical_symbols[1:] for n in names):
            raise ValueError("Cavities needs element names as particle types (radii come from the element); "
                             "for numbered LAMMPS types load the file with type_map={1: 'Zn', ...}")
        origin = np.asarray(cell.origin, float)
        atoms = Atoms(symbols=[str(t) for t in data.types], positions=data.positions - origin,
                      cell=np.asarray(cell.matrix, float), pbc=True)
        excluded = ()
        if self.exclude_selected and "Selection" in data:
            excluded = tuple(int(i) for i in np.flatnonzero(np.asarray(data["Selection"])))
        cavity = _cavity_module()
        space = cavity.from_ase(atoms, excluded=excluded)
        found = space.cavities(probe=float(self.probe), depth=self.depth, separation=self.separation,
                               spacing=float(self.spacing))
        rows = list(found.table)
        out = data.copy()
        out.tables["cavities"] = {
            "Label": np.array([r["label"] for r in rows], dtype=str),
            "Class": np.array([r["class"] for r in rows], dtype=str),
            "Kind": np.array([r["kind"] for r in rows], dtype=str),
            "Periodic Dimensions": np.array([r["periodic_dimensions"] for r in rows], dtype=np.int64),
            "Volume": np.array([r["volume_A3"] for r in rows], dtype=float),
            "Widest Clearance": np.array([r["widest_clearance_A"] for r in rows], dtype=float),
            "Widest Point": np.array([r["widest_cartesian_A"] for r in rows], dtype=float).reshape(-1, 3) + origin,
            "Multiplicity": np.array([r.get("multiplicity", 1) for r in rows], dtype=np.int64),
        }
        windows = list(found.windows)
        frac = np.array([w["fractional"] for w in windows], dtype=float).reshape(-1, 3)
        out.tables["cavity-windows"] = {
            "From": np.array([w["cavities"][0] for w in windows], dtype=str),
            "To": np.array([w["cavities"][-1] for w in windows], dtype=str),
            "Clearance": np.array([w["clearance_A"] for w in windows], dtype=float),
            "Position": frac @ np.asarray(cell.matrix, float) + origin,
        }
        volume = float(sum(r["volume_A3"] for r in rows))
        a = out.attributes
        a["Cavities.count"] = len(rows)
        a["Cavities.channels"] = sum(r["kind"] == "channel" for r in rows)
        a["Cavities.volume"] = volume
        a["Cavities.void_fraction"] = volume / float(abs(np.linalg.det(cell.matrix)))
        a["Cavities.largest_clearance"] = max((r["widest_clearance_A"] for r in rows), default=0.0)
        a["Cavities.space_group"] = str(found.space_group or "")
        return out

