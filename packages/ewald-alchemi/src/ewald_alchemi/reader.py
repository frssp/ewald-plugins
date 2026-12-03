"""Reader for the Zarr stores NVIDIA ALCHEMI Toolkit (``nvalchemi``) writes.

``nvalchemi`` keeps batched atomic data in one layout everywhere: datasets written with
``AtomicDataZarrWriter`` and trajectories recorded during dynamics by a ``SnapshotHook`` into a
``ZarrData`` sink. The store is a folder::

    run.zarr/
      meta/atoms_ptr      int64 [N+1]  where each sample's atoms start (CSR pointers)
      meta/samples_mask   bool  [N]    False: a sample deleted from the store
      meta/atoms_mask     bool  [V]    False: a deleted atom
      core/positions      [V, 3]       Angstrom; core/atomic_numbers [V]
      core/cell [N, 3, 3], core/pbc [N, 3], core/energy [N, 1], core/forces [V, 3], ...
      custom/<name>                    arrays a user added
      zarr.json (.zattrs)              attrs["fields"]: {"core": {name: level}, "custom": {...}}

Each sample is one structure. A snapshot of a batch of ``S`` systems writes ``S`` samples, so a
trajectory of one batch interleaves its systems: samples ``k, k + S, k + 2S, ...`` are system
``k`` over time. ``load("run.zarr")`` opens every sample as a frame (a dataset, or a run of one
system); ``load("run.zarr", systems=S, system=k)`` opens system ``k`` of a batch of ``S``. The
store says nothing about ``S`` (systems of the same composition look alike), so the user gives it.

Atom-level arrays become particle properties (``forces`` -> "Force", ``velocities`` ->
"Velocity", ``atomic_masses`` -> "Mass", ``charges`` -> "Charge", others under their own name)
and system-level ones attributes (``energy`` -> "Energy"; vectors and matrices as lists). Edge
arrays (neighbor lists) are left out. Read-only; arrays are read per frame, so a long trajectory
opens at once. Needs the ``zarr`` package (version 3), not nvalchemi or torch.
"""
from __future__ import annotations

import os

import numpy as np
from ewald.plugin_api import Cell, DataCollection, FrameReader

_ATOM_NAMES = {"forces": "Force", "velocities": "Velocity", "atomic_masses": "Mass", "charges": "Charge",
               "node_charges": "Charge", "momenta": "Momentum", "magmoms": "Magnetic Moment"}
_SYSTEM_NAMES = {"energy": "Energy", "energies": "Energy", "stress": "Stress", "virial": "Virial",
                 "temperature": "Temperature", "kinetic_energy": "Kinetic Energy", "charge": "Total Charge"}
_SKIP_ATOM = {"positions", "atomic_numbers"}
_SKIP_SYSTEM = {"cell", "pbc"}
#: Level names nvalchemi uses for one row per atom / per structure (older stores spell them singular).
_ATOM_LEVELS = {"atoms", "atom", "node", "nodes"}
_SYSTEM_LEVELS = {"system", "systems", "graph", "graphs"}


def is_alchemi_store(path) -> bool:
    """A folder with ``meta/atoms_ptr`` and ``core/positions`` (Zarr v3 or v2 metadata)."""
    path = os.fspath(path)
    if not os.path.isdir(path):
        return False

    def array(*parts):
        folder = os.path.join(path, *parts)
        return any(os.path.isfile(os.path.join(folder, m)) for m in ("zarr.json", ".zarray"))

    return array("meta", "atoms_ptr") and array("core", "positions")


def _name(key: str, level_names: dict) -> str:
    return level_names.get(key, key[:1].upper() + key[1:])


class AlchemiZarrReader(FrameReader):
    """A Zarr store of NVIDIA ALCHEMI Toolkit (a ``ZarrData`` trajectory or an
    ``AtomicDataZarrWriter`` dataset): every sample a frame, or with ``systems=S, system=k``
    system ``k`` of a batch of ``S`` recorded together. Deleted samples and atoms are skipped."""

    patterns = ("*.zarr",)
    priority = 40
    aliases = ("alchemi", "nvalchemi")
    description = "NVIDIA ALCHEMI Toolkit Zarr store (nvalchemi ZarrData trajectory or dataset), *.zarr folder"

    @staticmethod
    def sniff(path) -> bool:
        return is_alchemi_store(path)

    def __init__(self, path, systems: int = 1, system: int | None = None, type_map=None):
        import zarr

        self.path = os.fspath(path)
        if not is_alchemi_store(self.path):
            raise ValueError(f"{self.path}: not an ALCHEMI Zarr store (no meta/atoms_ptr and core/positions)")
        systems = int(systems)
        if systems < 1:
            raise ValueError("systems must be 1 or more")
        if system is not None and not 0 <= int(system) < systems:
            raise ValueError(f"system must be 0 to {systems - 1} for systems={systems}")
        self.systems, self.system = systems, (None if system is None else int(system))
        self.type_map = dict(type_map or {})
        self._root = zarr.open_group(self.path, mode="r")
        meta = self._root["meta"]
        self._ptr = np.asarray(meta["atoms_ptr"][:], dtype=np.int64)
        n = len(self._ptr) - 1
        keep = np.asarray(meta["samples_mask"][:], bool) if "samples_mask" in meta else np.ones(n, bool)
        index = np.arange(n)
        if self.system is not None:
            index = index[index % systems == self.system]
        self._samples = index[keep[index]]
        self._atoms_mask = meta["atoms_mask"] if "atoms_mask" in meta else None
        fields = dict(self._root.attrs.get("fields", {}) or {})
        self._levels = {}            # (group, name) -> "atom" | "system" (edge-level arrays are left out)
        for group in ("core", "custom"):
            if group not in self._root:
                continue
            declared = dict(fields.get(group, {}) or {})
            for name in self._root[group].array_keys():
                level = self._level(declared.get(name), self._root[group][name].shape[0], n)
                if level:
                    self._levels[(group, name)] = level
        if ("core", "atomic_numbers") not in self._levels:
            raise ValueError(f"{self.path}: no core/atomic_numbers")

    def _level(self, declared, rows: int, n_samples: int) -> str | None:
        if declared in _ATOM_LEVELS:
            return "atom"
        if declared in _SYSTEM_LEVELS:
            return "system"
        if declared:                 # edges or a custom level
            return None
        if rows == int(self._ptr[-1]):
            return "atom"
        return "system" if rows == n_samples else None

    def __len__(self) -> int:
        return len(self._samples)

    def sample(self, index: int) -> int:
        """The store's sample number of frame ``index``."""
        return int(self._samples[index])

    def read(self, index: int) -> DataCollection:
        from ase.data import chemical_symbols

        s = self.sample(index)
        a0, a1 = int(self._ptr[s]), int(self._ptr[s + 1])
        core = self._root["core"]
        keep = None if self._atoms_mask is None else np.asarray(self._atoms_mask[a0:a1], bool)

        def atoms(arr):
            values = np.asarray(arr[a0:a1])
            return values if keep is None or keep.all() else values[keep]

        positions = atoms(core["positions"]).astype(float)
        numbers = atoms(core["atomic_numbers"]).astype(int).reshape(-1)
        types = np.array([self.type_map.get(int(z), chemical_symbols[int(z)] if 0 < z < len(chemical_symbols)
                                            else f"X{int(z)}") for z in numbers])
        data = DataCollection(positions, types)
        if ("core", "cell") in self._levels:
            matrix = np.asarray(core["cell"][s], float).reshape(3, 3)
            pbc = (np.asarray(core["pbc"][s], bool).reshape(-1)[:3] if ("core", "pbc") in self._levels
                   else np.ones(3, bool))
            if np.any(matrix) or pbc.any():
                data.cell = Cell(matrix, origin=np.zeros(3), pbc=tuple(bool(p) for p in pbc))
        for (group, name), level in self._levels.items():
            arr = self._root[group][name]
            if level == "atom":
                if group == "core" and name in _SKIP_ATOM:
                    continue
                values = atoms(arr)
                if values.ndim == 2 and values.shape[1] == 1:
                    values = values[:, 0]
                data.particles[_name(name, _ATOM_NAMES)] = values
            else:
                if group == "core" and name in _SKIP_SYSTEM:
                    continue
                value = np.asarray(arr[s])
                data.attributes[_name(name, _SYSTEM_NAMES)] = value.item() if value.size == 1 else value.tolist()
        data.attributes["ALCHEMI sample"] = s
        if self.system is not None:
            data.attributes["ALCHEMI system"] = self.system
        return data
