# ewald-alchemi

Opens the Zarr stores that [NVIDIA ALCHEMI Toolkit](https://github.com/NVIDIA/nvalchemi-toolkit)
(`nvalchemi`) writes in EWALD: trajectories that a `SnapshotHook` records into a `ZarrData` sink
during batched dynamics, and datasets written with `AtomicDataZarrWriter`.

```bash
pip install "ewald-alchemi @ git+https://github.com/frssp/ewald-plugins#subdirectory=packages/ewald-alchemi"
```

```python
from ewald import load, msd

pipe = load("md.zarr")                            # every sample a frame
pipe = load("ladder.zarr", systems=12, system=3)  # system 3 of a batch of 12 recorded together
msd(pipe)
```

A store keeps one structure per sample. A snapshot of a batch of `S` systems writes `S` samples,
so samples `k, k + S, k + 2S, ...` are system `k` over time; the store does not record `S`, so
pass it as `systems=`. Atom arrays become particle properties (`forces` is "Force", `velocities`
"Velocity", `atomic_masses` "Mass", `charges` "Charge", custom arrays keep their name) and system
arrays attributes (`energy` is "Energy"). The cell and periodicity come from `core/cell` and
`core/pbc`. Samples and atoms marked deleted in `meta/samples_mask` and `meta/atoms_mask` are
skipped. `type_map={8: "Ox"}` renames elements.

Read-only. Needs `zarr` 3, not nvalchemi or PyTorch, so a store written on a GPU cluster opens on
a laptop. Frames are read on demand.

The tests build stores in the same layout with `zarr` directly:
`pip install -e packages/ewald-alchemi && pytest packages/ewald-alchemi/tests`. A check against a
store written by nvalchemi itself is still open.
