# ewald-cavitas

Cavities of porous frameworks (MOFs, zeolites, cages) in EWALD, found by the cavity engine of
[cavitas](https://github.com/deng-group/cavitas) (Apache-2.0). cavitas is installed as a
dependency; none of its code is copied here.

```bash
pip install "ewald-cavitas @ git+https://github.com/frssp/ewald-plugins#subdirectory=packages/ewald-cavitas"
```

or install **Cavities (cavitas)** from EWALD's Plugins side bar. Python 3.11 or newer (cavitas's
own requirement).

```python
from ewald import load, show, view
from ewald.modifiers import Cavities

pipe = load("framework.cif")
pipe.add(Cavities(probe=1.26))                 # the clearance in A a guest centre needs
data = pipe.compute(0)
data.tables["cavities"]                        # Label, Class, Kind, Volume, Widest Clearance, Widest Point, ...
data.attributes["Cavities.void_fraction"]
view(pipe, visuals=["Cavity spheres"])         # the largest sphere that fits in each cavity
```

## The step

`Cavities(probe=1.26, depth=None, separation=None, exclude_selected=False, spacing=0.3)` maps the
empty space of the periodic cell from van der Waals contact spheres (Alvarez radii) and cuts it
into cavities, as `cavitas.cavity` does (see cavitas's docs/cavity-component.md for the three
radii). It writes:

- table `cavities`: one row per cavity, with `Label` (named by symmetry, e.g. `A1`), `Class`,
  `Kind` (`pocket` or `channel`), `Periodic Dimensions`, `Volume` (A^3), `Widest Clearance` (A, the
  radius of the largest sphere that fits), `Widest Point` (A) and `Multiplicity`;
- table `cavity-windows`: the windows between cavities (`From`, `To`, `Clearance`, `Position`);
- attributes `Cavities.count`, `Cavities.channels`, `Cavities.volume`, `Cavities.void_fraction`,
  `Cavities.largest_clearance`, `Cavities.space_group`.

`exclude_selected=True` leaves selected atoms out of the framework, so guest molecules already in
the pores do not fill them. Types must be element names (load numbered LAMMPS types with
`type_map`). Over a trajectory the step runs frame by frame, so `TimeSeries` of
`Cavities.largest_clearance` follows a window breathing.

## The display

`Cavity spheres` (`CavitySpheres(opacity=0.35, color=None, scale=1.0)`) draws a see-through
sphere of radius `Widest Clearance` at each `Widest Point`: pockets blue, channels orange, or one
`color`. It draws in every renderer (3D view, OpenGL and ray-traced pictures, SVG/PDF).

## Speed

The map of a 104-atom aluminium formate cell takes about 0.5 s on 4 cores. cavitas's compiled
layer (`cavitas_native`) speeds up the map but is not on PyPI yet; build it from a cavitas checkout
with `maturin develop --release --manifest-path rust/cavitas-py/Cargo.toml`.

## Tests

```bash
pip install -e packages/ewald-cavitas && pytest packages/ewald-cavitas/tests
```
