# ewald-cp2k

CP2K as a simulation code in [EWALD](https://github.com/frssp/ewald), next to the built-in VASP
and LAMMPS. EWALD reads `-pos-1.xyz` trajectories itself; this plugin adds what EWALD knows about
the run.

```bash
pip install "ewald-cp2k @ git+https://github.com/frssp/ewald-plugins#subdirectory=packages/ewald-cp2k"
```

```python
from ewald import load, load_table, check_run, run_info

pipe = load("md/h2o-pos-1.xyz", thermo="auto")   # h2o-1.ener joined to the frames by MD step
pipe.compute(1).attributes["Temperature"]   # step 5 of the run
run_info(pipe)          # CP2K md NVT (csvr) 350 K, 0.5 fs steps, 2.5 fs per frame: from h2o.inp
check_run(pipe)         # SCF run NOT converged, [ABORT], no PROGRAM ENDED AT
load_table("md/h2o-1.ener")
```

- Files: `*-pos-*.xyz`, `*-pos-*.dcd`, `*-vel-*.xyz`, `*-frc-*.xyz`, `*.ener`, `*-1.cell`,
  `*-1.restart`; inputs (`.inp`) by `&FORCE_EVAL`/`&GLOBAL`, outputs (`.out`, `.log`) by their
  `CP2K|` lines. The input is `PROJECT.inp` for `PROJECT-pos-1.xyz`, else the only CP2K input in
  the folder.
- Run info: `RUN_TYPE` (MD, GEO_OPT, CELL_OPT, ENERGY, BAND, VIBRATIONAL_ANALYSIS), `&MD`
  `ENSEMBLE`, `STEPS`, `TIMESTEP` (with `[fs]`/`[ps]` units), `TEMPERATURE`, `&THERMOSTAT TYPE`,
  `&BAROSTAT PRESSURE`, the `&TRAJECTORY &EACH MD` stride; `@SET` variables are substituted,
  `@INCLUDE` files are named in the notes but not read; CP2K's defaults are named in the notes.
- `.ener`: Step, Time (fs), Kinetic, Potential and Conserved Energy (eV, from Hartree),
  Temperature (K), Used Time (s). With several projects in one folder, each trajectory takes the
  `.ener` whose name starts like its own.
- Workflows side bar: a folder with a CP2K input or output is a step with kind, last energy,
  atom count and state (finished on `PROGRAM ENDED AT`, failed on `[ABORT]`).

Tests use small synthetic CP2K files: `pip install -e packages/ewald-cp2k && pytest packages/ewald-cp2k/tests`.
`load_table`, the `.ener` join and turning the code off in Preferences › Codes need EWALD from
2026-12-11 (main) or later. A check against real CP2K outputs is still open.
