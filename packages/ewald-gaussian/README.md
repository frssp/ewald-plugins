# ewald-gaussian

Gaussian as a simulation code in [EWALD](https://github.com/frssp/ewald), next to the built-in VASP
and LAMMPS. ASE reads Gaussian structures; this plugin adds what EWALD knows about the job.

```bash
pip install "ewald-gaussian @ git+https://github.com/frssp/ewald-plugins#subdirectory=packages/ewald-gaussian"
```

```python
from ewald import load, load_table, check_run, run_info

pipe = load("opt/water.log", format="gaussian-out")
run_info(pipe)             # GAUSSIAN relax: route "#p B3LYP/6-31G(d) opt(maxcycles=50) freq"
check_run(pipe)            # Error termination, no Normal termination, opt not converged, imaginary frequencies
load_table("opt/water.log")  # Step, Energy (eV), Max Force, RMS Force (Hartree/Bohr)
```

- Files: `*.gjf`, `*.com`, `*.gau`, `*.chk`, `*.fchk`, and outputs (`.log`, `.out`) by their
  `Entering Gaussian System` banner.
- Run info: the route section (method, basis, opt and its `maxcycles`, freq, irc, admp/bomd).
  Kinds: opt is relax, freq alone is phonon (vibrations), IRC shows as neb, ADMP/BOMD as md.
- Checks: `Error termination` with the lines before it, a job without `Normal termination`, an
  optimization without `Optimization completed`, imaginary frequencies (one is expected at a
  transition state).
- Workflows side bar: a folder with a Gaussian output is a step with kind, method/basis, last SCF
  energy (eV), atom count, number of imaginary frequencies and state (failed on Error termination).

Tests use small synthetic Gaussian files: `pip install -e packages/ewald-gaussian && pytest packages/ewald-gaussian/tests`.
`load_table`, the `.ener` join and turning the code off in Preferences › Codes need EWALD from
2026-12-11 (main) or later. A check against real Gaussian outputs is still open.
