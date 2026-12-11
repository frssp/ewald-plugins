# ewald-gpaw

GPAW as a simulation code in [EWALD](https://github.com/frssp/ewald), next to the built-in VASP
and LAMMPS. GPAW runs are Python scripts, so what EWALD can tell about a run comes from GPAW's
text output (`txt=`) and, for MD, the log ASE's `MDLogger` writes.

```bash
pip install "ewald-gpaw @ git+https://github.com/frssp/ewald-plugins#subdirectory=packages/ewald-gpaw"
```

```python
from ewald import load, load_table, check_run, run_info

pipe = load("relax/relax.txt", format="gpaw-out")
run_info(pipe)               # GPAW relax, 8 k-points: 2 x 2 x 2 Monkhorst-Pack grid; mode, cutoff, XC
check_run(pipe)              # "Did not converge", no timing table at the end
load_table("relax/relax.txt")  # Step, Free Energy, Energy (extrapolated), Max Force
```

- Files: `*.gpw`, and GPAW text outputs of any name by their banner or documentation link.
- Run info: version, mode (pw, lcao, fd), plane-wave cutoff, XC, k-points, spin, atom count; the
  kind is relax when the output holds several ionic steps, md when an ASE MD log
  (`Time[ps] Etot[eV] ...`) sits next to it (the time between logged steps becomes the time per
  frame; ensemble and time step live in the script and are not guessed).
- Workflows side bar: a folder with a GPAW output is a step (the `.traj` when there is one), with
  its energy, energy per atom and state (finished when the timing table's `Total:` is there).

Tests use small synthetic GPAW outputs: `pip install -e packages/ewald-gpaw && pytest packages/ewald-gpaw/tests`.
`load_table`, the `.ener` join and turning the code off in Preferences › Codes need EWALD from
2026-12-11 (main) or later. A check against real GPAW outputs is still open.
