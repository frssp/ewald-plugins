# ewald-qe

Quantum ESPRESSO (pw.x) as a simulation code in [EWALD](https://github.com/frssp/ewald), next to
the built-in VASP and LAMMPS. ASE already reads pw.x structures; this plugin adds what EWALD knows
about the run.

```bash
pip install "ewald-qe @ git+https://github.com/frssp/ewald-plugins#subdirectory=packages/ewald-qe"
```

```python
from ewald import load, load_table, check_run, run_info

pipe = load("md/md.out", format="espresso-out")
run_info(pipe)          # QE md NVT (csvr) 800 K, 1.94 fs steps: from md.in next to the output
check_run(pipe)         # SCF not converged, pw.x error blocks, no "JOB DONE."
load_table("md/md.out") # Step, Energy (eV), Total Energy (eV), Temperature (K), Time (ps)
```

- Files: `*.pwo`, `*.pwi`, `pw.out`, `espresso.pwo`, and any pw.x output by its `Program PWSCF`
  banner (`scf.out`, `relax.log`). The input is the output's name with `.in` (`scf.out` ->
  `scf.in`), else `pw.in`, `pw.inp`, `espresso.pwi`, else the only pw.x input in the folder.
- Run info: `calculation` (md, vc-md, relax, vc-relax, scf), `dt` in Rydberg atomic units
  converted to fs, `nstep`, `ion_temperature` (svr, berendsen, andersen, rescaling) and `tempw`,
  the `K_POINTS` card; pw.x's defaults are named in the notes when an input leaves them out.
- Steps table: one row per `!` total energy (Step 0 is the first SCF); for MD the temperature,
  the conserved Ekin + Etot and the time pw.x prints after that SCF. Energies in eV.
- Workflows side bar: a folder with a pw.x output is a step with its energy, energy per atom,
  atom count, kind and state (finished on `JOB DONE.`, failed on a `%%%%` error block).
- Preferences › Codes lists Quantum ESPRESSO and can switch it off.

Tests use small synthetic pw.x files: `pip install -e packages/ewald-qe && pytest packages/ewald-qe/tests`.
`load_table`, the `.ener` join and turning the code off in Preferences › Codes need EWALD from
2026-12-11 (main) or later. A check against real pw.x outputs is still open.
