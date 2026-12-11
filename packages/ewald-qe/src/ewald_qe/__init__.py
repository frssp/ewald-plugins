"""Quantum ESPRESSO (pw.x) as an EWALD simulation code.

What it adds to EWALD (``ewald.codes``): pw.x outputs are known by name (``*.pwo``, ``pw.out``)
or by their ``Program PWSCF`` banner (``scf.out``, ``relax.log``); ``run_info`` reads the pw.x
input next to the output (calculation, ``dt`` in Rydberg atomic units, ``nstep``, thermostat,
``tempw``, k-points); ``check_run`` reports unconverged SCF, runs that did not end with
``JOB DONE.`` and pw.x's ``%%%%`` error blocks; a folder with a pw.x output is a step of the
Workflows side bar (energy, atoms, state); ``load_table("md.pwo")`` reads the energies,
temperatures and times of every ionic step. ASE reads the structures (format ``espresso-out``).
"""
from __future__ import annotations

import re

from ewald.plugin_api import Finding, SimulationCode, simulation_code

from . import _files
from ._files import RY_EV

__version__ = "0.1.0"
__all__ = ["quantum_espresso", "read_pw_input", "read_pw_steps", "is_pw_output", "find_input",
           "run_info", "check", "workflow_step", "RY_FS"]

#: pw.x time unit: Rydberg atomic units, 4.8378e-17 s = 4.8378e-2 fs
RY_FS = 4.8378e-2
_INPUTS = ("pw.in", "pw.inp", "espresso.pwi")
_OUTPUTS = ("pw.out", "espresso.pwo")
_THERMOSTATS = {"rescaling": "rescale", "rescale-v": "rescale", "rescale-t": "rescale", "reduce-t": "rescale",
                "berendsen": "berendsen", "andersen": "andersen", "svr": "csvr"}


# ---------------------------------------------------------------------------- reading
def is_pw_output(path) -> bool:
    """A pw.x output, by its banner (any file name)."""
    return b"Program PWSCF" in _files.head(path, 1 << 13)


def _is_pw_input(path) -> bool:
    head = _files.head(path, 1 << 13).upper()
    return b"&CONTROL" in head or (b"&SYSTEM" in head and b"ATOMIC_POSITIONS" in _files.head(path, 1 << 16).upper())


def read_pw_input(path) -> dict:
    """``key = value`` pairs of the namelists of a pw.x input (lower-case keys, quotes dropped,
    Fortran ``1.d-3`` read as floats) plus ``k_points`` (the K_POINTS card's mode and first line)."""
    out = {}
    lines = _files.text(path).split("\n")
    for k, raw in enumerate(lines):
        line = raw.split("!", 1)[0]
        if line.strip().upper().startswith("K_POINTS"):
            mode = line.strip()[8:].strip(" {}()").lower() or "tpiba"
            nxt = lines[k + 1].strip() if k + 1 < len(lines) and mode != "gamma" else ""
            out["k_points"] = f"{mode} {nxt}".strip()
            continue
        for key, value in re.findall(r"([A-Za-z_][\w()]*)\s*=\s*('[^']*'|\"[^\"]*\"|[^,\s]+)", line):
            value = value.strip("'\"")
            try:
                value = float(value.replace("d", "e").replace("D", "E"))
            except ValueError:
                if value.lower() in (".true.", ".false."):
                    value = value.lower() == ".true."
            out[key.lower()] = value
    return out


def find_input(path) -> str | None:
    """The pw.x input of the output ``path``: same name with ``.in``/``.pwi`` (``scf.out`` ->
    ``scf.in``), else ``pw.in``/``pw.inp``/``espresso.pwi``, else the only pw.x input in the folder."""
    folder, name = _files.parent(path), _files.basename(path)
    listed = _files.files_in(folder)
    lower = {n.lower(): n for n in listed}
    stem = name.rsplit(".", 1)[0].lower()
    for cand in (f"{stem}.in", f"{stem}.pwi", f"{stem}.inp", *_INPUTS):
        if cand in lower and lower[cand] != name:
            return _files.join(folder, lower[cand])
    inputs = [n for n in listed if n.lower().endswith((".in", ".pwi", ".inp")) and _is_pw_input(_files.join(folder, n))]
    return _files.join(folder, inputs[0]) if len(inputs) == 1 else None


_ENERGY = re.compile(r"^!\s+total energy\s+=\s+(-?[\d.]+)\s+Ry", re.MULTILINE)


def read_pw_steps(path) -> dict:
    """One row per ionic step of a pw.x output: ``Step`` (0 = the first SCF), ``Energy`` (eV,
    the ``!`` total energy), and for MD ``Temperature`` (K), ``Total Energy`` (eV, Ekin + Etot,
    the conserved quantity) and ``Time`` (ps)."""
    rows = []
    for line in _files.text(path).split("\n"):
        s = line.strip()
        if s.startswith("!") and "total energy" in s:
            m = _ENERGY.match(s)
            if m:
                rows.append({"Energy": float(m.group(1)) * RY_EV})
        elif not rows:
            continue
        elif s.startswith("temperature") and "=" in s and s.endswith("K"):
            rows[-1]["Temperature"] = float(s.split("=")[1].split()[0])
        elif s.startswith("Ekin + Etot (const)"):
            rows[-1]["Total Energy"] = float(s.split("=")[1].split()[0]) * RY_EV
        elif s.startswith("time") and "pico-seconds" in s:
            rows[-1]["Time"] = float(s.split("=")[1].split()[0])
    if not rows:
        raise ValueError(f"{_files.basename(path)}: no '!    total energy' line (not a pw.x output, or no SCF finished)")
    names = [k for k in ("Energy", "Total Energy", "Temperature", "Time") if any(k in r for r in rows)]
    table = {"Step": list(range(len(rows)))}
    for k in names:
        table[k] = [r.get(k, float("nan")) for r in rows]
    return table


# ---------------------------------------------------------------------------- hooks
def run_info(info, path):
    """Fill ``info`` (:class:`ewald.runinfo.RunInfo`) from the pw.x input next to ``path``."""
    source = path if _is_pw_input(path) else find_input(path)
    if source is None:
        info.notes.append("no pw.x input next to the output (pw.in, or the output's name with .in); "
                          "run parameters unknown")
        return
    p = read_pw_input(source)
    info.files.append(str(source))
    info.parameters = p
    calc = str(p.get("calculation", "scf")).lower()
    info.kind = {"md": "md", "vc-md": "md", "relax": "relax", "vc-relax": "relax"}.get(calc, "static")
    if p.get("k_points"):
        info.kpoints = str(p["k_points"])
    if isinstance(p.get("nstep"), float):
        info.steps = int(p["nstep"])
    elif info.kind == "md":
        info.steps = 50
        info.notes.append("nstep not set: pw.x's default 50 assumed")
    if info.kind != "md":
        return
    info.timestep = float(p.get("dt", 20.0)) * RY_FS
    if "dt" not in p:
        info.notes.append("dt not set: pw.x's default 20 Ry a.u. (0.97 fs) assumed")
    thermostat = str(p.get("ion_temperature", "not_controlled")).lower()
    if thermostat in ("not_controlled", "initial"):
        info.ensemble = "NVE" if calc == "md" else "NPH"
    else:
        info.ensemble = "NPT" if calc == "vc-md" else "NVT"
        info.thermostat = _THERMOSTATS.get(thermostat)
        if isinstance(p.get("tempw"), float):
            info.temperature = (p["tempw"], p["tempw"])
        else:
            info.temperature = (300.0, 300.0)
            info.notes.append("tempw not set: pw.x's default 300 K assumed")
    if isinstance(p.get("iprint"), float):   # pw.x writes positions every step regardless; note only
        info.notes.append(f"iprint = {int(p['iprint'])} (pw.x still writes positions every step)")
    info.time_per_frame = info.timestep / 1000.0


def check(chk, info, path):
    """Findings from the pw.x output: errors, unconverged SCF, a run that did not finish."""
    if path is None or not is_pw_output(path):
        return
    end = _files.tail(path, 1 << 15).decode("utf-8", "replace")
    full = _files.text(path)
    m = re.search(r"%{20,}\n(.*?)\n\s*%{20,}", full, re.DOTALL)
    if m:
        chk.findings.append(Finding("error", "pw.x stopped with an error", " ".join(m.group(1).split())[:300]))
    unconverged = full.count("convergence NOT achieved")
    if unconverged:
        chk.findings.append(Finding("error", "SCF did not converge",
                                    f"'convergence NOT achieved' {unconverged} time(s); raise electron_maxstep "
                                    "or lower mixing_beta"))
    if "JOB DONE." not in end and not m:
        chk.findings.append(Finding("warning", "pw.x has not finished",
                                    "no 'JOB DONE.' at the end of the output: still running, killed or cut off"))
    if info.kind == "relax" and "JOB DONE." in end and "End of BFGS Geometry Optimization" not in full:
        chk.findings.append(Finding("warning", "Relaxation not converged",
                                        "pw.x ended without 'End of BFGS Geometry Optimization' (nstep reached?)"))


def workflow_step(name, folder, entries):
    """A folder holding a pw.x output is one step: its energy (eV), atom count and state."""
    from ewald.plugin_api import WorkflowStep

    files = sorted(n for n, (is_dir, size) in entries.items() if not is_dir and size > 0)
    lower = {n.lower(): n for n in files}
    out = next((lower[f] for f in _OUTPUTS if f in lower), None)
    if out is None:
        out = next((n for n in files if n.lower().endswith(".pwo")), None)
    if out is None:
        cands = [n for n in files if n.lower().endswith((".out", ".log"))][:20]
        out = next((n for n in cands if is_pw_output(_files.join(folder, n))), None)
    if out is None:
        return None
    path = _files.join(folder, out)
    step = WorkflowStep(name, work_dir=str(folder), path=path)
    step.scalars["code"] = "qe"
    text = _files.text(path)
    m = re.search(r"number of atoms/cell\s*=\s*(\d+)", text)
    if m:
        step.scalars["atoms"] = int(m.group(1))
    energies = _ENERGY.findall(text)
    if energies:
        step.scalars["energy"] = round(float(energies[-1]) * RY_EV, 6)
        if "atoms" in step.scalars:
            step.scalars["energy/atom"] = round(step.scalars["energy"] / step.scalars["atoms"], 6)
        if len(energies) > 1:
            step.scalars["ionic steps"] = len(energies)
    source = find_input(path)
    if source is not None:
        calc = str(read_pw_input(source).get("calculation", "scf")).lower()
        step.scalars["kind"] = {"md": "md", "vc-md": "md", "relax": "relax", "vc-relax": "relax"}.get(calc, "static")
    step.state = ("finished" if "JOB DONE." in text[-4096:] else
                  "excepted" if re.search(r"%{20,}\n.*Error", text[-8192:], re.DOTALL) else "running")
    return step


@simulation_code
def quantum_espresso():
    return SimulationCode(
        "qe", "Quantum ESPRESSO",
        "Plane-wave DFT (pw.x): SCF, relaxations and Born-Oppenheimer MD; run parameters from the pw.x input, "
        "energies per ionic step, SCF and finish checks, run folders in the Workflows side bar.",
        files=("*.pwo", "*.pwi", "pw.out", "espresso.pwo"), markers=_INPUTS, formats=("espresso-out", "espresso-in"),
        run_info=run_info, check=check, workflow_step=workflow_step, read_thermo=read_pw_steps,
        detect=is_pw_output)
