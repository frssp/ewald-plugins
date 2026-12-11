"""GPAW as an EWALD simulation code.

GPAW runs are Python scripts, so what a run was comes from GPAW's text output (``txt=``) and, for
MD, the log ASE's ``MDLogger`` writes next to it. What it adds to EWALD (``ewald.codes``): GPAW
text outputs are known by their banner (any name: ``gpaw.txt``, ``relax.out``), ``.gpw`` files by
name; ``run_info`` reads the mode (plane waves and cutoff, LCAO, FD), XC functional, k-points
and spin from the output, and the kind (relaxation when several ionic steps, MD when an ASE MD log
sits next to it); ``check_run`` reports SCF that did not converge and runs without GPAW's timing
table at the end; a folder with a GPAW output is a step of the Workflows side bar;
``load_table("relax.txt")`` reads the energy, extrapolated energy and largest force of every
ionic step. ASE reads the structures (format ``gpaw-out``).
"""
from __future__ import annotations

import re

from ewald.plugin_api import Finding, SimulationCode, simulation_code

from . import _files

__version__ = "0.1.0"
__all__ = ["gpaw", "is_gpaw_output", "read_steps", "read_settings", "run_info", "check", "workflow_step"]

_BANNER = (b"___ ___ ___ _ _ _", b"gpaw.readthedocs.io", b"wiki.fysik.dtu.dk/gpaw")
_MD_LOG = re.compile(r"Time\[ps\]\s+Etot\[eV\]\s+Epot\[eV\]\s+Ekin\[eV\]\s+T\[K\]")


def is_gpaw_output(path) -> bool:
    """A GPAW text output, by its banner or documentation link (any file name)."""
    if _files.basename(path).lower().endswith((".gpw", ".py", ".traj")):
        return False
    head = _files.head(path, 1 << 12)
    return any(b in head for b in _BANNER)


def read_settings(path) -> dict:
    """What GPAW's text output says about the calculator: ``mode``, ``cutoff`` (eV), ``xc``,
    ``kpoints``, ``spinpol``, ``version``, ``atoms``."""
    text = _files.text(path, 4 << 20)
    out = {}
    m = re.search(r"\|__ \|  _\|___\|_____\|\s+([\w.+-]+)", text)
    if m:
        out["version"] = m.group(1)
    m = re.search(r"Wave functions:\s*(.*)", text)
    if m:
        kind = m.group(1).strip().lower()
        out["mode"] = "pw" if "plane wave" in kind else "lcao" if "lcao" in kind else "fd" if "uniform" in kind else kind
    m = re.search(r"Cutoff energy:\s*([\d.]+)\s*eV", text)
    if m:
        out["cutoff"] = float(m.group(1))
    m = re.search(r"XC parameters:\s*(\S+)", text)
    if m:
        out["xc"] = m.group(1)
    m = re.search(r"(\d+) k-points?: ([^\n]*)", text)
    if m:
        out["kpoints"] = f"{m.group(1)} k-points: {m.group(2).strip()}"
    m = re.search(r"Spin-polarized calculation", text)
    out["spinpol"] = bool(m)
    m = re.search(r"Number of atoms:\s*(\d+)", text)
    if m:
        out["atoms"] = int(m.group(1))
    return out


_FREE = re.compile(r"^Free energy:\s+(-?[\d.]+)", re.MULTILINE)
_EXTRA = re.compile(r"^Extrapolated:\s+(-?[\d.]+)", re.MULTILINE)


def read_steps(path) -> dict:
    """One row per ionic step of a GPAW output: ``Step``, ``Free Energy`` and ``Energy``
    (extrapolated to zero width; eV) and ``Max Force`` (eV/Å, when forces were printed)."""
    text = _files.text(path)
    blocks = re.split(r"\nEnergy contributions relative to reference atoms", text)[1:]
    rows = []
    for block in blocks:
        free, extra = _FREE.search(block), _EXTRA.search(block)
        if free is None:
            continue
        row = {"Free Energy": float(free.group(1)), "Energy": float(extra.group(1)) if extra else float(free.group(1))}
        forces = re.search(r"Forces in eV/Ang:\n((?:\s*\d+\s+\w+\s+-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+\s*\n)+)", block)
        if forces:
            vecs = [[float(x) for x in line.split()[2:5]] for line in forces.group(1).strip().split("\n")]
            row["Max Force"] = max((sum(c * c for c in v)) ** 0.5 for v in vecs)
        rows.append(row)
    if not rows:
        raise ValueError(f"{_files.basename(path)}: no 'Free energy:' line (not a GPAW output, or no SCF finished)")
    table = {"Step": list(range(len(rows)))}
    for k in ("Free Energy", "Energy", "Max Force"):
        if any(k in r for r in rows):
            table[k] = [r.get(k, float("nan")) for r in rows]
    return table


def _md_log_next_to(path) -> str | None:
    folder = _files.parent(path)
    for n in _files.files_in(folder):
        if n.lower().endswith((".log", ".txt")) and _MD_LOG.search(_files.head(_files.join(folder, n), 512).decode(
                "utf-8", "replace")):
            return _files.join(folder, n)
    return None


def _output_of(path) -> str | None:
    if path is None:
        return None
    if is_gpaw_output(path):
        return str(path)
    folder = _files.parent(path)
    cands = [n for n in _files.files_in(folder) if n.lower().endswith((".txt", ".out", ".log"))][:20]
    found = [n for n in cands if is_gpaw_output(_files.join(folder, n))]
    return _files.join(folder, found[0]) if found else None


def run_info(info, path):
    """Fill ``info`` from the GPAW output of ``path`` (and an ASE MD log next to it)."""
    out = _output_of(path)
    if out is None:
        info.notes.append("no GPAW text output (txt=) next to the file; run parameters unknown")
        return
    info.files.append(out)
    p = read_settings(out)
    info.parameters = p
    if p.get("kpoints"):
        info.kpoints = p["kpoints"]
    text = _files.text(out)
    ionic = len(_FREE.findall(text))
    md_log = _md_log_next_to(out)
    if md_log is not None:
        info.kind = "md"
        info.files.append(md_log)
        rows = [line.split() for line in _files.text(md_log).split("\n")[1:] if line.strip()]
        times = [float(r[0]) for r in rows if r and _number(r[0])]
        if len(times) > 1:
            info.time_per_frame = times[1] - times[0]   # ps between logged steps
        info.notes.append("GPAW MD runs through ASE; the ensemble and time step are in the script, not the "
                          "output: the time between logged steps comes from the ASE MD log")
    else:
        info.kind = "relax" if ionic > 1 else "static"
        if ionic > 1:
            info.steps = ionic


def _number(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def check(chk, info, path):
    """Findings from the GPAW output: SCF that did not converge, a run without the timing table."""
    out = _output_of(path)
    if out is None:
        return
    text = _files.text(out)
    if "Did not converge" in text or "KohnShamConvergenceError" in text:
        chk.findings.append(Finding("error", "SCF did not converge",
                                    "GPAW says 'Did not converge': raise maxiter, lower the mixer beta or smear "
                                    "the occupations"))
    if not re.search(r"^Total:\s+[\d.]+", text[-16384:], re.MULTILINE):
        chk.findings.append(Finding("warning", "GPAW has not finished",
                                    f"no timing table ('Total:') at the end of {_files.basename(out)}: still "
                                    "running, killed, or the script went on after the calculator"))


def workflow_step(name, folder, entries):
    """A folder with a GPAW text output is one step: kind, energy (eV), atoms and state."""
    from ewald.plugin_api import WorkflowOutput, WorkflowStep

    files = sorted(n for n, (is_dir, size) in entries.items() if not is_dir and size > 0)
    cands = [n for n in files if n.lower().endswith((".txt", ".out", ".log"))][:20]
    out = next((n for n in cands if is_gpaw_output(_files.join(folder, n))), None)
    if out is None:
        return None
    path = _files.join(folder, out)
    trajs = [n for n in files if n.lower().endswith(".traj")]
    step = WorkflowStep(name, work_dir=str(folder), path=_files.join(folder, trajs[0]) if trajs else path)
    step.scalars["code"] = "gpaw"
    text = _files.text(path)
    energies = _EXTRA.findall(text) or _FREE.findall(text)
    p = read_settings(path)
    step.scalars["kind"] = "md" if _md_log_next_to(path) else "relax" if len(_FREE.findall(text)) > 1 else "static"
    if energies:
        step.scalars["energy"] = round(float(energies[-1]), 6)
    if p.get("atoms"):
        step.scalars["atoms"] = p["atoms"]
        if "energy" in step.scalars:
            step.scalars["energy/atom"] = round(step.scalars["energy"] / p["atoms"], 6)
    step.state = "finished" if re.search(r"^Total:\s+[\d.]+", text[-16384:], re.MULTILINE) else "running"
    if trajs:
        step.outputs.append(WorkflowOutput(out, path, kind="file", note="GPAW output"))
    for n in files:
        if n.lower().endswith(".gpw"):
            step.outputs.append(WorkflowOutput(n, _files.join(folder, n), kind="data", note="GPAW restart file"))
    return step


@simulation_code
def gpaw():
    return SimulationCode(
        "gpaw", "GPAW",
        "Real-space, plane-wave and LCAO DFT driven from Python (ASE): mode, XC and k-points from the text output, "
        "energies and forces per ionic step, convergence and finish checks, run folders in the Workflows side bar.",
        files=("*.gpw",), formats=("gpaw-out", "gpw"),
        run_info=run_info, check=check, workflow_step=workflow_step, read_thermo=read_steps, detect=is_gpaw_output)
