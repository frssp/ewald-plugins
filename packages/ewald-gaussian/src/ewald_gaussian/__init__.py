"""Gaussian as an EWALD simulation code.

What it adds to EWALD (``ewald.codes``): Gaussian inputs (``*.gjf``, ``*.com``) and checkpoint
files (``*.chk``, ``*.fchk``) are known by name, outputs (``*.log``, ``*.out``) by their
``Entering Gaussian System`` banner; ``run_info`` reads the route section (method, basis,
``opt``, ``freq``, ``irc``, ``admp``/``bomd``) from the output or the input; ``check_run``
reports ``Error termination``, runs without ``Normal termination``, optimizations that did not
converge and imaginary frequencies; a folder with a Gaussian output is a step of the Workflows
side bar; ``load_table("opt.log")`` reads the SCF energy (eV) and the force criteria of every
optimization step. ASE reads the structures (format ``gaussian-out``).
"""
from __future__ import annotations

import re

from ewald.plugin_api import Finding, SimulationCode, simulation_code

from . import _files
from ._files import HARTREE_EV

__version__ = "0.1.0"
__all__ = ["gaussian", "is_gaussian_output", "read_route", "read_steps", "frequencies", "run_info", "check",
           "workflow_step"]

_SCF = re.compile(r"SCF Done:\s+E\((\S+)\)\s+=\s+(-?[\d.]+(?:[DdEe][-+]?\d+)?)")


def is_gaussian_output(path) -> bool:
    """A Gaussian output (any name), by its banner."""
    head = _files.head(path, 1 << 13)
    return b"Entering Gaussian System" in head or (b"Gaussian, Inc." in head and b"Cite this work" in head)


def _detect(path) -> bool:
    return _files.basename(path).lower().endswith((".log", ".out", ".txt")) and is_gaussian_output(path)


def read_route(path) -> str:
    """The route section (``#p B3LYP/6-31G(d) opt freq``) of a Gaussian output or input, on one line."""
    text = _files.text(path, 4 << 20)
    if is_gaussian_output(path):
        m = re.search(r"\n -{5,}\n( #.*?)\n -{5,}\n", text, re.DOTALL)
        if m:
            return " ".join(line.strip() for line in m.group(1).split("\n"))
    lines, route = text.split("\n"), []
    for k, line in enumerate(lines):
        if line.strip().startswith("#"):
            for nxt in lines[k:]:
                if not nxt.strip():
                    break
                route.append(nxt.strip())
            break
    if not route:
        raise ValueError(f"{_files.basename(path)}: no route section (# line)")
    return " ".join(route)


def _keywords(route: str) -> dict:
    """``{"method": "B3LYP", "basis": "6-31G(d)", "opt": "(tight)", "freq": "", ...}`` of a route."""
    body = route.strip()
    body = body[1:] if body.startswith("#") else body
    tokens = re.findall(r"[^\s(]+\([^)]*\)|\S+", body)
    if tokens and tokens[0].lower() in ("p", "n", "t"):
        tokens = tokens[1:]
    out = {}
    for tok in tokens:
        if "/" in tok and "=" not in tok.split("/")[0] and "method" not in out:
            out["method"], _, out["basis"] = tok.partition("/")
            continue
        key = re.split(r"[=(]", tok, maxsplit=1)[0].lower()
        out[key] = tok[len(key):].lstrip("=")
    return out


def frequencies(text: str) -> list[float]:
    """Harmonic frequencies (cm⁻¹, negative = imaginary) of the last frequency job in an output."""
    return [float(x) for line in re.findall(r"^ Frequencies --\s+(.*)$", text, re.MULTILINE) for x in line.split()]


def read_steps(path) -> dict:
    """One row per SCF of a Gaussian output (each optimization step): ``Step``, ``Energy``
    (eV) and, where printed, ``Max Force`` and ``RMS Force`` (Hartree/Bohr)."""
    rows = []
    for line in _files.text(path).split("\n"):
        m = _SCF.search(line)
        if m:
            rows.append({"Energy": float(m.group(2).replace("D", "E")) * HARTREE_EV})
            continue
        s = line.split()
        if rows and len(s) >= 4 and s[0] in ("Maximum", "RMS") and s[1] == "Force":
            rows[-1]["Max Force" if s[0] == "Maximum" else "RMS Force"] = float(s[2])
    if not rows:
        raise ValueError(f"{_files.basename(path)}: no 'SCF Done' line (not a Gaussian output, or no SCF finished)")
    table = {"Step": list(range(len(rows)))}
    for k in ("Energy", "Max Force", "RMS Force"):
        if any(k in r for r in rows):
            table[k] = [r.get(k, float("nan")) for r in rows]
    return table


def _source(path) -> str | None:
    if path is None:
        return None
    name = _files.basename(path).lower()
    if is_gaussian_output(path) or name.endswith((".gjf", ".com", ".gau")):
        return str(path)
    folder = _files.parent(path)
    stem = name.rsplit(".", 1)[0]
    listed = _files.files_in(folder)
    for n in listed:
        if n.lower().rsplit(".", 1)[0] == stem and n.lower().endswith((".log", ".out")) and is_gaussian_output(
                _files.join(folder, n)):
            return _files.join(folder, n)
    outs = [n for n in listed if _detect(_files.join(folder, n))]
    return _files.join(folder, outs[0]) if len(outs) == 1 else None


def run_info(info, path):
    """Fill ``info`` from the route section of the Gaussian output (or input) of ``path``."""
    source = _source(path)
    if source is None:
        info.notes.append("no Gaussian output or input next to the file; run parameters unknown")
        return
    info.files.append(source)
    try:
        route = read_route(source)
    except ValueError as exc:
        info.notes.append(str(exc))
        return
    kw = _keywords(route)
    info.parameters = {"route": route, **kw}
    if "opt" in kw:
        info.kind = "relax"
        m = re.search(r"maxcycles?=(\d+)", kw["opt"], re.IGNORECASE)
        if m:
            info.steps = int(m.group(1))
    elif "admp" in kw or "bomd" in kw:
        info.kind = "md"
        info.ensemble = "NVE"
        info.notes.append("ADMP/BOMD: microcanonical unless a thermostat is set in the route")
        m = re.search(r"maxpoints=(\d+)", route, re.IGNORECASE)
        if m:
            info.steps = int(m.group(1))
    elif "freq" in kw:
        info.kind = "phonon"
    elif "irc" in kw:
        info.kind = "neb"
        info.notes.append("IRC: a reaction path, shown as kind 'neb'")
    else:
        info.kind = "static"
    if "freq" in kw and info.kind == "relax":
        info.notes.append("opt freq: the frequencies are those of the optimized structure")


def check(chk, info, path):
    """Findings from the Gaussian output: error or no termination, optimization not converged,
    imaginary frequencies."""
    source = _source(path)
    if source is None or not is_gaussian_output(source):
        return
    text = _files.text(source)
    errors = re.findall(r"Error termination.*", text)
    if errors:
        before = text[:text.find(errors[0])].rstrip().split("\n")[-3:]
        chk.findings.append(Finding("error", "Gaussian stopped with an error",
                                    " ".join(" ".join(before).split())[-250:] + " | " + errors[0].strip()))
    elif "Normal termination" not in text[-4096:]:
        chk.findings.append(Finding("warning", "Gaussian has not finished",
                                    f"no 'Normal termination' at the end of {_files.basename(source)}: still "
                                    "running, killed or cut off"))
    if info.kind == "relax" and "Optimization completed" not in text and not errors:
        if "Normal termination" in text[-4096:] or "Optimization stopped" in text:
            chk.findings.append(Finding("warning", "Optimization not converged",
                                        "no 'Optimization completed' (MaxCycles reached?): the last structure is "
                                        "not a stationary point"))
    imaginary = [f for f in frequencies(text) if f < 0]
    if imaginary:
        level = "warning" if len(imaginary) > 1 or info.kind == "relax" else "info"
        chk.findings.append(Finding(level, f"{len(imaginary)} imaginary frequenc{'y' if len(imaginary) == 1 else 'ies'}",
                                    ", ".join(f"{f:.1f}i cm⁻¹".replace("-", "") for f in imaginary)
                                    + ("; one is expected at a transition state" if len(imaginary) == 1 else "")))


def workflow_step(name, folder, entries):
    """A folder with a Gaussian output is one step: kind, energy (eV), state."""
    from ewald.plugin_api import WorkflowOutput, WorkflowStep

    files = sorted(n for n, (is_dir, size) in entries.items() if not is_dir and size > 0)
    cands = [n for n in files if n.lower().endswith((".log", ".out"))][:20]
    out = next((n for n in cands if is_gaussian_output(_files.join(folder, n))), None)
    if out is None:
        return None
    path = _files.join(folder, out)
    step = WorkflowStep(name, work_dir=str(folder), path=path)
    step.scalars["code"] = "gaussian"
    text = _files.text(path)
    try:
        kw = _keywords(read_route(path))
        step.scalars["kind"] = ("relax" if "opt" in kw else "md" if ("admp" in kw or "bomd" in kw)
                                else "phonon" if "freq" in kw else "static")
        if kw.get("method"):
            step.scalars["method"] = f"{kw['method']}/{kw.get('basis', '')}".rstrip("/")
    except ValueError:
        pass
    energies = _SCF.findall(text)
    if energies:
        step.scalars["energy"] = round(float(energies[-1][1].replace("D", "E")) * HARTREE_EV, 6)
        if len(energies) > 1:
            step.scalars["steps"] = len(energies)
    m = re.search(r"NAtoms=\s*(\d+)", text)
    if m:
        step.scalars["atoms"] = int(m.group(1))
    imaginary = [f for f in frequencies(text) if f < 0]
    if frequencies(text):
        step.scalars["imaginary frequencies"] = len(imaginary)
    step.state = ("excepted" if "Error termination" in text else
                  "finished" if "Normal termination" in text[-4096:] else "running")
    for n in files:
        if n.lower().endswith((".chk", ".fchk")):
            step.outputs.append(WorkflowOutput(n, _files.join(folder, n), kind="data", note="checkpoint"))
    return step


@simulation_code
def gaussian():
    return SimulationCode(
        "gaussian", "Gaussian",
        "Molecular quantum chemistry: the route section as run info (opt, freq, IRC, ADMP/BOMD), SCF energies and "
        "forces per optimization step, termination, convergence and imaginary-frequency checks, run folders in "
        "the Workflows side bar.",
        files=("*.gjf", "*.com", "*.gau", "*.chk", "*.fchk"), formats=("gaussian-out", "gaussian-in"),
        run_info=run_info, check=check, workflow_step=workflow_step, read_thermo=read_steps, detect=_detect)
