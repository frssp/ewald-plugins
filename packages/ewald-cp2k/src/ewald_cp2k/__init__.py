"""CP2K as an EWALD simulation code.

What it adds to EWALD (``ewald.codes``): CP2K's files are known by name (``*-pos-*.xyz``,
``*.ener``, ``*-1.cell``, ``*.restart``) or content (an input with ``&GLOBAL``/``&FORCE_EVAL``, an
output with ``CP2K|`` lines); ``run_info`` reads the input next to them (``RUN_TYPE``, ``&MD``
``ENSEMBLE``, ``STEPS``, ``TIMESTEP``, ``TEMPERATURE``, thermostat, trajectory stride, ``@SET``
variables); the ``PROJECT-1.ener`` file is joined to the frames of ``PROJECT-pos-1.xyz``
(``import_file(..., thermo="auto")``; EWALD reads the step from the xyz comment ``i = ...``) and
``load_table("h2o-1.ener")`` reads it alone; ``check_run`` reports unconverged SCF, aborts and runs
without ``PROGRAM ENDED AT``; a folder with a CP2K run is a step of the Workflows side bar.
Energies are converted from Hartree to eV.
"""
from __future__ import annotations

import re

from ewald.plugin_api import Finding, SimulationCode, simulation_code

from . import _files
from ._files import HARTREE_EV

__version__ = "0.1.0"
__all__ = ["cp2k", "read_input", "read_ener", "is_cp2k_input", "is_cp2k_output", "find_input", "run_info",
           "check", "workflow_step"]

_KIND = {"md": "md", "geo_opt": "relax", "cell_opt": "relax", "energy": "static", "energy_force": "static",
         "band": "neb", "vibrational_analysis": "phonon", "wfn_opt": "static", "debug": "static"}
_ENSEMBLE = {"nve": "NVE", "nvt": "NVT", "npt_i": "NPT", "npt_f": "NPT", "npt_ia": "NPT", "nph": "NPH",
             "npe_i": "NPH", "npe_f": "NPH", "langevin": "NVT", "isokin": "NVT", "msst": "NPH",
             "msst_damped": "NPH", "reftraj": None, "hydrostatic_shock": "NPH"}
_THERMOSTAT = {"nose": "nose-hoover", "csvr": "csvr", "gle": "gld", "ad_langevin": "langevin"}
_ENERGY = re.compile(r"ENERGY\|\s*Total FORCE_EVAL \(\s*\w+\s*\) energy[^:]*:\s*(-?[\d.]+(?:[EeDd][-+]?\d+)?)")


# ---------------------------------------------------------------------------- reading
def is_cp2k_input(path) -> bool:
    head = _files.head(path, 1 << 14).upper()
    return b"&FORCE_EVAL" in head or (b"&GLOBAL" in head and b"PROJECT" in head)


def is_cp2k_output(path) -> bool:
    head = _files.head(path, 1 << 14)
    return b" CP2K| " in head or b"**** **** ******  **  PROGRAM STARTED AT" in head


def _detect(path) -> bool:
    name = _files.basename(path).lower()
    if name.endswith((".inp", ".in")):
        return is_cp2k_input(path)
    return name.endswith((".out", ".log")) and is_cp2k_output(path)


def read_input(path) -> dict:
    """The keywords of a CP2K input as ``{"SECTION/SUB/KEYWORD": value}`` (upper-case paths,
    numbers as floats, ``@SET`` variables substituted, ``[unit]`` prefixes dropped with the unit
    kept under ``KEYWORD@unit``). ``@INCLUDE`` files are not followed (noted under ``@INCLUDE``)."""
    out, stack, variables = {}, [], {}
    for raw in _files.text(path).split("\n"):
        line = re.split(r"[!#]", raw, maxsplit=1)[0].strip()
        if not line:
            continue
        upper = line.upper()
        if upper.startswith("@SET"):
            parts = line.split(None, 2)
            if len(parts) == 3:
                variables[parts[1].upper()] = parts[2].strip()
            continue
        if upper.startswith("@INCLUDE"):
            out.setdefault("@INCLUDE", []).append(line.split(None, 1)[-1])
            continue
        if upper.startswith("@"):
            continue
        line = re.sub(r"\$\{?(\w+)\}?", lambda m: variables.get(m.group(1).upper(), m.group(0)), line)
        if line.startswith("&"):
            word = line[1:].split()[0].upper() if len(line) > 1 else ""
            if word == "END":
                if stack:
                    stack.pop()
            else:
                stack.append(word)
                rest = line.split(None, 1)
                if len(rest) > 1:   # &KIND H, &MD (section parameter)
                    out["/".join(stack) + "/_"] = rest[1].strip()
            continue
        parts = line.split(None, 1)
        key, value = parts[0].upper(), parts[1].strip() if len(parts) > 1 else ".TRUE."
        unit = None
        m = re.match(r"\[([^\]]+)\]\s*(.*)", value)
        if m:
            unit, value = m.group(1), m.group(2)
        try:
            value = float(value.split()[0]) if len(value.split()) == 1 else value
        except ValueError:
            pass
        name = "/".join([*stack, key])
        out[name] = value
        if unit:
            out[name + "@unit"] = unit
    return out


def find_input(path) -> str | None:
    """The CP2K input of a run file: same project name (``h2o-pos-1.xyz`` -> ``h2o.inp``), else
    the only CP2K input in the folder."""
    folder, name = _files.parent(path), _files.basename(path)
    listed = _files.files_in(folder)
    inputs = [n for n in listed if n.lower().endswith((".inp", ".in")) and is_cp2k_input(_files.join(folder, n))]
    if name in inputs:
        return _files.join(folder, name)
    project = re.split(r"-(?:pos|vel|frc|1|cell)", name, maxsplit=1)[0].rsplit(".", 1)[0].lower()
    same = [n for n in inputs if n.rsplit(".", 1)[0].lower() == project]
    if same:
        return _files.join(folder, same[0])
    return _files.join(folder, inputs[0]) if len(inputs) == 1 else None


def read_ener(path) -> dict:
    """A CP2K ``.ener`` file as a table: ``Step``, ``Time`` (fs), ``Kinetic Energy``,
    ``Temperature`` (K), ``Potential Energy``, ``Conserved Energy`` (eV) and ``Used Time`` (s)."""
    rows = []
    for line in _files.text(path).split("\n"):
        tok = line.split()
        if not tok or tok[0].startswith("#"):
            continue
        try:
            values = [float(t) for t in tok[:7]]
        except ValueError:
            raise ValueError(f"{_files.basename(path)}: not a CP2K .ener file (line {line.strip()[:40]!r})") from None
        if len(values) >= 6:
            rows.append(values)
    if not rows:
        raise ValueError(f"{_files.basename(path)}: no rows (not a CP2K .ener file, or the run has not started)")
    table = {"Step": [int(r[0]) for r in rows], "Time": [r[1] for r in rows],
             "Kinetic Energy": [r[2] * HARTREE_EV for r in rows], "Temperature": [r[3] for r in rows],
             "Potential Energy": [r[4] * HARTREE_EV for r in rows],
             "Conserved Energy": [r[5] * HARTREE_EV for r in rows]}
    if all(len(r) > 6 for r in rows):
        table["Used Time"] = [r[6] for r in rows]
    return table


def _to_fs(value, unit) -> float:
    unit = (unit or "fs").lower()
    return float(value) * {"fs": 1.0, "ps": 1000.0, "au_t": 2.4188843265857e-2, "s": 1e15}.get(unit, 1.0)


# ---------------------------------------------------------------------------- hooks
def run_info(info, path):
    """Fill ``info`` (:class:`ewald.runinfo.RunInfo`) from the CP2K input of ``path``."""
    source = path if is_cp2k_input(path) else find_input(path)
    if source is None:
        info.notes.append("no CP2K input next to the file (PROJECT.inp); run parameters unknown")
        return
    p = read_input(source)
    info.files.append(str(source))
    info.parameters = {k: v for k, v in p.items() if not isinstance(v, list)}
    if p.get("@INCLUDE"):
        info.notes.append(f"@INCLUDE files not read: {', '.join(p['@INCLUDE'])}")
    run_type = str(p.get("GLOBAL/RUN_TYPE", "ENERGY_FORCE")).lower()
    info.kind = _KIND.get(run_type, "static")
    md = "MOTION/MD/"
    if info.kind == "relax":
        sec = "MOTION/GEO_OPT/" if run_type == "geo_opt" else "MOTION/CELL_OPT/"
        info.steps = int(p.get(sec + "MAX_ITER", 200))
    if info.kind != "md":
        return
    ensemble = str(p.get(md + "ENSEMBLE", "NVE")).lower()
    info.ensemble = _ENSEMBLE.get(ensemble, ensemble.upper())
    if md + "ENSEMBLE" not in p:
        info.notes.append("ENSEMBLE not set: CP2K's default NVE assumed")
    info.steps = int(p.get(md + "STEPS", 3))
    info.timestep = _to_fs(p.get(md + "TIMESTEP", 0.5), p.get(md + "TIMESTEP@unit"))
    if md + "TIMESTEP" not in p:
        info.notes.append("TIMESTEP not set: CP2K's default 0.5 fs assumed")
    if info.ensemble in ("NVT", "NPT"):
        t = float(p.get(md + "TEMPERATURE", 300.0))
        info.temperature = (t, t)
        if md + "TEMPERATURE" not in p:
            info.notes.append("TEMPERATURE not set: CP2K's default 300 K assumed")
        if ensemble == "langevin":
            info.thermostat = "langevin"
        else:
            kind = str(p.get(md + "THERMOSTAT/TYPE", "NOSE")).lower()
            info.thermostat = _THERMOSTAT.get(kind)
    if info.ensemble == "NPT" and isinstance(p.get(md + "BAROSTAT/PRESSURE"), float):
        info.pressure = p[md + "BAROSTAT/PRESSURE"]
    each = p.get("MOTION/PRINT/TRAJECTORY/EACH/MD", 1)
    try:
        info.time_per_frame = info.timestep * float(each) / 1000.0
    except (TypeError, ValueError):
        pass


def check(chk, info, path):
    """Findings from the CP2K output next to ``path``: aborts, SCF not converged, not finished."""
    out = _output_of(path)
    if out is None:
        return
    text = _files.text(out)
    aborted = _abort_message(text)
    if aborted is not None:
        chk.findings.append(Finding("error", "CP2K aborted", aborted))
    n = text.count("SCF run NOT converged")
    if n:
        chk.findings.append(Finding("warning", "SCF did not converge",
                                    f"'SCF run NOT converged' in {n} step(s); their energies and forces are "
                                    "not reliable (raise MAX_SCF, use OT or better mixing)"))
    if "PROGRAM ENDED AT" not in text[-8192:] and aborted is None:
        chk.findings.append(Finding("warning", "CP2K has not finished",
                                    f"no 'PROGRAM ENDED AT' at the end of {_files.basename(out)}: still running, "
                                    "killed or cut off"))


def _abort_message(text: str) -> str | None:
    """The message of CP2K's ``[ABORT]`` box (the lines after it up to the closing row of stars)."""
    lines = text.split("\n")
    for k, line in enumerate(lines):
        if "[ABORT]" in line:
            words = []
            for nxt in lines[k + 1:k + 12]:
                body = nxt.strip().strip("*").strip()
                if not body and set(nxt.strip()) <= {"*"} and nxt.strip():
                    break
                if body:
                    words.append(body)
            return " ".join(" ".join(words).split())[:300]
    return None


def _output_of(path) -> str | None:
    if path is None:
        return None
    if is_cp2k_output(path):
        return str(path)
    folder = _files.parent(path)
    outs = [n for n in _files.files_in(folder) if n.lower().endswith((".out", ".log"))][:20]
    found = [n for n in outs if is_cp2k_output(_files.join(folder, n))]
    return _files.join(folder, found[0]) if found else None


def workflow_step(name, folder, entries):
    """A folder with a CP2K input and an output or trajectory is one step: kind, energy (eV), state."""
    from ewald.plugin_api import WorkflowOutput, WorkflowStep

    files = sorted(n for n, (is_dir, size) in entries.items() if not is_dir and size > 0)
    inputs = [n for n in files if n.lower().endswith(".inp")][:10]
    inp = next((n for n in inputs if is_cp2k_input(_files.join(folder, n))), None)
    outs = [n for n in files if n.lower().endswith((".out", ".log"))][:20]
    out = next((n for n in outs if is_cp2k_output(_files.join(folder, n))), None)
    if inp is None and out is None:
        return None
    trajs = [n for n in files if re.search(r"-pos-\d+\.(xyz|dcd|pdb)$", n, re.IGNORECASE)]
    if inp is None and not trajs and out is None:
        return None
    kind = None
    if inp is not None:
        kind = _KIND.get(str(read_input(_files.join(folder, inp)).get("GLOBAL/RUN_TYPE", "ENERGY_FORCE")).lower())
    main = trajs[0] if trajs and kind in ("md", "relax", None) else out or (trajs[0] if trajs else inp)
    step = WorkflowStep(name, work_dir=str(folder), path=_files.join(folder, main))
    step.scalars["code"] = "cp2k"
    if kind:
        step.scalars["kind"] = kind
    if out is not None:
        text = _files.text(_files.join(folder, out))
        energies = _ENERGY.findall(text)
        if energies:
            step.scalars["energy"] = round(float(energies[-1].replace("D", "E")) * HARTREE_EV, 6)
            if len(energies) > 1:
                step.scalars["steps"] = len(energies)
        m = re.search(r"- Atoms:\s+(\d+)", text)
        if m:
            step.scalars["atoms"] = int(m.group(1))
            if "energy" in step.scalars:
                step.scalars["energy/atom"] = round(step.scalars["energy"] / step.scalars["atoms"], 6)
        step.state = ("finished" if "PROGRAM ENDED AT" in text[-8192:] else
                      "excepted" if _abort_message(text[-16384:]) is not None else "running")
        if main != out:
            step.outputs.append(WorkflowOutput(out, _files.join(folder, out), kind="file", note="output"))
    for n in files:
        if n.lower().endswith(".ener"):
            step.outputs.append(WorkflowOutput(n, _files.join(folder, n), kind="data", note="energies per MD step"))
    return step


@simulation_code
def cp2k():
    return SimulationCode(
        "cp2k", "CP2K",
        "DFT, tight-binding and force-field MD (Quickstep and others): run parameters from the input, the .ener "
        "file joined to the -pos-1.xyz frames, SCF and finish checks, run folders in the Workflows side bar.",
        files=("*-pos-*.xyz", "*-pos-*.dcd", "*-vel-*.xyz", "*-frc-*.xyz", "*.ener", "*-1.cell", "*-1.restart"),
        formats=("extxyz", "cp2k-dcd", "cp2k-restart"), thermo={"extxyz": ("*-1.ener",)},
        run_info=run_info, check=check, workflow_step=workflow_step, read_thermo=read_ener, detect=_detect)
