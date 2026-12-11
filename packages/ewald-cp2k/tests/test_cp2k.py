"""ewald-cp2k against small synthetic CP2K inputs, outputs, .ener and -pos-1.xyz files (written in
the layout CP2K 2024 prints; the container cannot download real runs)."""
import pytest

import ewald_cp2k
from ewald import codes, load, load_table, plugins
from ewald.runinfo import RunCheck, run_info

HARTREE_EV = 27.211386245988

INPUT = """@SET TEMP 350
&GLOBAL
  PROJECT h2o
  RUN_TYPE MD   ! molecular dynamics
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    &SCF
      MAX_SCF 30
    &END SCF
  &END DFT
&END FORCE_EVAL
&MOTION
  &MD
    ENSEMBLE NVT
    STEPS 10
    TIMESTEP [fs] 0.5
    TEMPERATURE ${TEMP}
    &THERMOSTAT
      TYPE CSVR
    &END THERMOSTAT
  &END MD
  &PRINT
    &TRAJECTORY
      &EACH
        MD 5
      &END EACH
    &END TRAJECTORY
  &END PRINT
&END MOTION
"""

ENER = """#     Step Nr.          Time[fs]        Kin.[a.u.]          Temp[K]            Pot.[a.u.]        Cons Qty[a.u.]        UsedTime[s]
         0            0.000000         0.004000000       350.000000000       -17.100000000       -17.096000000         0.000000000
         5            2.500000         0.004100000       358.000000000       -17.100500000       -17.096400000         1.200000000
        10            5.000000         0.003900000       341.000000000       -17.100200000       -17.096300000         2.400000000
"""

OUTPUT = """ DBCSR| Multiplication driver                                               BLAS
 **** **** ******  **  PROGRAM STARTED AT               2026-12-10 10:00:00.000
 CP2K| version string:                                          CP2K version 2024.1
 - Atoms:                                                                      3
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:              -17.100000000000000
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:              -17.100200000000000
"""
ENDED = " **** **** ******  **  PROGRAM ENDED AT                 2026-12-10 10:01:00.000\n"

FRAME = "3\n i =       {i}, time =        {t:.3f}, E =       -17.1\nO 0 0 0\nH 0.76 0.59 0\nH -0.76 0.59 0\n"


@pytest.fixture(autouse=True)
def registered(tmp_path, monkeypatch):
    monkeypatch.setenv("EWALD_CONFIG_DIR", str(tmp_path / "config"))
    plugins.register_simulation_code(ewald_cp2k.cp2k)


def write_run(folder, done=True, crlf=False):
    folder.mkdir(parents=True, exist_ok=True)
    nl = "\r\n" if crlf else "\n"
    for name, text in (("h2o.inp", INPUT), ("h2o-1.ener", ENER), ("cp2k.out", OUTPUT + (ENDED if done else "")),
                       ("h2o-pos-1.xyz", "".join(FRAME.format(i=i, t=i * 0.5) for i in (0, 5, 10)))):
        (folder / name).write_bytes(text.replace("\n", nl).encode())
    return folder / "h2o-pos-1.xyz"


def test_registered_and_files_known(tmp_path):
    traj = write_run(tmp_path / "md")
    assert codes.get("cp2k").title == "CP2K"
    for name in ("h2o-pos-1.xyz", "h2o-1.ener", "cp2k.out", "h2o.inp"):
        assert codes.code_of(traj.parent / name).name == "cp2k", name
    (tmp_path / "other.inp").write_text("title\n", encoding="utf-8")
    assert codes.code_of(tmp_path / "other.inp") is None


def test_input_sections_variables_and_units(tmp_path):
    write_run(tmp_path / "md")
    p = ewald_cp2k.read_input(tmp_path / "md" / "h2o.inp")
    assert p["GLOBAL/RUN_TYPE"] == "MD" and p["MOTION/MD/TEMPERATURE"] == 350.0
    assert p["MOTION/MD/TIMESTEP"] == 0.5 and p["MOTION/MD/TIMESTEP@unit"] == "fs"
    assert p["MOTION/PRINT/TRAJECTORY/EACH/MD"] == 5.0


@pytest.mark.parametrize("crlf", [False, True])
def test_run_info(tmp_path, crlf):
    traj = write_run(tmp_path / "md", crlf=crlf)
    info = run_info(str(traj))
    assert (info.code, info.kind, info.ensemble, info.thermostat, info.steps) == ("cp2k", "md", "NVT", "csvr", 10)
    assert info.timestep == 0.5 and info.temperature == (350.0, 350.0)
    assert info.time_per_frame == pytest.approx(0.0025)


def test_ener_joined_to_the_frames(tmp_path):
    traj = write_run(tmp_path / "md", crlf=True)
    (tmp_path / "md" / "ice-1.ener").write_text(ENER.replace("350.0", "100.0"), encoding="utf-8")
    pipe = load(str(traj), thermo="auto")
    frame = pipe.compute(1)
    assert frame.attributes["Timestep"] == 5
    assert frame.attributes["Temperature"] == pytest.approx(358.0)
    assert frame.attributes["Potential Energy"] == pytest.approx(-17.1005 * HARTREE_EV)
    table = load_table(tmp_path / "md" / "h2o-1.ener")
    assert list(table["Step"]) == [0, 5, 10] and list(table["Time"]) == [0.0, 2.5, 5.0]
    with pytest.raises(ValueError, match="not a CP2K"):
        ewald_cp2k.read_ener(tmp_path / "md" / "h2o.inp")


def test_checks(tmp_path):
    traj = write_run(tmp_path / "md", done=False)
    chk = RunCheck(run_info(str(traj)))
    ewald_cp2k.check(chk, chk.info, str(traj))
    assert [f.title for f in chk.findings] == ["CP2K has not finished"]
    (tmp_path / "md" / "cp2k.out").write_text(
        OUTPUT + " *** WARNING in qs_scf.F:542 :: SCF run NOT converged ***\n"
        " *******************************************************************************\n"
        " *   ___                                                                       *\n"
        " *  [ABORT]                                                                    *\n"
        " *  Cholesky decompose failed: matrix is not positive definite                 *\n"
        " *******************************************************************************\n", encoding="utf-8")
    chk = RunCheck(run_info(str(traj)))
    ewald_cp2k.check(chk, chk.info, str(traj))
    titles = {f.title: f for f in chk.findings}
    assert "Cholesky" in titles["CP2K aborted"].detail and "SCF did not converge" in titles


def test_workflow_folder(tmp_path):
    from ewald.workflow_folder import describe_folder

    write_run(tmp_path / "study" / "md")
    step = describe_folder(tmp_path / "study").steps[0]
    assert (step.scalars["code"], step.scalars["kind"], step.state) == ("cp2k", "md", "finished")
    assert step.path.endswith("h2o-pos-1.xyz") and step.scalars["atoms"] == 3
    assert step.scalars["energy"] == pytest.approx(-17.1002 * HARTREE_EV, abs=1e-5)
    assert {o.name for o in step.outputs} == {"cp2k.out", "h2o-1.ener"}
