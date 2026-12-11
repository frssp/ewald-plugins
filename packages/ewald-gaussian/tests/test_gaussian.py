"""ewald-gaussian against small synthetic Gaussian 16 inputs and outputs (written in the layout
Gaussian prints; the container cannot download real runs)."""
import pytest

import ewald_gaussian
from ewald import codes, load_table, plugins
from ewald.runinfo import RunCheck, run_info

HARTREE_EV = 27.211386245988

HEAD = """ Entering Gaussian System, Link 0=g16
 Input=water.gjf
 Output=water.log
 ******************************************
 Gaussian 16:  ES64L-G16RevC.01  3-Jul-2019
 ******************************************
 ----------------------------------
 #p B3LYP/6-31G(d) opt(maxcycles=50) freq
 ----------------------------------
 1/18=20,19=15,26=3,38=1/1,3;
 NAtoms=      3 NQM=        3 NQMF=       0 NMMM=      0 NMMMF=      0 NMic=       0
"""

OPT_STEP = """ SCF Done:  E(RB3LYP) =  {e:.9f}     A.U. after   10 cycles
         Item               Value     Threshold  Converged?
 Maximum Force            {f:.6f}     0.000450     {c}
 RMS     Force            {r:.6f}     0.000300     {c}
"""

FREQ = """ Frequencies --  {f1:.4f}              1712.0000              3727.0000
 Red. masses --      1.0800                 1.0800                 1.0400
"""

END = " Normal termination of Gaussian 16 at Wed Dec 10 10:01:00 2026.\n"


@pytest.fixture(autouse=True)
def registered(tmp_path, monkeypatch):
    monkeypatch.setenv("EWALD_CONFIG_DIR", str(tmp_path / "config"))
    plugins.register_simulation_code(ewald_gaussian.gaussian)


def write_run(folder, done=True, converged=True, f1=1650.0, crlf=False):
    folder.mkdir(parents=True, exist_ok=True)
    body = HEAD + OPT_STEP.format(e=-76.40, f=0.01, r=0.005, c="NO")
    body += OPT_STEP.format(e=-76.41, f=0.0001, r=0.00005, c="YES")
    if converged:
        body += "    -- Stationary point found.\n Optimization completed.\n" + FREQ.format(f1=f1)
    else:
        body += " Optimization stopped.\n    -- Number of steps exceeded,  NStep=  50\n"
    body += END if done else ""
    (folder / "water.log").write_bytes(body.replace("\n", "\r\n" if crlf else "\n").encode())
    (folder / "water.gjf").write_text("%chk=water.chk\n#p B3LYP/6-31G(d) opt(maxcycles=50) freq\n\nwater\n\n0 1\n"
                                      "O 0 0 0\nH 0 0.76 0.59\nH 0 -0.76 0.59\n\n", encoding="utf-8")
    return folder / "water.log"


def test_known_by_name_or_banner(tmp_path):
    out = write_run(tmp_path / "opt")
    assert codes.code_of(out).name == "gaussian" and codes.code_of("mol.gjf").name == "gaussian"
    (tmp_path / "other.log").write_text("hello\n", encoding="utf-8")
    assert codes.code_of(tmp_path / "other.log") is None


@pytest.mark.parametrize("crlf", [False, True])
def test_route_and_run_info(tmp_path, crlf):
    out = write_run(tmp_path / "opt", crlf=crlf)
    assert ewald_gaussian.read_route(out) == "#p B3LYP/6-31G(d) opt(maxcycles=50) freq"
    assert ewald_gaussian.read_route(tmp_path / "opt" / "water.gjf") == "#p B3LYP/6-31G(d) opt(maxcycles=50) freq"
    info = run_info(str(out))
    assert (info.code, info.kind, info.steps) == ("gaussian", "relax", 50)
    assert info.parameters["method"] == "B3LYP" and info.parameters["basis"] == "6-31G(d)"
    assert any("opt freq" in n for n in info.notes)
    info = run_info(str(tmp_path / "opt" / "water.chk"))      # a checkpoint finds the output next to it
    assert info.code == "gaussian" and info.kind == "relax"


def test_steps_table(tmp_path):
    out = write_run(tmp_path / "opt", crlf=True)
    table = load_table(out)
    assert list(table["Step"]) == [0, 1]
    assert list(table["Energy"]) == pytest.approx([-76.40 * HARTREE_EV, -76.41 * HARTREE_EV])
    assert list(table["Max Force"]) == pytest.approx([0.01, 0.0001])


def test_checks(tmp_path):
    out = write_run(tmp_path / "opt", f1=-120.5)
    chk = RunCheck(run_info(str(out)))
    ewald_gaussian.check(chk, chk.info, str(out))
    assert [(f.level, f.title) for f in chk.findings] == [("warning", "1 imaginary frequency")]
    assert "120.5i" in chk.findings[0].detail
    out = write_run(tmp_path / "unconverged", converged=False)
    chk = RunCheck(run_info(str(out)))
    ewald_gaussian.check(chk, chk.info, str(out))
    assert [f.title for f in chk.findings] == ["Optimization not converged"]
    out.write_text(HEAD + " Convergence failure -- run terminated.\n Error termination via Lnk1e in l502.exe\n",
                   encoding="utf-8")
    chk = RunCheck(run_info(str(out)))
    ewald_gaussian.check(chk, chk.info, str(out))
    assert [f.title for f in chk.findings] == ["Gaussian stopped with an error"]
    assert "Convergence failure" in chk.findings[0].detail
    out = write_run(tmp_path / "running", done=False, converged=False)
    chk = RunCheck(run_info(str(out)))
    ewald_gaussian.check(chk, chk.info, str(out))
    assert [f.title for f in chk.findings] == ["Gaussian has not finished", "Optimization not converged"]


def test_workflow_folder(tmp_path):
    from ewald.workflow import status
    from ewald.workflow_folder import describe_folder

    write_run(tmp_path / "study" / "1_opt")
    failed = write_run(tmp_path / "study" / "2_ts")
    failed.write_text(HEAD + " Error termination via Lnk1e in l9999.exe\n", encoding="utf-8")
    opt, ts = describe_folder(tmp_path / "study").steps
    assert (opt.scalars["code"], opt.scalars["kind"], opt.state) == ("gaussian", "relax", "finished")
    assert opt.scalars["energy"] == pytest.approx(-76.41 * HARTREE_EV, abs=1e-5)
    assert opt.scalars["method"] == "B3LYP/6-31G(d)" and opt.scalars["atoms"] == 3
    assert opt.scalars["imaginary frequencies"] == 0
    assert status(ts) == "failed"
