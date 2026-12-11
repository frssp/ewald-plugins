"""ewald-gpaw against small synthetic GPAW text outputs (written in the layout GPAW 24.x prints;
the container cannot download real runs)."""
import pytest

import ewald_gpaw
from ewald import codes, load_table, plugins
from ewald.runinfo import RunCheck, run_info

HEAD = """
  ___ ___ ___ _ _ _
 |   |   |_  | | | |
 | | | | | . | | | |
 |__ |  _|___|_____|  24.6.0
 |___|_|

User:   someone@node
Date:   Wed Dec 10 10:00:00 2026
Documentation:  https://gpaw.readthedocs.io/

XC parameters: PBE with 2 nearest neighbor stencil

Spin-paired calculation

Wave functions: Plane wave expansion
  Cutoff energy: 400.000 eV

8 k-points: 2 x 2 x 2 Monkhorst-Pack grid

Number of atoms: 2
"""

STEP = """
Converged after 12 iterations.

Dipole moment: (0.000000, 0.000000, 0.000000) |e|*Ang

Energy contributions relative to reference atoms: (reference = -15772.688500)

Kinetic:        +15.000000
Potential:      -12.000000
Local:           -1.000000
XC:              -9.000000
Entropy (-ST):   -0.002000
--------------------------
Free energy:   {free:.6f}
Extrapolated:  {extra:.6f}

Forces in eV/Ang:
  0 Si    0.00000    0.00000    {f:.5f}
  1 Si    0.00000    0.00000   -{f:.5f}
"""

TIMING = """
Timing:                              incl.     excl.
-----------------------------------------------------------
SCF-cycle:                           1.000     0.100  10.0% |---|
-----------------------------------------------------------
Total:                                         10.000 100.0%

Memory usage: 200.00 MiB
Date: Wed Dec 10 10:01:00 2026
"""


@pytest.fixture(autouse=True)
def registered(tmp_path, monkeypatch):
    monkeypatch.setenv("EWALD_CONFIG_DIR", str(tmp_path / "config"))
    plugins.register_simulation_code(ewald_gpaw.gpaw)


def write_run(folder, steps=2, done=True, crlf=False, name="relax.txt"):
    folder.mkdir(parents=True, exist_ok=True)
    body = HEAD + "".join(STEP.format(free=-10.8 - 0.01 * k, extra=-10.801 - 0.01 * k, f=0.3 / (k + 1))
                          for k in range(steps)) + (TIMING if done else "")
    (folder / name).write_bytes(body.replace("\n", "\r\n" if crlf else "\n").encode())
    return folder / name


def test_known_by_banner_or_gpw(tmp_path):
    out = write_run(tmp_path / "relax")
    assert codes.code_of(out).name == "gpaw" and codes.code_of("si.gpw").name == "gpaw"
    (tmp_path / "notes.txt").write_text("hello\n", encoding="utf-8")
    assert codes.code_of(tmp_path / "notes.txt") is None


@pytest.mark.parametrize("crlf", [False, True])
def test_settings_and_run_info(tmp_path, crlf):
    out = write_run(tmp_path / "relax", steps=3, crlf=crlf)
    p = ewald_gpaw.read_settings(out)
    assert p == {"version": "24.6.0", "mode": "pw", "cutoff": 400.0, "xc": "PBE",
                 "kpoints": "8 k-points: 2 x 2 x 2 Monkhorst-Pack grid", "spinpol": False, "atoms": 2}
    info = run_info(str(out))
    assert (info.code, info.kind, info.steps) == ("gpaw", "relax", 3)
    assert info.kpoints.startswith("8 k-points")


def test_md_from_the_ase_log(tmp_path):
    out = write_run(tmp_path / "md", steps=1)
    (tmp_path / "md" / "md.log").write_text(
        "Time[ps]      Etot[eV]     Epot[eV]     Ekin[eV]    T[K]\n"
        "0.0000         -10.7000     -10.8000       0.1000   386.8\n"
        "0.0100         -10.7001     -10.7900       0.0899   347.8\n", encoding="utf-8")
    info = run_info(str(out))
    assert info.kind == "md" and info.time_per_frame == pytest.approx(0.01)
    assert any("ASE" in n for n in info.notes)


def test_steps_table(tmp_path):
    out = write_run(tmp_path / "relax", steps=2, crlf=True)
    table = load_table(out)
    assert list(table["Step"]) == [0, 1]
    assert list(table["Energy"]) == pytest.approx([-10.801, -10.811])
    assert list(table["Max Force"]) == pytest.approx([0.3, 0.15])


def test_checks(tmp_path):
    out = write_run(tmp_path / "relax", done=False)
    chk = RunCheck(run_info(str(out)))
    ewald_gpaw.check(chk, chk.info, str(out))
    assert [f.title for f in chk.findings] == ["GPAW has not finished"]
    out.write_text(HEAD + "\nDid not converge!\n" + TIMING, encoding="utf-8")
    chk = RunCheck(run_info(str(out)))
    ewald_gpaw.check(chk, chk.info, str(out))
    assert [f.title for f in chk.findings] == ["SCF did not converge"]


def test_workflow_folder(tmp_path):
    from ewald.workflow_folder import describe_folder

    write_run(tmp_path / "study" / "relax", steps=2)
    write_run(tmp_path / "study" / "scf", steps=1, done=False, name="scf.out")
    relax, scf = describe_folder(tmp_path / "study").steps
    assert (relax.scalars["code"], relax.scalars["kind"], relax.state) == ("gpaw", "relax", "finished")
    assert relax.scalars["energy"] == pytest.approx(-10.811) and relax.scalars["atoms"] == 2
    assert scf.scalars["kind"] == "static" and scf.state == "running"
