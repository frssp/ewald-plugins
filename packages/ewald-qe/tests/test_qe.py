"""ewald-qe against small synthetic pw.x inputs and outputs (written in the layout pw.x 7.x
prints; the container cannot download real runs)."""
import pytest

import ewald_qe
from ewald import codes, load_table, plugins
from ewald.runinfo import RunCheck, run_info

PW_IN = """&CONTROL
  calculation = 'md'
  dt = 40, nstep = 3   ! Rydberg a.u.
/
&SYSTEM
  ibrav = 0, nat = 2, ntyp = 1, ecutwfc = 30.d0
/
&ELECTRONS
/
&IONS
  ion_temperature = 'svr', tempw = 800.d0
/
ATOMIC_SPECIES
Si 28.086 Si.pz-vbc.UPF
CELL_PARAMETERS angstrom
5.43 0 0
0 5.43 0
0 0 5.43
ATOMIC_POSITIONS angstrom
Si 0.0 0.0 0.0
Si 1.36 1.36 1.36
K_POINTS automatic
2 2 2 0 0 0
"""

PW_OUT = """
     Program PWSCF v.7.2 starts on 10Dec2026 at 10:00:00

     number of atoms/cell      =            2
!    total energy              =     -15.80000000 Ry

     Entering Dynamics:    iteration =     1
     time      =       0.0019 pico-seconds
     kinetic energy (Ekin) =        0.00500000 Ry
     temperature           =       790.00000000 K
     Ekin + Etot (const)   =     -15.79500000 Ry

!    total energy              =     -15.81000000 Ry

     Entering Dynamics:    iteration =     2
     time      =       0.0039 pico-seconds
     temperature           =       805.00000000 K
     Ekin + Etot (const)   =     -15.79600000 Ry

!    total energy              =     -15.82000000 Ry
"""

DONE = "\n     PWSCF        :      1.00s CPU      1.10s WALL\n\n   JOB DONE.\n"


@pytest.fixture(autouse=True)
def registered(tmp_path, monkeypatch):
    monkeypatch.setenv("EWALD_CONFIG_DIR", str(tmp_path / "config"))
    plugins.register_simulation_code(ewald_qe.quantum_espresso)


def write_run(folder, out_name="md.out", done=True, crlf=False):
    folder.mkdir(parents=True, exist_ok=True)
    nl = "\r\n" if crlf else "\n"
    (folder / (out_name.rsplit(".", 1)[0] + ".in")).write_bytes(PW_IN.replace("\n", nl).encode())
    (folder / out_name).write_bytes((PW_OUT + (DONE if done else "")).replace("\n", nl).encode())
    return folder / out_name


def test_registered_and_known_by_name_or_banner(tmp_path):
    qe = codes.get("qe")
    assert qe.title == "Quantum ESPRESSO" and "read_thermo" in qe.as_dict()["hooks"]
    assert codes.code_of("relax.pwo").name == "qe"
    out = write_run(tmp_path / "md")
    assert codes.code_of(out).name == "qe"            # scf.out, md.out: by the PWSCF banner
    other = tmp_path / "notes.out"
    other.write_text("hello\n", encoding="utf-8")
    assert codes.code_of(other) is None


@pytest.mark.parametrize("crlf", [False, True])
def test_run_info_from_the_input_next_to_the_output(tmp_path, crlf):
    out = write_run(tmp_path / "md", crlf=crlf)
    info = run_info(str(out))
    assert (info.code, info.kind, info.ensemble, info.thermostat, info.steps) == ("qe", "md", "NVT", "csvr", 3)
    assert info.timestep == pytest.approx(40 * ewald_qe.RY_FS) and info.temperature == (800.0, 800.0)
    assert info.kpoints == "automatic 2 2 2 0 0 0" and info.parameters["ecutwfc"] == 30.0
    assert info.files == [str(tmp_path / "md" / "md.in")]


def test_defaults_are_named_in_notes(tmp_path):
    folder = tmp_path / "nve"
    folder.mkdir()
    (folder / "pw.in").write_text("&control\n calculation='md'\n/\n", encoding="utf-8")
    (folder / "pw.out").write_text(PW_OUT, encoding="utf-8")
    info = run_info(str(folder / "pw.out"))
    assert info.ensemble == "NVE" and info.timestep == pytest.approx(20 * ewald_qe.RY_FS)
    assert any("dt not set" in n for n in info.notes) and any("nstep" in n for n in info.notes)


def test_steps_table_in_ev(tmp_path):
    out = write_run(tmp_path / "md", crlf=True)
    table = load_table(out)
    assert list(table["Step"]) == [0, 1, 2]
    assert table["Energy"][0] == pytest.approx(-15.8 * 13.605693122994)
    assert list(table["Temperature"][:2]) == pytest.approx([790.0, 805.0])   # the MD step after each SCF
    assert list(table["Time"][:2]) == pytest.approx([0.0019, 0.0039])
    with pytest.raises(ValueError, match="total energy"):
        ewald_qe.read_pw_steps(tmp_path / "md" / "md.in")


def test_checks(tmp_path):
    out = write_run(tmp_path / "md", done=False)
    chk = RunCheck(run_info(str(out)))
    ewald_qe.check(chk, chk.info, str(out))
    assert [f.title for f in chk.findings] == ["pw.x has not finished"]
    out.write_text(PW_OUT + "     convergence NOT achieved after 100 iterations: stopping\n"
                   " %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n     Error in routine c_bands (1):\n"
                   "     too many bands are not converged\n %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n",
                   encoding="utf-8")
    chk = RunCheck(run_info(str(out)))
    ewald_qe.check(chk, chk.info, str(out))
    titles = {f.title: f for f in chk.findings}
    assert "too many bands" in titles["pw.x stopped with an error"].detail
    assert "SCF did not converge" in titles


def test_workflow_folder(tmp_path):
    from ewald.workflow_folder import describe_folder

    write_run(tmp_path / "study" / "01_md")
    write_run(tmp_path / "study" / "02_md", out_name="pw.out", done=False)
    wf = describe_folder(tmp_path / "study")
    first, second = wf.steps
    assert first.scalars["code"] == "qe" and first.scalars["kind"] == "md" and first.state == "finished"
    assert first.scalars["energy"] == pytest.approx(-15.82 * 13.605693122994, abs=1e-5)
    assert first.scalars["atoms"] == 2 and first.scalars["ionic steps"] == 3
    assert second.state == "running" and second.path.endswith("pw.out")


def test_switched_off_in_preferences(tmp_path):
    out = write_run(tmp_path / "md")
    codes.set_enabled("qe", False)
    try:
        assert codes.code_of(out) is None and run_info(str(out)).code is None
    finally:
        codes.set_enabled("qe", True)
