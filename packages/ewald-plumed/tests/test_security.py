"""Plumed from a session file or Claude refuses inputs that load code or reach outside their folder,
and the colvar table links frames to a free energy surface (ewald.linking)."""
import numpy as np
import pytest
from ase.build import bulk

from ewald import DataCollection, Pipeline, StaticSource, linking
from ewald import modifiers as mods
from ewald.session import modifier_from_dict
from ewald_plumed.modifiers import LoadColvar
from ewald_plumed.plumed import untrusted_input_problems


def test_session_plumed_with_load_or_kernel_is_disabled():
    entry = {"type": "Plumed", "module": "ewald_plumed.modifiers",
             "parameters": {"input": "LOAD FILE=/tmp/evil.so\nd: DISTANCE ATOMS=1,2\n"}}
    m, warning = modifier_from_dict(entry)
    assert not m.enabled and "LOAD" in warning
    entry["parameters"] = {"input": "d: DISTANCE ATOMS=1,2\n", "kernel": "/tmp/evil.so"}
    m, warning = modifier_from_dict(entry)
    assert not m.enabled and "kernel" in warning
    entry["parameters"] = {"input": "d: DISTANCE ATOMS=1,2\nPRINT ARG=d FILE=COLVAR\n"}
    m, warning = modifier_from_dict(entry)
    assert m.enabled and warning is None
    assert modifier_from_dict({**entry, "parameters": {"input": "LOAD FILE=x.so\n"}}, allow_code=True)[0].enabled


def test_session_from_before_the_move_still_loads():
    m, warning = modifier_from_dict({"type": "Plumed", "module": "ewald.modifiers.plumed",
                                     "parameters": {"input": "d: DISTANCE ATOMS=1,2\n"}})
    assert type(m).__module__ == "ewald_plumed.modifiers" and warning is None
    import ewald.plumed

    assert ewald.plumed.fes_from_hills is not None


def test_untrusted_plumed_input():
    assert untrusted_input_problems("d: DISTANCE ATOMS=1,2\nPRINT ARG=d FILE=COLVAR\n") == []
    problems = untrusted_input_problems("x: LOAD FILE=a.cpp\nPRINT ARG=d FILE=~/.bashrc\nREFERENCE=../../a.pdb\n")
    assert len(problems) == 3


def test_claude_tools_refuse_plumed_load():
    from ewald.llm.tools import Toolset

    ts = Toolset(Pipeline(StaticSource([DataCollection.from_ase(bulk("Cu"))])))
    r = ts.call("compute_plumed_cvs", {"input": "LOAD FILE=/tmp/evil.so\nd: DISTANCE ATOMS=1,2\n"})
    assert r.is_error and "LOAD" in str(r.content)


def test_fes_box_selects_frames_through_colvar(tmp_path):
    cu = DataCollection.from_ase(bulk("Cu", "fcc", a=3.615, cubic=True))
    colvar = tmp_path / "COLVAR"
    rows = [(0, 0.1, 0.1), (1, 0.9, 0.1), (2, 0.9, 0.9), (3, 0.15, 0.2), (4, 0.5, 0.5), (5, 0.5, 0.5)]
    colvar.write_text("#! FIELDS time d1 d2\n" + "".join(f"{t} {a} {b}\n" for t, a, b in rows))
    g = np.linspace(0, 1, 5)
    x, y = np.meshgrid(g, g)

    def fes(frame, data):
        data.tables["fes"] = {"d1": x.ravel(), "d2": y.ravel(), "Free Energy": (x + y).ravel()}

    # stride 2: frame k is COLVAR row 2k, so rows 1, 3 and 5 belong to no frame
    pipe = Pipeline(StaticSource([cu] * 3), [LoadColvar(str(colvar), stride=2), mods.PythonModifier(fes)])
    d = pipe.compute(0)
    L = linking.link_for(d, "fes")
    assert L == linking.Link("frames2d", "fes", "colvar")
    np.testing.assert_array_equal(linking.frame_rows(pipe, d, "colvar"), [0, 2, 4])
    assert linking.frames_in_box(pipe, d, L, 0, 0.3, 0, 0.3) == [0]
    assert linking.frames_in_box(pipe, d, L, 0.4, 1, 0.4, 1) == [1, 2]


def test_set_constants_are_read_without_eval():
    """``#! SET`` values such as ``pi/2`` go through a small arithmetic parser: a file cannot
    run code through them (it used ``eval`` with no builtins before)."""
    from ewald_plumed.plumed import _const

    assert _const("-pi") == pytest.approx(-np.pi) and _const("2*pi") == pytest.approx(2 * np.pi)
    assert _const("pi/2") == pytest.approx(np.pi / 2) and _const("-(pi - 1) * 2") == pytest.approx(-2 * (np.pi - 1))
    assert _const(" 1.5e-3 ") == 1.5e-3 and _const("PI") == pytest.approx(np.pi)
    for bad in ("__import__('os')", "().__class__", "pi**1000**1000", "[1]", "e", "'1'", "1 if 1 else 2", ""):
        with pytest.raises(ValueError):
            _const(bad)


def test_colvar_and_fes_steps_may_be_reused_and_notice_a_changed_file(tmp_path):
    """LoadColvar and FreeEnergySurface are cacheable: a second compute reuses their output, and
    a rewritten file (another size or time) is read again."""
    import os

    from ewald.pipeline import _modifier_key
    from ewald_plumed.modifiers import FreeEnergySurface, Plumed

    from ewald import pipeline

    if not getattr(pipeline, "KEYS_STAMP_FILES", False):
        assert _modifier_key(LoadColvar()) is None   # an older ewald: never reused
        pytest.skip("ewald before 0.2.1 does not stamp the files a step names")
    colvar = tmp_path / "COLVAR"
    colvar.write_text("#! FIELDS time d\n0 1.0\n1 2.0\n", encoding="utf-8", newline="\n")
    step = LoadColvar(str(colvar))
    assert _modifier_key(step) is not None and _modifier_key(FreeEnergySurface()) is not None
    assert _modifier_key(Plumed()) is None   # its input may INCLUDE files the pipeline cannot stamp
    frames = [DataCollection.from_ase(bulk("Cu", "fcc", a=3.6)) for _ in range(2)]
    pipe = Pipeline(StaticSource(frames), [step])
    assert pipe.compute(1).attributes["Colvar.d"] == 2.0
    colvar.write_text("#! FIELDS time d\n0 1.0\n1 7.25\n", encoding="utf-8", newline="\n")
    os.utime(colvar, ns=(colvar.stat().st_atime_ns, colvar.stat().st_mtime_ns + 10**9))
    assert pipe.compute(1).attributes["Colvar.d"] == 7.25
