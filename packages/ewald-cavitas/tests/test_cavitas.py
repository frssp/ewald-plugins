"""ewald-cavitas: the Cavities step and the Cavity spheres display, on structures whose answer is known."""
import numpy as np
import pytest

pytest.importorskip("cavitas")

from ewald.data import Cell, DataCollection  # noqa: E402

from ewald_cavitas import Cavities, CavitySpheres  # noqa: E402

A = 7.0
R_SI = 2.19   # Alvarez van der Waals radius of Si (ase.data.vdw_alvarez), A


def simple_cubic(origin=(0.0, 0.0, 0.0), guest=False):
    """One Si per cubic cell of 7 A: one cavity at the body centre, clearance A*sqrt(3)/2 - r(Si)."""
    origin = np.asarray(origin, float)
    pos = [origin]
    types = ["Si"]
    if guest:   # a guest atom at the centre of the cavity
        pos.append(origin + A / 2)
        types.append("Ar")
    return DataCollection(np.array(pos), types, Cell(np.eye(3) * A, origin=origin, pbc=(True,) * 3))


def test_one_cavity_at_the_body_centre():
    out = Cavities().modify(simple_cubic())
    table = out.tables["cavities"]
    assert out.attributes["Cavities.count"] == 1
    np.testing.assert_allclose(table["Widest Point"], [[A / 2] * 3], atol=0.05)
    np.testing.assert_allclose(table["Widest Clearance"], [A * np.sqrt(3) / 2 - R_SI], atol=0.01)
    assert out.attributes["Cavities.largest_clearance"] == pytest.approx(A * np.sqrt(3) / 2 - R_SI, abs=0.01)
    assert 0 < out.attributes["Cavities.void_fraction"] < 1
    assert out.attributes["Cavities.volume"] == pytest.approx(out.attributes["Cavities.void_fraction"] * A ** 3)
    assert "221" in out.attributes["Cavities.space_group"]


def test_cell_origin_is_kept():
    """ewald cells may start anywhere (LAMMPS boxes); cavitas sees them from 0, and the points come back."""
    out = Cavities().modify(simple_cubic(origin=(1.0, -2.0, 3.0)))
    np.testing.assert_allclose(out.tables["cavities"]["Widest Point"], [[1 + A / 2, -2 + A / 2, 3 + A / 2]],
                               atol=0.05)


def test_input_frame_is_not_changed():
    data = simple_cubic()
    Cavities().modify(data)
    assert "cavities" not in data.tables and not any(k.startswith("Cavities.") for k in data.attributes)


def test_selected_guests_are_left_out():
    data = simple_cubic(guest=True)
    filled = Cavities().modify(data)
    assert filled.attributes["Cavities.largest_clearance"] < 2.0   # the guest fills the centre
    sel = np.array([0, 1])
    data.particles["Selection"] = sel
    empty = Cavities(exclude_selected=True).modify(data)
    assert empty.attributes["Cavities.largest_clearance"] == pytest.approx(A * np.sqrt(3) / 2 - R_SI, abs=0.01)


def test_smaller_probe_finds_windows():
    """A probe narrower than the face-centre window (A/sqrt(2) - r) sees windows to the next cells."""
    out = Cavities(probe=1.0).modify(simple_cubic())
    windows = out.tables["cavity-windows"]
    assert set(windows.keys()) >= {"From", "To", "Clearance", "Position"}
    assert len(windows["Clearance"]) == len(windows["Position"])


def test_needs_a_periodic_cell_and_elements():
    data = simple_cubic()
    data.cell = Cell(np.eye(3) * A, pbc=(True, True, False))
    with pytest.raises(ValueError, match="periodic"):
        Cavities().modify(data)
    numbered = DataCollection(np.zeros((1, 3)), ["1"], Cell(np.eye(3) * A, pbc=(True,) * 3))
    with pytest.raises(ValueError, match="type_map"):
        Cavities().modify(numbered)


def test_cavity_spheres_display():
    out = Cavities().modify(simple_cubic())
    element = CavitySpheres(opacity=0.5)
    assert element.applies(out) and not element.applies(simple_cubic())
    spheres = element.build(out, None)
    np.testing.assert_allclose(spheres.centers, out.tables["cavities"]["Widest Point"])
    np.testing.assert_allclose(spheres.radii, out.tables["cavities"]["Widest Clearance"])
    np.testing.assert_allclose(spheres.alpha, 0.5)
    red = CavitySpheres(color="red").build(out, None)
    np.testing.assert_allclose(red.rgb, [[1, 0, 0]])


def test_step_in_a_pipeline_and_parameters():
    import ewald

    pipe = ewald.Pipeline(ewald.io.StaticSource(simple_cubic())) if hasattr(ewald, "Pipeline") else None
    if pipe is None:
        pytest.skip("no Pipeline")
    pipe.add(Cavities(probe=1.1))
    data = pipe.compute(0)
    assert data.attributes["Cavities.count"] == 1
    assert Cavities(probe=1.1).parameters()["probe"] == 1.1
