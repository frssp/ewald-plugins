"""ewald-alchemi against synthetic stores in the nvalchemi ZarrData layout (nvalchemi needs torch,
so the tests write the layout with zarr directly)."""
import os

import numpy as np
import pytest

zarr = pytest.importorskip("zarr")

from ewald_alchemi import AlchemiZarrReader, is_alchemi_store  # noqa: E402


def write_store(path, samples, fields=True, deleted=(), deleted_atoms=()):
    """samples: list of (numbers, positions, cell, energy, forces). Interleaving is the caller's."""
    counts = [len(s[0]) for s in samples]
    ptr = np.concatenate([[0], np.cumsum(counts)]).astype(np.int64)
    root = zarr.open_group(os.fspath(path), mode="w")
    meta, core, custom = root.create_group("meta"), root.create_group("core"), root.create_group("custom")
    meta.create_array("atoms_ptr", data=ptr)
    mask = np.ones(len(samples), bool)
    mask[list(deleted)] = False
    meta.create_array("samples_mask", data=mask)
    amask = np.ones(int(ptr[-1]), bool)
    amask[list(deleted_atoms)] = False
    meta.create_array("atoms_mask", data=amask)
    core.create_array("atomic_numbers", data=np.concatenate([s[0] for s in samples]).astype(np.int64))
    core.create_array("positions", data=np.concatenate([s[1] for s in samples]).astype(np.float32))
    core.create_array("forces", data=np.concatenate([s[4] for s in samples]).astype(np.float32))
    core.create_array("cell", data=np.stack([s[2] for s in samples]).astype(np.float32))
    core.create_array("pbc", data=np.ones((len(samples), 3), bool))
    core.create_array("energy", data=np.array([[s[3]] for s in samples], np.float32))
    custom.create_array("site_label", data=np.arange(int(ptr[-1]), dtype=np.int64))
    if fields:
        root.attrs["fields"] = {
            "core": {"atomic_numbers": "atoms", "positions": "atoms", "forces": "atoms",
                     "cell": "system", "pbc": "system", "energy": "system"},
            "custom": {"site_label": "atoms"}}
    return path


def sample(numbers, shift, energy):
    n = len(numbers)
    pos = np.arange(3 * n, dtype=float).reshape(n, 3) * 0.5 + shift
    return (np.array(numbers), pos, np.eye(3) * 6.0, energy, np.full((n, 3), shift))


@pytest.fixture
def batch(tmp_path):
    """A batch of two systems (Li2 and LiO, three atoms vs two) over three snapshots, interleaved."""
    samples = []
    for t in range(3):
        samples.append(sample([3, 3, 8], 0.1 * t, -1.0 - t))      # system 0
        samples.append(sample([3, 8], 1.0 + 0.1 * t, -10.0 - t))  # system 1
    return write_store(tmp_path / "run.zarr", samples)


def test_sniff(batch, tmp_path):
    assert is_alchemi_store(batch) and AlchemiZarrReader.sniff(batch)
    other = zarr.open_group(os.fspath(tmp_path / "other.zarr"), mode="w")
    other.create_array("x", data=np.zeros(3))
    assert not is_alchemi_store(tmp_path / "other.zarr")
    assert not is_alchemi_store(tmp_path / "missing.zarr")


def test_every_sample_a_frame(batch):
    r = AlchemiZarrReader(batch)
    assert len(r) == 6
    d = r.read(1)
    assert list(d.types) == ["Li", "O"]
    assert d.attributes["Energy"] == pytest.approx(-10.0)
    assert d.attributes["ALCHEMI sample"] == 1
    np.testing.assert_allclose(d.cell.matrix, np.eye(3) * 6.0)
    np.testing.assert_allclose(d.particles["Force"], np.full((2, 3), 1.0), rtol=1e-6)
    np.testing.assert_array_equal(d.particles["Site_label"], [3, 4])   # custom arrays keep their name


def test_one_system_of_a_batch(batch):
    r = AlchemiZarrReader(batch, systems=2, system=1)
    assert len(r) == 3
    assert [r.sample(i) for i in range(3)] == [1, 3, 5]
    energies = [r.read(i).attributes["Energy"] for i in range(3)]
    assert energies == pytest.approx([-10.0, -11.0, -12.0])
    assert r.read(2).attributes["ALCHEMI system"] == 1
    with pytest.raises(ValueError):
        AlchemiZarrReader(batch, systems=2, system=2)


def test_deleted_samples_and_atoms(tmp_path):
    samples = [sample([3, 3, 8], 0.0, -1.0), sample([3, 3, 8], 0.1, -2.0), sample([3, 3, 8], 0.2, -3.0)]
    path = write_store(tmp_path / "d.zarr", samples, deleted=[1], deleted_atoms=[7])
    r = AlchemiZarrReader(path)
    assert len(r) == 2
    assert r.read(1).attributes["Energy"] == pytest.approx(-3.0)
    assert list(r.read(1).types) == ["Li", "O"]          # atom 7 = second Li of sample 2


def test_levels_from_row_counts(tmp_path):
    """Stores without attrs["fields"] (older writers) fall back to row counts."""
    path = write_store(tmp_path / "plain.zarr", [sample([29, 29], 0.0, -4.0)], fields=False)
    d = AlchemiZarrReader(path).read(0)
    assert list(d.types) == ["Cu", "Cu"] and d.attributes["Energy"] == pytest.approx(-4.0)


def test_type_map(batch):
    d = AlchemiZarrReader(batch, type_map={8: "Ox"}).read(0)
    assert list(d.types) == ["Li", "Li", "Ox"]


def test_load_through_ewald(batch):
    """A *.zarr folder opens with ewald.load (the plugin's entry point registers the reader)."""
    from ewald import load

    pipe = load(os.fspath(batch), systems=2, system=0)
    assert pipe.num_frames == 3
    data = pipe.compute(2)
    assert len(data.positions) == 3
    assert data.attributes["Energy"] == pytest.approx(-3.0)
