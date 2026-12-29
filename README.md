# EWALD plugin index

The list of plugins that EWALD's Plugins bar offers. Each plugin is one file in `plugins/`, and
`index.json` is generated from those files. EWALD reads `index.json` from this repository. To
read more indexes, such as a lab's own list, add their URLs under Preferences > Python > Plugin
catalogs.

This works the way Open VSX's `publish-extensions`, Homebrew taps and conda-forge feedstocks
do. A plugin's code stays in its own repository. This repository only records where each
release is and checks that it loads.

## First-party plugins

`packages/` holds plugins maintained with EWALD itself, for support tied to one outside code
(most of it used to be part of EWALD's core):

| Package | Plugin id | Adds |
|---|---|---|
| [ewald-phonopy](packages/ewald-phonopy) | `phonopy` | phonon bands from phonopy force constants (`phonopy-fc`), `from_phonopy`; band.yaml, VASP phonons and `PhononMode` are in EWALD itself since 2026-10-23 |
| [ewald-plumed](packages/ewald-plumed) | `plumed` | `Plumed`, `LoadColvar`, `FreeEnergySurface`, two Claude tools |
| [ewald-aiida](packages/ewald-aiida) | `aiida` | `load("aiida:1234")`: AiiDA structures, trajectories, bands, workflows and aiida-phonopy results by PK/UUID, local or over SSH (read-only) |
| [ewald-mp](packages/ewald-mp) | `mp` | `load("mp:mp-149/bands")`: Materials Project structures, band structures, DOS, charge densities and relaxation trajectories with your API key (kept in the keychain); nothing else to install (mp-api optional, for `/relax`); `search("Li-P-S", is_stable=True)`, a side bar |
| [ewald-qe](packages/ewald-qe) | `qe` | Quantum ESPRESSO (pw.x) as a simulation code: run info from the pw.x input, energies per ionic step (`load_table`), SCF and finish checks, run folders in the Workflows side bar |
| [ewald-cp2k](packages/ewald-cp2k) | `cp2k` | CP2K as a simulation code: run info from the input, the `.ener` file joined to `-pos-1.xyz` frames, SCF and abort checks, run folders |
| [ewald-gpaw](packages/ewald-gpaw) | `gpaw` | GPAW as a simulation code: mode, XC and k-points from the text output, energies and forces per step, convergence and finish checks, run folders |
| [ewald-gaussian](packages/ewald-gaussian) | `gaussian` | Gaussian as a simulation code: the route section as run info, SCF energies per optimization step, termination, convergence and imaginary-frequency checks, run folders |
| [ewald-alchemi](packages/ewald-alchemi) | `alchemi` | `load("run.zarr", systems=S, system=k)`: NVIDIA ALCHEMI Toolkit (nvalchemi) Zarr trajectories and datasets, with zarr only (no torch) |
| [ewald-cavitas](packages/ewald-cavitas) | `cavitas` | `Cavities` step: cavities of porous frameworks (pockets, channels, windows, void fraction) from [cavitas](https://github.com/deng-group/cavitas)'s cavity engine, and the `Cavity spheres` display |

A release points the entry's `source` at a commit (or a tag `ewald-<name>-vX.Y.Z`) with
`#subdirectory=packages/ewald-<name>`, and bumps `version` in the entry, `pyproject.toml` and
`ewald-plugin.toml` together.

Moved into EWALD's core: OPTIMADE (`packages/ewald-optimade` 0.2 only re-exports `ewald.optimade`)
and the `.npz` trajectory reader example (EWALD reads `.npz` built in), both on 2026-10-28. Their tests run against an installed EWALD:
`pip install -e packages/ewald-phonopy && pytest packages/ewald-phonopy/tests` (likewise ewald-alchemi and ewald-cavitas).

## Adding a plugin

1. Give the plugin a manifest so that EWALD knows its id and the versions it supports. A
   package uses `ewald-plugin.toml` plus an `ewald.plugins` entry point; a single file uses
   `__ewald__ = {...}` (see EWALD's docs/plugins/packaging.md). Tag a release.
2. Add `plugins/<id>.toml`:

   ```toml
   id = "cp2k"                       # = the plugin's id in EWALD (`ewald plugins`)
   name = "CP2K formats"
   summary = "Reads CP2K -pos-*.xyz trajectories"
   kinds = ["reader"]                # modifier reader writer visual overlay colormap theme tool ui_theme
                                     # ai_provider settings_page panel
   source = "pip:git+https://github.com/OWNER/ewald-cp2k@v0.2.0"
   version = "0.2.0"
   requires_ewald = ">=0.1"
   author = "OWNER"
   homepage = "https://github.com/OWNER/ewald-cp2k"
   description = "Longer text shown on the plugin's page."   # optional
   tests = "https://raw.githubusercontent.com/OWNER/ewald-cp2k/v0.2.0/tests/test_readers.py"  # optional
   ```

   `source` must be pinned, so the index never changes under a user. Use one of
   - `pip:git+https://github.com/OWNER/REPO@TAG` (or a commit) for a package,
   - `pip:NAME==VERSION` for a PyPI release,
   - `https://raw.githubusercontent.com/OWNER/REPO/TAG/path/plugin.py` for a single file. EWALD
     copies it into the plugin folder. Such an entry also needs `sha256 = "<hex>"` of the file
     (`sha256sum plugin.py`); EWALD refuses a download that does not match it, and
     `scripts/validate.py` checks it.

   Branch names such as `main` are rejected.
3. Run `python scripts/build_index.py` and `python scripts/validate.py <id>` in a throwaway
   virtualenv with ewald installed, then open a pull request with the entry and `index.json`.

To update a plugin, change `source` and `version` in its entry. To remove one, delete the file
and rebuild `index.json`.

## Checks

`scripts/build_index.py` checks every entry's fields and the source pin, then writes
`index.json`. `--check` only reports when the file is stale. `scripts/validate.py` installs each
entry into a scratch EWALD config folder and checks the following:

- the plugin loads (`plugins.installed()` state "loaded");
- its `requires-ewald` matches;
- it registers something of every kind it lists;
- its `tests`, when given, pass.

Private sources need `GITHUB_TOKEN`, or `--from-git OWNER/REPO=PATH` with a local clone. The
GitHub workflow runs both checks and is started by hand. It needs the `EWALD_TOKEN` secret,
with read access to frssp/ewald.

## index.json

```json
{"format": 1, "plugins": [{"id": "...", "name": "...", "summary": "...", "kinds": ["reader"],
  "source": "pip:git+https://github.com/...@v0.2.0", "version": "0.2.0",
  "requires_ewald": ">=0.1", "author": "...", "homepage": "...", "description": "...", "tests": "..."}]}
```

These are the `Entry` fields of `ewald.plugin_catalog`, plus `id`, `requires_ewald` and, for
single files, `sha256`. EWALD
uses `id` to match an entry with an installed plugin, and `version` to offer updates. Entries
are trusted only as far as this repository's review goes: installing one runs its code with
your user's rights, as with VS Code extensions.

## Contributing

[CONTRIBUTING.md](CONTRIBUTING.md) says how to list a plugin or change a first-party one.

## License

MIT ([LICENSE](LICENSE)), like EWALD itself. PLUMED, phonopy and AiiDA are separate packages with
their own licenses; the plugins only call them.
