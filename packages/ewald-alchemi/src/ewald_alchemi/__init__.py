"""EWALD plugin: NVIDIA ALCHEMI Toolkit Zarr stores (``nvalchemi`` trajectories and datasets).

```python
from ewald import load, msd

pipe = load("md.zarr")                          # every sample a frame (a dataset, or one system's run)
pipe = load("ladder.zarr", systems=12, system=3)  # system 3 of a batch of 12 recorded together
msd(pipe)
```

Reads the store with the ``zarr`` package; nvalchemi and torch are not needed.
"""
__version__ = "0.1.0"

from .reader import AlchemiZarrReader, is_alchemi_store  # noqa: E402

__all__ = ["AlchemiZarrReader", "is_alchemi_store"]
