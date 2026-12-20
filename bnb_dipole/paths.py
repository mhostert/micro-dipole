"""Locations of the data files shipped with the repository.

The package reads its inputs from ``data/`` next to the package directory, so
it must be used from a checkout: install it with ``pip install -e .``.
"""

from __future__ import annotations

import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data")
BEAMLINE = os.path.join(DATA, "beamline")
HEPDATA = os.path.join(DATA, "hepdata")
CONSTRAINTS = os.path.join(DATA, "constraints")
