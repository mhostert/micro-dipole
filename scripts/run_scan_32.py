"""Simulate the 3+2 dipole grid: nu_mu -> N5 -> N4 gamma.

A thin wrapper around ``run_scan.py --delta``.  The production coupling
``d_mu5`` and the decay coupling ``d_45`` are held at a fixed ratio along the
scan, so the limit stays one-dimensional; see
``bnb_dipole.model.Dipole32Model``.

    python scripts/run_scan_32.py --delta 0.2
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import run_scan

if __name__ == "__main__":
    if "--delta" not in sys.argv:
        sys.argv += ["--delta", "0.2"]
    raise SystemExit(run_scan.main())
