"""Run the existing register on real hosted Colab without a Drive mount.

The legacy platform detector assumes a mounted project Drive. This adapter
checks the actual hosted environment, supplies that verified platform flag to
the register, and redirects run records to the explicit private workspace.
It changes no scientific source and never enables a heavy entry on the Mac.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

from insar_wetlands import paths, register


def main():
    try:
        hosted = Path("/content").is_dir() and importlib.util.find_spec("google.colab") is not None
    except (ImportError, ValueError):
        hosted = False
    if not hosted:
        raise RuntimeError("private Colab adapter requires genuine hosted Colab")
    hub = paths.require_private_hub()
    if len(sys.argv) < 2:
        raise ValueError("provide a registered entry name and optional arguments")
    paths.on_colab = lambda: True  # verified above; Drive mounting is not a platform test
    register.runs_root = lambda: hub / "05_code/runs"
    raise SystemExit(register.run_entry(sys.argv[1], sys.argv[2:]))


if __name__ == "__main__":
    main()
