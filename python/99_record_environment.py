#!/usr/bin/env python

"""Validate and record the declared Python reproduction environment."""

from __future__ import annotations

import importlib
import importlib.metadata
import subprocess
import sys
from pathlib import Path


EXPECTED_PYTHON = (3, 9, 7)
EXPECTED_PACKAGES = {
    "anndata": "0.10.8",
    "arboreto": "0.1.6",
    "ctxcore": "0.2.0",
    "dask": "2024.5.0",
    "pandas": "2.0.3",
    "pyscenic": "0.12.1",
    "scanpy": "1.10.2",
    "scipy": "1.11.4",
    "scvelo": "0.3.3",
    "numpy": "1.23.5",
}
IMPORTS = (
    "anndata", "arboreto.algo", "ctxcore", "dask", "pandas",
    "pyscenic.aucell", "pyscenic.prune", "scanpy", "scipy", "scvelo",
)


def main() -> None:
    if sys.version_info[:3] != EXPECTED_PYTHON:
        raise RuntimeError(
            f"Expected Python {'.'.join(map(str, EXPECTED_PYTHON))}; "
            f"found {sys.version.split()[0]}."
        )
    mismatches = []
    for package, expected in EXPECTED_PACKAGES.items():
        try:
            observed = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            observed = "MISSING"
        if observed != expected:
            mismatches.append(f"{package}: expected {expected}, found {observed}")
    if mismatches:
        raise RuntimeError("Package validation failed:\n" + "\n".join(mismatches))
    for module in IMPORTS:
        importlib.import_module(module)

    repository = Path(__file__).resolve().parents[1]
    freeze = subprocess.run(
        [sys.executable, "-m", "pip", "freeze"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if not freeze:
        raise RuntimeError("pip freeze returned no packages.")
    (repository / "Python_environment.txt").write_text(
        f"Python {sys.version.split()[0]}\n\n{freeze}\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
