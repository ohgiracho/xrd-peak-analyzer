from __future__ import annotations

from pathlib import Path
import sys


def app_base_dir() -> Path:
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parents[1]


def default_reference_path() -> Path:
    return app_base_dir() / "data"


def default_outputs_dir() -> Path:
    output_dir = app_base_dir() / "outputs"
    output_dir.mkdir(parents=True, exist_ok=True)
    return output_dir
