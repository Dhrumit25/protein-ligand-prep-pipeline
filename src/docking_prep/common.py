"""Shared helpers for protein-ligand-prep-pipeline."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


class PrepError(RuntimeError):
    """A user-facing preparation error."""


def safe_name(value: str, fallback: str = "molecule") -> str:
    """Return a filesystem-safe, readable name."""

    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip()).strip("._-")
    return cleaned[:80] or fallback


def write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def find_meeko_script(script_name: str) -> Path:
    """Find a Meeko console script beside the active Python or on PATH.

    Do not resolve ``sys.executable`` first: in a virtual environment it is
    often a symlink to the system Python, while console scripts live beside
    the symlink inside the environment's ``bin``/``Scripts`` directory.
    """

    executable = Path(sys.executable)
    candidates = [
        executable.parent / script_name,
        Path(sys.prefix) / "bin" / script_name,
        Path(sys.prefix) / "Scripts" / script_name,
    ]
    # Windows console-script wrappers may omit or replace the .py suffix.
    if script_name.endswith(".py"):
        stem = script_name[:-3]
        candidates.extend(
            [
                executable.parent / stem,
                executable.parent / f"{stem}.exe",
                Path(sys.prefix) / "Scripts" / stem,
                Path(sys.prefix) / "Scripts" / f"{stem}.exe",
            ]
        )
    for candidate in candidates:
        if candidate.exists():
            return candidate
    found = shutil.which(script_name)
    if found:
        return Path(found)
    if script_name.endswith(".py"):
        found = shutil.which(script_name[:-3])
        if found:
            return Path(found)
    raise PrepError(
        f"Could not find {script_name}. Install the project dependencies with "
        "`python -m pip install -e .` inside your activated virtual environment, "
        "or install Meeko with `python -m pip install meeko gemmi scipy`."
    )


def run_command(command: list[str], *, description: str) -> subprocess.CompletedProcess[str]:
    """Run a command and turn failures into a readable PrepError."""

    result = subprocess.run(command, text=True, capture_output=True, check=False)
    if result.returncode != 0:
        details = "\n".join(
            part.strip() for part in (result.stdout, result.stderr) if part.strip()
        )
        raise PrepError(f"{description} failed.\n{details[-4000:]}")
    return result
