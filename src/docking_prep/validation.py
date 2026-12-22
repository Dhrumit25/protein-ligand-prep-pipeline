"""Validation for AutoDock PDBQT files."""

from __future__ import annotations

import math
from pathlib import Path

from .common import PrepError

# Common AutoDock atom types. Unknown types are warnings, not automatic
# failures, because specialised force fields can introduce additional types.
KNOWN_ATOM_TYPES = {
    "A", "C", "CA", "CL", "F", "H", "HD", "HS", "I", "MG", "MN", "N", "NA",
    "NS", "OA", "OS", "P", "SA", "S", "ZN", "FE", "CU", "BR", "SI", "B",
}


def validate_pdbqt(path: Path) -> dict:
    """Check coordinates, charges, atom types and torsion records."""

    if not path.exists():
        raise PrepError(f"PDBQT file not found: {path}")
    atoms = 0
    total_charge = 0.0
    atom_types: dict[str, int] = {}
    errors: list[str] = []
    warnings: list[str] = []
    torsdof = None
    roots = branches = 0

    for line_number, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        record = line[:6].strip()
        if record == "ROOT":
            roots += 1
        elif record == "BRANCH":
            branches += 1
        elif record == "TORSDOF":
            try:
                torsdof = int(line.split()[1])
            except (IndexError, ValueError):
                errors.append(f"Line {line_number}: malformed TORSDOF record")
        elif record in {"ATOM", "HETATM"}:
            atoms += 1
            try:
                x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                errors.append(f"Line {line_number}: unreadable coordinates")
                continue
            if not all(math.isfinite(value) for value in (x, y, z)):
                errors.append(f"Line {line_number}: non-finite coordinates")
            fields = line.split()
            if len(fields) < 2:
                errors.append(f"Line {line_number}: missing charge/atom type")
                continue
            atom_type = fields[-1].upper()
            atom_types[atom_type] = atom_types.get(atom_type, 0) + 1
            try:
                charge = float(fields[-2])
            except ValueError:
                errors.append(f"Line {line_number}: unreadable partial charge")
                continue
            if not math.isfinite(charge):
                errors.append(f"Line {line_number}: non-finite partial charge")
            total_charge += charge

    if atoms == 0:
        errors.append("No ATOM/HETATM records found")
    unknown = sorted(set(atom_types) - KNOWN_ATOM_TYPES)
    if unknown:
        warnings.append(f"Unrecognised AutoDock atom types: {', '.join(unknown)}")
    if torsdof is not None and torsdof != branches:
        warnings.append(
            f"TORSDOF is {torsdof} but {branches} BRANCH records were found; "
            "inspect the ligand torsion tree."
        )

    return {
        "file": str(path),
        "valid": not errors,
        "atom_count": atoms,
        "total_partial_charge": round(total_charge, 4),
        "atom_types": dict(sorted(atom_types.items())),
        "root_records": roots,
        "branch_records": branches,
        "torsdof": torsdof,
        "errors": errors,
        "warnings": warnings,
    }
