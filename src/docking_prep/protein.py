"""Protein cleaning, hydrogen addition, box suggestion and PDBQT conversion."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import gemmi

from .common import PrepError, find_meeko_script, run_command, safe_name, write_json
from .validation import validate_pdbqt

STANDARD_AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "SEC", "PYL",
}
WATER_RESIDUES = {"HOH", "WAT", "DOD", "H2O"}
# Residues commonly retained because deleting them can destroy the binding
# site or chemistry. Users can override with --remove-residue/--keep-hetero.
DEFAULT_RETAINED_HETERO = {
    "ZN", "MG", "MN", "FE", "FE2", "CU", "CU1", "CO", "NI", "CA", "NA", "K",
    "HEM", "HEC", "FAD", "FMN", "NAD", "NAP", "NDP", "ATP", "ADP", "GTP",
    "GDP", "COA", "PLP", "SAM", "SAH", "CLA", "BCL",
}


@dataclass
class ProteinOptions:
    ph: float = 7.4
    chains: list[str] = field(default_factory=list)
    keep_waters: bool = False
    keep_hetero: bool = False
    retain_residues: list[str] = field(default_factory=list)
    remove_residues: list[str] = field(default_factory=list)
    add_missing_residues: bool = False
    replace_nonstandard: bool = False
    box_center: tuple[float, float, float] | None = None
    box_size: tuple[float, float, float] | None = None
    box_padding: float = 8.0


def _residue_label(chain_name: str, residue: gemmi.Residue) -> str:
    seq = residue.seqid.num
    insertion = residue.seqid.icode.strip()
    return f"{chain_name}:{residue.name}:{seq}{insertion}"


def _atom_line(
    serial: int,
    chain_name: str,
    residue: gemmi.Residue,
    atom: gemmi.Atom,
    hetero: bool,
) -> str:
    record = "HETATM" if hetero else "ATOM  "
    element = atom.element.name if atom.element else ""
    insertion = residue.seqid.icode.strip() or " "
    return (
        f"{record}{serial:5d} {atom.name:^4s} {residue.name:>3s} "
        f"{chain_name[:1] or 'A'}{residue.seqid.num:4d}{insertion}   "
        f"{atom.pos.x:8.3f}{atom.pos.y:8.3f}{atom.pos.z:8.3f}"
        f"{atom.occ:6.2f}{atom.b_iso:6.2f}          {element:>2s}"
    )


def _selected_atoms(residue: gemmi.Residue) -> tuple[list[gemmi.Atom], int]:
    """Choose one altloc per atom name: blank/A preferred, then occupancy."""

    grouped: dict[str, list[gemmi.Atom]] = {}
    for atom in residue:
        grouped.setdefault(atom.name, []).append(atom)
    selected: list[gemmi.Atom] = []
    removed = 0
    for atoms in grouped.values():
        if len(atoms) == 1:
            selected.append(atoms[0])
            continue

        def score(atom: gemmi.Atom) -> tuple[int, float]:
            altloc = atom.altloc.strip()
            preference = 2 if altloc == "" else 1 if altloc == "A" else 0
            return preference, float(atom.occ)

        selected.append(max(atoms, key=score))
        removed += len(atoms) - 1
    return selected, removed


def _clean_structure(
    input_path: Path,
    cleaned_path: Path,
    options: ProteinOptions,
) -> tuple[dict, tuple[float, float, float] | None, tuple[float, float, float] | None]:
    try:
        structure = gemmi.read_structure(str(input_path))
    except Exception as exc:
        raise PrepError(f"Could not read protein structure {input_path}: {exc}") from exc
    if len(structure) == 0:
        raise PrepError(f"No structural model found in {input_path}")
    model = structure[0]
    available_chains = [chain.name for chain in model]
    selected_chains = options.chains or available_chains
    missing_chains = [chain for chain in selected_chains if chain not in available_chains]
    if missing_chains:
        raise PrepError(
            f"Chain(s) {', '.join(missing_chains)} not found. "
            f"Available chains: {', '.join(available_chains)}"
        )

    retain = {name.upper() for name in options.retain_residues}
    remove = {name.upper() for name in options.remove_residues}
    lines: list[str] = []
    serial = 1
    kept_residues: list[str] = []
    removed_residues: list[str] = []
    retained_hetero: list[str] = []
    removed_altloc_atoms = 0
    ligand_candidates: list[tuple[int, list[tuple[float, float, float]], str]] = []
    kept_coordinates: list[tuple[float, float, float]] = []

    for chain in model:
        if chain.name not in selected_chains:
            removed_residues.extend(
                _residue_label(chain.name, residue) + " (chain not selected)"
                for residue in chain
            )
            continue
        chain_has_atoms = False
        for residue in chain:
            residue_name = residue.name.upper()
            label = _residue_label(chain.name, residue)
            is_water = residue_name in WATER_RESIDUES
            is_standard = residue_name in STANDARD_AMINO_ACIDS
            is_hetero = not is_standard
            atoms, altloc_removed = _selected_atoms(residue)
            removed_altloc_atoms += altloc_removed
            coordinates = [(atom.pos.x, atom.pos.y, atom.pos.z) for atom in atoms]

            if residue_name in remove:
                keep = False
                reason = "explicit --remove-residue"
            elif is_water:
                keep = options.keep_waters or residue_name in retain
                reason = "water removed by default; use --keep-waters to retain"
            elif is_standard:
                keep = True
                reason = "standard amino acid"
            elif options.keep_hetero or residue_name in retain:
                keep = True
                reason = "hetero residue retained by user option"
            elif residue_name in DEFAULT_RETAINED_HETERO:
                keep = True
                reason = "common metal/cofactor retained by default"
            else:
                keep = False
                reason = "non-cofactor hetero/ligand removed by default; use --keep-hetero or --retain-residue to retain"
                if atoms:
                    ligand_candidates.append((len(atoms), coordinates, label))

            if not keep:
                removed_residues.append(f"{label} ({reason})")
                continue

            kept_residues.append(label)
            if is_hetero:
                retained_hetero.append(f"{label} ({reason})")
            for atom in atoms:
                lines.append(_atom_line(serial, chain.name, residue, atom, is_hetero))
                serial += 1
                kept_coordinates.append((atom.pos.x, atom.pos.y, atom.pos.z))
                chain_has_atoms = True
        if chain_has_atoms:
            lines.append("TER")

    if not kept_coordinates:
        raise PrepError("No protein atoms remained after cleaning; check chain/residue options")
    lines.append("END")
    cleaned_path.parent.mkdir(parents=True, exist_ok=True)
    cleaned_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    suggested_center = suggested_size = None
    box_source = "protein centroid/extent"
    if ligand_candidates:
        _, coordinates, label = max(ligand_candidates, key=lambda item: item[0])
        box_source = f"removed co-crystallised hetero residue {label}"
    else:
        coordinates = kept_coordinates
    if coordinates:
        mins = [min(point[axis] for point in coordinates) for axis in range(3)]
        maxs = [max(point[axis] for point in coordinates) for axis in range(3)]
        suggested_center = tuple((mins[axis] + maxs[axis]) / 2 for axis in range(3))
        suggested_size = tuple(
            min(35.0, max(18.0, (maxs[axis] - mins[axis]) + options.box_padding))
            for axis in range(3)
        )

    report = {
        "available_chains": available_chains,
        "selected_chains": selected_chains,
        "kept_residue_count": len(kept_residues),
        "kept_residues": kept_residues,
        "removed_residues": removed_residues,
        "retained_hetero_residues": retained_hetero,
        "removed_altloc_atoms": removed_altloc_atoms,
        "box_suggestion_source": box_source,
    }
    return report, suggested_center, suggested_size


def _pdbfixer_prepare(
    cleaned_path: Path,
    fixed_path: Path,
    options: ProteinOptions,
) -> tuple[Path, dict, list[str]]:
    warnings: list[str] = []
    report: dict = {"used": False}
    try:
        from openmm.app import PDBFile
        from pdbfixer import PDBFixer

        fixer = PDBFixer(filename=str(cleaned_path))
        fixer.findMissingResidues()
        missing_residues = {
            str(chain): [residue.name for residue in residues]
            for chain, residues in fixer.missingResidues.items()
        }
        if not options.add_missing_residues:
            # Do not invent loops/termini unless explicitly requested.
            fixer.missingResidues = {}
            if missing_residues:
                warnings.append(
                    "Missing residues were reported but not rebuilt. Use "
                    "--add-missing-residues only after inspecting whether rebuilding is justified."
                )
        fixer.findNonstandardResidues()
        nonstandard = [str(residue) for residue in fixer.nonstandardResidues]
        if options.replace_nonstandard and nonstandard:
            fixer.replaceNonstandardResidues()
        elif nonstandard:
            warnings.append(
                "Nonstandard residues were preserved. Use --replace-nonstandard only if "
                "replacement is chemically justified."
            )
        fixer.findMissingAtoms()
        missing_atoms = {
            str(residue): [atom.name for atom in atoms]
            for residue, atoms in fixer.missingAtoms.items()
        }
        missing_terminals = {
            str(residue): list(atoms)
            for residue, atoms in fixer.missingTerminals.items()
        }
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(options.ph)
        with fixed_path.open("w", encoding="utf-8") as handle:
            PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
        report = {
            "used": True,
            "missing_residues": missing_residues,
            "missing_residues_rebuilt": options.add_missing_residues,
            "nonstandard_residues": nonstandard,
            "nonstandard_replaced": options.replace_nonstandard,
            "missing_atoms_added": missing_atoms,
            "missing_terminals_added": missing_terminals,
            "hydrogens_added_at_ph": options.ph,
        }
        return fixed_path, report, warnings
    except Exception as exc:  # noqa: BLE001 - fall back with warning
        warnings.append(
            "PDBFixer/OpenMM preparation failed, so the cleaned PDB was passed to Meeko "
            f"without PDBFixer hydrogen addition: {exc}"
        )
        report["error"] = str(exc)
        return cleaned_path, report, warnings


def _markdown_report(report: dict) -> str:
    lines = [
        f"# Protein preparation report: {report['name']}",
        "",
        f"- Input: `{report['input']}`",
        f"- pH for hydrogen addition: {report['ph']}",
        f"- Selected chains: {', '.join(report['selected_chains'])}",
        f"- Kept residues: {report['kept_residue_count']}",
        f"- Removed residues: {len(report['removed_residues'])}",
        f"- Box centre: {report['box_center']}",
        f"- Box size: {report['box_size']}",
        f"- Box source: {report['box_source']}",
        "",
        "## Retained hetero residues",
        "",
    ]
    lines.extend(f"- {item}" for item in report["retained_hetero_residues"] or ["None"])
    lines.extend(["", "## Removed residues", ""])
    lines.extend(f"- {item}" for item in report["removed_residues"] or ["None"])
    lines.extend(["", "## Warnings", ""])
    lines.extend(f"- {item}" for item in report["warnings"] or ["None"])
    lines.extend(
        [
            "",
            (
                "Inspect the binding site, waters, metals/cofactors, histidine states and "
                "missing loops before docking. Automated preparation is a model choice, "
                "not proof that the receptor chemistry is correct."
            ),
            "",
        ]
    )
    return "\n".join(lines)


def prepare_protein(
    input_path: Path,
    output_dir: Path,
    options: ProteinOptions,
    *,
    name: str | None = None,
    source_metadata: dict | None = None,
) -> dict:
    """Clean/fix a protein and convert it to receptor PDBQT with Meeko."""

    if not input_path.exists():
        raise PrepError(f"Protein file not found: {input_path}")
    if input_path.suffix.lower() in {".fa", ".faa", ".fasta"}:
        raise PrepError(
            "A FASTA sequence alone is not a dockable 3D structure. Provide a PDB/mmCIF "
            "file, an RCSB PDB ID, or a UniProt accession with an AlphaFold DB model."
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = safe_name(name or input_path.stem)
    cleaned_path = output_dir / f"{stem}_cleaned.pdb"
    fixed_path = output_dir / f"{stem}_prepared.pdb"
    pdbqt_path = output_dir / f"{stem}_receptor.pdbqt"
    meeko_json_path = output_dir / f"{stem}_receptor.json"
    vina_box_path = output_dir / f"{stem}_vina_box.txt"
    report_path = output_dir / f"{stem}_report.json"
    markdown_path = output_dir / f"{stem}_report.md"

    clean_report, suggested_center, suggested_size = _clean_structure(
        input_path, cleaned_path, options
    )
    prepared_path, fixer_report, warnings = _pdbfixer_prepare(
        cleaned_path, fixed_path, options
    )
    if prepared_path == cleaned_path:
        # Still provide the expected prepared PDB filename for downstream users.
        fixed_path.write_text(cleaned_path.read_text(encoding="utf-8"), encoding="utf-8")
        prepared_path = fixed_path

    box_center = options.box_center or suggested_center
    box_size = options.box_size or suggested_size
    if box_center is None or box_size is None:
        raise PrepError("Could not determine a docking box; supply --box-center and --box-size")
    if any(not math.isfinite(value) or value <= 0 for value in box_size):
        raise PrepError("Box size values must be positive finite numbers")

    meeko = find_meeko_script("mk_prepare_receptor.py")
    command = [
        str(meeko),
        "--read_pdb", str(prepared_path),
        "-o", str(output_dir / stem),
        "-p", str(pdbqt_path),
        "-j", str(meeko_json_path),
        "-v", str(vina_box_path),
        "--box_center", *(f"{value:.3f}" for value in box_center),
        "--box_size", *(f"{value:.3f}" for value in box_size),
    ]
    run_command(command, description=f"Meeko receptor preparation for {stem}")
    if not pdbqt_path.exists():
        raise PrepError("Meeko finished without producing receptor PDBQT")
    validation = validate_pdbqt(pdbqt_path)
    if not validation["valid"]:
        raise PrepError(f"Generated receptor PDBQT failed validation: {validation['errors']}")

    report = {
        "name": stem,
        "input": str(input_path),
        "source_metadata": source_metadata or {},
        "ph": options.ph,
        **clean_report,
        "pdbfixer": fixer_report,
        "box_center": [round(float(value), 3) for value in box_center],
        "box_size": [round(float(value), 3) for value in box_size],
        "box_source": (
            "user supplied"
            if options.box_center or options.box_size
            else clean_report["box_suggestion_source"]
        ),
        "outputs": {
            "cleaned_pdb": str(cleaned_path),
            "prepared_pdb": str(prepared_path),
            "receptor_pdbqt": str(pdbqt_path),
            "meeko_json": str(meeko_json_path),
            "vina_box": str(vina_box_path),
            "report_json": str(report_path),
            "report_markdown": str(markdown_path),
        },
        "pdbqt_validation": validation,
        "warnings": warnings
        + [
            (
                "PDBFixer pH hydrogen assignment uses common residue states; it is not a "
                "full pKa calculation. Inspect catalytic residues and histidines."
            ),
            "Verify retained waters, metals and cofactors in the binding site before docking.",
        ],
    }
    write_json(report_path, report)
    markdown_path.write_text(_markdown_report(report), encoding="utf-8")
    return report


def uniprot_from_fasta(path: Path) -> str | None:
    """Extract a UniProt accession from a standard FASTA header, if present."""

    first_line = path.read_text(encoding="utf-8", errors="replace").splitlines()[0]
    match = re.search(r"(?:sp|tr)\|([A-Z0-9-]{6,15})\|", first_line)
    return match.group(1) if match else None
