"""Ligand standardisation, 3D generation, optimisation and PDBQT conversion."""

from __future__ import annotations

import csv
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

from .common import PrepError, find_meeko_script, run_command, safe_name, write_json
from .validation import validate_pdbqt

RDLogger.DisableLog("rdApp.*")


@dataclass
class LigandInput:
    name: str
    smiles: str | None = None
    mol: Chem.Mol | None = None
    source: str = "input"
    metadata: dict = field(default_factory=dict)


@dataclass
class LigandOptions:
    ph: float = 7.4
    protonate: bool = True
    enumerate_tautomers: bool = False
    max_tautomers: int = 8
    max_protomers: int = 4
    largest_fragment: bool = False
    conformers: int = 20
    seed: int = 42
    force_field: str = "MMFF94s"  # MMFF94s, MMFF94, UFF, or auto


def _mol_from_smiles(smiles: str, name: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise PrepError(f"RDKit could not parse SMILES for {name}: {smiles!r}")
    return mol


def load_ligand_file(path: Path) -> list[LigandInput]:
    """Load SDF/MOL/MOL2/PDB/SMI/CSV ligand inputs."""

    if not path.exists():
        raise PrepError(f"Ligand file not found: {path}")
    suffix = path.suffix.lower()
    inputs: list[LigandInput] = []

    if suffix in {".sdf", ".mol"}:
        supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
        for index, mol in enumerate(supplier, 1):
            if mol is None:
                inputs.append(
                    LigandInput(
                        name=f"{path.stem}_{index}",
                        source=str(path),
                        metadata={"load_error": "RDKit could not parse this SDF record"},
                    )
                )
                continue
            name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
            inputs.append(
                LigandInput(
                    name=safe_name(name or f"{path.stem}_{index}"),
                    mol=mol,
                    source=str(path),
                )
            )
    elif suffix == ".mol2":
        mol = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=True)
        if mol is None:
            raise PrepError(f"RDKit could not parse MOL2 file: {path}")
        inputs.append(LigandInput(name=safe_name(path.stem), mol=mol, source=str(path)))
    elif suffix == ".pdb":
        mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=True)
        if mol is None:
            raise PrepError(
                f"RDKit could not parse ligand PDB file: {path}. "
                "PDB bond orders are often ambiguous; SDF or SMILES is safer."
            )
        inputs.append(LigandInput(name=safe_name(path.stem), mol=mol, source=str(path)))
    elif suffix in {".smi", ".smiles", ".txt"}:
        for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = stripped.split()
            name = parts[1] if len(parts) > 1 else f"{path.stem}_{line_number}"
            inputs.append(
                LigandInput(
                    name=safe_name(name),
                    smiles=parts[0],
                    source=f"{path}:{line_number}",
                )
            )
    elif suffix == ".csv":
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames:
                raise PrepError(f"CSV file has no header: {path}")
            fields = {field.lower(): field for field in reader.fieldnames}
            smiles_field = next(
                (fields[key] for key in ("smiles", "canonical_smiles", "isomeric_smiles") if key in fields),
                None,
            )
            if smiles_field is None:
                raise PrepError("CSV must contain a smiles, canonical_smiles, or isomeric_smiles column")
            name_field = next(
                (fields[key] for key in ("name", "id", "compound_id", "chembl_id") if key in fields),
                None,
            )
            for index, row in enumerate(reader, 1):
                inputs.append(
                    LigandInput(
                        name=safe_name(row.get(name_field) if name_field else f"{path.stem}_{index}"),
                        smiles=(row.get(smiles_field) or "").strip(),
                        source=f"{path}:row{index + 1}",
                    )
                )
    else:
        raise PrepError(
            f"Unsupported ligand file type {suffix}. Use .sdf, .mol, .mol2, .pdb, .smi, or .csv."
        )

    if not inputs:
        raise PrepError(f"No ligands found in {path}")
    return inputs


def _fragment_report(mol: Chem.Mol, largest_fragment: bool) -> tuple[Chem.Mol, dict, list[str]]:
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    fragment_smiles = [Chem.MolToSmiles(fragment, isomericSmiles=True) for fragment in fragments]
    warnings: list[str] = []
    if len(fragments) > 1:
        warnings.append(
            f"Input has {len(fragments)} fragments/salts. "
            + (
                "Largest fragment selected because --largest-fragment was used."
                if largest_fragment
                else "All fragments were preserved; Meeko may reject disconnected ligands. "
                "Use --largest-fragment only if removing salts/counterions is scientifically intended."
            )
        )
    if largest_fragment and len(fragments) > 1:
        mol = max(fragments, key=lambda fragment: fragment.GetNumHeavyAtoms())
    return mol, {"fragments": fragment_smiles, "fragment_count": len(fragments)}, warnings


def _variants(mol: Chem.Mol, options: LigandOptions) -> tuple[list[tuple[str, Chem.Mol]], list[str]]:
    """Generate tautomer/protomer variants without silently choosing one."""

    warnings: list[str] = []
    tautomers = [mol]
    if options.enumerate_tautomers:
        enumerator = rdMolStandardize.TautomerEnumerator()
        enumerator.SetMaxTautomers(options.max_tautomers)
        tautomers = list(enumerator.Enumerate(mol))
        warnings.append(
            f"Enumerated {len(tautomers)} tautomer(s). RDKit canonicalisation is for "
            "consistency, not proof of the biologically dominant tautomer."
        )

    variants: list[tuple[str, Chem.Mol]] = []
    seen: set[str] = set()
    for tautomer_index, tautomer in enumerate(tautomers, 1):
        smiles = Chem.MolToSmiles(tautomer, isomericSmiles=True)
        state_smiles = [smiles]
        if options.protonate:
            try:
                from dimorphite_dl import protonate_smiles

                state_smiles = protonate_smiles(
                    smiles,
                    ph_min=options.ph,
                    ph_max=options.ph,
                    max_variants=options.max_protomers,
                )
            except Exception as exc:  # noqa: BLE001 - optional tool must never silently guess
                warnings.append(
                    "Dimorphite-DL protonation failed, so input protonation was preserved: "
                    f"{exc}"
                )
                state_smiles = [smiles]
        if len(state_smiles) > options.max_protomers:
            warnings.append(
                f"Protonation produced {len(state_smiles)} states; keeping first "
                f"{options.max_protomers} because of --max-protomers."
            )
            state_smiles = state_smiles[: options.max_protomers]
        for protomer_index, state in enumerate(state_smiles, 1):
            canonical = Chem.CanonSmiles(state, useChiral=True)
            if canonical in seen:
                continue
            seen.add(canonical)
            label = f"tautomer{tautomer_index}_protomer{protomer_index}"
            variants.append((label, _mol_from_smiles(state, label)))

    if options.protonate and len(variants) > 1:
        warnings.append(
            f"{len(variants)} protonation/tautomer variant(s) were prepared separately. "
            "Docking only one state can miss the relevant form."
        )
    if not options.protonate:
        warnings.append("Protonation enumeration disabled; input protonation was preserved.")
    return variants, warnings


def _embed_and_optimise(mol: Chem.Mol, options: LigandOptions) -> tuple[Chem.Mol, dict]:
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = options.seed
    params.numThreads = 1
    params.pruneRmsThresh = 0.5
    params.useRandomCoords = mol_h.GetNumAtoms() > 100
    conformer_ids = list(
        AllChem.EmbedMultipleConfs(mol_h, numConfs=max(1, options.conformers), params=params)
    )
    if not conformer_ids:
        params.useRandomCoords = True
        conformer_ids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=20, params=params))
    if not conformer_ids:
        raise PrepError("RDKit could not generate a 3D conformer")

    requested = options.force_field
    energies: list[tuple[float, int]] = []
    used_force_field = requested
    optimisation_status = "not_run"

    mmff_props = None
    if requested in {"MMFF94s", "MMFF94", "auto"}:
        variant = "MMFF94s" if requested == "auto" else requested
        mmff_props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant=variant)
        if mmff_props is not None:
            used_force_field = variant
            results = AllChem.MMFFOptimizeMoleculeConfs(
                mol_h, numThreads=1, mmffVariant=variant, maxIters=1000
            )
            energies = [
                (float(energy), conformer_id)
                for conformer_id, (_, energy) in zip(conformer_ids, results)
            ]
            optimisation_status = "converged_or_max_iterations"

    if not energies:
        if requested not in {"UFF", "auto"}:
            raise PrepError(
                f"{requested} parameters are unavailable for this molecule. "
                "Use --force-field auto or UFF if that approximation is acceptable."
            )
        used_force_field = "UFF"
        results = AllChem.UFFOptimizeMoleculeConfs(mol_h, numThreads=1, maxIters=1000)
        energies = [
            (float(energy), conformer_id)
            for conformer_id, (_, energy) in zip(conformer_ids, results)
        ]
        optimisation_status = "converged_or_max_iterations"

    best_energy, best_conformer = min(energies)
    single = Chem.Mol(mol_h)
    conformer = Chem.Conformer(single.GetNumAtoms())
    source_conformer = mol_h.GetConformer(best_conformer)
    for atom_index in range(single.GetNumAtoms()):
        conformer.SetAtomPosition(atom_index, source_conformer.GetAtomPosition(atom_index))
    single.RemoveAllConformers()
    single.AddConformer(conformer, assignId=True)
    return single, {
        "force_field": used_force_field,
        "optimisation_status": optimisation_status,
        "optimisation_energy_kcal_mol": best_energy,
        "conformers_generated": len(conformer_ids),
        "selected_conformer_id": int(best_conformer),
        "note": "Force-field geometry cleanup, not quantum-chemical optimisation.",
    }


def _properties(mol: Chem.Mol) -> dict:
    centres = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False
    )
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": round(Descriptors.MolWt(mol), 4),
        "exact_molecular_weight": round(Descriptors.ExactMolWt(mol), 4),
        "formal_charge": Chem.GetFormalCharge(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
        "hydrogen_bond_donors": Lipinski.NumHDonors(mol),
        "hydrogen_bond_acceptors": Lipinski.NumHAcceptors(mol),
        "stereocentres": [
            {"atom_index": int(index), "assignment": assignment}
            for index, assignment in centres
        ],
        "undefined_stereocentres": sum(1 for _, assignment in centres if assignment == "?"),
    }


def prepare_ligand(
    ligand: LigandInput,
    output_dir: Path,
    options: LigandOptions,
) -> list[dict]:
    """Prepare one ligand input; returns one report per generated variant."""

    if ligand.metadata.get("load_error"):
        raise PrepError(str(ligand.metadata["load_error"]))
    if ligand.mol is not None:
        mol = Chem.Mol(ligand.mol)
        input_smiles = Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
    elif ligand.smiles:
        mol = _mol_from_smiles(ligand.smiles, ligand.name)
        input_smiles = ligand.smiles
    else:
        raise PrepError(f"No SMILES or molecule supplied for {ligand.name}")

    mol, fragment_info, warnings = _fragment_report(mol, options.largest_fragment)
    variants, variant_warnings = _variants(mol, options)
    warnings.extend(variant_warnings)
    output_dir.mkdir(parents=True, exist_ok=True)
    reports: list[dict] = []
    meeko = find_meeko_script("mk_prepare_ligand.py")

    for variant_index, (label, variant) in enumerate(variants, 1):
        variant_warnings = list(warnings)
        properties = _properties(variant)
        if properties["undefined_stereocentres"]:
            variant_warnings.append(
                "Undefined stereocentre(s) detected. The prepared file does not prove "
                "which stereoisomer should be docked."
            )
        prepared, optimisation = _embed_and_optimise(variant, options)
        stem = safe_name(ligand.name)
        if len(variants) > 1:
            stem = f"{stem}_{label}"
        sdf_path = output_dir / f"{stem}.sdf"
        pdb_path = output_dir / f"{stem}.pdb"
        pdbqt_path = output_dir / f"{stem}.pdbqt"
        report_path = output_dir / f"{stem}_report.json"

        writer = Chem.SDWriter(str(sdf_path))
        writer.write(prepared)
        writer.close()
        Chem.MolToPDBFile(prepared, str(pdb_path))
        run_command(
            [str(meeko), "-i", str(sdf_path), "-o", str(pdbqt_path)],
            description=f"Meeko ligand preparation for {ligand.name}",
        )
        validation = validate_pdbqt(pdbqt_path)
        if not validation["valid"]:
            raise PrepError(f"Generated PDBQT failed validation: {validation['errors']}")

        report = {
            "name": ligand.name,
            "variant": label,
            "variant_index": variant_index,
            "source": ligand.source,
            "source_metadata": ligand.metadata,
            "input_smiles": input_smiles,
            "prepared_smiles": Chem.MolToSmiles(variant, isomericSmiles=True),
            "ph": options.ph if options.protonate else None,
            "protonation_enumerated": options.protonate,
            "tautomers_enumerated": options.enumerate_tautomers,
            **fragment_info,
            **properties,
            **optimisation,
            "outputs": {
                "sdf": str(sdf_path),
                "pdb": str(pdb_path),
                "pdbqt": str(pdbqt_path),
                "report": str(report_path),
            },
            "pdbqt_validation": validation,
            "warnings": variant_warnings,
        }
        write_json(report_path, report)
        reports.append(report)
    return reports


def prepare_ligands(
    ligands: Iterable[LigandInput],
    output_dir: Path,
    options: LigandOptions,
) -> tuple[list[dict], list[dict]]:
    """Prepare a batch, isolating failures per input ligand."""

    successes: list[dict] = []
    failures: list[dict] = []
    for ligand in ligands:
        try:
            successes.extend(prepare_ligand(ligand, output_dir, options))
        except Exception as exc:  # noqa: BLE001 - batch mode must continue
            failures.append(
                {"name": ligand.name, "source": ligand.source, "error": str(exc)}
            )
    summary = {"successes": successes, "failures": failures}
    write_json(output_dir / "ligand_summary.json", summary)
    with (output_dir / "ligand_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "name", "variant", "status", "formula", "molecular_weight",
                "formal_charge", "prepared_smiles", "pdbqt", "error",
            ],
        )
        writer.writeheader()
        for report in successes:
            writer.writerow(
                {
                    "name": report["name"],
                    "variant": report["variant"],
                    "status": "success",
                    "formula": report["formula"],
                    "molecular_weight": report["molecular_weight"],
                    "formal_charge": report["formal_charge"],
                    "prepared_smiles": report["prepared_smiles"],
                    "pdbqt": report["outputs"]["pdbqt"],
                    "error": "",
                }
            )
        for failure in failures:
            writer.writerow(
                {
                    "name": failure["name"],
                    "variant": "",
                    "status": "failed",
                    "formula": "",
                    "molecular_weight": "",
                    "formal_charge": "",
                    "prepared_smiles": "",
                    "pdbqt": "",
                    "error": failure["error"],
                }
            )
    return successes, failures
