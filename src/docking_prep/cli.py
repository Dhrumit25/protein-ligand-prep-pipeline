"""Command-line interface for protein-ligand-prep-pipeline."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import yaml

from .common import PrepError, safe_name, write_json
from .demo_data import DEMO_LIGANDS, DEMO_PROTEIN_PDB
from .downloads import chembl_ligand, download_alphafold, download_rcsb, pubchem_ligand
from .ligand import LigandInput, LigandOptions, load_ligand_file, prepare_ligands
from .protein import ProteinOptions, prepare_protein, uniprot_from_fasta
from .validation import validate_pdbqt


def _add_ligand_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--ph", type=float, default=7.4, help="pH for protonation states (default: 7.4)")
    parser.add_argument("--no-protonation", action="store_true", help="Preserve input protonation")
    parser.add_argument("--enumerate-tautomers", action="store_true", help="Prepare tautomer variants separately")
    parser.add_argument("--max-tautomers", type=int, default=8)
    parser.add_argument("--max-protomers", type=int, default=4)
    parser.add_argument(
        "--largest-fragment",
        action="store_true",
        help="Keep only the largest fragment (explicitly removes salts/counterions)",
    )
    parser.add_argument("--conformers", type=int, default=20, help="3D conformers to generate before selecting lowest energy")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--force-field",
        choices=["MMFF94s", "MMFF94", "UFF", "auto"],
        default="MMFF94s",
    )


def _add_protein_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--ph", type=float, default=7.4, help="pH for protein hydrogen addition (default: 7.4)")
    parser.add_argument("--chains", nargs="+", help="Chains to keep, for example --chains A B")
    parser.add_argument("--keep-waters", action="store_true", help="Retain crystallographic waters")
    parser.add_argument("--keep-hetero", action="store_true", help="Retain all hetero residues/ligands")
    parser.add_argument("--retain-residue", action="append", default=[], help="Residue name to retain; repeat as needed")
    parser.add_argument("--remove-residue", action="append", default=[], help="Residue name to remove; repeat as needed")
    parser.add_argument("--add-missing-residues", action="store_true", help="Rebuild missing residues with PDBFixer")
    parser.add_argument("--replace-nonstandard", action="store_true", help="Replace nonstandard residues with PDBFixer")
    parser.add_argument("--box-center", nargs=3, type=float, metavar=("X", "Y", "Z"))
    parser.add_argument("--box-size", nargs=3, type=float, metavar=("X", "Y", "Z"))
    parser.add_argument("--box-padding", type=float, default=8.0)


def _ligand_options(args: argparse.Namespace) -> LigandOptions:
    return LigandOptions(
        ph=args.ph,
        protonate=not args.no_protonation,
        enumerate_tautomers=args.enumerate_tautomers,
        max_tautomers=args.max_tautomers,
        max_protomers=args.max_protomers,
        largest_fragment=args.largest_fragment,
        conformers=args.conformers,
        seed=args.seed,
        force_field=args.force_field,
    )


def _protein_options(args: argparse.Namespace) -> ProteinOptions:
    return ProteinOptions(
        ph=args.ph,
        chains=args.chains or [],
        keep_waters=args.keep_waters,
        keep_hetero=args.keep_hetero,
        retain_residues=args.retain_residue,
        remove_residues=args.remove_residue,
        add_missing_residues=args.add_missing_residues,
        replace_nonstandard=args.replace_nonstandard,
        box_center=tuple(args.box_center) if args.box_center else None,
        box_size=tuple(args.box_size) if args.box_size else None,
        box_padding=args.box_padding,
    )


def _collect_ligands(args: argparse.Namespace, download_dir: Path) -> list[LigandInput]:
    ligands: list[LigandInput] = []
    for item in args.smiles or []:
        if "=" in item and not item.startswith("="):
            name, smiles = item.split("=", 1)
        else:
            name, smiles = f"ligand_{len(ligands) + 1}", item
        ligands.append(LigandInput(name=safe_name(name), smiles=smiles, source="SMILES argument"))
    for file_name in args.file or []:
        ligands.extend(load_ligand_file(Path(file_name)))
    for cid in args.pubchem_cid or []:
        name, smiles, metadata = pubchem_ligand("cid", str(cid))
        ligands.append(LigandInput(name=name, smiles=smiles, source="PubChem CID", metadata=metadata))
    for name in args.pubchem_name or []:
        ligand_name, smiles, metadata = pubchem_ligand("name", name)
        ligands.append(LigandInput(name=ligand_name, smiles=smiles, source="PubChem name", metadata=metadata))
    for inchi in args.pubchem_inchi or []:
        ligand_name, smiles, metadata = pubchem_ligand("inchi", inchi)
        ligands.append(LigandInput(name=ligand_name, smiles=smiles, source="PubChem InChI", metadata=metadata))
    for chembl_id in args.chembl_id or []:
        ligand_name, smiles, metadata = chembl_ligand(chembl_id)
        ligands.append(LigandInput(name=ligand_name, smiles=smiles, source="ChEMBL", metadata=metadata))
    if not ligands:
        raise PrepError(
            "No ligand supplied. Use --smiles, --file, --pubchem-cid, "
            "--pubchem-name, --pubchem-inchi, or --chembl-id."
        )
    return ligands


def _resolve_protein_input(args: argparse.Namespace, download_dir: Path) -> tuple[Path, dict]:
    supplied = [
        bool(args.file), bool(args.pdb_id), bool(args.uniprot), bool(args.fasta)
    ]
    if sum(supplied) != 1:
        raise PrepError("Supply exactly one protein input: --file, --pdb-id, --uniprot, or --fasta")
    if args.file:
        return Path(args.file), {"source": "local file"}
    if args.pdb_id:
        path = download_rcsb(args.pdb_id, download_dir, fmt=args.rcsb_format)
        return path, {"source": "RCSB PDB", "pdb_id": args.pdb_id.upper()}
    if args.uniprot:
        path = download_alphafold(args.uniprot, download_dir)
        return path, {"source": "AlphaFold DB", "uniprot": args.uniprot.upper()}
    fasta_path = Path(args.fasta)
    if not fasta_path.exists():
        raise PrepError(f"FASTA file not found: {fasta_path}")
    accession = uniprot_from_fasta(fasta_path)
    if not accession:
        raise PrepError(
            "This FASTA file does not contain a UniProt accession in its header, and a "
            "sequence alone is not a dockable 3D structure. Find the protein in UniProt/"
            "AlphaFold DB and rerun with --uniprot ACCESSION, or provide a PDB/mmCIF file."
        )
    path = download_alphafold(accession, download_dir)
    return path, {
        "source": "AlphaFold DB via FASTA UniProt accession",
        "uniprot": accession,
        "fasta": str(fasta_path),
    }


def _write_manifest(
    output_dir: Path,
    protein_report: dict | None,
    ligand_reports: list[dict],
    failures: list[dict],
) -> dict:
    manifest = {
        "protein": protein_report,
        "ligands": ligand_reports,
        "ligand_failures": failures,
        "docking_ready": bool(protein_report and ligand_reports),
        "notes": [
            "Inspect preparation reports before docking.",
            "PDBQT files are suitable inputs for GNINA/AutoDock Vina-style workflows.",
            "Preparation choices can change docking results; they are recorded in reports.",
        ],
    }
    if protein_report:
        center = protein_report["box_center"]
        size = protein_report["box_size"]
        receptor = protein_report["outputs"]["receptor_pdbqt"]
        manifest["example_commands"] = {
            "vina": (
                f"vina --receptor {receptor} --ligand LIGAND.pdbqt "
                f"--center_x {center[0]} --center_y {center[1]} --center_z {center[2]} "
                f"--size_x {size[0]} --size_y {size[1]} --size_z {size[2]} "
                "--out docked.pdbqt"
            ),
            "gnina": (
                f"gnina -r {receptor} -l LIGAND.pdbqt "
                f"--center_x {center[0]} --center_y {center[1]} --center_z {center[2]} "
                f"--size_x {size[0]} --size_y {size[1]} --size_z {size[2]} "
                "-o docked.sdf.gz"
            ),
        }
    write_json(output_dir / "manifest.json", manifest)
    (output_dir / "manifest.yaml").write_text(
        yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8"
    )
    return manifest


def _run_ligand(args: argparse.Namespace) -> int:
    output_dir = Path(args.output_dir)
    ligands = _collect_ligands(args, output_dir / "downloads")
    successes, failures = prepare_ligands(ligands, output_dir, _ligand_options(args))
    print(f"Prepared {len(successes)} ligand variant(s); {len(failures)} failure(s).")
    print(f"Summary: {output_dir / 'ligand_summary.csv'}")
    return 0 if successes and not failures else 1 if failures else 0


def _run_protein(args: argparse.Namespace) -> int:
    output_dir = Path(args.output_dir)
    input_path, metadata = _resolve_protein_input(args, output_dir / "downloads")
    report = prepare_protein(
        input_path,
        output_dir,
        _protein_options(args),
        name=args.name,
        source_metadata=metadata,
    )
    print(f"Receptor PDBQT: {report['outputs']['receptor_pdbqt']}")
    print(f"Report: {report['outputs']['report_markdown']}")
    return 0


def _config_value(config: dict, section: str, key: str, default=None):
    return config.get(section, {}).get(key, default)


def _run_prepare(args: argparse.Namespace) -> int:
    config: dict = {}
    if args.config:
        config_path = Path(args.config)
        if not config_path.exists():
            raise PrepError(f"Config file not found: {config_path}")
        config = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}

    output_dir = Path(args.output_dir or config.get("output_dir", "results/prepared"))
    # CLI values fill a namespace compatible with the ligand/protein collectors.
    ligand_args = argparse.Namespace(
        smiles=args.smiles or _config_value(config, "ligands", "smiles", []),
        file=args.ligand_file or _config_value(config, "ligands", "files", []),
        pubchem_cid=args.pubchem_cid or _config_value(config, "ligands", "pubchem_cids", []),
        pubchem_name=args.pubchem_name or _config_value(config, "ligands", "pubchem_names", []),
        pubchem_inchi=args.pubchem_inchi or _config_value(config, "ligands", "pubchem_inchis", []),
        chembl_id=args.chembl_id or _config_value(config, "ligands", "chembl_ids", []),
    )
    protein_config = config.get("protein", {})
    protein_args = argparse.Namespace(
        file=args.protein_file or protein_config.get("file"),
        pdb_id=args.pdb_id or protein_config.get("pdb_id"),
        uniprot=args.uniprot or protein_config.get("uniprot"),
        fasta=args.fasta or protein_config.get("fasta"),
        rcsb_format=args.rcsb_format or protein_config.get("rcsb_format", "pdb"),
    )

    ligand_options = _ligand_options(args)
    protein_options = _protein_options(args)
    # Config can set the most important scientific choices if CLI defaults remain.
    if "ph" in config.get("ligands", {}):
        ligand_options.ph = float(config["ligands"]["ph"])
    if "ph" in protein_config:
        protein_options.ph = float(protein_config["ph"])
    if protein_config.get("chains"):
        protein_options.chains = list(protein_config["chains"])
    if protein_config.get("box_center"):
        protein_options.box_center = tuple(float(v) for v in protein_config["box_center"])
    if protein_config.get("box_size"):
        protein_options.box_size = tuple(float(v) for v in protein_config["box_size"])

    protein_path, metadata = _resolve_protein_input(protein_args, output_dir / "downloads")
    protein_report = prepare_protein(
        protein_path,
        output_dir / "protein",
        protein_options,
        name=args.protein_name or protein_config.get("name"),
        source_metadata=metadata,
    )
    ligands = _collect_ligands(ligand_args, output_dir / "downloads")
    successes, failures = prepare_ligands(
        ligands, output_dir / "ligands", ligand_options
    )
    manifest = _write_manifest(output_dir, protein_report, successes, failures)
    print(f"Docking-ready folder: {output_dir}")
    print(f"Manifest: {output_dir / 'manifest.json'}")
    print(f"Prepared {len(successes)} ligand variant(s); {len(failures)} failure(s).")
    return 0 if manifest["docking_ready"] and not failures else 1


def _run_validate(args: argparse.Namespace) -> int:
    results = [validate_pdbqt(Path(file_name)) for file_name in args.files]
    print(json.dumps(results, indent=2))
    return 0 if all(result["valid"] for result in results) else 1


def _run_demo(args: argparse.Namespace) -> int:
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    protein_input = output_dir / "demo_protein_input.pdb"
    protein_input.write_text(DEMO_PROTEIN_PDB, encoding="utf-8")
    protein_report = prepare_protein(
        protein_input,
        output_dir / "protein",
        ProteinOptions(ph=7.4, box_center=(0.0, 0.0, 0.0), box_size=(22.0, 22.0, 22.0)),
        name="demo_protein",
        source_metadata={"source": "synthetic offline demo fixture"},
    )
    ligands = [
        LigandInput(name=name, smiles=smiles, source="offline demo")
        for name, smiles in DEMO_LIGANDS
    ]
    successes, failures = prepare_ligands(
        ligands,
        output_dir / "ligands",
        LigandOptions(ph=7.4, conformers=10),
    )
    _write_manifest(output_dir, protein_report, successes, failures)
    print("Demo complete. This uses aspirin/caffeine and a synthetic peptide fixture.")
    print(f"Protein PDBQT: {protein_report['outputs']['receptor_pdbqt']}")
    for report in successes:
        print(f"Ligand PDBQT: {report['outputs']['pdbqt']}")
    print(f"Manifest: {output_dir / 'manifest.json'}")
    return 0 if successes and not failures else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="docking-prep",
        description="Prepare ligands and proteins for GNINA/AutoDock Vina docking.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    ligand = subparsers.add_parser("ligand", help="Prepare ligand PDBQT files")
    ligand.add_argument("--smiles", action="append", help="SMILES or name=SMILES; repeat as needed")
    ligand.add_argument("--file", action="append", help="SDF/MOL/MOL2/PDB/SMI/CSV file; repeat as needed")
    ligand.add_argument("--pubchem-cid", action="append", type=int)
    ligand.add_argument("--pubchem-name", action="append")
    ligand.add_argument("--pubchem-inchi", action="append")
    ligand.add_argument("--chembl-id", action="append")
    ligand.add_argument("--output-dir", default="results/ligands")
    _add_ligand_options(ligand)
    ligand.set_defaults(func=_run_ligand)

    protein = subparsers.add_parser("protein", help="Prepare a receptor PDBQT file")
    protein.add_argument("--file", help="Protein PDB/mmCIF file")
    protein.add_argument("--pdb-id", help="RCSB PDB ID, for example 1IEP")
    protein.add_argument("--uniprot", help="UniProt accession for AlphaFold DB model")
    protein.add_argument("--fasta", help="FASTA file; UniProt accession in header is used to fetch AlphaFold model")
    protein.add_argument("--rcsb-format", choices=["pdb", "cif"], default="pdb")
    protein.add_argument("--name", help="Output name")
    protein.add_argument("--output-dir", default="results/protein")
    _add_protein_options(protein)
    protein.set_defaults(func=_run_protein)

    prepare = subparsers.add_parser("prepare", help="Prepare one protein plus ligands together")
    prepare.add_argument("--config", help="YAML config file; see examples/prepare.yaml")
    prepare.add_argument("--output-dir")
    prepare.add_argument("--protein-file")
    prepare.add_argument("--pdb-id")
    prepare.add_argument("--uniprot")
    prepare.add_argument("--fasta")
    prepare.add_argument("--rcsb-format", choices=["pdb", "cif"])
    prepare.add_argument("--protein-name")
    prepare.add_argument("--smiles", action="append")
    prepare.add_argument("--ligand-file", action="append")
    prepare.add_argument("--pubchem-cid", action="append", type=int)
    prepare.add_argument("--pubchem-name", action="append")
    prepare.add_argument("--pubchem-inchi", action="append")
    prepare.add_argument("--chembl-id", action="append")
    # Combined command uses one pH default for both sides unless config overrides.
    _add_ligand_options(prepare)
    prepare.add_argument("--chains", nargs="+")
    prepare.add_argument("--keep-waters", action="store_true")
    prepare.add_argument("--keep-hetero", action="store_true")
    prepare.add_argument("--retain-residue", action="append", default=[])
    prepare.add_argument("--remove-residue", action="append", default=[])
    prepare.add_argument("--add-missing-residues", action="store_true")
    prepare.add_argument("--replace-nonstandard", action="store_true")
    prepare.add_argument("--box-center", nargs=3, type=float, metavar=("X", "Y", "Z"))
    prepare.add_argument("--box-size", nargs=3, type=float, metavar=("X", "Y", "Z"))
    prepare.add_argument("--box-padding", type=float, default=8.0)
    prepare.set_defaults(func=_run_prepare)

    validate = subparsers.add_parser("validate", help="Validate PDBQT files")
    validate.add_argument("files", nargs="+")
    validate.set_defaults(func=_run_validate)

    demo = subparsers.add_parser("demo", help="Run the offline aspirin/caffeine + synthetic protein demo")
    demo.add_argument("--output-dir", default="results/demo")
    demo.set_defaults(func=_run_demo)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except PrepError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
