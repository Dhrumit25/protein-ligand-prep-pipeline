"""Tests for protein-ligand-prep-pipeline.

Network download helpers are tested with mocked JSON responses so the suite
runs offline. Ligand/protein preparation tests use the real RDKit/Meeko/
PDBFixer stack installed in the development environment.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from docking_prep import downloads
from docking_prep.cli import build_parser, main
from docking_prep.common import PrepError, find_meeko_script
from docking_prep.demo_data import DEMO_PROTEIN_PDB
from docking_prep.ligand import LigandInput, LigandOptions, load_ligand_file, prepare_ligands
from docking_prep.protein import ProteinOptions, prepare_protein, uniprot_from_fasta
from docking_prep.validation import validate_pdbqt


def test_meeko_script_locator_finds_venv_script() -> None:
    script = find_meeko_script("mk_prepare_receptor.py")
    assert script.exists()
    assert script.name.startswith("mk_prepare_receptor")


def test_ligand_smiles_to_pdbqt(tmp_path: Path) -> None:
    successes, failures = prepare_ligands(
        [LigandInput(name="aspirin", smiles="CC(=O)Oc1ccccc1C(=O)O", source="test")],
        tmp_path,
        LigandOptions(ph=7.4, conformers=5),
    )
    assert failures == []
    assert len(successes) == 1
    report = successes[0]
    assert report["formula"].startswith("C9H")
    assert report["formal_charge"] == -1  # aspirin carboxylate at pH 7.4
    pdbqt = Path(report["outputs"]["pdbqt"])
    assert pdbqt.exists()
    assert validate_pdbqt(pdbqt)["valid"]
    assert Path(report["outputs"]["sdf"]).exists()
    assert Path(report["outputs"]["pdb"]).exists()
    assert (tmp_path / "ligand_summary.csv").exists()


def test_ligand_batch_failure_isolation(tmp_path: Path) -> None:
    successes, failures = prepare_ligands(
        [
            LigandInput(name="caffeine", smiles="CN1C=NC2=C1C(=O)N(C(=O)N2C)C"),
            LigandInput(name="broken", smiles="not-a-smiles"),
        ],
        tmp_path,
        LigandOptions(ph=7.4, conformers=5),
    )
    assert len(successes) == 1
    assert len(failures) == 1
    assert failures[0]["name"] == "broken"
    summary = json.loads((tmp_path / "ligand_summary.json").read_text())
    assert len(summary["successes"]) == 1
    assert len(summary["failures"]) == 1


def test_load_smi_and_csv(tmp_path: Path) -> None:
    smi = tmp_path / "ligands.smi"
    smi.write_text("CCO ethanol\nCC(=O)O acetic_acid\n", encoding="utf-8")
    csv_file = tmp_path / "ligands.csv"
    csv_file.write_text("name,smiles\nethanol,CCO\n", encoding="utf-8")
    assert [item.name for item in load_ligand_file(smi)] == ["ethanol", "acetic_acid"]
    assert load_ligand_file(csv_file)[0].smiles == "CCO"


def test_protein_fixture_to_receptor_pdbqt(tmp_path: Path) -> None:
    protein = tmp_path / "demo.pdb"
    protein.write_text(DEMO_PROTEIN_PDB, encoding="utf-8")
    report = prepare_protein(
        protein,
        tmp_path / "out",
        ProteinOptions(ph=7.4, box_center=(0.0, 0.0, 0.0), box_size=(22.0, 22.0, 22.0)),
        name="demo_protein",
    )
    pdbqt = Path(report["outputs"]["receptor_pdbqt"])
    assert pdbqt.exists()
    assert validate_pdbqt(pdbqt)["valid"]
    assert report["kept_residue_count"] == 6
    assert Path(report["outputs"]["report_markdown"]).exists()


def test_fasta_without_accession_is_clear_error(tmp_path: Path) -> None:
    fasta = tmp_path / "protein.fasta"
    fasta.write_text(">my protein\nMKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFP\n", encoding="utf-8")
    assert uniprot_from_fasta(fasta) is None
    with pytest.raises(PrepError, match="not a dockable 3D structure"):
        prepare_protein(fasta, tmp_path / "out", ProteinOptions())


def test_uniprot_accession_from_fasta(tmp_path: Path) -> None:
    fasta = tmp_path / "protein.fasta"
    fasta.write_text(">sp|P00533|EGFR_HUMAN Epidermal growth factor receptor\nMKT\n", encoding="utf-8")
    assert uniprot_from_fasta(fasta) == "P00533"


def test_validate_rejects_empty_pdbqt(tmp_path: Path) -> None:
    empty = tmp_path / "empty.pdbqt"
    empty.write_text("REMARK nothing here\n", encoding="utf-8")
    result = validate_pdbqt(empty)
    assert not result["valid"]
    assert result["errors"]


def test_pubchem_current_smiles_schema(monkeypatch: pytest.MonkeyPatch) -> None:
    def fake_get_json(url: str) -> dict:
        assert "SMILES,ConnectivitySMILES" in url
        return {
            "PropertyTable": {
                "Properties": [
                    {
                        "CID": 2519,
                        "SMILES": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                        "ConnectivitySMILES": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                        "Title": "Caffeine",
                    }
                ]
            }
        }

    monkeypatch.setattr(downloads, "_get_json", fake_get_json)
    name, smiles, metadata = downloads.pubchem_ligand("cid", "2519")
    assert name == "Caffeine_CID2519"
    assert smiles.startswith("CN1C")
    assert metadata["cid"] == 2519


def test_chembl_helper(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        downloads,
        "_get_json",
        lambda url: {
            "pref_name": "ASPIRIN",
            "molecule_structures": {"canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O"},
        },
    )
    name, smiles, _ = downloads.chembl_ligand("CHEMBL25")
    assert name == "ASPIRIN_CHEMBL25"
    assert smiles.startswith("CC(=O)")


def test_cli_demo(tmp_path: Path) -> None:
    output = tmp_path / "demo"
    assert main(["demo", "--output-dir", str(output)]) == 0
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["docking_ready"] is True
    assert len(manifest["ligands"]) == 2
    assert Path(manifest["protein"]["outputs"]["receptor_pdbqt"]).exists()


def test_cli_repeated_smiles_and_largest_fragment_placement() -> None:
    parser = build_parser()
    args = parser.parse_args(
        [
            "ligand",
            "--smiles",
            "ethanol=CCO",
            "--smiles",
            "acetic_acid=CC(=O)O",
            "--largest-fragment",
        ]
    )
    assert args.smiles == ["ethanol=CCO", "acetic_acid=CC(=O)O"]
    assert args.largest_fragment is True

    prepare_args = parser.parse_args(
        ["prepare", "--smiles", "ethanol=CCO", "--largest-fragment"]
    )
    assert prepare_args.smiles == ["ethanol=CCO"]
    assert prepare_args.largest_fragment is True
