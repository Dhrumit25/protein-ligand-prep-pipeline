# protein-ligand-prep-pipeline

[![Licence: MIT](https://img.shields.io/badge/Licence-MIT-yellow.svg)](LICENSE)
[![Python 3.10–3.12](https://img.shields.io/badge/Python-3.10%E2%80%933.12-blue.svg)](pyproject.toml)
[![CI](https://github.com/Dhrumit25/protein-ligand-prep-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/Dhrumit25/protein-ligand-prep-pipeline/actions/workflows/ci.yml)

**Protein–ligand preparation for molecular docking: convert SMILES to PDBQT and prepare receptor PDBQT files for AutoDock Vina and GNINA**

This beginner-friendly Python pipeline handles protein ligand preparation for molecular docking. It can convert SMILES to PDBQT, prepare a receptor PDBQT from a PDB/mmCIF structure, and create AutoDock Vina/GNINA input files with RDKit, Meeko and PDBFixer. Ligands can come from SMILES, SDF, PubChem or ChEMBL; proteins can come from a local structure, RCSB PDB or AlphaFold. It cleans structures, adds hydrogens/protonates, optimises ligands, assigns charges, validates outputs and records every preparation decision.

**New to GitHub, Python, or the terminal? Start here:**
[Beginner guide](docs/beginner_guide.md)

This repository is **preparation only**. It does not run AutoDock Vina or
GNINA. Keeping preparation separate makes each docking run reproducible and
auditable: protonation, tautomer, water, metal and cofactor decisions are
recorded in reports and a manifest before any CPU/GPU docking time is spent.
A docking runner can then read those prepared files without silently changing
the chemistry.

The installed command is still called `docking-prep` for simplicity; the
repository name is `protein-ligand-prep-pipeline`.

![Workflow diagram: ligand inputs (SMILES, SDF, batch files, PubChem, ChEMBL) and protein inputs (PDB/mmCIF, RCSB PDB ID, AlphaFold) are cleaned, protonated, optimised, charged and validated, producing ligand PDBQT, receptor PDBQT, reports and a manifest. A FASTA sequence alone is not dockable.](docs/assets/workflow.svg)

*How it works: protein and ligand inputs in, validated PDBQT files and a
preparation manifest out. Docking itself is a separate step.*

![Terminal output of the offline demo command, producing aspirin, caffeine and synthetic receptor PDBQT files plus a manifest.](docs/assets/demo-terminal.svg)

*The offline demo (`docking-prep demo --output-dir results/demo`) prepares
aspirin and caffeine plus a synthetic peptide fixture — no internet needed.*

![Table of demo outputs from the manifest: aspirin PDBQT with formal charge −1 at pH 7.4, caffeine PDBQT and synthetic receptor PDBQT, all valid.](docs/assets/demo-outputs.svg)

*What the demo actually produces, with values taken from its own preparation
reports. The demo receptor is a synthetic fixture, not a biological target.*

Current version: **v0.1.0** — first public release. See
[CHANGELOG.md](CHANGELOG.md).

## Who is this for? Common use cases

- Students learning molecular docking who need to **convert SMILES to PDBQT** without manually clicking through several tools.
- Researchers who want to **prepare a protein for AutoDock Vina** or GNINA from an RCSB PDB structure or AlphaFold model.
- Virtual-screening projects that need batch ligand preparation from SMILES, SDF, PubChem or ChEMBL.
- Anyone who wants an auditable preparation manifest instead of unexplained PDBQT files.

After preparation, dock the files with the companion
[vina-gnina-docking-pipeline](https://github.com/Dhrumit25/vina-gnina-docking-pipeline).
For a complete project example using host scRNA-seq and pathogen docking, see
[tb-scrna-docking-pipeline](https://github.com/Dhrumit25/tb-scrna-docking-pipeline).


## What it does

### Ligands

Input can be:

- SMILES text, for example aspirin or caffeine
- `.smi`, `.csv`, `.sdf`, `.mol`, `.mol2`, or ligand `.pdb` files
- PubChem CID, name, or InChI
- ChEMBL ID

For each ligand it:

1. Parses and sanitises the molecule with RDKit.
2. Reports fragments/salts instead of silently deleting them.
3. Enumerates protonation states at a chosen pH with Dimorphite-DL.
4. Optionally enumerates tautomers.
5. Generates 3D conformers and optimises geometry with MMFF94s/MMFF94/UFF.
6. Writes prepared `.sdf` and `.pdb` files.
7. Converts to PDBQT with Meeko, including AutoDock atom types/charges and
   rotatable-bond records.
8. Writes a JSON report and batch CSV/JSON summary.
9. Validates the generated PDBQT.

Batch mode isolates failures: one bad ligand does not stop the rest.

### Proteins

Input can be:

- Local PDB or mmCIF file
- RCSB PDB ID, for example `1IEP`
- UniProt accession for an AlphaFold DB model
- FASTA file containing a UniProt accession in its header, used to fetch the
  AlphaFold model

For each protein it:

1. Selects chains.
2. Chooses one alternate location per atom and reports removals.
3. Removes waters and non-cofactor hetero residues by default, while
   retaining common metals/cofactors and anything explicitly requested.
4. Reports every removed and retained residue.
5. Uses PDBFixer/OpenMM to add missing atoms and hydrogens at a chosen pH.
   Missing residues and nonstandard-residue replacement are opt-in.
6. Converts the receptor to PDBQT with Meeko.
7. Suggests a docking box from a removed co-crystallised ligand when present,
   otherwise from protein extent; user-supplied centre/size always wins.
8. Writes cleaned/prepared PDB, receptor PDBQT, Vina box text, Meeko JSON,
   and JSON/Markdown preparation reports.
9. Validates the generated PDBQT.

### Combined preparation

Prepare one protein plus ligands into one docking-ready folder:

```bash
docking-prep prepare --config examples/prepare.yaml
```

Outputs include `manifest.json` and `manifest.yaml` with receptor/ligand
paths, box centre/size, reports, failures, and example Vina/GNINA commands.
The example commands are documentation only; this tool does not run docking.

A combined/demo output folder looks like this (names vary with your inputs):

```text
results/demo/
├── manifest.json
├── manifest.yaml
├── ligands/
│   ├── aspirin.pdbqt
│   ├── aspirin.sdf
│   ├── aspirin_report.json
│   ├── caffeine.pdbqt
│   ├── ligand_summary.csv
│   └── ligand_summary.json
└── protein/
    ├── demo_protein_receptor.pdbqt
    ├── demo_protein_prepared.pdb
    ├── demo_protein_cleaned.pdb
    ├── demo_protein_vina_box.txt
    ├── demo_protein_receptor.json
    ├── demo_protein_report.json
    └── demo_protein_report.md
```

The manifest is a full preparation record, not just a file list. Abridged
from the real demo manifest:

```json
{
  "docking_ready": true,
  "ligand_failures": [],
  "protein": {
    "box_center": [0.0, 0.0, 0.0],
    "box_size": [22.0, 22.0, 22.0],
    "outputs": {
      "receptor_pdbqt": "results/demo/protein/demo_protein_receptor.pdbqt",
      "vina_box": "results/demo/protein/demo_protein_vina_box.txt",
      "report_markdown": "results/demo/protein/demo_protein_report.md"
    }
  },
  "ligands": [
    {
      "name": "aspirin",
      "formal_charge": -1,
      "prepared_smiles": "CC(=O)Oc1ccccc1C(=O)[O-]",
      "outputs": {"pdbqt": "results/demo/ligands/aspirin.pdbqt"}
    }
  ]
}
```

## Quick start

Python 3.10–3.12 is supported.

```bash
git clone https://github.com/Dhrumit25/protein-ligand-prep-pipeline.git
cd protein-ligand-prep-pipeline
python -m venv .venv
source .venv/bin/activate        # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

### Installation notes: pip vs conda

`pip install -e .` inside a Python 3.10–3.12 virtual environment is the
simplest route. RDKit, OpenMM/PDBFixer and Meeko ship
large binary dependencies, though, so on some Windows/macOS setups pip wheels
can clash or be unavailable for a new Python version. If pip installation
fails, use the supplied conda environment instead; it installs RDKit, Meeko,
Gemmi, SciPy, ProDy, OpenMM and PDBFixer from conda-forge, then installs this
project and Dimorphite-DL with pip:

```bash
conda env create -f environment.yml
conda activate protein-ligand-prep
```

Do not mix a conda environment and a separate `.venv` in the same terminal
session. Whichever route you choose, run the offline demo before real work.

Run the offline demo:

```bash
docking-prep demo --output-dir results/demo
```

The demo prepares aspirin and caffeine plus a synthetic poly-alanine peptide
fixture. It verifies installation and output generation. The peptide is not a
biological receptor and must not be used for scientific docking.

If `docking-prep` is not found, use:

```bash
python -m docking_prep demo --output-dir results/demo
```

## Examples

Prepare ligands from SMILES:

```bash
docking-prep ligand \
  --smiles "aspirin=CC(=O)Oc1ccccc1C(=O)O" \
  --smiles "caffeine=CN1C=NC2=C1C(=O)N(C(=O)N2C)C" \
  --output-dir results/ligands
```

`--smiles` is repeatable: use it once per ligand, as above. Salts/fragments
are preserved unless `--largest-fragment` is added to the same
`docking-prep ligand` (or `docking-prep prepare`) command.

Prepare a ligand batch:

```bash
docking-prep ligand --file examples/ligands.smi --output-dir results/ligands
docking-prep ligand --file examples/ligands.csv --output-dir results/ligands
```

Download and prepare from PubChem or ChEMBL:

```bash
docking-prep ligand --pubchem-cid 2519 --output-dir results/ligands
docking-prep ligand --pubchem-name caffeine --output-dir results/ligands
docking-prep ligand --chembl-id CHEMBL25 --output-dir results/ligands
```

Prepare a protein from a file or PDB ID:

```bash
docking-prep protein --file my_protein.pdb --chains A --output-dir results/protein
docking-prep protein --pdb-id 1IEP --chains A --output-dir results/protein
docking-prep protein --uniprot P00533 --output-dir results/protein
```

Validate PDBQT files:

```bash
docking-prep validate results/protein/*_receptor.pdbqt results/ligands/*.pdbqt
```

### What PDBQT validation does — and does not — check

`docking-prep validate` performs basic structural checks. It fails a file
when it is missing, has no `ATOM`/`HETATM` records, has unreadable or
non-finite coordinates, has a missing/unreadable/non-finite partial charge,
or has a malformed `TORSDOF` record. It reports atom count, total partial
charge and AutoDock atom-type counts. Unrecognised atom types and a
`TORSDOF`/`BRANCH` mismatch are warnings, not automatic failures, because
specialised setups can legitimately differ.

Validation does **not** prove correct protonation, tautomer, stereochemistry,
cofactor/metal retention, histidine state, binding-site choice or docking
box. Those scientific decisions must be checked in the preparation reports
and by inspecting the structure.

## Important scientific warnings

Automated preparation is a model choice, not proof that the chemistry is
correct.

- Protonation and tautomer enumeration can miss the biologically relevant
  state. Inspect prepared SMILES, formal charge, and warnings.
- Undefined stereocentres are reported. A prepared file does not prove which
  stereoisomer should be docked.
- Salts/fragments are preserved by default. Use `--largest-fragment` only
  when removing counterions is scientifically intended.
- Force-field optimisation is geometry cleanup, not quantum-chemical
  optimisation.
- Protein waters, metals, cofactors, histidine states, missing loops, and
  binding-site residues must be inspected before docking.
- PDBFixer hydrogen addition at a pH is not a full pKa calculation.
- Meeko receptor conversion plus PDBFixer can be finicky around
  non-standard cofactors, metals and protonation/charge conventions. Before
  docking, open the protein `*_report.md`/`*_report.json` and check
  `retained_hetero_residues`, `removed_residues`, warnings and total PDBQT
  charge. Override decisions explicitly with `--retain-residue NAME`,
  `--remove-residue NAME`, `--keep-waters` or `--keep-hetero` (repeat
  `--retain-residue`/`--remove-residue` as needed), then inspect the prepared
  PDB/PDBQT in a molecular viewer. Retaining a cofactor in the PDB does not
  guarantee Meeko assigns it chemically sensible atom types/charges.
- A FASTA sequence alone is not a dockable 3D structure. Use a PDB/mmCIF
  structure or an AlphaFold model.
- Docking hits require experimental validation.

## Troubleshooting

- **`docking-prep: command not found`:** activate the same virtual/conda
  environment used for installation, or run `python -m docking_prep --help`.
  If that also fails, reinstall from the repository root with
  `python -m pip install -e .`.
- **SSL, timeout or network errors from PubChem/ChEMBL/RCSB/AlphaFold:**
  check the internet connection, institutional proxy/firewall and identifier
  spelling, then retry. These are live database downloads; the offline demo
  needs no network. Prefer a PubChem CID over an ambiguous compound name.
- **Empty or invalid PDBQT:** run `docking-prep validate FILE.pdbqt`, then
  read the ligand `*_report.json` or protein `*_report.md`. Common causes are
  invalid SMILES, unsupported atoms/fragments, an empty structure file, or a
  cofactor/metal that Meeko could not type. Do not dock a file that failed
  validation just because a docking program opens it.
- **Meeko script not found (`mk_prepare_ligand.py` /
  `mk_prepare_receptor.py`):** Meeko was installed into a different
  environment from the active Python. Activate the project environment and
  reinstall with `python -m pip install -e .`, or recreate it from
  `environment.yml`.

## FAQ

### How do I convert SMILES to PDBQT?

Install the project, then run `docking-prep ligand --smiles "name=SMILES" --output-dir results/ligands`. The tool generates a 3D structure, optimises it, protonates it at the chosen pH and writes a Meeko PDBQT file plus a preparation report.

### How do I prepare a protein for AutoDock Vina or GNINA?

Run `docking-prep protein --pdb-id 1IEP --chains A --output-dir results/protein`, or use `--file` for a local PDB/mmCIF and `--uniprot` for an AlphaFold model. Check the report for retained waters, metals and cofactors before docking.

### Does this repository run docking?

No. This repository is preparation only. Use the companion [vina-gnina-docking-pipeline](https://github.com/Dhrumit25/vina-gnina-docking-pipeline) to run AutoDock Vina or GNINA, rank docking scores and summarise post-docking contacts.

### Can I prepare many ligands for virtual screening?

Yes. Use a `.smi` or `.csv` batch file, or download ligands from PubChem/ChEMBL. One failed ligand is reported without stopping the rest of the batch.

### Can I dock a FASTA sequence directly?

No. A FASTA sequence is not a 3D structure. Use an experimental PDB/mmCIF structure or an AlphaFold model first.


## Roadmap to v0.2.0

- Versioned `manifest.json` schema so downstream runners can validate inputs.
- Scientific benchmark/redocking validation on known protein–ligand
  complexes, with failures documented rather than hidden.
- More protonation/tautomer edge-case tests.
- More metals, cofactors and alternate-location (altloc) tests.
- Deeper integration with the companion
  [vina-gnina-docking-pipeline](https://github.com/Dhrumit25/vina-gnina-docking-pipeline),
  which already consumes this manifest; preparation and docking will remain
  separate tools.

## Repository layout

- `src/docking_prep/` — ligand, protein, download, validation, and CLI code
- `examples/` — ligand batch and combined-preparation examples
- `docs/beginner_guide.md` — step-by-step guide for new students
- `tests/` — automated tests
- `environment.yml` — conda environment definition
- `CITATION.cff` — citation metadata

## Licence

MIT. See [LICENSE](LICENSE).

Third-party tools and databases keep their own terms. Check RDKit, Meeko,
OpenMM/PDBFixer, Dimorphite-DL, PubChem, ChEMBL, RCSB PDB, and AlphaFold DB
terms for your use.
