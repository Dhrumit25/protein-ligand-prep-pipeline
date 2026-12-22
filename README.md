# protein-ligand-prep-pipeline

**Prepare protein and ligand PDBQT files for molecular docking**

Prepare protein and ligand PDBQT files for molecular docking: clean structures, add hydrogens/protonate, optimise ligands, assign charges, validate outputs and record every preparation decision.

**New to GitHub, Python, or the terminal? Start here:**
[Beginner guide](docs/beginner_guide.md)

This repository is **preparation only**. It does not run AutoDock Vina or
GNINA. It produces docking-ready PDBQT files plus a manifest that a future
docking-runner can read.

The installed command is still called `docking-prep` for simplicity; the
repository name is `protein-ligand-prep-pipeline`.

![Workflow diagram: ligand inputs (SMILES, SDF, batch files, PubChem, ChEMBL) and protein inputs (PDB/mmCIF, RCSB PDB ID, AlphaFold) are cleaned, protonated, optimised, charged and validated, producing ligand PDBQT, receptor PDBQT, reports and a manifest. A FASTA sequence alone is not dockable.](docs/assets/workflow.svg)

*How it works: protein and ligand inputs in, validated PDBQT files and a
preparation manifest out. Docking itself is a separate step.*

![Terminal showing the offline demo command completing and producing aspirin, caffeine and receptor PDBQT files plus a manifest, followed by PDBQT validation reporting all three files valid.](docs/assets/demo-terminal.svg)

*The offline demo (`docking-prep demo --output-dir results/demo`) prepares
aspirin and caffeine plus a synthetic peptide fixture — no internet needed.*

![Demo output summary from the verified demo reports: aspirin PDBQT with formal charge −1 at pH 7.4, caffeine PDBQT, synthetic receptor PDBQT, all valid, and a manifest reporting docking_ready true.](docs/assets/demo-outputs.svg)

*What the demo actually produces, with values taken from its own preparation
reports. The demo receptor is a synthetic fixture, not a biological target.*

Current version: **v0.1.0** — first public release. See
[CHANGELOG.md](CHANGELOG.md).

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
- A FASTA sequence alone is not a dockable 3D structure. Use a PDB/mmCIF
  structure or an AlphaFold model.
- Docking hits require experimental validation.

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
