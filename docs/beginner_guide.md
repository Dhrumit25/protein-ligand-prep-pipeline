# Beginner guide

**protein-ligand-prep-pipeline**

Prepare protein and ligand PDBQT files for molecular docking: clean structures, add hydrogens/protonate, optimise ligands, assign charges, validate outputs and record every preparation decision.

This guide assumes you have never used GitHub, Python, or a terminal.

## What is this project?

Before docking, two files must be prepared:

- **Ligand:** the small molecule/drug-like compound.
- **Protein/receptor:** the biological target.

Docking tools such as AutoDock Vina and GNINA usually need both in **PDBQT**
format. PDBQT contains 3D coordinates, partial charges, AutoDock atom types,
and—for ligands—rotatable-bond information.

This project prepares those files and writes reports explaining what changed.
It does **not** run docking.

## Step 1: Download the project

### Easiest: Download ZIP

1. Open the GitHub repository page.
2. Click the green **Code** button.
3. Click **Download ZIP**.
4. Extract/unzip the downloaded file.
5. Remember the extracted folder location.

You do not need Git for this route.

### Alternative: Git clone

If Git is installed:

```bash
git clone https://github.com/Dhrumit25/protein-ligand-prep-pipeline.git
cd protein-ligand-prep-pipeline
```

## Step 2: Install Python

Install Python **3.10, 3.11, or 3.12**.

### Windows

1. Download Python from python.org.
2. Run the installer.
3. Tick **“Add python.exe to PATH.”** This is important.
4. Finish installation.
5. Open PowerShell and check:

```powershell
py --version
python --version
```

At least one should print a Python version.

### macOS/Linux

Install Python 3.10–3.12, then check:

```bash
python3 --version
```

## Step 3: Open a terminal inside the project folder

The terminal must be inside the extracted `protein-ligand-prep-pipeline` folder.
Many beginner errors happen because commands are run in the wrong folder.

### Windows PowerShell

Open the extracted folder in File Explorer. Click the address bar, type
`powershell`, and press Enter.

### macOS Terminal

Open Terminal, type `cd `, drag the extracted folder into Terminal, and press
Enter.

### Check you are in the right folder

Windows PowerShell:

```powershell
dir
```

macOS/Linux:

```bash
ls
```

You should see files/folders such as `README.md`, `src`, `examples`, and
`pyproject.toml`.

## Step 4: Create a virtual environment

A virtual environment is a private Python folder for this project. It prevents
package versions from mixing with other projects.

### Windows PowerShell

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
```

If `py` does not work, try:

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
```

If PowerShell blocks activation, use Command Prompt instead:

```bat
py -m venv .venv
.venv\Scripts\activate.bat
```

### macOS/Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
```

After activation, your terminal usually shows `(.venv)` at the start of the
line.

## Step 5: Install the project

With the virtual environment activated:

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

This downloads RDKit, Meeko, PDBFixer/OpenMM, and other dependencies. It can
take several minutes.

You should not see a final red error. Warnings are usually okay.

## Step 6: Run the demo

```bash
docking-prep demo --output-dir results/demo
```

If `docking-prep` is not found:

```bash
python -m docking_prep demo --output-dir results/demo
```

You should see messages similar to:

```text
Demo complete. This uses aspirin/caffeine and a synthetic peptide fixture.
Protein PDBQT: results/demo/protein/demo_protein_receptor.pdbqt
Ligand PDBQT: results/demo/ligands/aspirin.pdbqt
Ligand PDBQT: results/demo/ligands/caffeine.pdbqt
Manifest: results/demo/manifest.json
```

Open these folders:

- `results/demo/ligands/` — aspirin/caffeine PDBQT, SDF, PDB, reports
- `results/demo/protein/` — receptor PDBQT and protein report
- `results/demo/manifest.json` — combined docking-ready summary

The demo protein is synthetic. It only proves the software works.

## Step 7: Prepare your own ligand

### From SMILES

SMILES is a text code for a molecule. Example:

```bash
docking-prep ligand --smiles "aspirin=CC(=O)Oc1ccccc1C(=O)O" --output-dir results/ligands
```

### From PubChem

```bash
docking-prep ligand --pubchem-cid 2519 --output-dir results/ligands
docking-prep ligand --pubchem-name caffeine --output-dir results/ligands
```

CID means PubChem Compound ID. Prefer CID when a name is ambiguous.

### From ChEMBL

```bash
docking-prep ligand --chembl-id CHEMBL25 --output-dir results/ligands
```

### From a batch file

```bash
docking-prep ligand --file examples/ligands.smi --output-dir results/ligands
docking-prep ligand --file examples/ligands.csv --output-dir results/ligands
```

Supported ligand files: `.smi`, `.csv`, `.sdf`, `.mol`, `.mol2`, `.pdb`.

Open `results/ligands/ligand_summary.csv` to see successes and failures.
Open each `*_report.json` to check charge, stereochemistry, optimisation, and
warnings.

## Step 8: Prepare your own protein

### From a PDB/mmCIF file

Put your structure file in the project folder or use its full path:

```bash
docking-prep protein --file my_protein.pdb --chains A --output-dir results/protein
```

`--chains A` means keep chain A. If you do not know the chains, omit it and
read the report.

### From RCSB PDB ID

```bash
docking-prep protein --pdb-id 1IEP --chains A --output-dir results/protein
```

### From UniProt/AlphaFold

```bash
docking-prep protein --uniprot P00533 --output-dir results/protein
```

### What about FASTA?

FASTA is a sequence, not a 3D structure. Docking needs 3D coordinates.

If your FASTA header contains a UniProt accession, this tool can fetch the
AlphaFold model:

```bash
docking-prep protein --fasta my_protein.fasta --output-dir results/protein
```

If there is no UniProt accession, find a PDB structure or AlphaFold model
first.

## Step 9: Prepare protein + ligands together

Edit `examples/prepare.yaml`, then run:

```bash
docking-prep prepare --config examples/prepare.yaml
```

Open `manifest.json` in the output folder. It lists receptor/ligand PDBQT
paths, docking box centre/size, reports, failures, and example Vina/GNINA
commands.

This project stops at preparation. Docking itself is a separate step.

## Step 10: Validate PDBQT files

```bash
docking-prep validate results/protein/demo_protein_receptor.pdbqt
```

Validation checks coordinates, charges, atom types, and torsion records. It
cannot prove the scientific preparation choices are correct.

## Common errors

### `python is not recognized`

Python is not installed or was not added to PATH. On Windows, reinstall Python
and tick **“Add python.exe to PATH,”** or use `py`.

### `docking-prep is not recognized` / `command not found`

Activate the virtual environment again, then try:

```bash
python -m docking_prep --help
```

### PowerShell activation is blocked

Use Command Prompt activation:

```bat
.venv\Scripts\activate.bat
```

### File not found

Check that the terminal is inside the project folder and that the input file
path is correct. Use `dir` on Windows or `ls` on macOS/Linux.

### Ligand preparation failed

Open `ligand_summary.csv`. Common causes are invalid SMILES, undefined or
impossible stereochemistry, disconnected salts, unsupported atoms, or a
force field that does not cover the molecule.

### Protein preparation removed something important

Open the protein `*_report.md`. It lists removed/retained residues. Use
options such as:

```bash
docking-prep protein --file my_protein.pdb --keep-waters --output-dir results/protein
docking-prep protein --file my_protein.pdb --retain-residue HEM --output-dir results/protein
docking-prep protein --file my_protein.pdb --keep-hetero --output-dir results/protein
```

Do not blindly keep everything. Inspect the binding site.

## Glossary

- **SMILES:** text representation of a molecule.
- **FASTA:** text representation of a protein/DNA sequence.
- **PDB/mmCIF:** 3D structure file formats.
- **PDBQT:** docking format with coordinates, charges, and atom types.
- **Protonation:** which atoms carry hydrogens/charges at a chosen pH.
- **Tautomer:** same formula, different hydrogen/bond arrangement.
- **Optimisation:** force-field geometry cleanup of a 3D molecule.
- **Virtual environment:** private Python package folder for one project.
- **Manifest:** summary file listing prepared outputs and docking box values.

## Scientific warnings

- Preparation choices can change docking results.
- Inspect protonation, tautomers, stereoisomers, waters, metals, cofactors,
  histidines, missing loops, and the binding site.
- Force-field optimisation is not quantum chemistry.
- AlphaFold models are predictions; check confidence and binding-site quality.
- Docking scores are hypotheses. Experimental validation is required.
