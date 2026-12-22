# Changelog

## Unreleased

- Documentation: clearer prep-only boundary, real output tree/manifest
  snippet, pip-vs-conda installation notes, exact PDBQT validation scope,
  Meeko/PDBFixer cofactor and metal caveats, troubleshooting and v0.2.0
  roadmap.

## v0.1.0 — First public release

Prepare protein and ligand PDBQT files for molecular docking: clean
structures, add hydrogens/protonate, optimise ligands, assign charges,
validate outputs and record every preparation decision.

### Features

- Ligand preparation from SMILES, batch `.smi`/`.csv`, `.sdf`/`.mol`/
  `.mol2`/ligand `.pdb`, PubChem CID/name/InChI and ChEMBL ID.
- Protonation enumeration at a chosen pH (Dimorphite-DL), optional tautomer
  enumeration, 3D conformer generation and MMFF94s/MMFF94/UFF optimisation
  (RDKit), PDBQT conversion with Meeko.
- Protein preparation from PDB/mmCIF, RCSB PDB ID or AlphaFold model
  (UniProt accession): chain selection, explicit water/cofactor handling,
  PDBFixer repair and hydrogen addition, receptor PDBQT, docking-box
  suggestion.
- Combined preparation with `manifest.json`/`manifest.yaml` for a future
  docking-runner, plus a PDBQT validation command.
- Offline demo, beginner guide and automated tests.

Try it:

```bash
docking-prep demo --output-dir results/demo
```

### Limitations

- Preparation only: this tool does not run AutoDock Vina or GNINA.
- Protonation/tautomer choices are model choices, not proof of the
  biologically dominant state. Inspect reports before docking.
- PDBFixer pH hydrogen assignment is not a full pKa calculation.
- Waters, cofactors, metals, histidines, missing loops and stereochemistry
  still require human inspection.
- A FASTA sequence alone is not dockable; a 3D structure is required.

### Licence

MIT. See [LICENSE](LICENSE).
