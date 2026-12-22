"""Offline demo inputs.

The protein is a synthetic poly-alanine peptide generated for software testing.
It is not a biological receptor and must not be used for scientific docking.
"""

DEMO_PROTEIN_PDB = """REMARK Synthetic poly-alanine demo fixture for protein-ligand-prep-pipeline
ATOM      1  N   ALA A   1       9.225   0.043   0.842  1.00 20.00           N
ATOM      2  CA  ALA A   1       8.187   0.939   0.345  1.00 20.00           C
ATOM      3  C   ALA A   1       7.086   0.091  -0.257  1.00 20.00           C
ATOM      4  O   ALA A   1       6.981  -0.168  -1.453  1.00 20.00           O
ATOM      5  CB  ALA A   1       8.812   1.819  -0.711  1.00 20.00           C
ATOM      6  N   ALA A   2       6.216  -0.370   0.713  1.00 20.00           N
ATOM      7  CA  ALA A   2       5.052  -1.163   0.392  1.00 20.00           C
ATOM      8  C   ALA A   2       3.968  -0.312  -0.260  1.00 20.00           C
ATOM      9  O   ALA A   2       3.975   0.919  -0.285  1.00 20.00           O
ATOM     10  CB  ALA A   2       5.395  -2.405  -0.399  1.00 20.00           C
ATOM     11  N   ALA A   3       2.921  -1.062  -0.757  1.00 20.00           N
ATOM     12  CA  ALA A   3       1.773  -0.382  -1.302  1.00 20.00           C
ATOM     13  C   ALA A   3       0.864   0.090  -0.176  1.00 20.00           C
ATOM     14  O   ALA A   3       0.888  -0.350   0.971  1.00 20.00           O
ATOM     15  CB  ALA A   3       0.992  -1.324  -2.189  1.00 20.00           C
ATOM     16  N   ALA A   4      -0.046   1.028  -0.616  1.00 20.00           N
ATOM     17  CA  ALA A   4      -0.991   1.612   0.311  1.00 20.00           C
ATOM     18  C   ALA A   4      -2.123   0.659   0.676  1.00 20.00           C
ATOM     19  O   ALA A   4      -2.701   0.721   1.761  1.00 20.00           O
ATOM     20  CB  ALA A   4      -1.615   2.828  -0.340  1.00 20.00           C
ATOM     21  N   ALA A   5      -2.533  -0.166  -0.352  1.00 20.00           N
ATOM     22  CA  ALA A   5      -3.675  -1.042  -0.223  1.00 20.00           C
ATOM     23  C   ALA A   5      -4.977  -0.249  -0.261  1.00 20.00           C
ATOM     24  O   ALA A   5      -5.067   0.914  -0.651  1.00 20.00           O
ATOM     25  CB  ALA A   5      -3.566  -1.967   0.968  1.00 20.00           C
ATOM     26  N   ALA A   6      -6.081  -0.995   0.098  1.00 20.00           N
ATOM     27  CA  ALA A   6      -7.387  -0.377   0.079  1.00 20.00           C
ATOM     28  C   ALA A   6      -7.683   0.515   1.270  1.00 20.00           C
ATOM     29  O   ALA A   6      -8.671   1.237   1.347  1.00  20.00           O
ATOM     30  CB  ALA A   6      -8.439  -1.464   0.055  1.00 20.00           C
ATOM     31  OXT ALA A   6      -6.782   0.382   2.272  1.00 20.00           O
TER
END
"""

DEMO_LIGANDS = [
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("caffeine", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"),
]
