# Reproducibility scripts for Schur saturation and the Clifford ceiling

This repository contains the minimal Python verification package for the computational LDPC instance used in the paper:

**Schur saturation and the Clifford ceiling in qudit CSS codes**

The script verifies the qudit hypergraph-product CSS code

\[
[[58,16,3]]_5.
\]

It checks the CSS commutation relation, ranks, logical dimension, Schur saturation of \(\ker H_Z\), and distance certification by exhaustive search up to weight 3.

## Contents

```text
.
├── README.md
├── requirements.txt
├── verify_hgp_58_16_3_f5.py
├── data/
│   └── H_7_4_3_F5.txt
├── outputs/
│   └── hgp_58_16_3_report.txt
├── supplementary_note.md
├── CITATION.cff
└── LICENSE
```

## Requirements

Python 3.10 or newer is recommended.

Install the only required dependency with:

```bash
pip install -r requirements.txt
```

## Run

From the repository root:

```bash
python verify_hgp_58_16_3_f5.py
```

To regenerate the report file:

```bash
python verify_hgp_58_16_3_f5.py --output outputs/hgp_58_16_3_report.txt
```

## Expected verified claims

The script verifies over \(\mathbb{F}_5\):

1. \(H_XH_Z^T=0\).
2. \(\operatorname{rank}(H_X)=\operatorname{rank}(H_Z)=21\).
3. \(n=58\) and \(k=58-21-21=16\).
4. \(\dim \ker(H_Z)=37\).
5. \(\dim((\ker H_Z)*(\ker H_Z))=58\), hence
   \((\ker H_Z)*(\ker H_Z)=\mathbb{F}_5^{58}\).
6. Exhaustive search finds no logical operators of weight 1 or 2.
7. Exhaustive search finds logical representatives of weight 3 on both the X and Z sides.

Therefore the hypergraph-product CSS code has parameters \([[58,16,3]]_5\) and satisfies Schur saturation.

## Reproducibility note

The file `outputs/hgp_58_16_3_report.txt` is a saved output from a clean run of the script. A referee can either inspect that file or regenerate it using the command above.

## Suggested data availability statement

The Python script verifying the hypergraph-product instance \([[58,16,3]]_5\) is available in this repository and as supplementary material. It constructs the CSS matrices, verifies \(H_XH_Z^T=0\), computes the ranks and logical dimension, certifies Schur saturation, and exhaustively searches logical operators up to weight 3.
