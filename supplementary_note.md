# Supplementary computational verification

This supplementary package supports the computational claim that the hypergraph-product CSS code constructed from the base classical parity-check matrix

```text
1 0 0 1 1 0 1
0 1 0 1 0 1 1
0 0 1 0 1 1 1
```

over \(\mathbb{F}_5\) has parameters \([[58,16,3]]_5\) and satisfies the Schur-saturation condition

\[
(\ker H_Z)*(\ker H_Z)=\mathbb{F}_5^{58}.
\]

The script `verify_hgp_58_16_3_f5.py` performs all computations over \(\mathbb{F}_5\), constructs the hypergraph-product CSS matrices \(H_X\) and \(H_Z\), verifies CSS commutation, computes the matrix ranks, checks Schur saturation by pairwise Schur products and by the rank-one symmetric column criterion, and exhaustively searches logical operators up to weight 3.

The saved output is provided in `outputs/hgp_58_16_3_report.txt`.
