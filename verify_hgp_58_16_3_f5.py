#!/usr/bin/env python3
"""
Reproducible verification for the qudit hypergraph-product CSS code [[58,16,3]]_5.

The script verifies over F_5:
  1. H_X H_Z^T = 0.
  2. rank(H_X) = rank(H_Z) = 21, hence k = 58 - 21 - 21 = 16.
  3. dim ker(H_Z) = 37.
  4. dim((ker H_Z) * (ker H_Z)) = 58, so Schur saturation holds.
  5. Exhaustive search up to weight 3 gives d_Q = 3.

Run:
    python verify_hgp_58_16_3_f5.py

Optional:
    python verify_hgp_58_16_3_f5.py --output outputs/hgp_58_16_3_report.txt
"""

from __future__ import annotations

import argparse
from itertools import combinations, product
from pathlib import Path
from typing import Iterable

import numpy as np

P = 5

BASE_H = np.array(
    [
        [1, 0, 0, 1, 1, 0, 1],
        [0, 1, 0, 1, 0, 1, 1],
        [0, 0, 1, 0, 1, 1, 1],
    ],
    dtype=int,
) % P


def mod_inv(a: int, p: int = P) -> int:
    """Multiplicative inverse of a nonzero element modulo p."""
    a %= p
    if a == 0:
        raise ZeroDivisionError("zero has no inverse modulo p")
    return pow(int(a), -1, p)


def rref_mod(matrix: np.ndarray, p: int = P) -> tuple[np.ndarray, list[int]]:
    """Reduced row echelon form over F_p, returning the matrix and pivot columns."""
    A = np.array(matrix, dtype=int) % p
    m, n = A.shape
    pivots: list[int] = []
    row = 0

    for col in range(n):
        pivot = None
        for i in range(row, m):
            if A[i, col] % p:
                pivot = i
                break
        if pivot is None:
            continue

        if pivot != row:
            A[[row, pivot]] = A[[pivot, row]]

        A[row] = (A[row] * mod_inv(int(A[row, col]), p)) % p

        for i in range(m):
            if i != row and A[i, col] % p:
                A[i] = (A[i] - A[i, col] * A[row]) % p

        pivots.append(col)
        row += 1
        if row == m:
            break

    return A, pivots


def rank_mod(matrix: np.ndarray, p: int = P) -> int:
    """Rank over F_p."""
    _, pivots = rref_mod(matrix, p)
    return len(pivots)


def nullspace_mod(matrix: np.ndarray, p: int = P) -> np.ndarray:
    """Basis for the right nullspace over F_p, returned as row vectors."""
    A = np.array(matrix, dtype=int) % p
    _, n = A.shape
    R, pivots = rref_mod(A, p)
    pivot_set = set(pivots)
    free_cols = [j for j in range(n) if j not in pivot_set]
    basis = []

    for free_col in free_cols:
        x = np.zeros(n, dtype=int)
        x[free_col] = 1
        for row, pivot_col in enumerate(pivots):
            x[pivot_col] = (-R[row, free_col]) % p
        basis.append(x % p)

    return np.array(basis, dtype=int) % p


def classical_min_distance_by_enumeration(H: np.ndarray, p: int = P) -> tuple[int, np.ndarray]:
    """Minimum distance of the classical code ker(H) by full enumeration."""
    K = nullspace_mod(H, p)
    min_wt = H.shape[1] + 1
    example = None

    for coeff in product(range(p), repeat=K.shape[0]):
        if all(c == 0 for c in coeff):
            continue
        v = sum(c * K[i] for i, c in enumerate(coeff)) % p
        wt = int(np.count_nonzero(v))
        if wt < min_wt:
            min_wt = wt
            example = v.copy()

    if example is None:
        raise RuntimeError("No nonzero codeword found in classical enumeration")
    return min_wt, example


def schur_square_rank(D_basis: np.ndarray, p: int = P) -> int:
    """Rank of the span of pairwise Schur products of basis vectors for D."""
    rows = []
    r = D_basis.shape[0]
    for i in range(r):
        for j in range(i, r):
            rows.append((D_basis[i] * D_basis[j]) % p)
    return rank_mod(np.array(rows, dtype=int), p)


def rank_one_column_test(D_basis: np.ndarray, p: int = P) -> int:
    """
    Equivalent Schur-saturation criterion.

    D*D = F_p^n iff the n symmetric rank-one tensors g_i g_i^T are
    linearly independent in Sym_r(F_p), where g_i is column i of a
    generator matrix for D.
    """
    rows = []
    r, _ = D_basis.shape
    for a in range(r):
        for b in range(a, r):
            rows.append((D_basis[a] * D_basis[b]) % p)
    M = np.array(rows, dtype=int) % p
    return rank_mod(M, p)


def search_logicals_up_to_weight(
    HX: np.ndarray, HZ: np.ndarray, max_w: int = 3, p: int = P
) -> tuple[tuple[dict[int, int], np.ndarray], tuple[dict[int, int], np.ndarray]]:
    """
    Exhaustive search for logical operators up to weight max_w.

    X logicals are ker(HZ) minus row(HX).
    Z logicals are ker(HX) minus row(HZ).
    """
    ker_HX = nullspace_mod(HX, p)  # row(HX)^perp
    ker_HZ = nullspace_mod(HZ, p)  # row(HZ)^perp

    def search(side: str) -> tuple[dict[int, int], np.ndarray]:
        if side == "X":
            check = HZ
            orthogonal_to_stabilizer = ker_HX
        elif side == "Z":
            check = HX
            orthogonal_to_stabilizer = ker_HZ
        else:
            raise ValueError("side must be 'X' or 'Z'")

        counts = {w: 0 for w in range(1, max_w + 1)}
        first_example = None
        n = check.shape[1]

        for w in range(1, max_w + 1):
            for support in combinations(range(n), w):
                check_support = check[:, support]
                orth_support = orthogonal_to_stabilizer[:, support]
                for coeff in product(range(1, p), repeat=w):
                    a = np.array(coeff, dtype=int) % p
                    if np.all((check_support @ a) % p == 0):
                        # Not in stabilizer row space iff it pairs nontrivially
                        # with some vector in the orthogonal complement.
                        if np.any((orth_support @ a) % p != 0):
                            counts[w] += 1
                            if first_example is None:
                                v = np.zeros(n, dtype=int)
                                v[list(support)] = a
                                first_example = v

        if first_example is None:
            first_example = np.zeros(n, dtype=int)
        return counts, first_example

    return search("X"), search("Z")


def support_and_values(v: np.ndarray, p: int = P) -> tuple[list[int], list[int]]:
    """Return support and nonzero values as plain Python integers."""
    supp = [int(i) for i in np.nonzero(v % p)[0]]
    vals = [int(v[i] % p) for i in supp]
    return supp, vals


def format_matrix(M: np.ndarray) -> str:
    """Compact matrix formatting for reports."""
    return "\n".join("[" + " ".join(str(int(x)) for x in row) + "]" for row in M)


def build_hgp_matrices(H: np.ndarray, p: int = P) -> tuple[np.ndarray, np.ndarray]:
    """Construct hypergraph-product CSS matrices from the base matrix H."""
    n0 = H.shape[1]
    r0 = H.shape[0]
    I_n = np.eye(n0, dtype=int)
    I_r = np.eye(r0, dtype=int)

    HX = np.hstack([np.kron(H, I_n), np.kron(I_r, H.T)]) % p
    HZ = np.hstack([np.kron(I_n, H), (-np.kron(H.T, I_r)) % p]) % p
    return HX, HZ


def make_report(lines: Iterable[str]) -> str:
    return "\n".join(lines) + "\n"


def verify() -> str:
    H = BASE_H
    HX, HZ = build_hgp_matrices(H, P)

    n = HX.shape[1]
    rank_HX = rank_mod(HX, P)
    rank_HZ = rank_mod(HZ, P)
    k = n - rank_HX - rank_HZ
    D = nullspace_mod(HZ, P)

    d_classical, ex_classical = classical_min_distance_by_enumeration(H, P)
    css_comm_nonzero = int(np.count_nonzero((HX @ HZ.T) % P))
    schur_rank = schur_square_rank(D, P)
    rank_one_rank = rank_one_column_test(D, P)
    (counts_X, ex_X), (counts_Z, ex_Z) = search_logicals_up_to_weight(HX, HZ, 3, P)

    conclusion_distance = (
        counts_X[1] == counts_X[2] == counts_Z[1] == counts_Z[2] == 0
        and counts_X[3] > 0
        and counts_Z[3] > 0
    )
    conclusion_schur = schur_rank == n and rank_one_rank == n

    lines = [
        "Reproducible verification for the qudit HGP code [[58,16,3]]_5",
        "Base field: F_5",
        "",
        "Base parity-check matrix H:",
        format_matrix(H),
        "",
        f"classical rank(H) = {rank_mod(H, P)}",
        f"classical ker(H) dimension = {nullspace_mod(H, P).shape[0]}",
        f"classical minimum distance = {d_classical}",
        f"classical first min-distance example support, values = {support_and_values(ex_classical)}",
        "",
        f"HX shape = {HX.shape}",
        f"HZ shape = {HZ.shape}",
        f"nonzero entries in HX HZ^T mod 5 = {css_comm_nonzero}",
        f"rank(HX) = {rank_HX}",
        f"rank(HZ) = {rank_HZ}",
        f"n = {n}",
        f"k = n - rank(HX) - rank(HZ) = {k}",
        f"dim ker(HZ) = {D.shape[0]}",
        "",
        f"dim((ker HZ)*(ker HZ)) by pairwise Schur products = {schur_rank}",
        f"rank-one symmetric column criterion rank = {rank_one_rank}",
        "",
        "Exhaustive search of logical operators up to weight 3:",
        f"X-side counts by weight = {counts_X}",
        f"Z-side counts by weight = {counts_Z}",
        f"first X-side weight-3 example support, values = {support_and_values(ex_X)}",
        f"first Z-side weight-3 example support, values = {support_and_values(ex_Z)}",
        "",
        "Conclusion: d_Q = 3." if conclusion_distance else "Conclusion: d_Q was not certified as 3 by this search.",
        "Conclusion: (ker HZ)*(ker HZ) = F_5^58." if conclusion_schur else "Conclusion: Schur saturation was not certified.",
    ]
    return make_report(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Verify the qudit HGP code [[58,16,3]]_5 and Schur saturation over F_5."
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional path where the verification report will be written.",
    )
    args = parser.parse_args()

    report = verify()
    print(report, end="")

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
