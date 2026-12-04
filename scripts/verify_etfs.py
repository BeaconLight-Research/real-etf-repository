#!/usr/bin/env python3
"""
Standalone zero-float verifier for Real ETF certificates.

Runs cleanly under `python3 -I -S` (stdlib only, no site-packages, no floats
for any mathematical certificate check).

Usage:
    python3 -I -S scripts/verify_etfs.py
    python3 -I -S scripts/verify_etfs.py --mutate
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
CERTS_DIR = ROOT / "certificates"
ETFS_DIR = ROOT / "etfs"


def _exact_rank_int(W: list[list[int]], d: int, N: int) -> int:
    """Exact rank over Q using Fraction Gaussian elimination (only called if W W^T != c*I)."""
    mat = [[Fraction(x) for x in row] for row in W]
    rank = 0
    col = 0
    for r in range(d):
        while col < N and mat[r][col] == 0:
            swap = next((i for i in range(r + 1, d) if mat[i][col] != 0), None)
            if swap is not None:
                mat[r], mat[swap] = mat[swap], mat[r]
                break
            col += 1
        if col >= N:
            break
        piv = mat[r][col]
        for j in range(col, N):
            mat[r][j] /= piv
        for i in range(r + 1, d):
            factor = mat[i][col]
            if factor != 0:
                for j in range(col, N):
                    mat[i][j] -= factor * mat[r][j]
        rank += 1
        col += 1
    return rank


def verify_certificate(cert: dict[str, Any], name: str) -> None:
    d = cert["d"]
    N = cert["N"]
    if not (isinstance(d, int) and isinstance(N, int) and 1 <= d < N):
        raise AssertionError(f"{name}: invalid dimensions d={d}, N={N}")

    welch = Fraction(N - d, d * (N - 1))
    mu_sq = Fraction(cert["mu_sq_num"], cert["mu_sq_den"])
    if mu_sq != welch:
        raise AssertionError(f"{name}: mu^2 {mu_sq} != Welch bound {welch}")

    D_frac = Fraction(cert["D_num"], cert["D_den"])
    if D_frac != 1 - welch:
        raise AssertionError(f"{name}: D {D_frac} != 1 - Welch {1 - welch}")

    ctype = cert["cert_type"]
    if ctype == "integer_frame":
        W = cert["W"]
        diag_sq = cert["diag_norm_sq"]
        if len(W) != d or any(len(row) != N for row in W):
            raise AssertionError(f"{name}: W shape mismatch")
        if not isinstance(diag_sq, int) or diag_sq <= 0:
            raise AssertionError(f"{name}: invalid diag_norm_sq={diag_sq}")

        for j in range(N):
            col_sq = sum(W[r][j] * W[r][j] for r in range(d))
            if col_sq != diag_sq:
                raise AssertionError(f"{name}: col {j} norm^2={col_sq} != {diag_sq}")

        mu_num, mu_den = cert["mu_sq_num"], cert["mu_sq_den"]
        target_rhs = diag_sq * diag_sq * mu_num
        for i in range(N):
            for j in range(i + 1, N):
                ip = sum(W[r][i] * W[r][j] for r in range(d))
                if ip * ip * mu_den != target_rhs:
                    raise AssertionError(
                        f"{name}: pair ({i},{j}) ip^2={ip*ip} fails exact Welch ratio"
                    )

        # Verify rank == d (fast path: W W^T == c * I_d)
        c0 = sum(W[0][c] * W[0][c] for c in range(N))
        tight = c0 > 0
        if tight:
            for r1 in range(d):
                for r2 in range(r1, d):
                    dot = sum(W[r1][c] * W[r2][c] for c in range(N))
                    if dot != (c0 if r1 == r2 else 0):
                        tight = False
                        break
                if not tight:
                    break
        if not tight:
            rk = _exact_rank_int(W, d, N)
            if rk != d:
                raise AssertionError(f"{name}: rank {rk} != {d}")

    elif ctype == "seidel_srg":
        M = cert["M"]
        a = cert["a"]
        b = cert["b"]
        tk = cert["theta_ker"]
        if len(M) != N or any(len(row) != N for row in M):
            raise AssertionError(f"{name}: M shape mismatch")

        for i in range(N):
            if M[i][i] != 0:
                raise AssertionError(f"{name}: M[{i}][{i}]={M[i][i]} != 0")
            for j in range(i + 1, N):
                v = M[i][j]
                if v not in (-1, 1) or M[j][i] != v:
                    raise AssertionError(f"{name}: invalid off-diag M[{i}][{j}]={v}")

        # Exact integer minimal polynomial M^2 == a*M + b*I
        for i in range(N):
            for j in range(i, N):
                dot = sum(M[i][t] * M[t][j] for t in range(N))
                target = a * M[i][j] + (b if i == j else 0)
                if dot != target:
                    raise AssertionError(
                        f"{name}: M^2[{i}][{j}]={dot} != {target} (a={a}, b={b})"
                    )

        if tk is None:
            if a != 0 or b != N - 1 or 2 * d != N:
                raise AssertionError(f"{name}: invalid conference params a={a}, b={b}, d={d}, N={N}")
        else:
            if tk * tk - a * tk - b != 0:
                raise AssertionError(f"{name}: theta_ker={tk} is not a root of t^2 - {a}t - {b}")
            if tk * tk * (N - d) != d * (N - 1):
                raise AssertionError(f"{name}: theta_ker^2={tk*tk} != d(N-1)/(N-d)")
            theta_im = a - tk
            if d * theta_im + (N - d) * tk != 0:
                raise AssertionError(f"{name}: trace != 0")
            if theta_im * tk >= 0:
                raise AssertionError(f"{name}: eigenvalues do not have opposite signs")
    else:
        raise AssertionError(f"{name}: unknown cert_type {ctype}")


def verify_txt_shape(txt_path: Path, d: int, N: int, name: str) -> None:
    if not txt_path.exists():
        raise AssertionError(f"{name}: missing {txt_path}")
    lines = [ln for ln in txt_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) != d:
        raise AssertionError(f"{name}: {txt_path.name} has {len(lines)} rows != {d}")
    for r, ln in enumerate(lines):
        parts = ln.split()
        if len(parts) != N:
            raise AssertionError(f"{name}: row {r} has {len(parts)} cols != {N}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Zero-float Real ETF certificate verifier")
    parser.add_argument(
        "--mutate",
        action="store_true",
        help="Run negative-control mutation test and exit 1 loudly when corruption is detected",
    )
    args = parser.parse_args()

    cert_files = sorted(CERTS_DIR.glob("*.json"))
    if not cert_files:
        print("ERROR: No certificate files found.", file=sys.stderr)
        return 1

    first_cert = None
    for cf in cert_files:
        cert = json.loads(cf.read_text(encoding="utf-8"))
        if first_cert is None:
            first_cert = (cf.stem, cert)
        verify_certificate(cert, cf.stem)
        verify_txt_shape(ETFS_DIR / f"{cf.stem}.txt", cert["d"], cert["N"], cf.stem)

    print(f"PASS: Verified {len(cert_files)} Real ETFs in zero-float exact integer/rational arithmetic.")

    if args.mutate and first_cert is not None:
        stem, orig = first_cert
        bad = copy.deepcopy(orig)
        if bad["cert_type"] == "integer_frame":
            bad["W"][0][0] += 1
        else:
            bad["M"][0][1] = -bad["M"][0][1]
        try:
            verify_certificate(bad, f"{stem}__MUTATED")
        except AssertionError as exc:
            print(f"MUTATION CAUGHT AS EXPECTED: {exc}", file=sys.stderr)
            return 1
        print("ERROR: Mutation was NOT caught!", file=sys.stderr)
        return 2

    return 0


if __name__ == "__main__":
    sys.exit(main())
