#!/usr/bin/env python3
"""
Generate Naimark complements (N - d, N) for all Real ETFs (d, N) in the repository.

Given a Real ETF F in R^{d x N} with unit-norm columns and F F^T = (N/d) I_d:
  - Unnormalized Naimark Gram:  G_unnorm = (N/d) I_N - F^T F  (diag = N/d - 1, rank = N - d)
  - Unit-normalized Naimark Gram: G_unit = (d/(N-d)) * ((N/d) I_N - F^T F) = (N/(N-d)) (I_N - (d/N) F^T F)

Classification of the 69 base ETFs in certificates/:
  - 9 Steiner ETFs: Naimark complements were not in the repository; all 9 have exact
    rational Welch bound mu_tilde = 1 / k_tilde and exact {0, +-1} Seidel matrix
    M = -(W^T W - r I_N) satisfying M^2 = a M + b I_N. Four of these yield brand-new
    (d, N) pairs: (78, 144), (210, 400), (300, 576), (341, 496).
  - 6 LJCR Z_2^m ETFs: already paired as exact Naimark complements in certificates/.
  - 16 Symplectic / Orthogonal Polar / Triangular T(6) SRG ETFs: already paired as
    exact Naimark complements (same Seidel matrix M, opposite theta_ker) in certificates/.
  - 38 Conference SRG ETFs (32 Paley + 6 OA): self-dual dimension N = 2d (complement
    Seidel matrix is -M).

Idempotent: safe to re-run; skips existing *_naimark.json files when scanning base ETFs.
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from sympy import Rational

ROOT = Path(__file__).resolve().parent.parent
CERTS_DIR = ROOT / "certificates"
ETFS_DIR = ROOT / "etfs"
BEATS_DIR = ROOT / "beats"
SOURCES = ROOT / "sources"
NAIMARK_DIR = ROOT / "naimark_complements"
GRASSTAB = SOURCES / "grassTab_live.html"


def seidel_cert_to_phi(cert: dict[str, Any]) -> np.ndarray:
    """Compute normalized d x N floating-point frame Phi from verified Seidel certificate."""
    M = np.array(cert["M"], dtype=np.float64)
    N = cert["N"]
    d = cert["d"]
    if cert["theta_ker"] is None:
        G = np.eye(N) + M / math.sqrt(N - 1)
    else:
        tk = float(cert["theta_ker"])
        G = np.eye(N) - M / tk
    evals, evecs = np.linalg.eigh(G)
    idx = np.argsort(evals)[::-1][:d]
    top_vals = evals[idx]
    assert np.allclose(top_vals, N / d, atol=1e-9), f"Bad eigenvalues {top_vals[:5]}"
    Phi = (evecs[:, idx] * np.sqrt(top_vals)).T
    norms = np.linalg.norm(Phi, axis=0, keepdims=True)
    Phi = Phi / norms
    return Phi


def write_txt(path: Path, Phi: np.ndarray) -> None:
    lines = [" ".join(f"{val:.17g}" for val in row) for row in Phi]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_grasstab(path: Path) -> dict[tuple[int, int], tuple[str, Rational, str]]:
    sloane: dict[tuple[int, int], tuple[str, Rational, str]] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.match(r"^\s*(\d+)\s+1\s+(\d+)\s+([0-9.]+)\s*(.*)$", line)
        if m:
            d, N = int(m.group(1)), int(m.group(2))
            D_str = m.group(3)
            sloane[(d, N)] = (D_str, Rational(D_str), m.group(4).strip())
    return sloane


def build_steiner_naimark_cert(src_cert: dict[str, Any], stem: str) -> tuple[dict[str, Any], np.ndarray]:
    """Construct exact seidel_srg certificate and frame Phi_tilde for a Steiner ETF's Naimark complement."""
    d = src_cert["d"]
    N = src_cert["N"]
    r = src_cert["diag_norm_sq"]
    cd = N - d
    W = np.array(src_cert["W"], dtype=np.int64)
    assert W.shape == (d, N)

    # Exact integer Gram of W: G_W = W^T W; off-diagonal entries are +-1 for Steiner ETFs
    G_W = W.T @ W
    assert np.all(np.diag(G_W) == r)
    M_np = -G_W
    np.fill_diagonal(M_np, 0)

    # Verify all off-diagonal entries are in {-1, +1}
    off_mask = ~np.eye(N, dtype=bool)
    assert np.all(np.isin(M_np[off_mask], (-1, 1))), f"{stem}: off-diagonal entries not +-1"

    # Compute exact minimal polynomial M^2 = a*M + b*I
    M2 = M_np @ M_np
    b = int(M2[0, 0])
    a = int(M2[0, 1]) * int(M_np[0, 1])
    assert b == N - 1, f"{stem}: b={b} != N-1={N-1}"
    assert np.array_equal(M2, a * M_np + b * np.eye(N, dtype=np.int64)), f"{stem}: M^2 != aM + bI"

    # Exact theta_ker for dimension cd = N - d
    tk_sq, rem = divmod(cd * (N - 1), d)
    assert rem == 0, f"{stem}: cd*(N-1)/d not integer"
    k_tilde = math.isqrt(tk_sq)
    assert k_tilde * k_tilde == tk_sq, f"{stem}: non-square theta_ker^2={tk_sq}"

    if k_tilde * k_tilde - a * k_tilde - b == 0:
        tk = k_tilde
    else:
        tk = -k_tilde
    assert tk * tk - a * tk - b == 0
    theta_im = a - tk
    assert cd * theta_im + d * tk == 0
    assert theta_im * tk < 0

    welch_num = N - cd
    welch_den = cd * (N - 1)
    g = math.gcd(welch_num, welch_den)
    mu_sq_num = welch_num // g
    mu_sq_den = welch_den // g

    cert_tilde: dict[str, Any] = {
        "cert_type": "seidel_srg",
        "d": cd,
        "N": N,
        "naimark_source": stem,
        "a": a,
        "b": b,
        "theta_ker": tk,
        "mu_sq_num": mu_sq_num,
        "mu_sq_den": mu_sq_den,
        "D_num": mu_sq_den - mu_sq_num,
        "D_den": mu_sq_den,
        "M": M_np.tolist(),
    }

    Phi_tilde = seidel_cert_to_phi(cert_tilde)

    # Cross-check against original frame F = sqrt(d / (N*r)) * sqrt(N/d) * W = W / sqrt(r)
    Phi_orig = W.astype(np.float64) / math.sqrt(r)
    G_unnorm = (N / d) * np.eye(N) - Phi_orig.T @ Phi_orig
    G_unit_expected = (d / cd) * G_unnorm
    G_unit_actual = Phi_tilde.T @ Phi_tilde
    assert np.allclose(G_unit_actual, G_unit_expected, atol=1e-11), f"{stem}: Gram mismatch"
    assert np.allclose(Phi_orig @ Phi_tilde.T, 0.0, atol=1e-11), f"{stem}: not orthogonal to ker(F)"
    assert np.allclose(Phi_tilde @ Phi_tilde.T, (N / cd) * np.eye(cd), atol=1e-11), f"{stem}: not tight"

    return cert_tilde, Phi_tilde


def main() -> None:
    NAIMARK_DIR.mkdir(parents=True, exist_ok=True)

    # Load base (non-naimark) certificates
    base_files = sorted(p for p in CERTS_DIR.glob("*.json") if not p.stem.endswith("_naimark"))
    base_certs = [(p.stem, json.loads(p.read_text(encoding="utf-8"))) for p in base_files]
    base_dN = {(c["d"], c["N"]) for _, c in base_certs}

    # Map (d, N, cert_type) to stems for pairing lookup
    by_dN: dict[tuple[int, int], list[str]] = {}
    for stem, c in base_certs:
        by_dN.setdefault((c["d"], c["N"]), []).append(stem)

    new_certs: list[tuple[str, dict[str, Any], np.ndarray]] = []
    index_entries: list[dict[str, Any]] = []

    for stem, c in base_certs:
        d, N = c["d"], c["N"]
        cd = N - d
        if cd < 2:
            continue

        mu_tilde_sq = Fraction(d, cd * (N - 1))
        unnorm_diag = Fraction(N, d) - 1

        if c["cert_type"] == "integer_frame" and "steiner" in stem:
            tag = stem.split("_", 1)[1] + "_naimark"
            comp_stem = f"{cd}x{N}_{tag}"
            cert_tilde, Phi_tilde = build_steiner_naimark_cert(c, stem)

            (CERTS_DIR / f"{comp_stem}.json").write_text(
                json.dumps(cert_tilde, separators=(",", ":")) + "\n",
                encoding="utf-8",
            )
            write_txt(ETFS_DIR / f"{comp_stem}.txt", Phi_tilde)
            new_certs.append((comp_stem, cert_tilde, Phi_tilde))

            is_new_dN = (cd, N) not in base_dN
            index_entries.append({
                "source_stem": stem,
                "d": d,
                "N": N,
                "complement_d": cd,
                "complement_stem": comp_stem,
                "status": "new_dN_pair" if is_new_dN else "new_construction_existing_dN",
                "unnormalized_norm_sq": str(unnorm_diag),
                "complement_mu_sq": str(mu_tilde_sq),
            })
        elif d == cd:
            index_entries.append({
                "source_stem": stem,
                "d": d,
                "N": N,
                "complement_d": cd,
                "complement_stem": stem,
                "status": "self_dual_dimension_conference",
                "note": "N = 2d; Naimark complement Seidel matrix is -M",
                "unnormalized_norm_sq": str(unnorm_diag),
                "complement_mu_sq": str(mu_tilde_sq),
            })
        else:
            # Already paired in certificates/ (LJCR Z2 or Symplectic/Orthogonal/T6 SRG)
            candidates = by_dN.get((cd, N), [])
            index_entries.append({
                "source_stem": stem,
                "d": d,
                "N": N,
                "complement_d": cd,
                "complement_stems_in_repo": candidates,
                "status": "already_in_repo_paired",
                "unnormalized_norm_sq": str(unnorm_diag),
                "complement_mu_sq": str(mu_tilde_sq),
            })

    (NAIMARK_DIR / "index.json").write_text(
        json.dumps(index_entries, indent=2) + "\n",
        encoding="utf-8",
    )

    # Write naimark_complements/README.md
    new_dN_rows = [e for e in index_entries if e["status"] == "new_dN_pair"]
    new_const_rows = [e for e in index_entries if e["status"] == "new_construction_existing_dN"]
    paired_rows = [e for e in index_entries if e["status"] == "already_in_repo_paired"]
    conf_rows = [e for e in index_entries if e["status"] == "self_dual_dimension_conference"]

    readme_lines = [
        "# Naimark Complements",
        "",
        "Generated by `scripts/generate_naimark_complements.py` using:",
        "- Unnormalized Naimark Gram: $(N/d) I_N - F^T F$ (vectors in $\\mathbb{R}^{N-d}$ of norm $\\sqrt{N/d - 1}$)",
        "- Unit-normalized Naimark Gram: $\\frac{d}{N-d}\\left(\\frac{N}{d} I_N - F^T F\\right)$",
        "",
        "## Summary Across All 69 Base Real ETFs",
        "",
        f"- **New `(d, N)` pairs added to `certificates/` & `etfs/`:** {len(new_dN_rows)} (from large Steiner ETFs)",
        f"- **New Steiner-complement constructions for existing `(d, N)` pairs:** {len(new_const_rows)}",
        "- **Already paired in `certificates/` (LJCR $\\mathbb{Z}_2^m$, $\\mathrm{Sp}(2m,2)$, $O^\\pm(2m,2)$, $T(6)$):** " + str(len(paired_rows)),
        f"- **Self-dual dimension conference ETFs ($N = 2d$, Seidel complement $-M$):** {len(conf_rows)}",
        "",
        "## Newly Added Steiner Naimark Complements (9 total, 4 new `(d, N)` pairs)",
        "",
        "| Source `(d, N)` | Complement `(N-d, N)` | New `(d, N)`? | Exact `seidel_srg` `(a, b, theta_ker)` | Certificate |",
        "|---|---|---:|---|---|",
    ]
    for comp_stem, cert_tilde, _ in sorted(new_certs, key=lambda x: (x[1]["d"], x[1]["N"])):
        cd, N = cert_tilde["d"], cert_tilde["N"]
        src_d = N - cd
        is_new = "YES" if (cd, N) not in base_dN else "no (existing pair)"
        readme_lines.append(
            f"| ({src_d}, {N}) | **({cd}, {N})** | {is_new} | `({cert_tilde['a']}, {cert_tilde['b']}, {cert_tilde['theta_ker']})` | `{comp_stem}.json` |"
        )
    (NAIMARK_DIR / "README.md").write_text("\n".join(readme_lines) + "\n", encoding="utf-8")

    # Check all new complements against grassTab_live.html (direct + deletions)
    sloane = parse_grasstab(GRASSTAB)
    tol = Rational(1, 10**9)
    new_beats = []
    new_ties = []
    for comp_stem, cert_tilde, _ in new_certs:
        cd, N = cert_tilde["d"], cert_tilde["N"]
        D_rat = Rational(cert_tilde["D_num"], cert_tilde["D_den"])
        for N_sub in range(N, cd, -1):
            if (cd, N_sub) in sloane:
                D_str, D_sl, comm = sloane[(cd, N_sub)]
                diff = D_rat - D_sl
                if diff > tol:
                    new_beats.append((cd, N_sub, N, comp_stem, float(diff)))
                elif N_sub == N and abs(diff) <= tol:
                    new_ties.append((cd, N, comp_stem))

    all_cert_files = sorted(CERTS_DIR.glob("*.json"))
    all_dN = set()
    for p in all_cert_files:
        c = json.loads(p.read_text(encoding="utf-8"))
        all_dN.add((c["d"], c["N"]))

    print(f"Generated {len(new_certs)} new Steiner Naimark complement certificates & frames.")
    print(f"Catalog totals: {len(all_cert_files)} Real ETFs across {len(all_dN)} distinct (d, N) pairs.")
    print(f"New distinct (d, N) pairs: {sorted(all_dN - base_dN)}")
    print(f"New grassTab beats (incl. deletions): {len(new_beats)} | Direct grassTab ties among new certs: {len(new_ties)}")


if __name__ == "__main__":
    main()
