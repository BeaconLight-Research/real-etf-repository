#!/usr/bin/env python3
"""
Zero-float constructive Real Equiangular Tight Frame (ETF) repository builder.

Constructs explicit Real ETFs across:
  1. LJCR Z_2^m Menon/Hadamard difference sets (integer {-1, +1} frames)
  2. Steiner Real ETFs from BIBD(v_0, k_0, 1) + Hadamard H_{r+1} (integer {0, -1, +1} frames)
  3. Paley(q) conference SRGs for prime powers q == 1 (mod 4) (exact integer Seidel matrices)
  4. Symplectic Sp(2m, 2) SRGs (exact integer Seidel matrices)
  5. Orthogonal polar O-(2m, 2) and O+(2m, 2) SRGs (exact integer Seidel matrices)
  6. Orthogonal array OA(q, (q+1)/2) SRGs for odd prime powers q (exact integer Seidel matrices)
  7. Triangular graph T(6) SRG (exact integer Seidel matrices)

Every exported ETF is strictly verified in zero-float exact integer/rational arithmetic
(SymPy / Python int & Fraction) before exporting:
  - Game-of-Sloanes compatible column-vector .txt under etfs/<d>x<N>_<family>.txt
  - Exact integer/rational certificate under certificates/<d>x<N>_<family>.json
  - Beat packings (strictly beating Sloane grassTab.html) under beats/<d>x<N>_<family>.txt
  - Full comparison table in BENCHMARK_VS_GRASSTAB.md
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from sympy import GF, Matrix, Rational, factorint, gcd, igcd
from sympy.polys.galoistools import gf_irreducible_p, gf_mul, gf_rem

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "sources"
ETFS_DIR = ROOT / "etfs"
CERTS_DIR = ROOT / "certificates"
BEATS_DIR = ROOT / "beats"

DS_JSON = SOURCES / "ljcr-z2-sweep" / "difference-sets" / "ds.json"
GRASSTAB = SOURCES / "grassTab_live.html"


# ---------------------------------------------------------------------------
# Finite-field arithmetic over GF(q) (zero-float, exact integer tuples)
# ---------------------------------------------------------------------------

def gf_elements_and_squares(q: int) -> tuple[list[Any], set[Any], dict[tuple[Any, Any], Any], dict[tuple[Any, Any], Any]]:
    """
    Build exact GF(q) addition/multiplication tables and quadratic residues.
    Returns (elements, nonzero_squares, add_map, mul_map).
    """
    fac = factorint(q)
    assert len(fac) == 1, f"{q} is not a prime power"
    p, r = next(iter(fac.items()))

    if r == 1:
        elems = list(range(p))
        add_map = {(a, b): (a + b) % p for a in elems for b in elems}
        mul_map = {(a, b): (a * b) % p for a in elems for b in elems}
        squares = {(a * a) % p for a in elems if a != 0}
        return elems, squares, add_map, mul_map

    # Find monic irreducible polynomial of degree r over GF(p)
    # Represent polynomial as list [c_d, ..., c_0] for gf_* functions
    K = GF(p)
    poly = None
    # Deterministic search for irreducible polynomial of degree r
    for mask in range(p ** r):
        coeffs = [1]
        tmp = mask
        digits = []
        for _ in range(r):
            digits.append(tmp % p)
            tmp //= p
        coeffs.extend(reversed(digits))
        f_poly = [K(c) for c in coeffs]
        if gf_irreducible_p(f_poly, p, K):
            poly = f_poly
            break
    assert poly is not None, f"Failed to find irreducible poly over GF({p}) deg {r}"

    # Elements as r-tuples (c_{r-1}, ..., c_0)
    elems = []
    for idx in range(q):
        tmp = idx
        tup = []
        for _ in range(r):
            tup.append(tmp % p)
            tmp //= p
        elems.append(tuple(reversed(tup)))

    def to_poly(t: tuple[int, ...]) -> list[Any]:
        res = [K(c) for c in t]
        while res and res[0] == 0:
            res.pop(0)
        return res

    def from_poly(f_p: list[Any]) -> tuple[int, ...]:
        vals = [int(c) % p for c in f_p]
        if len(vals) < r:
            vals = [0] * (r - len(vals)) + vals
        return tuple(vals)

    zero = tuple([0] * r)
    add_map = {}
    mul_map = {}
    for a in elems:
        pa = to_poly(a)
        for b in elems:
            add_map[(a, b)] = tuple((x + y) % p for x, y in zip(a, b))
            pb = to_poly(b)
            prod = gf_rem(gf_mul(pa, pb, p, K), poly, p, K)
            mul_map[(a, b)] = from_poly(prod)

    squares = {mul_map[(a, a)] for a in elems if a != zero}
    return elems, squares, add_map, mul_map


# ---------------------------------------------------------------------------
# Hadamard matrices (exact +-1 integer matrices)
# ---------------------------------------------------------------------------

def sylvester_hadamard(n: int) -> list[list[int]]:
    assert n >= 1 and (n & (n - 1)) == 0
    H = [[1]]
    while len(H) < n:
        m = len(H)
        new_H = []
        for i in range(m):
            new_H.append(H[i] + H[i])
        for i in range(m):
            new_H.append(H[i] + [-x for x in H[i]])
        H = new_H
    return H


def paley_hadamard(n: int) -> list[list[int]]:
    """Construct exact +-1 Hadamard matrix of order n = q + 1 where q == 3 (mod 4) is prime power."""
    q = n - 1
    assert q % 4 == 3
    elems, squares, add_map, mul_map = gf_elements_and_squares(q)
    zero = elems[0]
    neg = {a: next(b for b in elems if add_map[(a, b)] == zero) for a in elems}
    # Jacobsthal matrix Q[i][j] = chi(a_i - a_j)
    # Paley Type I: H = [[1, 1^T], [-1, Q - I]]
    H = [[1] * n]
    for i, a in enumerate(elems):
        row = [-1]
        for j, b in enumerate(elems):
            if i == j:
                row.append(1)
            else:
                diff = add_map[(a, neg[b])]
                row.append(1 if diff in squares else -1)
        H.append(row)
    # Verify H H^T = n I
    for i in range(n):
        for j in range(n):
            dot = sum(H[i][k] * H[j][k] for k in range(n))
            assert dot == (n if i == j else 0), f"Paley H_{n} failed at ({i},{j})"
    return H


def get_hadamard(n: int) -> list[list[int]]:
    if n & (n - 1) == 0:
        return sylvester_hadamard(n)
    return paley_hadamard(n)


# ---------------------------------------------------------------------------
# Exact integer verification helpers
# ---------------------------------------------------------------------------

def verify_integer_frame(W: list[list[int]], d: int, N: int, label: str) -> dict[str, Any]:
    """Verify exact integer frame W (d x N) satisfies Welch bound and rank d."""
    assert len(W) == d and all(len(row) == N for row in W), f"{label}: bad shape"
    diag_sq = sum(W[r][0] * W[r][0] for r in range(d))
    assert diag_sq > 0, f"{label}: zero norm"

    # Check all columns have identical squared norm
    for j in range(N):
        col_sq = sum(W[r][j] * W[r][j] for r in range(d))
        assert col_sq == diag_sq, f"{label}: col {j} norm^2={col_sq} != {diag_sq}"

    # Check Welch bound exactness on all N(N-1)/2 pairs
    welch_num = N - d
    welch_den = d * (N - 1)
    g = math.gcd(welch_num, welch_den)
    mu_sq_num = welch_num // g
    mu_sq_den = welch_den // g

    for i in range(N):
        for j in range(i + 1, N):
            ip = sum(W[r][i] * W[r][j] for r in range(d))
            assert ip * ip * mu_sq_den == diag_sq * diag_sq * mu_sq_num, (
                f"{label}: pair ({i},{j}) ip={ip} fails Welch {mu_sq_num}/{mu_sq_den}"
            )

    # Check W W^T is proportional to I_d (or rank == d)
    row_diag = sum(W[0][c] * W[0][c] for c in range(N))
    is_scaled_id = True
    for r1 in range(d):
        for r2 in range(r1, d):
            dot = sum(W[r1][c] * W[r2][c] for c in range(N))
            target = row_diag if r1 == r2 else 0
            if dot != target:
                is_scaled_id = False
                break
        if not is_scaled_id:
            break
    if not is_scaled_id:
        rk = Matrix(W).rank()
        assert rk == d, f"{label}: rank {rk} != {d}"

    D_num = mu_sq_den - mu_sq_num
    D_den = mu_sq_den
    return {
        "cert_type": "integer_frame",
        "d": d,
        "N": N,
        "diag_norm_sq": diag_sq,
        "mu_sq_num": mu_sq_num,
        "mu_sq_den": mu_sq_den,
        "D_num": D_num,
        "D_den": D_den,
        "W": W,
    }


def verify_srg_and_build_seidel(
    adj: list[list[int]], v: int, k: int, lam: int, mu: int, label: str
) -> list[dict[str, Any]]:
    """
    Verify adj is an exact SRG(v, k, lam, mu) with k = 2*mu, build N = v + 1
    exact integer Seidel-type matrix M = 2A - J + I, verify M^2 = a*M + b*I,
    and return exact certificates for both complementary Real ETFs (or 1 if d1==d2).
    """
    assert k == 2 * mu, f"{label}: k={k} != 2*mu={2*mu}"
    assert len(adj) == v and all(len(row) == v for row in adj)

    # Verify SRG parameters in pure integer arithmetic
    for i in range(v):
        assert adj[i][i] == 0
        assert sum(adj[i]) == k, f"{label}: vertex {i} deg != {k}"
        for j in range(i + 1, v):
            assert adj[i][j] == adj[j][i]
            common = sum(adj[i][t] * adj[j][t] for t in range(v))
            target = lam if adj[i][j] == 1 else mu
            assert common == target, f"{label}: ({i},{j}) common={common} != {target}"

    N = v + 1
    # Build M = 2A - J + I where A = [[0, 1^T], [1, adj]]
    # Vertex 0 is adjacent to all 1..v -> M[0][j] = M[j][0] = 1 for j >= 1, M[0][0] = 0
    M = [[0] * N for _ in range(N)]
    for j in range(1, N):
        M[0][j] = 1
        M[j][0] = 1
    for i in range(v):
        for j in range(v):
            if i != j:
                M[i + 1][j + 1] = 1 if adj[i][j] == 1 else -1

    # Compute exact eigenvalue parameters from Theorem 2.3 (arXiv:1509.04059)
    # disc = (v - 2k - 1)^2 + 4v
    diff_vk = v - 2 * k - 1
    disc = diff_vk * diff_vk + 4 * v
    sq = math.isqrt(disc)

    certs = []
    if v == 2 * k + 1:
        # Conference case: d1 = d2 = N // 2, M^2 = v * I
        assert N % 2 == 0
        d = N // 2
        a, b = 0, v
        pairs = [(d, "conference")]
    else:
        assert sq * sq == disc, f"{label}: non-square discriminant {disc}"
        # Eigenvalues of M:
        # Let's check: tr(M) = 0, and M^2 = a*M + b*I
        # d1, d2 = ((v+1)*(sq +/- diff_vk)) // (2*sq)
        d1 = ((v + 1) * (sq + diff_vk)) // (2 * sq)
        d2 = N - d1
        # Check exact integer roots theta1 > 0 > theta2:
        # theta^2 = d * (N - 1) / (N - d)
        # For d1: theta_ker_1^2 = d1 * (N - 1) // d2
        # For d2: theta_ker_2^2 = d2 * (N - 1) // d1
        t1_sq = (d1 * (N - 1)) // d2
        t2_sq = (d2 * (N - 1)) // d1
        t1 = math.isqrt(t1_sq)
        t2 = math.isqrt(t2_sq)
        assert t1 * t1 == t1_sq and t2 * t2 == t2_sq
        # Sign of theta_ker: tr(M) = d1*theta_ker_2 + d2*theta_ker_1 = 0?
        # Wait: ker(G_d1) has dimension N - d1 = d2, so eigenvalue on ker(G_d1) is theta_ker_1,
        # and eigenvalue on im(G_d1) (dim d1) is theta_ker_2.
        # Since G = I - (1/theta_ker) * M >= 0, we need (1 - theta_im / theta_ker) > 0,
        # which holds iff theta_im and theta_ker have OPPOSITE signs!
        # Also tr(M) = d2 * theta_ker_1 + d1 * theta_ker_2 = 0.
        # Note (v - 2k - 1) = diff_vk:
        # Check which sign assignment satisfies M^2 = a*M + b*I by testing row 0!
        # Row 0 of M has 0 at col 0 and +1 at cols 1..v.
        # (M^2)[0][0] = v. (a*M + b*I)[0][0] = b => b = v!
        # Wait: b = -theta_ker_1 * theta_ker_2 = v ALWAYS!
        # And (M^2)[0][1] = sum_{j=1..v} M[1][j] = k*(+1) + (v-1-k)*(-1) = 2k - v + 1.
        # While (a*M + b*I)[0][1] = a * 1 + 0 = a!
        # SO a = 2k - v + 1 = -diff_vk ALWAYS!!
        a = 2 * k - v + 1
        b = v
        # Verify t1, t2 match roots of t^2 - a*t - b = 0:
        if t1 * t1 - a * t1 - b == 0:
            tk1 = t1
            tk2 = -t2
        else:
            tk1 = -t1
            tk2 = t2
        assert tk1 * tk1 - a * tk1 - b == 0
        assert tk2 * tk2 - a * tk2 - b == 0
        assert d2 * tk1 + d1 * tk2 == 0
        pairs = [(d1, tk1), (d2, tk2)]

    # Verify M^2 == a*M + b*I for ALL N x N entries in pure integer arithmetic
    for i in range(N):
        for j in range(i, N):
            dot = sum(M[i][t] * M[t][j] for t in range(N))
            target = a * M[i][j] + (b if i == j else 0)
            assert dot == target, f"{label}: M^2[{i},{j}]={dot} != {target}"

    for d, tk in pairs:
        welch_num = N - d
        welch_den = d * (N - 1)
        g = math.gcd(welch_num, welch_den)
        mu_sq_num = welch_num // g
        mu_sq_den = welch_den // g
        certs.append({
            "cert_type": "seidel_srg",
            "d": d,
            "N": N,
            "srg_params": [v, k, lam, mu],
            "a": a,
            "b": b,
            "theta_ker": tk if isinstance(tk, int) else None,
            "mu_sq_num": mu_sq_num,
            "mu_sq_den": mu_sq_den,
            "D_num": mu_sq_den - mu_sq_num,
            "D_den": mu_sq_den,
            "M": M,
        })
    return certs


# ---------------------------------------------------------------------------
# Family constructors
# ---------------------------------------------------------------------------

def construct_ljcr_z2_etfs() -> list[tuple[str, dict[str, Any], np.ndarray]]:
    """Construct exact {-1, +1} frames from LJCR Z_2^m Menon difference sets."""
    with DS_JSON.open(encoding="utf-8") as f:
        ds = json.load(f)

    pat = re.compile(r"^DS\((\d+),(\d+),(\d+),\[([\d,]+)\]\)$")
    results = []
    for key, rec in ds.items():
        m_re = pat.fullmatch(key)
        if not m_re:
            continue
        v, k, lam = int(m_re.group(1)), int(m_re.group(2)), int(m_re.group(3))
        G_grp = [int(x) for x in m_re.group(4).split(",")]
        sets = rec.get("sets", [])
        if not sets:
            continue
        if all(x == 2 for x in G_grp) and (1 << len(G_grp)) == v:
            m_dim = len(G_grp)
            if m_dim not in (4, 6, 8):
                continue
            d_set = sets[0]
            xs = [[(i >> b) & 1 for b in range(m_dim)] for i in range(v)]
            d_tuples = {tuple(x) for x in d_set}
            comp_set = [x for x in xs if tuple(x) not in d_tuples]

            for tag, s_vecs in [("ljcr_z2", d_set), ("ljcr_z2_comp", comp_set)]:
                d = len(s_vecs)
                W = [
                    [1 if (sum(a * b for a, b in zip(dv, x)) & 1) == 0 else -1 for x in xs]
                    for dv in s_vecs
                ]
                cert = verify_integer_frame(W, d, v, f"{tag}({d},{v})")
                cert["family"] = tag
                cert["source"] = f"LJCR Z_2^{m_dim} difference set DS({v},{k},{lam})"
                Phi = np.array(W, dtype=np.float64) / math.sqrt(d)
                results.append((tag, cert, Phi))
    return results


def construct_steiner_etfs() -> list[tuple[str, dict[str, Any], np.ndarray]]:
    """Construct Steiner Real ETFs from BIBD(v0, k0, 1) + Hadamard H_{r+1}."""
    results = []

    def build_from_bibd(v0: int, blocks: list[tuple[int, ...]], k0: int, tag: str, src: str) -> None:
        r = (v0 - 1) // (k0 - 1)
        b = len(blocks)
        H = get_hadamard(r + 1)
        # Drop first row of H (after normalizing first row to all +1s; our H already has row 0 = all +1s!)
        assert all(x == 1 for x in H[0])
        S = H[1:]  # r x (r+1)
        N = v0 * (r + 1)
        W = [[0] * N for _ in range(b)]
        # Track how many times each point v_pt has appeared in blocks so far
        pt_row_idx = [0] * v0
        for blk_idx, blk in enumerate(blocks):
            for pt in blk:
                s_row = pt_row_idx[pt]
                pt_row_idx[pt] += 1
                col_start = pt * (r + 1)
                for c in range(r + 1):
                    W[blk_idx][col_start + c] = S[s_row][c]
        cert = verify_integer_frame(W, b, N, f"{tag}({b},{N})")
        cert["family"] = tag
        cert["source"] = src
        Phi = np.array(W, dtype=np.float64) / math.sqrt(r)
        results.append((tag, cert, Phi))

    # 1. K_{4t} = BIBD(4t, 2, 1) for t = 1..6 (N = 16, 64, 144, 256, 400, 576)
    for t in range(1, 7):
        v0 = 4 * t
        blocks = [(i, j) for i in range(v0) for j in range(i + 1, v0)]
        build_from_bibd(v0, blocks, 2, f"steiner_k{v0}", f"Steiner ETF from K_{v0} + Hadamard H_{v0}")

    # 2. PG(d_pg, 2) = BIBD(2^(d_pg+1)-1, 3, 1) for d_pg = 2, 3, 4
    for d_pg in (2, 3, 4):
        m_bits = d_pg + 1
        v0 = (1 << m_bits) - 1
        pts = list(range(1, v0 + 1))
        blocks = []
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                third = pts[i] ^ pts[j]
                if third > pts[j]:
                    blocks.append((pts[i] - 1, pts[j] - 1, third - 1))
        build_from_bibd(v0, blocks, 3, f"steiner_pg{d_pg}_2", f"Steiner ETF from PG({d_pg},2) + H_{1<<d_pg}")

    return results


def seidel_cert_to_phi(cert: dict[str, Any]) -> np.ndarray:
    """Compute normalized d x N floating-point frame Phi from verified Seidel certificate."""
    M = np.array(cert["M"], dtype=np.float64)
    N = cert["N"]
    d = cert["d"]
    a = cert["a"]
    b = cert["b"]
    if cert["theta_ker"] is None:
        # Conference case: G = I + (1/sqrt(N-1)) * M
        G = np.eye(N) + M / math.sqrt(N - 1)
    else:
        tk = float(cert["theta_ker"])
        G = np.eye(N) - M / tk
    evals, evecs = np.linalg.eigh(G)
    # Keep top d eigenvalues (all equal to N/d, others are 0)
    idx = np.argsort(evals)[::-1][:d]
    top_vals = evals[idx]
    assert np.allclose(top_vals, N / d, atol=1e-9), f"Bad eigenvalues {top_vals[:5]}"
    Phi = (evecs[:, idx] * np.sqrt(top_vals)).T  # d x N
    # Normalize columns to unit norm for clean precision
    norms = np.linalg.norm(Phi, axis=0, keepdims=True)
    Phi = Phi / norms
    return Phi


def construct_paley_etfs(max_q: int = 257) -> list[tuple[str, dict[str, Any], np.ndarray]]:
    results = []
    for q in range(5, max_q + 1):
        if q % 4 != 1:
            continue
        fac = factorint(q)
        if len(fac) != 1:
            continue
        elems, squares, add_map, _ = gf_elements_and_squares(q)
        zero = elems[0]
        neg = {a: next(b for b in elems if add_map[(a, b)] == zero) for a in elems}
        adj = [[0] * q for _ in range(q)]
        for i in range(q):
            for j in range(i + 1, q):
                if add_map[(elems[i], neg[elems[j]])] in squares:
                    adj[i][j] = adj[j][i] = 1
        certs = verify_srg_and_build_seidel(adj, q, (q - 1) // 2, (q - 5) // 4, (q - 1) // 4, f"Paley({q})")
        for cert in certs:
            tag = "paley"
            cert["family"] = tag
            cert["source"] = f"Paley({q}) SRG({q},{(q-1)//2},{(q-5)//4},{(q-1)//4})"
            Phi = seidel_cert_to_phi(cert)
            results.append((tag, cert, Phi))
    return results


def construct_symplectic_etfs() -> list[tuple[str, dict[str, Any], np.ndarray]]:
    results = []
    for m in (2, 3, 4):
        v = (1 << (2 * m)) - 1
        vecs = [tuple((x >> b) & 1 for b in range(2 * m)) for x in range(1, v + 1)]
        adj = [[0] * v for _ in range(v)]
        for i in range(v):
            ui = vecs[i]
            for j in range(i + 1, v):
                vj = vecs[j]
                symp = sum(ui[2 * t] * vj[2 * t + 1] ^ ui[2 * t + 1] * vj[2 * t] for t in range(m)) & 1
                if symp == 0:
                    adj[i][j] = adj[j][i] = 1
        k = (1 << (2 * m - 1)) - 2
        lam = (1 << (2 * m - 2)) - 3
        mu = (1 << (2 * m - 2)) - 1
        certs = verify_srg_and_build_seidel(adj, v, k, lam, mu, f"Sp({2*m},2)")
        for cert in certs:
            tag = f"sp{2*m}_2"
            cert["family"] = tag
            cert["source"] = f"Symplectic Sp({2*m},2) SRG({v},{k},{lam},{mu})"
            Phi = seidel_cert_to_phi(cert)
            results.append((tag, cert, Phi))
    return results


def construct_orthogonal_polar_etfs() -> list[tuple[str, dict[str, Any], np.ndarray]]:
    """Construct O-(2m, 2) and O+(2m, 2) polar graph SRGs for m = 3, 4."""
    results = []
    for m in (3, 4):
        # O-(2m, 2): Q-(x) = x0^2 + x0*x1 + x1^2 + sum_{t=1..m-1} x_{2t}*x_{2t+1} == 0 (mod 2)
        pts_minus = []
        for x in range(1, 1 << (2 * m)):
            bits = [(x >> b) & 1 for b in range(2 * m)]
            q_val = (bits[0] + bits[0] * bits[1] + bits[1]) & 1
            for t in range(1, m):
                q_val ^= (bits[2 * t] & bits[2 * t + 1])
            if q_val == 0:
                pts_minus.append(bits)
        vm = len(pts_minus)
        adj_m = [[0] * vm for _ in range(vm)]
        for i in range(vm):
            u = pts_minus[i]
            for j in range(i + 1, vm):
                w = pts_minus[j]
                # Bilinear form B-(u, w) = u0*w1 + u1*w0 + sum_{t=1..m-1}(u_{2t}*w_{2t+1} + u_{2t+1}*w_{2t})
                b_val = (u[0] & w[1]) ^ (u[1] & w[0])
                for t in range(1, m):
                    b_val ^= (u[2 * t] & w[2 * t + 1]) ^ (u[2 * t + 1] & w[2 * t])
                if b_val == 0:
                    adj_m[i][j] = adj_m[j][i] = 1
        km = sum(adj_m[0])
        lamm = sum(adj_m[0][t] * adj_m[1][t] for t in range(vm)) if adj_m[0][1] == 1 else sum(adj_m[0][t] * adj_m[next(z for z in range(1, vm) if adj_m[0][z] == 1)][t] for t in range(vm))
        mum = km // 2
        certs_m = verify_srg_and_build_seidel(adj_m, vm, km, lamm, mum, f"O-({2*m},2)")
        for cert in certs_m:
            tag = f"o_minus_{2*m}_2"
            cert["family"] = tag
            cert["source"] = f"Orthogonal polar O-({2*m},2) SRG({vm},{km},{lamm},{mum})"
            Phi = seidel_cert_to_phi(cert)
            results.append((tag, cert, Phi))

        # O+(2m, 2): Q+(x) = sum_{t=0..m-1} x_{2t}*x_{2t+1} == 0 (mod 2)
        pts_plus = []
        for x in range(1, 1 << (2 * m)):
            bits = [(x >> b) & 1 for b in range(2 * m)]
            q_val = 0
            for t in range(m):
                q_val ^= (bits[2 * t] & bits[2 * t + 1])
            if q_val == 0:
                pts_plus.append(bits)
        vp = len(pts_plus)
        adj_p = [[0] * vp for _ in range(vp)]
        for i in range(vp):
            u = pts_plus[i]
            for j in range(i + 1, vp):
                w = pts_plus[j]
                b_val = 0
                for t in range(m):
                    b_val ^= (u[2 * t] & w[2 * t + 1]) ^ (u[2 * t + 1] & w[2 * t])
                if b_val == 0:
                    adj_p[i][j] = adj_p[j][i] = 1
        kp = sum(adj_p[0])
        # Note: for O+(2m,2), k = 2*mu holds for the COMPLEMENT if B=0 doesn't have k=2*mu!
        mup_cand = sum(adj_p[0][t] * adj_p[next(z for z in range(1, vp) if adj_p[0][z] == 0)][t] for t in range(vp))
        if kp != 2 * mup_cand:
            adj_p = [[(1 - adj_p[i][j]) if i != j else 0 for j in range(vp)] for i in range(vp)]
            kp = sum(adj_p[0])
        lamp = sum(adj_p[0][t] * adj_p[next(z for z in range(1, vp) if adj_p[0][z] == 1)][t] for t in range(vp))
        mup = sum(adj_p[0][t] * adj_p[next(z for z in range(1, vp) if adj_p[0][z] == 0)][t] for t in range(vp))
        certs_p = verify_srg_and_build_seidel(adj_p, vp, kp, lamp, mup, f"O+({2*m},2)")
        for cert in certs_p:
            tag = f"o_plus_{2*m}_2"
            cert["family"] = tag
            cert["source"] = f"Orthogonal polar O+({2*m},2) SRG({vp},{kp},{lamp},{mup})"
            Phi = seidel_cert_to_phi(cert)
            results.append((tag, cert, Phi))

    return results


def construct_oa_etfs() -> list[tuple[str, dict[str, Any], np.ndarray]]:
    """Construct OA(q, (q+1)/2) conference SRGs for odd prime powers q in {3,5,7,9,11,13}."""
    results = []
    for q in (3, 5, 7, 9, 11, 13):
        elems, _, add_map, mul_map = gf_elements_and_squares(q)
        g = (q + 1) // 2
        # Use g parallel classes in AG(2, q): vertical (x = const) + g-1 slopes from elems[0..g-2]
        slopes = elems[: g - 1]
        v = q * q
        pts = [(x, y) for x in elems for y in elems]
        zero = elems[0]
        neg = {a: next(b for b in elems if add_map[(a, b)] == zero) for a in elems}
        adj = [[0] * v for _ in range(v)]
        for i in range(v):
            x1, y1 = pts[i]
            for j in range(i + 1, v):
                x2, y2 = pts[j]
                connected = False
                if x1 == x2:
                    connected = True
                else:
                    dy = add_map[(y1, neg[y2])]
                    dx = add_map[(x1, neg[x2])]
                    for m_sl in slopes:
                        if mul_map[(m_sl, dx)] == dy:
                            connected = True
                            break
                if connected:
                    adj[i][j] = adj[j][i] = 1
        k = g * (q - 1)
        lam = (g - 1) * (g - 2) + q - 2
        mu = g * (g - 1)
        certs = verify_srg_and_build_seidel(adj, v, k, lam, mu, f"OA({q},{g})")
        for cert in certs:
            tag = f"oa_{q}_{g}"
            cert["family"] = tag
            cert["source"] = f"Orthogonal array OA({q},{g}) SRG({v},{k},{lam},{mu})"
            Phi = seidel_cert_to_phi(cert)
            results.append((tag, cert, Phi))
    return results


def construct_triangular_t6_etfs() -> list[tuple[str, dict[str, Any], np.ndarray]]:
    """Construct Triangular graph T(6) SRG(15, 8, 4, 4)."""
    pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    v = len(pairs)
    adj = [[0] * v for _ in range(v)]
    for a in range(v):
        for b in range(a + 1, v):
            if len(set(pairs[a]) & set(pairs[b])) == 1:
                adj[a][b] = adj[b][a] = 1
    certs = verify_srg_and_build_seidel(adj, 15, 8, 4, 4, "T(6)")
    results = []
    for cert in certs:
        tag = "triangular_t6"
        cert["family"] = tag
        cert["source"] = "Triangular graph T(6) SRG(15,8,4,4)"
        Phi = seidel_cert_to_phi(cert)
        results.append((tag, cert, Phi))
    return results


# ---------------------------------------------------------------------------
# Export & Benchmark
# ---------------------------------------------------------------------------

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


def main() -> None:
    ETFS_DIR.mkdir(parents=True, exist_ok=True)
    CERTS_DIR.mkdir(parents=True, exist_ok=True)
    BEATS_DIR.mkdir(parents=True, exist_ok=True)

    all_etfs: list[tuple[str, dict[str, Any], np.ndarray]] = []
    all_etfs.extend(construct_ljcr_z2_etfs())
    all_etfs.extend(construct_steiner_etfs())
    all_etfs.extend(construct_paley_etfs(257))
    all_etfs.extend(construct_symplectic_etfs())
    all_etfs.extend(construct_orthogonal_polar_etfs())
    all_etfs.extend(construct_oa_etfs())
    all_etfs.extend(construct_triangular_t6_etfs())

    # Sort deterministically by (d, N, family)
    all_etfs.sort(key=lambda item: (item[1]["d"], item[1]["N"], item[0]))

    for tag, cert, Phi in all_etfs:
        d, N = cert["d"], cert["N"]
        stem = f"{d}x{N}_{tag}"
        write_txt(ETFS_DIR / f"{stem}.txt", Phi)
        (CERTS_DIR / f"{stem}.json").write_text(
            json.dumps(cert, separators=(",", ":")) + "\n",
            encoding="utf-8",
        )

    # Benchmark against live Sloane grassTab.html (including deletions for strict beats)
    sloane = parse_grasstab(GRASSTAB)
    tol = Rational(1, 10**9)

    seen_dN = {}
    for tag, cert, Phi in all_etfs:
        d, N = cert["d"], cert["N"]
        D_rat = Rational(cert["D_num"], cert["D_den"])
        if (d, N) not in seen_dN:
            seen_dN[(d, N)] = (tag, cert, Phi, D_rat)

    direct_rows = []
    beat_rows = []

    for (d, N), (tag, cert, Phi, D_rat) in sorted(seen_dN.items()):
        if (d, N) in sloane:
            D_str, D_sl, comm = sloane[(d, N)]
            diff = D_rat - D_sl
            status = "BEAT" if diff > tol else ("TIE" if abs(diff) <= tol else "LOSS")
            direct_rows.append((d, N, tag, D_rat, D_str, status, float(diff), comm))

        # Check deletions N_sub <= N for strict beats
        for N_sub in range(N, d, -1):
            if (d, N_sub) in sloane:
                D_str, D_sl, comm = sloane[(d, N_sub)]
                diff = D_rat - D_sl
                if diff > tol:
                    beat_rows.append((d, N_sub, N, tag, D_rat, D_str, float(diff), comm))
                    if N_sub < N:
                        write_txt(BEATS_DIR / f"{d}x{N_sub}_from_{N}_{tag}.txt", Phi[:, :N_sub])

    md = [
        "# Benchmark vs. Neil Sloane's `grassTab.html` (Real Grassmannian Packings, $n=1$)",
        "",
        f"Compared **{len(seen_dN)}** distinct `(d, N)` Real ETFs (from **{len(all_etfs)}** verified constructions) against **{len(sloane)}** `n=1` rows in live `grassTab.html`.",
        "",
        f"## Strict Beats (`D_etf - D_sloane > 1e-9`): **{len(beat_rows)}**",
        "",
        "| `d` | `N` | Source ETF | `D_etf` (exact) | `D_etf` (float) | `grassTab.html` | Gain | Sloane Note |",
        "|---:|---:|---|---|---:|---:|---:|---|",
    ]
    for d, N_sub, N_orig, tag, D_rat, D_str, diff, comm in beat_rows:
        src_desc = f"`{tag}` ({d}x{N_orig})" if N_sub == N_orig else f"`{tag}` ({d}x{N_orig}, del {N_orig - N_sub})"
        md.append(
            f"| {d} | {N_sub} | {src_desc} | `{D_rat}` | {float(D_rat):.12f} | {D_str} | **+{diff:.6e}** | `{comm}` |"
        )

    md.extend([
        "",
        f"## Direct `(d, N)` Matches in `grassTab.html`: **{len(direct_rows)}**",
        "",
        "| `d` | `N` | Family | `D_etf` (exact) | `grassTab.html` | Status | Diff | Sloane Note |",
        "|---:|---:|---|---|---|---|---:|---|",
    ])
    for d, N, tag, D_rat, D_str, status, diff, comm in direct_rows:
        md.append(
            f"| {d} | {N} | `{tag}` | `{D_rat}` | {D_str} | **{status}** | {diff:+.3e} | `{comm}` |"
        )

    (ROOT / "BENCHMARK_VS_GRASSTAB.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"Built & verified {len(all_etfs)} Real ETFs ({len(seen_dN)} distinct (d,N) pairs).")
    print(f"Direct grassTab hits: {len(direct_rows)} | Strict beats (incl. deletions): {len(beat_rows)}")


if __name__ == "__main__":
    main()
