# Real Equiangular Tight Frames (Real ETF) Repository

A **zero-float, algebraically certified** open-source repository of real equiangular tight frames (Real ETFs) $\Phi \in \mathbb{R}^{d \times N}$, constructed explicitly from Strongly Regular Graphs (SRGs), Steiner BIBDs, and $\mathbb{Z}_2^m$ difference sets.

Every exported frame is verified in **exact integer/rational arithmetic** (`python3 -I -S scripts/verify_etfs.py`, stdlib-only, zero floats in verification) against:
1. Exact unit-norm scaling across all $N$ columns,
2. Exact Welch bound equality $\mu^2 = \frac{N - d}{d(N - 1)}$ across all $\binom{N}{2}$ pairs,
3. Exact rank $d$ (via integer Gram / tight-frame / minimal-polynomial certification).

---

## Highlights & `grassTab.html` Benchmark

- **78 verified Real ETFs** across **54 distinct `(d, N)` pairs** ($d \in [3, 341]$, $N \in [6, 576]$).
- **8 strict improvements over Neil Sloane's `grassTab.html`** (all at $d = 15$, see [`BENCHMARK_VS_GRASSTAB.md`](BENCHMARK_VS_GRASSTAB.md)):
  - **`(15, 36)`** from $O^+(6, 2)$ ($\mathrm{srg}(35, 18, 9, 9)$): $D = 24/25 = 0.960000000000$ vs. Sloane `0.952578254623759` (**`+7.42e-03`**)
  - **`(15, 35)` .. `(15, 31)`**: 1- to 5-vector deletions of `(15, 36)` (**`+8.32e-04` to `+6.24e-03`**)
  - **`(15, 29)` & `(15, 28)`**: 1- and 2-vector deletions of $\mathrm{Paley}(29)$ `(15, 30)` (**`+3.22e-03` and `+1.67e-03`**)

---

## Constructive Families Included

| Family | Construction | Certificate Type | Parameters $(d, N)$ |
|---|---|---|---|
| **LJCR $\mathbb{Z}_2^m$ Menón** | Walsh–Hadamard rows indexed by $\mathbb{Z}_2^m$ difference sets & complements ($m=4,6,8$) | `integer_frame` ($\{\pm 1\}^{d \times N}$) | $(6,16), (10,16), (28,64), (36,64), (120,256), (136,256)$ |
| **Steiner ETFs** | $\mathrm{BIBD}(v_0, k_0, 1)$ ($K_{4t}$ for $t=1..6$, $\mathrm{PG}(d, 2)$ for $d=2,3,4$) + Hadamard $H_{r+1}$ | `integer_frame` ($\{0, \pm 1\}^{d \times N}$) | $(6,16), (7,28), (28,64), (35,120), (66,144), (120,256), (155,496), (190,400), (276,576)$ |
| **Steiner Naimark Complements** | Naimark complements $(N-d, N)$ of all 9 Steiner ETFs via $M = -(W^T W - r I_N)$ | `seidel_srg` ($M^2 = aM + bI$) | $(10,16), (21,28), (36,64), (78,144), (85,120), (136,256), (210,400), (300,576), (341,496)$ |
| **Paley($q$)** | $\mathrm{Paley}(q)$ conference SRGs for prime powers $q \equiv 1 \pmod 4$, $5 \le q \le 257$ | `seidel_srg` ($M^2 = q I$) | $(\frac{q+1}{2}, q+1)$ for 32 prime powers ($N \in [6, 258]$) |
| **Symplectic $\mathrm{Sp}(2m, 2)$** | Non-orthogonality / orthogonality SRGs on $\mathbb{F}_2^{2m} \setminus \{0\}$ ($m=2,3,4$) | `seidel_srg` ($M^2 = aM + bI$) | $(6,16), (10,16), (28,64), (36,64), (120,256), (136,256)$ |
| **Orthogonal Polar $O^\pm(2m, 2)$** | Singular points of $Q^\pm$ on $\mathbb{F}_2^{2m}$ ($m=3,4$) | `seidel_srg` ($M^2 = aM + bI$) | $(7,28), (21,28), (15,36), (21,36), (35,120), (85,120), (51,136), (85,136)$ |
| **Orthogonal Array $\mathrm{OA}(q, \frac{q+1}{2})$** | Affine plane $\mathrm{AG}(2, q)$ parallel classes for $q \in \{3,5,7,9,11,13\}$ | `seidel_srg` ($M^2 = q^2 I$) | $(5,10), (13,26), (25,50), (41,82), (61,122), (85,170)$ |
| **Triangular $T(6)$** | Line graph of $K_6$ ($\mathrm{srg}(15, 8, 4, 4)$) | `seidel_srg` ($M^2 = 2M + 15I$) | $(6,16), (10,16)$ |

---

## Repository Layout

- `etfs/<d>x<N>_<family>.txt` — Normalized column-vector matrices ($d$ rows $\times$ $N$ space-separated columns, `%.17g` precision), ready for `numpy.loadtxt()`.
- `certificates/<d>x<N>_<family>.json` — Exact integer/rational algebraic certificates (`W` or `M`, `mu_sq_num/den`, `D_num/den`, `a`, `b`, `theta_ker`, `srg_params`).
- `beats/<d>x<N>_from_<N0>_<family>.txt` — Sub-frames obtained by vector deletion that strictly beat `grassTab.html`.
- `naimark_complements/` — Full Naimark complement index (`index.json`, `README.md`) across all 69 base ETFs.
- `scripts/build_real_etf_repo.py` — Deterministic generator + exact verifier + `grassTab.html` benchmark.
- `scripts/generate_naimark_complements.py` — Deterministic Naimark complement generator & `grassTab.html` checker.
- `scripts/verify_etfs.py` — Standalone zero-float stdlib-only verifier (`python3 -I -S`).
- `BENCHMARK_VS_GRASSTAB.md` — Full comparison table against Neil Sloane's `grassTab.html`.
- `sources/` — Cached primary mathematical tables and references.

---

## Naimark Complementation

Given a Real ETF $F \in \mathbb{R}^{d \times N}$ with unit-norm columns ($FF^T = \frac{N}{d} I_d$), its **Naimark complement** $\widetilde{F} \in \mathbb{R}^{(N-d) \times N}$ is realized by the orthogonal complement $\ker(F)$:
- Unnormalized Naimark Gram matrix: $\frac{N}{d} I_N - F^T F$ (norm $\sqrt{N/d - 1}$ per vector),
- Unit-normalized Naimark Gram matrix: $\frac{d}{N-d}\left(\frac{N}{d} I_N - F^T F\right) = \frac{N}{N-d}\left(I_N - \frac{d}{N} F^T F\right)$.

Running `scripts/generate_naimark_complements.py` adds the **9 Steiner Naimark complements** (including 4 new `(d, N)` pairs: `(78, 144)`, `(210, 400)`, `(300, 576)`, `(341, 496)`) as exact `seidel_srg` certificates and verifies that the remaining 60 base ETFs are already paired or self-dual in dimension ($N = 2d$).

**References & Acknowledgment:**
- M. A. Neumark, *On a representation of additive operator set functions*, C. R. (Doklady) Acad. Sci. URSS (N.S.) **41** (1943), 359–361.
- D. Han and D. R. Larson, *Frames, bases and group representations*, Mem. Amer. Math. Soc. **147** (2000), no. 697.
- *Linear and Multilinear Algebra*, Vol. 74, No. 4, pp. 541–547 ([arXiv:2504.09534](https://arxiv.org/abs/2504.09534)).
- We thank **Emily King** for suggesting Naimark complementation for this repository.

---

## Verification

```bash
# Run standalone zero-float verifier (stdlib only, no site-packages):
python3 -I -S scripts/verify_etfs.py

# Negative control (mutates a certificate and verifies loud exit code 1):
python3 -I -S scripts/verify_etfs.py --mutate
```

---

## Credits & Primary References

This repository builds directly on the foundational work of:
- **Matthew Fickus, John Jasper, Dustin G. Mixon, Jesse D. Peterson, Cody E. Watson** — *Equiangular tight frames with centroidal symmetry* ([arXiv:1509.04059](https://arxiv.org/abs/1509.04059))
- **Matthew Fickus, Dustin G. Mixon** — *Tables of the existence of equiangular tight frames* ([arXiv:1504.00253](https://arxiv.org/abs/1504.00253))
- **Emily J. King, John Jasper, Dustin G. Mixon** — *Game of Sloanes* ([github.com/gnikylime/GameofSloanes](https://github.com/gnikylime/GameofSloanes))
- **Andries E. Brouwer** — *Parameters of Strongly Regular Graphs* ([srgtab.html](https://aeb.win.tue.nl/graphs/srg/srgtab.html), `srgw.pdf`)
- **Dan Gordon** — *La Jolla Difference Set Repository* ([dmgordon.org/ljcr/](https://dmgordon.org/ljcr/))
- **Neil J. A. Sloane** — *Packings in Grassmannian Spaces* ([grassTab.html](https://neilsloane.com/grass/grassTab.html))
