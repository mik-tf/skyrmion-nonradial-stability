# Full Nonradial Linear Stability of the B=1 Skyrmion Hedgehog at Physical and Zero Pion Mass

Michaël Perreault (ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658))

Version 1.0.1, 2026-12-27.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25677140.svg)](https://doi.org/10.5281/zenodo.25677140)

Archived at [doi:10.5281/zenodo.25677140](https://doi.org/10.5281/zenodo.25677140).

This repository contains the research paper, plain-language companion introduction, publication figures, independent computer-assisted stability certificates (standalone zero-libm C99 and 400-bit Arb), 27-mode sabotage test suite, symbolic checks, and Lean 4 algebraic formalization establishing full nonradial linear (energetic) stability of the $B = 1$ $SU(2)$ Skyrmion hedgehog at both the conventional rounded physical pion mass calibration $m = 0.526 = 263/500$ (treated as an exact rational parameter) and the massless limit $m = 0$.

## Main result

For both $m = 0.526 = 263/500$ ($R_{\mathrm{tail}} = 16$) and $m = 0$ ($R_{\mathrm{tail}} = 64$), with nested exact dyadic shooting brackets $I_{\mathrm{Arb}} \Subset I_{\mathrm{C99}}$ defined in `code/witness_data.json`:

1. **Certified profile existence and tail asymptotics.** There exists a smooth $B = 1$ hedgehog profile $F : [0, \infty) \to [0, \pi]$ with $0 < F(r) < \pi$ and $F'(r) < 0$ for all $r > 0$, whose initial slope $-F'(0)$ lies in the open inner bracket $I_{\mathrm{Arb}} \Subset I_{\mathrm{C99}}$ and whose tail remains inside an outward-pointing corridor on $[R_{\mathrm{tail}}, \infty)$, obeying exact Yukawa decay ($m = 0.526$) or inverse-square dipole decay ($m = 0$). Every regular nonexiting shot in $I_{\mathrm{C99}}$ satisfies the C99 enclosures and stability conclusions, and every regular nonexiting shot in the nested inner bracket $I_{\mathrm{Arb}}$ is certified independently by both 400-bit Arb and standalone C99 (additionally satisfying the tighter Arb margins).
2. **Full nonradial linear stability and exact 6-dimensional kernel.** On the ambient tangent Sobolev space $\mathcal{H}_m = H^1(\mathbb{R}^3; T_{U_0} S^3)$ ($m > 0$) or $\mathcal{H}_0 \subset \dot{H}^1(\mathbb{R}^3; \mathbb{R}^4)$ ($m = 0$), the extended second variation $Q$ (defined by differentiation on smooth compactly supported tangent fields and unique continuous extension to $\mathcal{H}$) is nonnegative across all grand spins $K \ge 0$, all magnetic indices $-K \le m_K \le K$, and both parities, and $\ker Q$ is exactly the 6-dimensional space spanned by the three spatial translations and three relative rotations/isorotations (all lying in $H^1(\mathbb{R}^3; T_{U_0} S^3) \subset \mathcal{H}$ along each fixed profile). In the $K = 1$ translation sector, factoring out the translation zero modes yields a reduced scalar Hardy bound with certified global constant $\mu_1 \ge 3.500000$ (Arb on $I_{\mathrm{Arb}}$) and $\mu_1 \ge 3.400012$ (C99 on $I_{\mathrm{C99}}$) for $m = 0.526$, and $\mu_1 \ge 0.269813$ (Arb on $I_{\mathrm{Arb}}$) and $\mu_1 \ge 0.250000$ (C99 on $I_{\mathrm{C99}}$) for $m = 0$ (against a proved sharp exterior asymptotic limit of $1/3$).

This establishes linear (energetic) stability only; nonlinear orbital or asymptotic stability and global profile uniqueness are not claimed.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `skyrmion-nonradial-stability.pdf` | the research paper |
| `intro/intro.md`, `intro/can-a-knotted-pion-wobble-without-unravelling.pdf` | plain-language companion introduction |
| `code/` | standalone C99 certifier (`skyrmion_cert.c`, `iv.h`, `replay.sh`), 400-bit Arb certifier (`certify_arb.py`, `skprofile.py`), shared dyadic witness (`witness_data.json`, `witness_data.h`), SymPy reductions and checks (`identities.py`, `identities2.py`), 27-mode sabotage suite (`sabotage.py`), and figure generator (`generate_figures.py`) |
| `lean/` | Lean 4.36.0 project (`SkyrmionStability.lean`: 18 pointwise algebraic theorems starting from the sector expressions, zero `sorry`, standard axioms only) |
| `figures/` | three Okabe-Ito publication figures in PDF and PNG |
| `results/` | archived C99, UBSan, Arb, sabotage, and Lean verification receipts plus `SHA256SUMS` |
| `PROVENANCE.md` | commit history, authorship, AI disclosure, and unformalized-prose lemma inventory |

## Verification

Run from the repository root:

```
make check           # runs check-sympy, check-c99, check-arb, check-sabotage, verify-sums
make check-sympy     # exact SymPy reductions from E[U] and algebraic checks
make check-c99       # C99 -O0/-O2 disassembly/linkage audit + UBSan parity & empty stderr
make check-arb       # 400-bit Arb replay into build_arb/ + deterministic parity check
make check-sabotage  # builds C99 binary if needed; 2/2 C99 controls + 27/27 sabotage rejections
make verify-sums     # sha256sum -c results/SHA256SUMS (untouched by make check)
make figures         # regenerates all three figures from code/witness_data.json
make pdf             # compiles paper and intro PDFs via mdtexpdf
make lean            # builds Lean 4 project and runs leanchecker (requires elan)
```

The standalone C99 verifier (`code/skyrmion_cert.c`, `code/iv.h`) requires GCC/Clang on x86-64 with SSE2 for MXCSR directed rounding and compiles with `-std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`. Its `-O0` and `-O2` builds pass positive-controlled disassembly and dynamic-linkage audits (`fma=0`, `hwsqrt=0`, `x87=0`, `libm=0`) and runtime `MXCSR = 0x5f80`; its UBSan build (`-O1 -fsanitize=undefined -fno-sanitize-recover=all`) emits empty stderr and byte-identical stdout matching `-O0` and `-O2`.

The Lean 4.36.0 formalization (`lean/SkyrmionStability.lean`) starts from the radial sector expressions (not deriving them from $E[U]$, which is verified symbolically in `code/identities.py`) and kernel-checks 18 pointwise real-variable algebraic identities, completions of squares, the exact assembled $K = 0$ core interface, $L$-monotonicity from $L = 6$ to all $L \ge 6$, the massive tail corridor difference identities (the massless difference identity is checked in `code/identities2.py`), and pointwise assembly implications with zero `sorry` and standard axioms `[propext, Classical.choice, Quot.sound]` only. It does not link interval-arithmetic outputs into Lean, nor does it formalize calculus, ODE shooting, harmonic completeness, or Sobolev density (all proved analytically in the research paper and inventoried in `PROVENANCE.md`).

## Cite as

Michaël Perreault, *Full Nonradial Linear Stability of the B=1 Skyrmion Hedgehog at Physical and Zero Pion Mass*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The research paper, companion introduction, figures, and archived certificate receipts are licensed under CC BY 4.0 (`LICENSE-paper.md`). The accompanying code in `code/` and Lean 4 project in `lean/` are licensed under the MIT License (`LICENSE`).
