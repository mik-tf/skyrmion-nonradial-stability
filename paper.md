---
title: "Full Nonradial Linear Stability of the B=1 Skyrmion Hedgehog at Physical and Zero Pion Mass"
description: "A computer-assisted proof of full nonradial linear energetic stability and exact 6-dimensional kernel for the B=1 SU(2) Skyrmion hedgehog at both m = 0.526 and m = 0."
author: "Michaël Perreault"
date: "2026-12-27"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Nonradial linear stability of the B=1 Skyrmion"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove full nonradial linear (energetic) stability of the $B = 1$ $SU(2)$ Skyrmion hedgehog at both the rounded physical pion mass $m = 0.526 = 263/500$ (exact rational) and $m = 0$. For both masses, we prove existence of a smooth profile $F : [0, \infty) \to [0, \pi]$ inside nested exact dyadic shooting brackets $I_{\mathrm{Arb}} \Subset I_{\mathrm{C99}}$, show every regular nonexiting shot in $I_{\mathrm{C99}}$ remains in a certified outward-pointing tail corridor with exact Yukawa ($m = 0.526$) or inverse-square ($m = 0$) dipole decay, and prove that the extended second variation $Q$ of the Skyrme energy (extended continuously from $C_c^\infty$ tangent fields to $\mathcal{H}_m$ for $m > 0$ or $\mathcal{H}_0$ for $m = 0$) is nonnegative across all grand spins $K \ge 0$, magnetic indices $|m_K| \le K$, and both parities, with exact 6-dimensional kernel spanned by translations and relative rotations/isorotations. Using full 3D stationarity and $SO(3)_{\mathrm{diag}}$ harmonic decomposition, toroidal modes ($K \ge 1$) are nonnegative by inspection, the breathing mode ($K = 0$) is positive via a Jacobi dilation identity, all $K \ge 2$ ($L = K(K+1) \ge 6$) are certified together by a single completion of squares with affine diagonals and quadratic determinant in $L$, and $K = 1$ reduces, after factoring out translation zero modes, via a dyadic-rational globally $C^0$, piecewise-$C^1$ cubic Riccati witness to a global Hardy-weighted lower bound with $\mu_1 \ge 3.500000$ (Arb, $I_{\mathrm{Arb}}$) and $3.400012$ (in C99 on $I_{\mathrm{C99}}$) for $m = 0.526$, and for $m = 0$, $\mu_1 \ge 0.269813$ (Arb on $I_{\mathrm{Arb}}$, over $80\%$ of the proved sharp exterior limit $1/3$) and $0.250000$ (C99 on $I_{\mathrm{C99}}$). Independent 400-bit Arb and zero-libm C99 binary64 interval arithmetic (`-O0`/`-O2` audited for zero FMA, hardware square-root, x87, and `libm`, UBSan-parity verified) certify $I_{\mathrm{Arb}}$, backed by 2 C99 controls, a 27-mode sabotage suite, SymPy reductions, and 18 Lean 4 sector algebraic theorems. Nonlinear stability and global uniqueness are not claimed.

**Keywords.** Skyrme model, Skyrmion hedgehog, nonradial linear stability, computer-assisted proof, interval arithmetic, Hardy inequality, Lean 4.

**MSC 2020.** 35Q51 (primary); 35B35, 35P05, 65G20, 81T13 (secondary).

*Version 1.0.1, 2026-12-27. DOI: [10.5281/zenodo.25677140](https://doi.org/10.5281/zenodo.25677140). Research paper. The text and figures are licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## Physical and mathematical setting {#sec.setting}

In his nonlinear meson field theory of baryons, Skyrme [Sky61, Sky62] proposed modeling nucleons as topological solitons of an $SU(2)$-valued field $U : \mathbb{R}^3 \to SU(2)$ approaching the vacuum $I \in SU(2)$ at spatial infinity. In standard dimensionless Skyrme units with pion mass parameter $m \ge 0$, the static Skyrme energy functional is
$$E[U] = \int_{\mathbb{R}^3} \left[ \frac{1}{2} \mathrm{tr}(D) + \frac{1}{4}\left((\mathrm{tr}\, D)^2 - \mathrm{tr}(D^2)\right) + m^2 \left(1 - \frac{1}{2}\mathrm{Tr}(U)\right) \right] dx,$$
where $L_i = U^\dagger \partial_i U$ is the anti-Hermitian left-invariant $\mathfrak{su}(2)$ current ($L_i^\dagger = -L_i$),
$$D_{ij} = -\frac{1}{2}\mathrm{Tr}(L_i L_j) = \frac{1}{2}\mathrm{Tr}(L_i^\dagger L_j)$$
is the positive-semidefinite pullback strain tensor, and $\mathrm{tr}(D) = g^{ij} D_{ij}$, $\mathrm{tr}(D^2) = g^{ij} g^{kl} D_{ik} D_{jl}$ are spatial traces in Euclidean $\mathbb{R}^3$.

Identifying $SU(2) \cong S^3 \subset \mathbb{R}^4$ via $U = u_0 I + i \vec{u} \cdot \tau \leftrightarrow (u_0, \vec{u})$ with Pauli matrices $\tau_a$ satisfying $\mathrm{Tr}(\tau_a \tau_b) = 2\delta_{ab}$, the spherically symmetric baryon-number-one ($B = 1$) hedgehog ansatz is
$$U_0(x) = \exp\!\left(i F(r)\, \hat{x} \cdot \tau\right) = \cos F(r)\, I + i \sin F(r)\, \hat{x} \cdot \tau, \qquad r = |x|,\; \hat{x} = x / r,$$
where the radial profile $F : [0, \infty) \to [0, \pi]$ satisfies $F(0) = \pi$ and $F(\infty) = 0$. Throughout the mathematical exposition we reserve $x \in \mathbb{R}^3$ for the spatial point and set $S = \sin F$, $C = \cos F$, $G = F'$, and $\xi = S^2 / r^2$ (denoted `x` in the verification code). Direct evaluation yields $1 - \frac{1}{2}\mathrm{Tr}(U_0) = 1 - \cos F$ and reduced radial energy density $r^2\left[\frac{1}{2}(G^2 + 2\xi) + \frac{1}{2}(2 G^2 \xi + \xi^2) + m^2(1 - C)\right]$. Its Euler-Lagrange equation is
$$P_1 F'' + 2 r F' + 2 \sin F \cos F \left((F')^2 - 1 - \frac{\sin^2 F}{r^2}\right) = m^2 r^2 \sin F, \qquad P_1 = r^2 + 2\sin^2 F.$$

Adkins, Nappi and Witten [ANW83] quantized the massless hedgehog ($m = 0$) to compute static nucleon observables, and following Adkins and Nappi [AN84] the value $m = 0.526$ became the conventional rounded physical pion mass calibration in these units (treated here as the exact rational parameter $263/500$); Manton and Sutcliffe [MS04] give a comprehensive monograph account. On the analytical side, Esteban [Est86] together with her subsequent correction [Est04] proved by direct variational methods that the massless Skyrme functional attains an energy minimum in the $B = 1$ homotopy class, and McLeod and Troy [MT91] proved existence and uniqueness of the smooth radial hedgehog solution in the massless case. For dynamical and linear stability, Bizoń, Chmaj and Rostworowski [BCR07] gave numerical evidence for asymptotic relaxation in the corotational symmetry class, and Creek, Donninger, Schlag and Snelson [CDSS17] proved linear stability of the massless $B = 1$ Skyrmion under corotational (purely radial, $K = 0$) perturbations alongside new proofs of existence and the GGMT bound. Vibrational spectra around $B \ge 1$ Skyrmions, including nonradial multipoles at fixed pion mass $m = 1$, have been studied numerically by Gudnason and Halcrow [GH18].

**Prior art and what is new.** A literature search conducted in December 2026 across arXiv, Crossref, and published monographs [MS04] located rigorous linear stability proofs for the $B = 1$ Skyrmion only within the corotational (radial) symmetry reduction [CDSS17], and variational existence of a massless $B = 1$ minimizer [Est86, Est04] without identifying the minimizer with the hedgehog or establishing coercivity of its full nonradial second variation. (For [Est86], [Est04], [MT91], [ANW83], [AN84], [Sky61], [Sky62], [BCR07], [CDSS17], [GH18], and [MS04], bibliographic metadata and abstracts or secondary summaries were verified; full paywalled journal texts were not consulted.) What is new here is a complete computer-assisted proof of **full nonradial linear (energetic) stability** of the $B = 1$ hedgehog at both $m = 0.526 = 263/500$ and $m = 0$: we certify nonnegativity of the extended three-dimensional second variation across all grand spins $K \ge 0$, all magnetic indices, and both parities, identify its kernel as the exact 6-dimensional symmetry space, and establish a quantitative Hardy-weighted lower bound in the dipole $K = 1$ sector together with its sharp exterior asymptotic massless limit $1/3$.

## Function space, extended Hessian, and main theorem {#sec.main}

For a fixed smooth hedgehog profile $U_0 : \mathbb{R}^3 \to S^3 \subset \mathbb{R}^4$, write
$$H^1(\mathbb{R}^3; T_{U_0} S^3) := \left\{ v \in H^1(\mathbb{R}^3; \mathbb{R}^4) : v(x) \in T_{U_0(x)} S^3 \text{ a.e.} \right\}$$
for the tangent $H^1$ space along $U_0$, and define the ambient tangent Sobolev space $\mathcal{H}$ by
$$\mathcal{H}_m := H^1(\mathbb{R}^3; T_{U_0} S^3) \quad (m > 0),$$
$$\mathcal{H}_0 := \left\{ v \in \dot{H}^1(\mathbb{R}^3; \mathbb{R}^4) : v(x) \in T_{U_0(x)} S^3 \text{ a.e.} \right\} \quad (m = 0),$$
where $\dot{H}^1(\mathbb{R}^3; \mathbb{R}^4) = \overline{C_c^\infty(\mathbb{R}^3; \mathbb{R}^4)}^{\|\nabla \cdot\|_{L^2}} \hookrightarrow L^6(\mathbb{R}^3; \mathbb{R}^4) \cap L^2(\mathbb{R}^3, r^{-2}\,dx)$ enforces the homogeneous vacuum boundary condition at infinity in the Sobolev sense.

Direct differentiation along the normalized path $U_\varepsilon = (U_0 + \varepsilon v) / |U_0 + \varepsilon v|$ does not extend verbatim to arbitrary rough fields $v \in H^1(\mathbb{R}^3; T_{U_0} S^3)$: for instance, in a smooth orthonormal tangent frame on a ball away from the origin, taking the components of $v$ to be a smooth cutoff times $y / |y|$ (with $y$ measured from the ball center) gives $\nabla v \in L^2(\mathbb{R}^3)$, yet for every fixed $\varepsilon \ne 0$ the two angular singular values of $\nabla U_\varepsilon$ grow like $|\varepsilon| / (\sqrt{1 + \varepsilon^2}|y|)$ up to bounded terms, so the quartic Skyrme energy of $U_\varepsilon$ diverges like $\int \rho^{-2}\, d\rho$. Accordingly, we define the second variation first on smooth compactly supported tangent fields $v \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$ by
$$Q[v] := \left.\frac{d^2}{d\varepsilon^2}\right|_{\varepsilon=0} E\!\left[\frac{U_0 + \varepsilon v}{|U_0 + \varepsilon v|}\right] \qquad \left(v \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)\right),$$
where $U_\varepsilon$ is smooth and agrees with $U_0$ outside a compact set, and then extend $Q$ uniquely by continuity to all of $\mathcal{H}$ (using boundedness of $Q$ on $C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$ in the $\mathcal{H}$-norm, proved in Section \ref{sec.hardy}). At $U_0(x) = (\cos F(r), \sin F(r)\, \hat{x}) \in S^3 \subset \mathbb{R}^4$, we write $\hat{e}_F(x) := (-\sin F(r), \cos F(r)\, \hat{x}) \in T_{U_0(x)} S^3$ for the unit radial-profile tangent vector.

```{=latex}
\begin{theorem}[Certified profile existence and full nonradial linear stability]\label{thm:main}
```

For both the exact rational massive pion mass $m = 0.526 = 263/500$ ($m^2 = 69169/250000$, $R_{\mathrm{tail}} = 16$) and the massless limit $m = 0$ ($R_{\mathrm{tail}} = 64$), let $I_{\mathrm{Arb}} = [b_-^{\mathrm{Arb}}, b_+^{\mathrm{Arb}}] \Subset I_{\mathrm{C99}} = [b_-^{\mathrm{C99}}, b_+^{\mathrm{C99}}]$ be the nested exact dyadic shooting brackets defined in `code/witness_data.json` and listed in Tables 1 and 2 (exact widths $2^{-55} \subset 2^{-32}$ for $m = 0.526$, and $2^{-50} \subset 2^{-23}$ for $m = 0$). Then the following hold.

(1) **Certified profile existence, nonexiting enclosure, and exact tail asymptotics.** There exists a smooth $B = 1$ hedgehog profile $F : [0, \infty) \to [0, \pi]$ with $F(0) = \pi$, $F(\infty) = 0$, $0 < F(r) < \pi$, and $F'(r) < 0$ for all $r > 0$, whose initial slope $b^* = -F'(0)$ lies in the open inner bracket $(b_-^{\mathrm{Arb}}, b_+^{\mathrm{Arb}}) \subset (b_-^{\mathrm{C99}}, b_+^{\mathrm{C99}})$, which stays inside the certified outward-pointing tail corridor on $[R_{\mathrm{tail}}, \infty)$, and which satisfies exact Yukawa dipole decay
$$F(r) = A_m \left(\frac{m}{r} + \frac{1}{r^2}\right) e^{-mr} \left(1 + O\!\left(\frac{e^{-2mr}}{r^2}\right)\right) \qquad (m = 0.526)$$
or exact dipole decay
$$F(r) = A_0 r^{-2} \left(1 + O(r^{-4})\right) \qquad (m = 0)$$
with $A_m, A_0 > 0$. Moreover, every regular nonexiting $B = 1$ hedgehog shot with $-F'(0) \in I_{\mathrm{C99}}$ (that is, every smooth solution starting at $F(0) = \pi$ and $-F'(0) \in I_{\mathrm{C99}}$ with regular odd expansion at $r = 0$ satisfying $0 < F(r) < \pi$ and $F'(r) < 0$ for all $r > 0$) remains inside all C99 certified enclosures on $[0, R_{\mathrm{tail}}]$ and inside the tail corridor on $[R_{\mathrm{tail}}, \infty)$, and satisfies part (2) with the C99 margins below; every regular nonexiting shot with $-F'(0) \in I_{\mathrm{Arb}} \subset I_{\mathrm{C99}}$ is certified independently by both 400-bit Arb and standalone C99, and additionally satisfies the tighter Arb margins below.

(2) **Nonnegativity, reduced scalar Hardy bound, and exact 6-dimensional kernel.** Decompose any tangent perturbation $v \in \mathcal{H}$ into real $L^2(S^2)$-orthonormal vector spherical harmonics ($\int_{S^2} Y_{K, m_K}^2\,d\Omega = 1$, $K \ge 0$, $-K \le m_K \le K$, $L = K(K+1)$, $k = \sqrt{L}$):
$$v \longleftrightarrow \sum_{K \ge 0} \sum_{m_K = -K}^{K} \left[ a_{K, m_K}(r) Y_{K, m_K} \hat{e}_F + \sin F(r) \left( B_{K, m_K}(r) \nabla_{\mathbb{S}^2} Y_{K, m_K} + C_{t; K, m_K}(r)\, \hat{r} \times \nabla_{\mathbb{S}^2} Y_{K, m_K} \right) \right].$$
Then the extended quadratic form $Q[v]$ splits orthogonally across all $(K, m_K)$ and between toroidal ($C_t$) and radial-spheroidal ($a, B$) parities, with every $m_K \in \{-K, \dots, K\}$ sharing the identical $m_K = 0$ radial quadratic form:
(a) in the toroidal sector ($K \ge 1$), $Q_{c, K}[C_t] \ge 0$, vanishing iff $C_t \equiv 0$ ($K \ge 2$) or $C_t \equiv \mathrm{const}$ ($K = 1$, the three relative rotation/isorotation zero modes);
(b) in the breathing/radial sector ($K = 0$), $Q_0[a] > 0$ for every nonzero $a$ in the $K = 0$ form domain;
(c) in the grand-spin tail ($K \ge 2$, all $L \ge 6$ simultaneously), $Q_{ab, K}[a, B] > 0$ for every nonzero $(a, B)$ and every $K \ge 2$;
(d) in the translation sector ($K = 1$, $L = 2$), factoring out the translation zero modes via $a = F' \phi$, $B = \phi/r + w$ gives, on $C_c^\infty(0, \infty)$ and by closure on the $K = 1$ domain,
$$Q_{ab, 1}[a, B] \ge \int_0^\infty \Phi \left(\phi' + \frac{U w' + V w}{\Phi}\right)^2 dr + \mu_1 \int_0^\infty \sin^2 F(r)\, w(r)^2\, dr,$$
with strictly positive global margin $\mu_1 \ge 3.500000$ (Arb, on $I_{\mathrm{Arb}}$) and $\mu_1 \ge 3.400012$ (C99, on $I_{\mathrm{C99}}$) for $m = 0.526$, and $\mu_1 \ge 0.269813$ (Arb, on $I_{\mathrm{Arb}}$) and $\mu_1 \ge 0.250000$ (C99, on $I_{\mathrm{C99}}$) for $m = 0$ (against the sharp exterior asymptotic limit $1/3$ of Proposition \ref{prop:ceiling}); moreover, $Q_{ab, 1}[a, B] = 0$ iff $w \equiv 0$ and $\phi \equiv \mathrm{const}$ (the three translation zero modes).
Consequently, $Q[v] \ge 0$ for every $v \in \mathcal{H}$, and $\ker Q \subset \mathcal{H}$ is exactly the 6-dimensional space spanned by the three spatial translations $\partial_j U_0$ and three relative rotations/isorotations $v_{\mathrm{rot}, j} = -i\sin F(r)\,(\hat{e}_j \times \hat{x})\cdot\tau$ ($j = 1, 2, 3$), all six of which lie in the tangent Sobolev space $H^1(\mathbb{R}^3; T_{U_0} S^3) \subset \mathcal{H}$ along each fixed profile $U_0$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: results/arb_cert_results.json
-->

Theorem \ref{thm:main} establishes linear (energetic) stability of $U_0$ on $\mathcal{H}$; nonlinear orbital or asymptotic stability and bracket or global uniqueness of $F$ are not claimed. Because $Q$ satisfies both the continuity upper bound and the Gårding coercivity lower bound $Q[v] + C \|v\|_{L^2(\mathbb{R}^3)}^2 \ge c \|v\|_{H^1(\mathbb{R}^3)}^2$ ($c > 0$) on $H^1(\mathbb{R}^3; T_{U_0} S^3)$ (proved in Section \ref{sec.hardy} from the Dirichlet gradient term and the nonnegative rank-one quartic symbol via the squared-minors formula), $Q$ is closed on $H^1(\mathbb{R}^3; T_{U_0} S^3)$. For the Friedrichs self-adjoint realization of the closed nonnegative form $Q$ on $L^2(\mathbb{R}^3; T_{U_0} S^3)$ with form domain $H^1(\mathbb{R}^3; T_{U_0} S^3)$, zero is a 6-dimensional $L^2$ eigenvalue for both masses. When $m = 0$, there is moreover no unweighted $L^2(\mathbb{R}^3)$ spectral gap on $(\ker Q)^\perp$: fixing any nonzero $\phi \in C_c^\infty(1, 2)$, the rescaled $K = 0$ radial tangent fields $v_R(x) = R^{-3/2} \phi(|x|/R)\, \hat{e}_F(x) \in C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3) \cap (\ker Q)^\perp$ have constant norm $\|v_R\|_{L^2(\mathbb{R}^3)}^2 = 4\pi \int_1^2 \rho^2 \phi(\rho)^2\, d\rho > 0$ while $|\nabla v_R(x)| = O(R^{-5/2})$ on $\{R \le |x| \le 2R\}$ and $|\nabla U_0(x)| = O(R^{-3})$ yield $Q[v_R] = O(R^{-2}) \to 0$ as $R \to \infty$, so $0$ is not an isolated eigenvalue. Accordingly, the $K = 1$ estimate is a Hardy-weighted coercivity bound ($\int \sin^2 F(r)\, w^2\, dr$ with $\sin^2 F(r) \sim A_0^2 r^{-4}$) rather than an unweighted $L^2(\mathbb{R}^3)$ spectral gap, and no quotient-norm bound on $\mathcal{H} / \ker Q$ is claimed beyond the explicit completed-square inequality in Theorem \ref{thm:main}.

# Stationarity, harmonic decomposition, and exact operator identities {#sec.identities}

## Full 3D stationarity, $SO(3)_{\mathrm{diag}}$ equivariance, and zonal reduction {#sec.so3}

Let $SO(3)_{\mathrm{diag}} \subset SO(3)_{\mathrm{space}} \times SO(3)_{\mathrm{iso}}$ act on $SU(2)$-valued fields by simultaneous spatial rotation $x \mapsto R x$ and target isorotation $(R \cdot U)(x) := \tilde{R} U(R^{-1} x) \tilde{R}^\dagger$, where $\tilde{R} \in SU(2)$ covers $R \in SO(3)$. Because $\tilde{R}((R^{-1}\hat{x}) \cdot \tau)\tilde{R}^\dagger = \hat{x} \cdot \tau$, simultaneous rotations leave $U_0(x)$ pointwise invariant. By contrast, relative rotations holding space fixed while rotating the target ($U \mapsto \tilde{R} U \tilde{R}^\dagger$) act nontrivially on $U_0$ and generate the three nonzero toroidal $K = 1$ rotational/isorotational zero-mode fields
$$v_{\mathrm{rot}, j}(x) = \frac{i}{2}[\tau_j, U_0(x)] = -i \sin F(r)\, (\hat{e}_j \times \hat{x}) \cdot \tau \qquad (j = 1, 2, 3),$$
equivalently the real tangent pairs $(0, -\sin F(r)(\hat{e}_j \times \hat{x}))$ in $\mathbb{R}^4$, corresponding to $C_t \equiv \mathrm{const}$ in the three $K = 1$ magnetic components $m_K \in \{-1, 0, 1\}$.

**Full 3D stationarity and path independence.** We first verify that a smooth solution $F$ of the radial Euler-Lagrange equation makes $U_0$ a critical point of the full three-dimensional Skyrme functional $E$. For any $v \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$, the first variation $\delta E[U_0](v) := \left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} E[(U_0 + \varepsilon v)/|U_0 + \varepsilon v|]$ is a continuous linear functional invariant under $SO(3)_{\mathrm{diag}}$ (since $E[R \cdot U] = E[U]$ and $R \cdot U_0 = U_0$). Averaging over normalized Haar measure $dR$ on $SO(3)$ gives
$$\delta E[U_0](v) = \delta E[U_0](\bar{v}), \qquad \bar{v}(x) := \int_{SO(3)} \tilde{R}\, v(R^{-1} x)\, \tilde{R}^\dagger\, dR \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3).$$
At each $x \ne 0$, the stabilizer $SO(2) \subset SO(3)_{\mathrm{diag}}$ fixes $\hat{x}$ and rotates $\hat{x}^\perp \subset \mathbb{R}^3$ without nonzero fixed vectors, so the $\mathbb{R}^3$ component of $\bar{v}(x)$ is parallel to $\hat{x}$. Tangency to $S^3$ at $U_0(x) = (\cos F(r), \sin F(r)\,\hat{x})$ forces $\bar{v}(x) = \bar{a}(r) \hat{e}_F(x)$ for a smooth compactly supported radial function $\bar{a}(r)$ with $\bar{a}(0) = 0$ (at $r = 0$, $U_0(0) = (-1, 0)$ has $T_{U_0(0)} S^3 = \{0\} \times \mathbb{R}^3$, which contains no nonzero $SO(3)$-invariant vector, so $\bar{v}(0) = 0$ and $\bar{a}(r) = O(r)$). Evaluating along the radial curve $U_\varepsilon(x) = (\cos(F(r) + \varepsilon \bar{a}(r)), \sin(F(r) + \varepsilon \bar{a}(r))\,\hat{x})$ gives
$$\delta E[U_0](\bar{v}) = 4\pi \left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} \int_0^\infty e_{\mathrm{rad}}(r, F + \varepsilon \bar{a}, F' + \varepsilon \bar{a}')\, dr = 0$$
by integration by parts (the boundary term at $r = 0$ vanishes since $P_1 \bar{a} = O(r^3)$) and the radial Euler-Lagrange equation (verified in `code/identities.py`, check `0b`). Hence $\delta E[U_0](v) = 0$ for every $v \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$, and by continuity for every $v \in \mathcal{H}$.

Full stationarity has two immediate consequences. First, for any smooth $S^3$-valued path $U_\varepsilon$ agreeing with $U_0$ outside a compact set with $U_\varepsilon = U_0 + \varepsilon v + \frac{1}{2}\varepsilon^2 w + O(\varepsilon^3)$, the normal component $w^\perp = -|v|^2 U_0$ is fixed uniquely by $|U_\varepsilon|^2 \equiv 1$, while the tangential component $w^\top \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$ contributes $\delta E[U_0](w^\top) = 0$ to $\left.\frac{d^2}{d\varepsilon^2}\right|_{\varepsilon=0} E[U_\varepsilon]$. Therefore $\left.\frac{d^2}{d\varepsilon^2}\right|_{\varepsilon=0} E[U_\varepsilon]$ depends only on $v$ and agrees with $Q[v]$ along both the normalized path and the spherical-angle coordinate path used below. Second, along any smooth finite-energy symmetry orbit $U_\varepsilon$ (translations $U_0(x + \varepsilon \hat{e}_j)$ or target isorotations $e^{i\varepsilon \tau_j/2} U_0 e^{-i\varepsilon \tau_j/2}$), $E[U_\varepsilon] \equiv E[U_0]$, and the second-order tangential acceleration $w^\top \in H^1(\mathbb{R}^3; T_{U_0} S^3)$ satisfies $\delta E[U_0](w^\top) = 0$, justifying $Q[v_{\mathrm{sym}}] = 0$ in Section \ref{sec.kernel}.

**Harmonic decomposition and $H^1$ convergence.** At each fixed $r > 0$, identifying $T_{U_0(x)} S^3 = \mathbb{R}\hat{e}_F(x) \oplus (\{0\} \times T_{\hat{x}} S^2)$ decomposes $L^2(S^2; T_{U_0} S^3)$ under the unitary action of $SO(3)_{\mathrm{diag}}$ into irreducible spin-$K$ representations ($K \ge 0$, dimension $2K + 1$) spanned by the real $L^2(S^2)$-orthonormal vector spherical harmonics ($\int_{S^2} Y_{K, m_K} Y_{K', m'_{K'}}\, d\Omega = \delta_{K K'} \delta_{m_K m'_{K'}}$, $L = K(K+1)$): radial harmonics $Y_{K, m_K} \hat{e}_F$ of parity $(-1)^K$ ($K \ge 0$), spheroidal harmonics $L^{-1/2} \nabla_{\mathbb{S}^2} Y_{K, m_K}$ of parity $(-1)^K$ ($K \ge 1$), and toroidal harmonics $L^{-1/2} \hat{r} \times \nabla_{\mathbb{S}^2} Y_{K, m_K}$ of parity $(-1)^{K+1}$ ($K \ge 1$). Because $SO(3)_{\mathrm{diag}}$ acts unitarily on $L^2(\mathbb{R}^3; \mathbb{R}^4)$ and commutes with the Euclidean gradient $\nabla$ (via the tensor-product representation on $\mathbb{R}^3 \otimes \mathbb{R}^4$), Schur's lemma implies that distinct $(K, m_K)$ subspaces are mutually orthogonal in both $L^2(\mathbb{R}^3; \mathbb{R}^4)$ and $\dot{H}^1(\mathbb{R}^3; \mathbb{R}^4)$. Consequently, for every $v \in \mathcal{H}$ (and in particular every $v \in C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3)$), the harmonic partial sums $v^{(N)} = \sum_{K=0}^N \sum_{m_K = -K}^K v_{K, m_K}$ converge strongly to $v$ in $\mathcal{H}$.

Both $E[U]$ and $U_0$ are invariant under $SO(3)_{\mathrm{diag}}$ and under simultaneous spatial-target inversion $(x, U) \mapsto (-x, U^\dagger)$ (which fixes $U_0$ because $\exp(i F(r)(-\hat{x})\cdot\tau) = U_0(x)^\dagger$). Therefore the continuous symmetric bilinear form $Q(u, v) = \frac{1}{4}(Q[u+v] - Q[u-v])$ on $\mathcal{H}$ commutes with $SO(3)_{\mathrm{diag}}$ and parity. By Schur's lemma, polarization, and strong $\mathcal{H}$-convergence $v^{(N)} \to v$, distinct grand spins $K \ne K'$, distinct magnetic indices $m_K \ne m'_{K'}$ in any real orthonormal basis of the spin-$K$ representation, and opposite parities (toroidal versus radial-spheroidal) are $Q$-orthogonal, and every magnetic index $m_K \in \{-K, \dots, K\}$ shares the identical zonal ($m_K = 0$) radial quadratic form normalized by $\int_{S^2} Y_{K, 0}^2\, d\Omega = 1$:
$$Q[v] = \lim_{N \to \infty} Q[v^{(N)}] = \sum_{K \ge 0} \sum_{m_K = -K}^{K} \left( Q_{ab, K}[a_{K, m_K}, B_{K, m_K}] + Q_{c, K}[C_{t; K, m_K}] \right),$$
with $Q_{c, 0} \equiv 0$ and $Q_{ab, 0}[a, 0] = Q_0[a]$.

**Zonal coordinate reduction and angular integrals.** To evaluate $Q_{ab, K}$ and $Q_{c, K}$ for fixed $K \ge 1$ (and $K = 0$ with $B = C_t = 0$), take the axisymmetric zonal harmonic $Y(\theta) := Y_{K, 0}(\theta)$ normalized by $\langle Y^2 \rangle := \int_{S^2} Y^2\, d\Omega = 2\pi \int_0^\pi Y(\theta)^2 \sin\theta\, d\theta = 1$, satisfying Legendre's equation
$$Y'' + \cot\theta\, Y' + L Y = 0 \qquad (L = K(K+1)),$$
with $Y'(\theta) = O(\sin\theta)$ at the poles $\theta = 0, \pi$ (so $Y'(\theta)/\sin\theta$ is smooth on $S^2$). In target spherical angles $(F_{\mathrm{tgt}}, \Theta_{\mathrm{tgt}}, \Phi_{\mathrm{tgt}})$ on $S^3$ (metric $dF_{\mathrm{tgt}}^2 + \sin^2 F_{\mathrm{tgt}}(d\Theta_{\mathrm{tgt}}^2 + \sin^2\Theta_{\mathrm{tgt}}\, d\Phi_{\mathrm{tgt}}^2)$), the hedgehog is $(F(r), \theta, \varphi)$ and for $a, B, C_t \in C_c^\infty(0, \infty)$ the smooth coordinate path
$$F_\varepsilon = F(r) + \varepsilon a(r) Y(\theta), \qquad \Theta_\varepsilon = \theta + \varepsilon B(r) Y'(\theta), \qquad \Phi_\varepsilon = \varphi + \varepsilon C_t(r) \frac{Y'(\theta)}{\sin\theta}$$
has initial velocity $v = a Y \hat{e}_F + \sin F(r)(B Y' \hat{\theta} + C_t Y' \hat{\varphi}) = a Y \hat{e}_F + \sin F(r)(B \nabla_{\mathbb{S}^2} Y + C_t\, \hat{r} \times \nabla_{\mathbb{S}^2} Y)$ (since $\hat{r} \times \hat{\theta} = \hat{\varphi}$ and $|\partial_\varphi| = \sin\theta$). Expanding the Skyrme energy density to order $\varepsilon^2$ along this path (`code/identities.py`, checks `1a`-`1c`) expresses $Q[v]$ as a linear combination of exactly five angular integrals, each evaluated directly from Legendre's equation and integration by parts with vanishing boundary terms at $\theta = 0, \pi$:
1. $\langle Y^2 \rangle = 1$ by normalization;
2. $\langle (Y')^2 \rangle = -2\pi \int_0^\pi Y (\sin\theta\, Y')'\, d\theta = L \langle Y^2 \rangle = L$;
3. $\langle Y Y'' + \cot\theta\, Y Y' \rangle = \langle Y(Y'' + \cot\theta\, Y') \rangle = -L \langle Y^2 \rangle = -L$;
4. $\langle \cot\theta\, Y' Y'' \rangle = 2\pi \int_0^\pi \cos\theta\, Y' Y''\, d\theta = 2\pi \left[\frac{1}{2}\cos\theta (Y')^2\right]_0^\pi + \frac{1}{2} \cdot 2\pi \int_0^\pi (Y')^2 \sin\theta\, d\theta = \frac{1}{2}\langle (Y')^2 \rangle = \frac{L}{2}$;
5. squaring Legendre's equation gives $(Y'')^2 + \cot^2\theta\,(Y')^2 = L^2 Y^2 - 2\cot\theta\, Y' Y''$, so integrating over $S^2$ yields the integrated Hessian norm
$$\langle (Y'')^2 + \cot^2\theta\, (Y')^2 \rangle = L^2 \langle Y^2 \rangle - 2 \langle \cot\theta\, Y' Y'' \rangle = L^2 - L = L(L - 1).$$
Substituting these five exact integrals yields the radial quadratic forms in Lemma \ref{lem:identities}(1)-(2).

## Radial quadratic forms and completions of squares {#sec.radial}

Set $S = \sin F$, $C = \cos F$, $G = F'$, $\xi = S^2 / r^2$, $P_1 = r^2 + 2S^2$, $P_2 = r^2 + S^2$, and
$$s_0 = m^2 r^2 C + 2 G^2 - 4 G^2 S^2 + 2 + 6 \xi - 4 S^2 - \frac{8 S^4}{r^2}.$$
The reduction from $E[U]$ to items 1 and 2 of Lemma \ref{lem:identities} and the symbolic evaluation formulas in `code/certfun.py` are verified by symbolic algebra in `code/identities.py` and `code/identities2.py`. Starting from those radial sector expressions (not deriving them from $E[U]$), the pointwise real-variable algebraic identities in items 1 through 5 below modulo $S^2 + C^2 = 1$ and the profile ODE $P_1 F'' = m^2 r^2 S - 2 r G - 2 S C (G^2 - 1 - \xi)$ are also kernel-checked independently in Lean 4 (`lean/SkyrmionStability.lean`, zero `sorry`).

```{=latex}
\begin{lemma}[Exact sector identities and completions of squares]\label{lem:identities}
```

Let $F$ satisfy the profile equation on $(0, \infty)$ with $S > 0$ and $G < 0$. On compactly supported smooth radial amplitudes in $C_c^\infty(0, \infty)$, the following exact representations hold.

(1) **Toroidal sector ($K \ge 1$, $L = K(K+1) \ge 2$):**
$$Q_{c, K}[C_t] = L \int_0^\infty \left[ P_2 S^2 (C_t')^2 + (L - 2)(1 + G^2) S^2 C_t^2 \right] dr.$$

(2) **Radial-spheroidal matrix form ($K \ge 1$, $y = (a, k S B)^T$, $k = \sqrt{L}$):**
$$Q_{ab, K}[a, B] = \int_0^\infty \left( y'^T P y' + 2 y'^T R y + y^T S_L y \right) dr, \qquad P = \mathrm{diag}(P_1, P_2),$$
$$R = \begin{pmatrix} 4 C G S & -2 G k S \\ -G k S & -C G P_2 / S \end{pmatrix}, \qquad S_L = \begin{pmatrix} s_0 + L(1+\xi) & -C k(G^2 + 4\xi + 2) \\ -C k(G^2 + 4\xi + 2) & (L-2)(1+G^2) + L \xi + C^2 G^2 P_2 / S^2 \end{pmatrix}.$$

(3) **Grand-spin tail completion ($K \ge 2$, $L \ge 6$):** With symmetric multiplier $W = \begin{pmatrix} 4 C G S & -\frac{3}{2} k G S \\ -\frac{3}{2} k G S & -C G P_2 / S \end{pmatrix}$,
$$Q_{ab, K}[a, B] = \int_0^\infty \left| P^{-1/2}\!\left(P y' + (R - W) y\right) \right|^2 dr + \int_0^\infty y^T M_L y\, dr,$$
where $M_L = S_L - W' - (W - R)^T P^{-1}(W - R) = \begin{pmatrix} A + L\alpha & k d \\ k d & B + L\beta \end{pmatrix}$ has $L$-independent entries
$$\alpha = 1 + \xi \frac{4(1+\xi) - G^2}{4(1+\xi)}, \qquad \beta = 1 + \xi + G^2 \frac{4 + 7\xi}{4(1 + 2\xi)} \ge 1,$$
$$A = s_0 - (4 C G S)', \qquad B = -2(1+G^2) + \frac{C^2 G^2 P_2}{S^2} + \left(\frac{C G P_2}{S}\right)', \qquad d = -C(G^2 + 4\xi + 2) + \frac{3}{2}(G S)'.$$
Consequently,
$$\det M_L = \det M_6 + (L - 6) q'(6) + (L - 6)^2 \alpha \beta, \qquad q'(6) = 12 \alpha \beta + A \beta + B \alpha - d^2.$$
Whenever $G^2 < 4(1+\xi)$ (so $\alpha \ge 1$), $A + 6\alpha > 0$, $\det M_6 > 0$, and $q'(6) > 0$ at $r$, we have $M_L(r) \succ 0$ for every $L \ge 6$ simultaneously. For diagnostic display on the origin and core, we define $L_{\mathrm{crit}}(r)$ to be the larger real root of $\det M_L(r) = \alpha\beta L^2 + (A\beta + B\alpha - d^2)L + AB = 0$ when its discriminant is nonnegative, with sentinel convention $L_{\mathrm{crit}}(r) = -1$ when the discriminant is strictly negative (so $\det M_L(r) > 0$ for all $L \in \mathbb{R}$).

(4) **Breathing sector ($K = 0$) and core assembly:** Let $h = -r G > 0$ and $J = S F'' + C(G^2 - \xi) + \frac{1}{2} m^2 r^2$. Then $H_0 h := -(P_1 h' + 4 C G S h)' + 4 C G S h' + s_0 h = 4 S J$, so substituting $a = h \psi$ gives
$$Q_0[a] = \int_0^\infty \left( P_1 h^2 (\psi')^2 + 4 S J h \psi^2 \right) dr.$$
In the core variables $M = r^2$, $T = S^2$, $\xi = T/M$, $g = -r G / S$, with $H = (J - \frac{1}{2}m^2 M)/\xi = (2g + 2C(1 + \xi - g^2 \xi) + m^2 M)/(1 + 2\xi) + C(g^2 - 1)$, we have the exact identity
$$\frac{J}{T} = \frac{H}{M} + \frac{m^2 M}{2 T}.$$

(5) **Translation factorization and Riccati completion ($K = 1$, $L = 2$):** Substituting $a = G \phi$ and $B = \phi / r + w$ (valid since $G < 0$ everywhere) and integrating by parts the total derivatives $(T_1 \phi^2 + T_2 \phi w)'$ and $-2(UV/\Phi) w w' = -((UV/\Phi) w^2)' + (UV/\Phi)' w^2$ gives
$$Q_{ab, 1}[a, B] = \int_0^\infty \Phi \left(\phi' + \frac{U w' + V w}{\Phi}\right)^2 dr + \int_0^\infty \left(p (w')^2 + q w^2\right) dr,$$
where $\Phi = P_1 G^2 + 2 P_2 \xi > 0$, $U = 2 P_2 S^2 / r$, $V = 2 S^2(1 + \xi - G^2)$, $p = 2 P_2 S^2 P_1 G^2 / \Phi > 0$, and $q = 4 S^4 / r^2 - V^2 / \Phi + (UV/\Phi)'$. For any globally $C^0$, piecewise-$C^1$ witness $z(r)$ with $W = p(C G / S + z(r)/r)$,
$$\int_0^\infty \left(p (w')^2 + q w^2\right) dr = \int_0^\infty p \left(w' + \frac{W}{p} w\right)^2 dr + \int_0^\infty S^2 E_1(r) w^2\, dr, \qquad E_1 = \frac{q + W' - W^2 / p}{S^2} \quad \text{a.e. on } (0, \infty),$$
with zero boundary or interior jump terms because $W$ is continuous on $(0, \infty)$ and $w \in C_c^\infty(0, \infty)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.identities
label: PROVED
-->

*Proof of Lemma \ref{lem:identities}.* Items 1 and 2 follow from the zonal angular reduction of Section \ref{sec.so3} (`code/identities.py`, checks `1a`-`1d`). Items 3 through 5 are exact algebraic rearrangements modulo $S^2 + C^2 = 1$ and the profile ODE, followed by integration by parts on $C_c^\infty(0, \infty)$ where all boundary terms vanish identically. In item 5, continuity of $z(r)$ across every knot implies continuity of $W(r) w(r)^2$, so piecewise integration by parts of $(W w^2)'$ telescopes to zero and the identity holds with $E_1$ defined away from the finite set of slope-jump knots (hence a.e. on $(0, \infty)$). Starting from the radial sector expressions of items 1 and 2, the pointwise real-variable algebraic identities in items 1 through 5 (including `k0_core_J_over_T_identity`, with `k1_translation_factorization` keeping the mixed $-2(UV/\Phi) w w'$ term prior to integration by parts) are kernel-checked in `lean/SkyrmionStability.lean` and verified symbolically in `code/identities.py` and `code/identities2.py`. $\square$

## Sharp exterior asymptotic $1/3$ limit for the massless $K = 1$ scalar form {#sec.ceiling}

Before describing the numerical certificates, we prove that for $m = 0$ the exterior asymptotic limit of the reduced $K = 1$ scalar Rayleigh quotient is exactly $1/3$, establishing $1/3$ as a sharp asymptotic upper ceiling on any global Hardy constant $\mu_1$ (without claiming global equality on $(0, \infty)$).

```{=latex}
\begin{proposition}[Sharp massless exterior Hardy limit and global ceiling]\label{prop:ceiling}
```

Let $m = 0$, and let $F$ be any smooth profile satisfying the dipole asymptotics $S(r) = A_0 r^{-2}(1 + O(r^{-4}))$ and $G(r) = -2 A_0 r^{-3}(1 + O(r^{-4}))$ with $A_0 > 0$. Then
$$\lim_{R \to \infty} \inf_{w \in C_c^\infty(R, \infty) \setminus \{0\}} \frac{\int_R^\infty (p (w')^2 + q w^2)\, dr}{\int_R^\infty S^2 w^2\, dr} = \frac{1}{3},$$
and consequently
$$\inf_{w \in C_c^\infty(0, \infty) \setminus \{0\}} \frac{\int_0^\infty (p (w')^2 + q w^2)\, dr}{\int_0^\infty S^2 w^2\, dr} \le \frac{1}{3}.$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.ceiling
label: PROVED
-->

*Proof of Proposition \ref{prop:ceiling}.* To avoid differentiating any big-$O$ asymptotic error in $UV / \Phi$, we first integrate the $(UV/\Phi)' w^2$ term in $q = 4 S^4 / r^2 - V^2 / \Phi + (UV/\Phi)'$ back by parts for any $w \in C_c^\infty(R, \infty)$ ($R > 0$):
$$\int_R^\infty (p (w')^2 + q w^2)\, dr = \int_R^\infty \left[ p (w')^2 + \left(\frac{4 S^4}{r^2} - \frac{V^2}{\Phi}\right) w^2 - 2 \frac{UV}{\Phi} w w' \right] dr.$$
Direct algebraic substitution of $S(r) = A_0 r^{-2}(1 + O(r^{-4}))$ and $G(r) = -2 A_0 r^{-3}(1 + O(r^{-4}))$ into Lemma \ref{lem:identities}(5) (using $\Phi = 6 A_0^2 r^{-4}(1 + O(r^{-4}))$, $U = 2 A_0^2 r^{-3}(1 + O(r^{-4}))$, $V = 2 A_0^2 r^{-4}(1 + O(r^{-4}))$) gives
$$p(r) = \frac{4}{3} A_0^2 r^{-2}(1 + \epsilon_1(r)), \qquad \frac{4 S^4}{r^2} - \frac{V^2}{\Phi} = -\frac{2}{3} A_0^2 r^{-4}(1 + \epsilon_2(r)), \qquad \frac{UV}{\Phi} = \frac{2}{3} A_0^2 r^{-3}(1 + \epsilon_3(r)),$$
with $|\epsilon_j(r)| \le C r^{-4}$ ($j = 1, 2, 3$) for all sufficiently large $r$.

For any $w \in C_c^\infty(R, \infty)$, change variables to $\tau = \ln r \in (\ln R, \infty)$ ($dr = r\, d\tau$) and set $w(r) = r^{3/2} v(\tau)$ with $v \in C_c^\infty(\ln R, \infty)$, so $w' = r^{1/2}(\frac{3}{2} v + v_\tau)$ and $w w' dr = r^3(\frac{3}{2} v^2 + v v_\tau)\, d\tau$. Since $\int_{\ln R}^\infty v v_\tau\, d\tau = \frac{1}{2}\int_{\ln R}^\infty (v^2)_\tau\, d\tau = 0$, we have the exact identities
$$\int_R^\infty r^{-2} (w')^2\, dr = \int_{\ln R}^\infty \left(\frac{9}{4} v^2 + v_\tau^2\right) d\tau, \qquad \int_R^\infty r^{-3} w w'\, dr = \frac{3}{2} \int_{\ln R}^\infty v^2\, d\tau, \qquad \int_R^\infty r^{-4} w^2\, dr = \int_{\ln R}^\infty v^2\, d\tau.$$
Thus the leading terms combine to
$$A_0^2 \int_{\ln R}^\infty \left[ \frac{4}{3}\left(\frac{9}{4} v^2 + v_\tau^2\right) - \frac{2}{3} v^2 - 2 \cdot \frac{2}{3} \cdot \frac{3}{2} v^2 \right] d\tau = A_0^2 \int_{\ln R}^\infty \left(\frac{1}{3} v^2 + \frac{4}{3} v_\tau^2\right) d\tau.$$
Bounding the error integrands on $(R, \infty)$ by $|\epsilon_j(r)| \le C R^{-4}$ and $|v v_\tau| \le \frac{1}{2}(v^2 + v_\tau^2)$ yields a constant $C_1 > 0$ such that for all sufficiently large $R$ and every $w \in C_c^\infty(R, \infty)$,
$$\int_R^\infty (p (w')^2 + q w^2)\, dr \ge A_0^2 \left(\frac{1}{3} - C_1 R^{-4}\right) \int_{\ln R}^\infty v^2\, d\tau + A_0^2 \left(\frac{4}{3} - C_1 R^{-4}\right) \int_{\ln R}^\infty v_\tau^2\, d\tau \ge A_0^2 \left(\frac{1}{3} - C_1 R^{-4}\right) \int_{\ln R}^\infty v^2\, d\tau.$$
Since $\int_R^\infty S^2 w^2\, dr = A_0^2(1 + O(R^{-4})) \int_{\ln R}^\infty v^2\, d\tau$, the exterior infimum over $C_c^\infty(R, \infty) \setminus \{0\}$ satisfies the lower bound $\ge \frac{1}{3} - O(R^{-4})$ as $R \to \infty$.

For the matching upper bound, fix $\chi \in C_c^\infty(-1, 1) \setminus \{0\}$, and for $L > \ln R$ define $v_L(\tau) = \chi((\tau - 2L)/L)$ and $w_L(r) = r^{3/2} v_L(\ln r) \in C_c^\infty(R, \infty)$ (with $\mathrm{supp}(w_L) \subset [e^L, e^{3L}] \subset (R, \infty)$). Because $\int v_{L, \tau}^2\, d\tau / \int v_L^2\, d\tau = O(L^{-2})$ and $r \ge e^L$ on $\mathrm{supp}(w_L)$, the same expansion gives
$$\frac{\int_R^\infty (p (w_L')^2 + q w_L^2)\, dr}{\int_R^\infty S^2 w_L^2\, dr} = \frac{1}{3} + \frac{4}{3} \frac{\int v_{L, \tau}^2\, d\tau}{\int v_L^2\, d\tau} + O(e^{-4L}) = \frac{1}{3} + O(L^{-2}) \longrightarrow \frac{1}{3}$$
as $L \to \infty$. Together the lower and upper limits prove that the exterior infimum tends to $1/3$ as $R \to \infty$, and since $C_c^\infty(R, \infty) \subset C_c^\infty(0, \infty)$ the global infimum on $(0, \infty)$ is at most $1/3$. $\square$

Our 400-bit Arb certificate achieves $\mu_1 \ge 0.269813$, capturing $80.9\%$ of this sharp asymptotic ceiling.

# Profile existence, first-exit shooting, and exact asymptotics {#sec.profile}

## Origin contraction, local holomorphic germ, and global continuation {#sec.origin}

Near $r = 0$, introduce $M = r^2 \in [0, 1/16]$, $q(M) = -F'(r)$, $s(M) = \sin F(r) / r$, and $c(M) = -\cos F(r)$, with derivation $D = r \frac{d}{dr} = 2 M \frac{d}{dM}$. The profile ODE transforms to the regular-singular system
$$(1 + 2 s^2) D q = -2 q - 2 s c (q^2 - 1 - s^2) - m^2 M s, \qquad D s = c q - s, \qquad D c = -M s q,$$
with initial condition $u(0) = (q(0), s(0), c(0)) = (b, b, 1)$. Expanding formally to degree $N_O - 1$ ($N_O = 40$ in Arb, $N_O = 20$ in C99) yields a unique polynomial jet $p(M; b)$ whose coefficients are rational functions of $b$ and $m^2$ (with $j$-th recurrence determinant $2j(2j + 3) > 0$ for all $j \ge 1$). Writing $u(M) = p(M; b) + M^{N_O} e(M)$ reduces the system to the Volterra-type fixed-point equation
$$e(M) = T_b(e)(M) := \frac{1}{2 N_O} \int_0^1 F_{\mathrm{rem}}\!\left(M \tau^{1/N_O}, e\!\left(M \tau^{1/N_O}\right); b\right) d\tau,$$
where $F_{\mathrm{rem}}(M, e; b)$ is rational in $(M, e, b)$ with denominator $1 + 2 s^2$.

```{=latex}
\begin{lemma}[Origin contraction, local holomorphic germ, circle conservation, and global continuation]\label{lem:origin}
```

Suppose on a real box $E \subset \mathbb{R}^3$ and shooting bracket $b \in [b_-, b_+]$ that $1 + 2 s^2 > 0$ throughout $[0, 1/16] \times E \times [b_-, b_+]$, that $T_b$ maps the closed ball $C([0, 1/16]; E)$ strictly into its interior, and that the uniform sup-norm Jacobian bound satisfies $\mathrm{contr} := \sup \frac{1}{2 N_O} \|\partial_e F_{\mathrm{rem}}\|_\infty < 1$. Then:

(1) For each $b \in [b_-, b_+]$, there exists a unique continuous fixed point $e(\cdot; b) \in C([0, 1/16]; E)$, which extends to a real-analytic germ at $M = 0$ jointly holomorphic in $(M, b)$ near $(0, b_0)$ for every $b_0 \in [b_-, b_+]$.

(2) Along this solution, $c(M)^2 + M s(M)^2 \equiv 1$ on $[0, 1/16]$, hence $S(r)^2 + C(r)^2 \equiv 1$ on $[0, 1/4]$ and globally on its maximal interval of existence.

(3) Every solution starting at $(S, C, G)(r_0)$ with $r_0 > 0$ and $S(r_0)^2 + C(r_0)^2 = 1$ continues real-analytically (with $C^\infty$ dependence on $b$ on every compact $[r_0, R] \subset (0, \infty)$) to all of $(0, \infty)$ without finite-radius blowup.

(4) Every smooth $B = 1$ hedgehog solution with $F(0) = \pi$ and $-F'(0) = b \in [b_-, b_+]$ (having regular odd expansion at $r = 0$) coincides with this certified branch on $[0, 1/4]$ and hence on all of $(0, \infty)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.origin
label: PROVED
-->

*Proof of Lemma \ref{lem:origin}.* On the real interval $[0, 1/16]$, the verified real interval bounds imply that $T_b$ is a uniform strict contraction on $C([0, 1/16]; E)$ with factor $\mathrm{contr} < 1$, giving a unique continuous fixed point $e(\cdot; b)$ depending smoothly on $b \in [b_-, b_+]$ by the parametrized Banach contraction theorem. To obtain real-analyticity at $M = 0$ without invoking a global complex disk of radius $1/16$, evaluate the fixed-point equation at $M = 0$: for any $b_0 \in [b_-, b_+]$, the point $e_0 = e(0; b_0) \in E$ satisfies $e_0 = \frac{1}{2 N_O} F_{\mathrm{rem}}(0, e_0; b_0)$ and $\frac{1}{2 N_O} \|\partial_e F_{\mathrm{rem}}(0, e_0; b_0)\|_\infty \le \mathrm{contr} < 1$. Since $F_{\mathrm{rem}}(M, e; b)$ is rational with $1 + 2 s^2$ nonvanishing at $(0, e_0, b_0)$, it extends holomorphically to a complex neighborhood of $(0, e_0, b_0)$. By continuity, there exist sufficiently small radii $\delta_M, \delta_e, \delta_b > 0$ such that for every complex $b$ with $|b - b_0| < \delta_b$, $T_b$ maps the closed ball of bounded holomorphic functions $f : \{|M| < \delta_M\} \to \overline{B_{\mathbb{C}^3}(e_0, \delta_e)}$ into itself as a strict contraction. Uniform Picard iteration yields a unique holomorphic germ $e_{\mathrm{hol}}(M; b)$ near $(0, b_0)$, jointly holomorphic in $(M, b)$, which coincides with the certified real solution on $[0, \delta_M]$ by uniqueness of the real continuous fixed point.

For item 2, the origin equations give $2 M \frac{d}{dM}(c^2 + M s^2) = 2 c(-M s q) + 2 M s^2 + 2 M s(c q - s) = 0$. Since $c(0)^2 + 0 \cdot s(0)^2 = 1$, we obtain $c(M)^2 + M s(M)^2 \equiv 1$ on $[0, 1/16]$, i.e., $S(r)^2 + C(r)^2 \equiv 1$ on $[0, 1/4]$; for $r > 0$, $(S^2 + C^2)' = 2 S(C G) + 2 C(-S G) = 0$, preserving $S^2 + C^2 \equiv 1$ on the maximal interval of existence.

For item 3, along any solution of the profile ODE on $(0, \infty)$ with $S^2 + C^2 = 1$, direct differentiation (checked in `code/identities.py`, check `0c`) yields the identity
$$\frac{d}{dr}\!\left(\frac{1}{2} P_1 G^2\right) = -r G^2 + 2 S C G (1 + \xi) + m^2 r^2 S G.$$
On any finite positive-radius interval $[r_0, R] \subset (0, \infty)$, we have $P_1 = r^2 + 2 S^2 \ge r_0^2 > 0$, $|S| \le 1$, $|C| \le 1$, $0 \le \xi = S^2/r^2 \le r_0^{-2}$, and $-r G^2 \le 0$. Applying absolute bounds to the forcing terms gives
$$\frac{d}{dr}\!\left(\frac{1}{2} P_1 G^2\right) \le \left(2(1 + r_0^{-2}) + m^2 R^2\right)|G| \le \frac{2(1 + r_0^{-2}) + m^2 R^2}{r_0} \sqrt{P_1 G^2}.$$
Hence $Y(r) := \sqrt{1 + P_1(r) G(r)^2}$ satisfies $Y'(r) \le (2(1 + r_0^{-2}) + m^2 R^2) / r_0$ on $[r_0, R]$, preventing blowup of $|G|$ on every compact $[r_0, R] \subset (0, \infty)$. Because $(S, C)$ stays on the unit circle and $P_1 \ge r^2 > 0$, the regular real-analytic ODE continues globally to all of $(0, \infty)$ with $C^\infty$ dependence on $b$ on every compact subinterval.

For item 4, if $F$ is any smooth hedgehog solution with $F(0) = \pi$ and $-F'(0) = b \in [b_-, b_+]$, then $u(M) = (-F'(r), \sin F(r)/r, -\cos F(r))$ is smooth in $M = r^2$ near $0$, so the recurrence uniquely determines its Taylor polynomial $p(M; b)$ of degree $N_O - 1$ and its limiting remainder $e(0) = \lim_{M \to 0^+} (u(M) - p(M; b))/M^{N_O}$. By the local contraction at $M = 0$, $e(0)$ must equal $e(0; b) \in E$, so on a sufficiently small $[0, \delta]$ the remainder lies in $E$ and satisfies $e = T_b(e)$, forcing $u(M)$ to coincide with the certified branch on $[0, \delta]$ and hence on all of $(0, \infty)$ by Picard-Lindelof uniqueness and item 3. $\square$

## Outward-pointing tail corridor and Lyapunov boundedness {#sec.corridor}

Write $t = 1/r$, $T = S^2 = \sin^2 F$, $C = \sqrt{1 - T}$, $g = -F'/S$, and $u = -r F'/S = g / t$. Along any solution of the profile ODE, the identity from the proof of Lemma \ref{lem:origin} reads
$$\frac{d}{dr}\!\left(\frac{1}{2} P_1 G^2\right) = -r G^2 + 2 S C G (1 + \xi) + m^2 r^2 S G < 0 \qquad (r > 0,\; S > 0,\; C > 0,\; G < 0).$$
Hence while $S > 0$, $C > 0$, and $G < 0$ on $[r_1, r_2)$, $|G(r)| \le \sqrt{P_1(r_1)} |G(r_1)| / r_1$ stays uniformly bounded and $T$ is strictly decreasing (since $T' = -2 C g T < 0$).

On $[R_{\mathrm{tail}}, \infty)$, we define an **outward-pointing (repelling) tail corridor** in which $S > 0$, $C = \sqrt{1 - T} > 0$, $0 < T \le T_0 < 1/2$, and either $|g - g_0(1/r)| \le \delta_g$ ($m = 0.526$, $R_{\mathrm{tail}} = 16$, $T_0 = 10^{-8}$, $\delta_g = 10^{-3}$, where $g_0(t) = m + t + t^2/(m + t)$ satisfies $g_0'(r) = g_0^2 - 2 t g_0 - m^2 - 2 t^2$) or $|u - 2| \le \delta_u$ ($m = 0$, $R_{\mathrm{tail}} = 64$, $T_0 = 10^{-5}$, $\delta_u = 10^{-3}$).

```{=latex}
\begin{lemma}[Repelling tail corridor exits]\label{lem:corridor}
```

Suppose on $[R_{\mathrm{tail}}, \infty)$ with $0 < T \le T_0$ and $C = \sqrt{1 - T}$ the following certified inequalities hold uniformly:
(a) for $m = 0.526$: $g_0(t) - \delta_g > t > 0$, $(g - g_0)'|_{g_0 + \delta_g} \ge c_1 > 0$, $\partial_g g'|_{g_0 + \delta_g} \ge c_2 > 0$, $(g - g_0)'|_{g_0 - \delta_g} < 0$, $g'|_{g_0 - \delta_g} \le -c < 0$, and $g'|_{g = 0} \le -c < 0$;
(b) for $m = 0$: $2 - \delta_u > 1$, $(r u')|_{2 + \delta_u} \ge c_1 > 0$, $\partial_u (r u')|_{2 + \delta_u} \ge c_2 > 0$, $(r u')|_{2 - \delta_u} \le -c < 0$, and $(r u')|_{u = 0} \le -c < 0$.
Then any trajectory with $S(r_1) > 0$, $T(r_1) = S(r_1)^2 \le T_0$, $C(r_1) > 0$, and $G(r_1) < 0$ (equivalently $g(r_1) = -G(r_1)/S(r_1) > 0$) at some $r_1 \ge R_{\mathrm{tail}}$ that lies above the upper corridor boundary exits transversely at $S(r_*) = 0$ with $G(r_*) < 0$ at some finite $r_* > r_1$, whereas any such trajectory below the lower corridor boundary exits transversely at $G(r_*) = 0$ with $S(r_*) > 0$, $C(r_*) > 0$ at some finite $r_* > r_1$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.corridor
label: PROVED
-->

*Proof of Lemma \ref{lem:corridor}.* The explicit sign hypotheses $S(r_1) > 0$, $C(r_1) > 0$, and $G(r_1) < 0$ distinguish $(S, G)$ from $(-S, -G)$ (which share the same $(T, C, g)$) and ensure $C = +\sqrt{1 - T}$. Both production verifiers check $S > 0$, $C > 0$, $G < 0$, and $T < T_0$ separately at entry before applying this lemma. In both mass cases, the differential equation for $g$ (respectively $r u'$) is a strictly convex quadratic in $g$ (respectively $u$) with leading coefficient $C(1 + \frac{2\xi}{1+2\xi}) \ge \sqrt{1 - T_0} > 0$. While $S > 0$, $C > 0$, $G < 0$ (so $T$ decreases in $(0, T_0]$ and $C$ increases in $[\sqrt{1 - T_0}, 1]$):
1. Above the upper boundary, quadratic convexity yields $(g - g_0)' \ge c_1 + c_2 y + \sqrt{1 - T_0}\, y^2$ for $y = g - (g_0 + \delta_g) \ge 0$ (and identically for $r u'$ in $\tau = \ln r$). Hence $y$ cannot return to $0$ and blows up to $+\infty$ at a finite radius $r_* < \infty$. Because $|G(r)|$ is uniformly bounded by the Lyapunov inequality, $g = -G/S \to +\infty$ forces $S(r_*) = 0$ and $C(r_*) = 1$. Since $(0, 1, 0)$ is an equilibrium of the regular ODE at $r_* > 0$, IVP uniqueness forces $G(r_*) < 0$, so $S'(r_*) = G(r_*) < 0$ is a transverse first exit across $S = 0$.
2. Below the lower boundary, convexity on $[0, g_0 - \delta_g]$ (respectively $[0, 2 - \delta_u]$) yields $g' \le -c < 0$ (respectively $r u' \le -c < 0$) everywhere on the interval, so $g$ (respectively $u$) reaches $0$ at a finite $r_* > r_1$ while $S(r_*) > 0$ and $C(r_*) > 0$, giving $G(r_*) = 0$ and $P_1 G'(r_*) = 2 S C (1 + \xi) + m^2 r_*^2 S > 0$, a transverse first exit across $G = 0$. $\square$

The repelling corridor therefore acts as a sharp separator on $[R_{\mathrm{tail}}, \infty)$: any trajectory leaving it cannot return and must cross either $S = 0$ or $G = 0$ transversely in finite radius.

## Transverse first-exit shooting and exact tail asymptotics {#sec.shooting}

Both verifiers certify over their respective propagated brackets ($I_{\mathrm{Arb}}$ in 400-bit Arb and the enclosing $I_{\mathrm{C99}}$ by contiguous slices in C99) that $S(r; b) > 0$ and $G(r; b) < 0$ for all $r \in (0, R_{\mathrm{tail}}]$, and that $C(R_{\mathrm{tail}}; b) > 0$ and $T(R_{\mathrm{tail}}; b) < T_0$ (so $C > 0.999$). For any bracket $[b_-, b_+]$ on which these core bounds hold, define the first-exit radius
$$r_*(b) := \sup\left\{ R \ge R_{\mathrm{tail}} : S(r; b) > 0 \text{ and } G(r; b) < 0 \text{ for all } r \in (0, R] \right\} \in [R_{\mathrm{tail}}, \infty].$$
Since $C' = -S G > 0$ on $[R_{\mathrm{tail}}, r_*(b))$, we have $C(r; b) \ge C(R_{\mathrm{tail}}; b) > 0$ throughout $[R_{\mathrm{tail}}, r_*(b)]$. At any finite first exit $r_*(b) < \infty$, Lemma \ref{lem:origin}(3) extends $(S, C, G)$ smoothly past $r_*(b)$, and IVP uniqueness at $r_*(b) > 0$ precludes $S(r_*) = G(r_*) = 0$. Consequently, the finite-exit parameter set partitions into two **disjoint** sets:
$$U_S = \{ b \in [b_-, b_+] : r_*(b) < \infty,\; S(r_*(b); b) = 0,\; G(r_*(b); b) < 0 \},$$
$$U_G = \{ b \in [b_-, b_+] : r_*(b) < \infty,\; G(r_*(b); b) = 0,\; S(r_*(b); b) > 0 \}.$$
At $r_*(b)$, $S'(r_*) = G(r_*) < 0$ on $U_S$ and $P_1 G'(r_*) = 2 S C(1 + \xi) + m^2 r_*^2 S > 0$ on $U_G$; by transversality and smooth dependence on $b$ (Lemma \ref{lem:origin}), both $U_S$ and $U_G$ are **open** in $[b_-, b_+]$.

Figure \ref{sec.fig1} displays numerical DOP853 illustrations of the profiles across their radial certification regimes and of the two transverse first-exit mechanisms.

![Hedgehog profiles and illustrative shooting geometry (DOP853 numerical plots). (a) Profiles $F(r)$ for $m = 0.526$ (solid blue, $R_{\mathrm{tail}} = 16$) and $m = 0$ (dashed vermilion, $R_{\mathrm{tail}} = 64$), with separate shading for the shared origin $[0, 1/4]$, shared core $[1/4, 16]$, intermediate band $[16, 64]$ (massive tail corridor; massless core), and shared tail region $[64, \infty)$. (b) Illustrative DOP853 trajectories at $m = 0.526$ displaced by $\pm 0.006$ from a binary64 reference slope $b_0$ (well outside the narrow certified brackets and exiting before $r = 16$), depicting the two transverse first-exit mechanisms ($F' = 0$ turning up vs. $F = 0$ crossing zero).](figures/fig1_profiles_and_shooting.pdf){#sec.fig1 width=92%}

<!-- audio-description
Two-panel plot on logarithmic and linear horizontal scales. Panel (a) shows the hedgehog profile curves F(r) descending monotonically from pi at r = 0 to 0 at infinity for m = 0.526 (solid blue, tail at r = 16) and m = 0 (dashed vermilion, tail at r = 64), over four shaded bands marking the origin, core, intermediate region, and shared tail. Panel (b) shows three trajectories for m = 0.526: the reference curve approaches zero smoothly, while b0 - 0.006 turns upward at an orange circle where F' = 0 and b0 + 0.006 crosses zero at a purple square where F = 0.
-->

Both verifiers implement a strict three-state first-exit shooter that preserves the competing sign while seeking a crossing, fails immediately as undecided if the competing sign is lost, and checks $S > 0$, $C > 0$, $G < 0$, $T < T_0$ before invoking Lemma \ref{lem:corridor}. In 400-bit Arb, opposite exits are certified for both the narrow inner endpoint pair $(b_-^{\mathrm{Arb}}, b_+^{\mathrm{Arb}})$ and the outer pair $(b_-^{\mathrm{C99}}, b_+^{\mathrm{C99}})$; standalone C99 independently certifies opposite exits for $(b_-^{\mathrm{C99}}, b_+^{\mathrm{C99}})$ and covers all of $I_{\mathrm{C99}}$ by contiguous slices. By connectedness of $I_{\mathrm{Arb}} \Subset I_{\mathrm{C99}}$, there exists $b^* \in (b_-^{\mathrm{Arb}}, b_+^{\mathrm{Arb}}) \setminus (U_G \cup U_S)$. Every regular nonexiting solution with $-F'(0) \in I_{\mathrm{C99}}$ remains inside the C99 enclosures on $[0, R_{\mathrm{tail}}]$ and cannot leave the repelling corridor on $[R_{\mathrm{tail}}, \infty)$, while every regular nonexiting shot in the nested inner bracket $I_{\mathrm{Arb}}$ additionally remains inside the 400-bit Arb enclosures.

```{=latex}
\begin{proposition}[Exact Yukawa and dipole tail asymptotics]\label{prop:asymp}
```

Let $F$ be any nonexiting solution with $-F'(0) \in I_{\mathrm{C99}}$, remaining inside the tail corridor on $[R_{\mathrm{tail}}, \infty)$.

(1) For $m = 0.526$ ($R_{\mathrm{tail}} = 16$), there exists $A_m > 0$ such that
$$F(r) = A_m \left(\frac{m}{r} + \frac{1}{r^2}\right) e^{-mr} \left(1 + O\!\left(\frac{e^{-2mr}}{r^2}\right)\right), \qquad F'(r) = -A_m \left(\frac{m^2}{r} + \frac{2m}{r^2} + \frac{2}{r^3}\right) e^{-mr} \left(1 + O(T(r))\right).$$

(2) For $m = 0$ ($R_{\mathrm{tail}} = 64$), there exists $A_0 > 0$ such that
$$F(r) = A_0 r^{-2} \left(1 + O(r^{-4})\right), \qquad F'(r) = -2 A_0 r^{-3} \left(1 + O(r^{-4})\right).$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.asymp
label: PROVED
-->

*Proof of Proposition \ref{prop:asymp}.* For $m = 0.526$, inside the corridor $g \ge g_0(1/r) - \delta_g > m - \delta_g$ and $C \ge \sqrt{1 - T_0}$, so $T' = -2 C g T \le -2\gamma T$ with $\gamma = \sqrt{1 - T_0}(m - \delta_g) > 0.52$, giving $T(r) \le T(R_{\mathrm{tail}}) e^{-2\gamma(r - R_{\mathrm{tail}})}$. Setting $e(r) = g(r) - g_0(1/r)$ ($|e| \le \delta_g$), the exact difference identity (checked in `code/identities2.py` and in Lean 4 as `massive_tail_corridor_identity`) gives
$$e'(r) = a(r) e(r) + \rho(r), \qquad a(r) = 2(g_0(1/r) - 1/r) + e(r) \ge 2m - \delta_g > 1.05,$$
with $|\rho(r)| \le K_1 T(r)$ uniformly in the corridor. Writing $A(r) = \int_{R_{\mathrm{tail}}}^r a(s)\, ds$ (so $A(s) - A(r) \ge a_0(s - r)$ with $a_0 = 2m - \delta_g > 0$) and integrating $(e^{-A(s)} e(s))' = e^{-A(s)} \rho(s)$ backward from $\infty$ (using boundedness of $e$ and monotonicity of $T$) gives
$$e(r) = -\int_r^\infty e^{-(A(s) - A(r))} \rho(s)\, ds \implies |e(r)| \le \frac{K_1}{a_0} T(r) = O(T(r)).$$
Because $-g_0(1/r) = \frac{d}{dr}\ln\!\left((\frac{m}{r} + \frac{1}{r^2})e^{-mr}\right)$, the ratio $H(r) := S(r) / \left((\frac{m}{r} + \frac{1}{r^2})e^{-mr}\right)$ satisfies
$$\frac{H'(r)}{H(r)} = -C g + g_0 = \frac{T}{1 + C} g - e(r) = O(T(r)) \in L^1([R_{\mathrm{tail}}, \infty)).$$
Integrating from $r$ to $\infty$ yields a limit $A_m > 0$ with $S(r) = A_m(\frac{m}{r} + \frac{1}{r^2})e^{-mr}(1 + O(T(r)))$, and substituting $T(r) = S(r)^2 = O(e^{-2mr}/r^2)$ together with $F = \arcsin S = S + O(S^3)$ and $F' = -g S$ gives item 1.

For $m = 0$, inside the corridor $u \ge 2 - \delta_u = 1.999$ and $C \ge \sqrt{1 - T_0}$, so $r T' = -2 C u T \le -2\alpha T$ with $\alpha = \sqrt{1 - T_0}(2 - \delta_u) > 1.99$, giving $T(r) \le T(R_{\mathrm{tail}})(r / R_{\mathrm{tail}})^{-2\alpha}$. Setting $\tau = \ln r$ and $e(\tau) = u(e^\tau) - 2$, the exact massless difference identity checked symbolically in `code/identities2.py` gives
$$e_\tau = a(\tau) e + \rho_0(\tau), \qquad a(\tau) = 3 + e(\tau) \ge 3 - \delta_u = 2.999, \qquad |\rho_0(\tau)| \le K_0 T(e^\tau).$$
Backward integration from $\tau = \infty$ yields $|e(\tau)| \le \frac{K_0}{3 - \delta_u} T(e^\tau) = O(T(e^\tau))$. Then $\frac{d}{d\tau}\ln(r^2 S) = 2 - C u = 2 - (1 - \frac{T}{1 + C})(2 + e) = O(T(e^\tau)) \in L^1([\ln R_{\mathrm{tail}}, \infty))$, yielding $A_0 > 0$ with $S(r) = A_0 r^{-2}(1 + O(r^{-4}))$, $F(r) = A_0 r^{-2}(1 + O(r^{-4}))$, and $F'(r) = -2 A_0 r^{-3}(1 + O(r^{-4}))$. $\square$

# Global stability, cutoff density, and kernel identification {#sec.density}

## Exact dyadic piecewise-cubic $K = 1$ witness {#sec.witness}

To eliminate every transcendental function from the computer-assisted certificates, the $K = 1$ Riccati witness $z(r)$ in Lemma \ref{lem:identities}(5) is constructed as a globally $C^0$, piecewise-$C^1$ Hermite cubic spline on exact dyadic knots $1/4 = r_0 < r_1 < \dots < r_M = R_{\mathrm{tail}}$ ($M = 48$ pieces for $m = 0.526$; $M = 64$ pieces for $m = 0$), extended by constants $z(r) = z_{\mathrm{left}}$ on $[0, 1/4]$ ($z_{\mathrm{left}} = -9573/65536$ massive, $157074/65536$ massless) and $z(r) = z_{\mathrm{right}} = 1/2$ on $[R_{\mathrm{tail}}, \infty)$. Every knot, value, and Hermite slope is an exact dyadic rational with denominator dividing $2^{16}$, hence bit-exact in IEEE 754 binary64. The spline is $C^1$ across all interior knots $r_1, \dots, r_{M-1}$ and $C^0$ at the two boundary joins $r_0 = 1/4$ and $r_M = R_{\mathrm{tail}}$ (where the one-sided core slopes are $-1061583/65536$ and $-102219/32768$ for $m = 0.526$, and $-355691/65536$ and $-3/32768$ for $m = 0$). Both production verifiers check exact continuity at every knot before evaluating $E_1(r)$.

Figure \ref{sec.fig2} illustrates the core behavior of the $K = 0$ positivity quantities and the simultaneous $K \ge 2$ barrier $L_{\mathrm{crit}}(r) < 6$ along numerical reference profiles over $[1/4, R_{\mathrm{tail}}]$.

![Illustrative core behavior of the $K = 0$ and $K \ge 2$ margins on $[1/4, R_{\mathrm{tail}}]$ (DOP853 plots). (a) Scaled breathing-sector Jacobi quantity on the core: $J/S^2$ for $m = 0.526$ (solid blue, Arb core minimum $\ge 0.544362$, clipped vertically above $250$, reaching $1.46 \times 10^{11}$ at $r = 16$) and $r^2 J/S^2$ for $m = 0$ (dashed vermilion, core minimum $\ge 0.029562$; note $r^2 J/S^2 \to 0$ as $r \to 0^+$, while $J/r^2 > 0$ is certified separately on $[0, 1/4]$). (b) Grand-spin tail ($K \ge 2$) on the core: $L_{\mathrm{crit}}(r)$ (using the sentinel $-1$ where $\det M_L$ has no real roots, visible for $m = 0.526$ beyond $r \approx 2.1$) stays below the $L = 6$ barrier, while $\lambda_{\min}(M_6)$ stays strictly positive (massive curve clipped vertically above $10.6$, reaching $72.8$ at $r = 16$; massless curve unclipped).](figures/fig2_k0_k2_margins.pdf){#sec.fig2 width=92%}

<!-- audio-description
Two-panel logarithmic-x plot on the core interval [1/4, R_tail]. Panel (a) shows the breathing-sector Jacobi quantities J/S^2 (massive, solid blue, minimum annotated at least 0.544) and r^2 J/S^2 (massless, dashed vermilion, minimum annotated at least 0.02956), both strictly positive across the core. Panel (b) shows L_crit(r) for both masses staying well below the horizontal L = 6 barrier line (dropping to the sentinel -1 for m = 0.526 beyond r about 2.1), while the lowest eigenvalue lambda_min(M_6) stays strictly above zero for both masses.
-->

Figure \ref{sec.fig3} displays the exact dyadic cubic Riccati witness $z(r)$ and illustrates the resulting pointwise core residual $E_1(r)$ alongside the sharp asymptotic ceiling $1/3$ on any uniform global massless constant $\mu_1$ (Proposition \ref{prop:ceiling}).

![Exact dyadic cubic $K = 1$ witness and illustrative core residual $E_1(r)$. (a) Globally $C^0$, piecewise-$C^1$ Hermite cubic witness $z(r)$ on $48$ dyadic pieces for $m = 0.526$ (solid blue) and $64$ dyadic pieces for $m = 0$ (dashed vermilion), joining continuously to $z_{\mathrm{right}} = 1/2$ on the tail. (b) Pointwise Riccati residual $E_1(r)$ on the core $(1/4, R_{\mathrm{tail}})$ (unclipped) compared with the proved sharp ceiling $1/3$ (dotted green) on any uniform global massless constant $\mu_1$ (Arb certifies global $\mu_1 \ge 3.500000$ massive and $\mu_1 \ge 0.269813$ massless on $I_{\mathrm{Arb}}$).](figures/fig3_k1_witness_and_hardy.pdf){#sec.fig3 width=92%}

<!-- audio-description
Two-panel plot of the K = 1 Riccati witness and core residual. Panel (a) shows the piecewise-cubic witness z(r) for m = 0.526 (solid blue, 48 pieces) and m = 0 (dashed vermilion, 64 pieces), both joining continuously to the horizontal line z_right = 1/2 at the tail boundary. Panel (b) shows the positive pointwise core residual E_1(r) on a log-log scale for both masses, with the massive curve well above 3.5 and the massless curve remaining above 0.28 on the core against the dotted green horizontal ceiling line at 1/3.
-->

Figures \ref{sec.fig2} and \ref{sec.fig3} illustrate the core profiles qualitatively; rigorous global separation from zero across the origin $[0, 1/4]$, core $[1/4, R_{\mathrm{tail}}]$, and infinite tail $[R_{\mathrm{tail}}, \infty)$ is established by the interval certificates in Section \ref{sec.cert}.

## Form continuity and 3D Hardy cutoff density {#sec.hardy}

In Cartesian coordinates on $S^3 \subset \mathbb{R}^4$, the smooth hedgehog $U_0 \in C^\infty(\mathbb{R}^3; S^3)$ satisfies $|\nabla U_0(x)|^2 = F'(r)^2 + 2\sin^2 F(r) / r^2 \in L^\infty(\mathbb{R}^3)$, with exponential decay for $m = 0.526$ and $|\nabla U_0(x)| = O(r^{-3})$ for $m = 0$ by Proposition \ref{prop:asymp}. Expanding the quadratic and quartic Skyrme integrands on $v \in C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$ produces a symmetric quadratic form whose gradient-squared coefficients are bounded globally by $C(1 + |\nabla U_0|^2) \in L^\infty(\mathbb{R}^3)$, whose gradient-field cross terms are bounded by $C(|\nabla U_0| + |\nabla U_0|^3)$, and whose zero-order terms are bounded by $C(|\nabla U_0|^2 + |\nabla U_0|^4 + m^2)$ (which decay like $O(r^{-4})$ when $m = 0$). Using Cauchy-Schwarz and, for $m = 0$, the 3D Hardy inequality $\int_{\mathbb{R}^3} |v|^2 r^{-2}\, dx \le 4 \int_{\mathbb{R}^3} |\nabla v|^2\, dx$, we obtain $|Q[v]| \le C_m (\|\nabla v\|_{L^2}^2 + \|v\|_{L^2}^2)$ on $\mathcal{H}_m$ ($m > 0$) and $|Q[v]| \le C_0 \|\nabla v\|_{L^2}^2$ on $\mathcal{H}_0$ ($m = 0$). Hence $Q$ extends uniquely by continuity from $C_c^\infty(\mathbb{R}^3; T_{U_0} S^3)$ to a bounded symmetric quadratic form on $\mathcal{H}$. Moreover, $Q$ satisfies the Gårding coercivity lower bound $Q[v] + C \|v\|_{L^2(\mathbb{R}^3)}^2 \ge c \|v\|_{H^1(\mathbb{R}^3)}^2$ ($c > 0$) on $H^1(\mathbb{R}^3; T_{U_0} S^3)$, so $Q$ is closed on $H^1(\mathbb{R}^3; T_{U_0} S^3)$. Indeed, extending the second-variation integrand smoothly to $\mathbb{R}^4$-valued fields (preserving its quadratic gradient terms, or working locally in a smooth orthonormal tangent frame), the Dirichlet term contributes $|\xi|^2 |\eta|^2$ to the Legendre-Hadamard principal symbol while the quartic Skyrme term $\frac{1}{4}((\mathrm{tr}\, D)^2 - \mathrm{tr}(D^2)) = \frac{1}{2} \sum_{i < j} |\partial_i U \wedge \partial_j U|^2$ has nonnegative rank-one principal symbol $\sum_{i < j} |\eta \wedge (\xi_i \partial_j U_0 - \xi_j \partial_i U_0)|^2 \ge 0$ (since $\partial_i v \wedge \partial_j v$ vanishes on rank-one derivatives $\xi \otimes \eta$), so the smooth bounded profile coefficients give the standard Gårding inequality on $\mathbb{R}^3$ and hence on $H^1(\mathbb{R}^3; T_{U_0} S^3)$. In radial harmonic amplitudes, the kinetic weights of $Q$ are $P_1 (a')^2 + L P_2 S^2 (B')^2 + L P_2 S^2 (C_t')^2$, where $P_2 S^2 = (r^2 + S^2) S^2 \sim b^2(1 + b^2) r^4$ near $r = 0$.

```{=latex}
\begin{lemma}[Cutoff density of smooth compactly supported tangent fields]\label{lem:density}
```

The space $C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3)$ is dense in $\mathcal{H}_m$ ($m > 0$) and in $\mathcal{H}_0$ ($m = 0$).

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.density
label: PROVED
-->

*Proof of Lemma \ref{lem:density}.* Let $v \in \mathcal{H}$, and choose smooth radial cutoffs $\eta_{\varepsilon, R}(r) = \chi_0(r / \varepsilon)\chi_\infty(r / R)$ with $\chi_0 \equiv 0$ on $[0, 1]$, $\chi_0 \equiv 1$ on $[2, \infty)$, $\chi_\infty \equiv 1$ on $[0, 1]$, and $\chi_\infty \equiv 0$ on $[2, \infty)$. Since $\eta_{\varepsilon, R}$ is scalar-valued, $v_{\varepsilon, R} = \eta_{\varepsilon, R} v$ remains tangent to $T_{U_0(x)} S^3$ a.e., and $\nabla(v_{\varepsilon, R} - v) = (\eta_{\varepsilon, R} - 1)\nabla v + v \nabla \eta_{\varepsilon, R}$. The first term converges to $0$ in $L^2(\mathbb{R}^3)$ as $\varepsilon \to 0$ and $R \to \infty$ by dominated convergence. For the second term, $|\nabla \eta_{\varepsilon, R}(x)| \le \frac{2C}{r}(\mathbf{1}_{\{\varepsilon \le r \le 2\varepsilon\}} + \mathbf{1}_{\{R \le r \le 2R\}})$, and the 3D Hardy inequality gives $|v|/r \in L^2(\mathbb{R}^3)$ for every $v \in \dot{H}^1(\mathbb{R}^3)$, so
$$\| v \nabla \eta_{\varepsilon, R} \|_{L^2(\mathbb{R}^3)}^2 \le 4 C^2 \left( \int_{\varepsilon \le |x| \le 2\varepsilon} \frac{|v|^2}{r^2}\, dx + \int_{R \le |x| \le 2R} \frac{|v|^2}{r^2}\, dx \right) \longrightarrow 0 \qquad (\varepsilon \to 0,\; R \to \infty).$$
For $m > 0$, $\|(\eta_{\varepsilon, R} - 1) v\|_{L^2} \to 0$ holds directly by dominated convergence. Mollifying $v_{\varepsilon, R}$ on the compact annulus $\{\varepsilon/2 < r < 4R\}$ and projecting smoothly onto $T_{U_0(x)} S^3$ produces a sequence in $C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3)$ converging strongly to $v$ in $\mathcal{H}$. $\square$

## Nonnegativity, strong local annulus convergence, and exact 6-dimensional kernel {#sec.kernel}

For completeness, direct series expansion from the origin and tail asymptotics of Section \ref{sec.profile} (using the explicit algebraic forms of $W, U, V, \Phi$ and the $T_1, T_2$ formulas verified symbolically and printed by `code/identities.py`, which checks the algebraic identities rather than these asymptotic expansions) yields the boundary-multiplier asymptotics near $r = 0$ and $r = \infty$: near $r = 0$, $(P_1 h' + 4 C G S h) a^2 / h = (1 + 6 b^2) r a^2 + O(r^3 a^2)$, $W_{11} = 4 b^2 r + O(r^3)$, $W_{12} = \frac{3}{2} b^2 k r + O(r^3)$, $W_{22} = -(1 + b^2) r + O(r^3)$, $T_1 = O(r)$, $T_2 = O(r^2)$, $UV/\Phi = \frac{4 b^2(1 + b^2)}{4 b^2 + 3} r^3 + O(r^5)$, and $W = O(r^3)$; near $r = \infty$ for $m = 0$, $W_{11} = -8 A_0^2 r^{-5} + O(r^{-7})$, $W_{12} = 3 k A_0^2 r^{-5} + O(r^{-9})$, $W_{22} = 2 r + O(r^{-3})$ (acting on $y_2 = k S B$), $T_1 = -14 A_0^2 r^{-5} + O(r^{-7})$, $T_2 = -4 A_0^2 r^{-4} + O(r^{-6})$, $UV/\Phi = \frac{2}{3} A_0^2 r^{-3} + O(r^{-6})$, and $W = -2 A_0^2 r^{-3} + O(r^{-5})$ (while for $m = 0.526$ all terms except $W_{22} = O(r^2)$ decay exponentially). Because our proof approximates $v \in \mathcal{H}$ by $C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3)$ rather than integrating by parts directly on rough fields, the proof of Theorem \ref{thm:main} does not depend on these boundary-multiplier estimates.

*Proof of Theorem \ref{thm:main}.* Item 1 follows from Lemma \ref{lem:origin}, Lemma \ref{lem:corridor}, the certified shooting brackets ($b_- \in U_G$, $b_+ \in U_S$), connectedness of $I_{\mathrm{Arb}} \Subset I_{\mathrm{C99}}$, and Proposition \ref{prop:asymp}.

For item 2, let $v \in \mathcal{H}$ and choose $v_n \in C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3)$ with $v_n \to v$ strongly in $\mathcal{H}$ by Lemma \ref{lem:density}. For every $v_n$, all boundary terms vanish identically, so the $H^1$-convergent orthogonal harmonic splitting of Section \ref{sec.so3} and Lemma \ref{lem:identities} together with the certified positivity inequalities ($J > 0$, $G^2 < 4(1+\xi)$, $A + 6\alpha > 0$, $\det M_6 > 0$, $q'(6) > 0$ on $(0, \infty)$, and $E_1 \ge \mu_1 > 0$ a.e. on $(0, \infty)$, with both one-sided limits $\ge \mu_1$ at the two boundary joins $r \in \{1/4, R_{\mathrm{tail}}\}$) give
$$Q[v_n] = \sum_{K, m_K} \int_0^\infty q_{\mathrm{comp}}^{(K, m_K)}[v_n]\, dr \ge 0,$$
where each completed-square density $q_{\mathrm{comp}}^{(K, m_K)}$ is nonnegative a.e. on $(0, \infty)$. By continuity of $Q$ on $\mathcal{H}$, $Q[v] = \lim_{n \to \infty} Q[v_n] \ge 0$.

Now fix any compact annulus $[r_1, r_2] \subset (0, \infty)$. By nonnegativity a.e. of each density,
$$\sum_{K, m_K} \int_{r_1}^{r_2} q_{\mathrm{comp}}^{(K, m_K)}[v_n]\, dr \le Q[v_n] \longrightarrow Q[v].$$
On $[r_1, r_2]$, the denominator and coercivity weights $P_1, P_2, S, |G|, \Phi, p$, and $E_1$ (a.e.) are bounded strictly away from $0$ and $\infty$; for each fixed $K$, the eigenvalues of $M_L$ are bounded strictly away from $0$ and $\infty$ (since $\lambda_{\min}(M_L)$ is bounded below uniformly in $K \ge 2$ while $\lambda_{\max}(M_L) = O(L)$ is bounded above for each fixed $K$), and all remaining coefficients (including the scalar multiplier $W$, which changes sign for $m = 0$ because $1 + z_{\mathrm{left}} > 0$ near $0$ and $z_{\mathrm{right}} - 2 < 0$ near $\infty$) are bounded on $[r_1, r_2]$, with $W'$ bounded almost everywhere (jumping at most at the spline boundary joins $1/4$ and $R_{\mathrm{tail}}$). Since $v_n \to v$ strongly in $H^1([r_1, r_2] \times S^2)$ (and hence each mode amplitude converges strongly in $H^1(r_1, r_2)$), passing to the limit $n \to \infty$ on $[r_1, r_2]$ gives $\int_{r_1}^{r_2} q_{\mathrm{comp}}^{(K, m_K)}[v]\, dr \le Q[v]$ for every $(K, m_K)$.

In particular, restricting to a single $K = 1$ radial-spheroidal mode $v$ with amplitudes $(a, B)$ and $(\phi, w) = (a/G, B - a/(r G))$, strong $H^1(r_1, r_2)$ convergence of $(\phi_n, w_n) \to (\phi, w)$ on every compact $[r_1, r_2] \subset (0, \infty)$ yields
$$\int_{r_1}^{r_2} \left[ \Phi \left(\phi' + \frac{U w' + V w}{\Phi}\right)^2 + \mu_1 S^2 w^2 \right] dr \le Q_{ab, 1}[a, B].$$
Exhausting $(0, \infty)$ by increasing compact annuli $[r_1, r_2] \uparrow (0, \infty)$ and applying the monotone convergence theorem establishes the global $K = 1$ completed-square and Hardy inequality of Theorem \ref{thm:main}(2)(d) on the entire $K = 1$ form domain in $\mathcal{H}$.

Suppose $Q[v] = 0$. Then on every compact $[r_1, r_2] \subset (0, \infty)$:
1. $K = 0$: $4 S J h \psi^2 = 0$ a.e. forces $a_{0, 0} = 0$.
2. $K \ge 2$: $(L - 2)(1 + G^2) S^2 C_t^2 = 0$ and $y^T M_L y = 0$ a.e. force $C_{t; K, m_K} = 0$ and $(a_{K, m_K}, B_{K, m_K}) = (0, 0)$.
3. $K = 1$ toroidal: $P_2 S^2 (C_{t; 1, m_K}')^2 = 0$ a.e. forces $C_{t; 1, m_K} \equiv \mathrm{const}$ on $(0, \infty)$.
4. $K = 1$ radial-spheroidal: $\mu_1 S^2 w^2 = 0$ a.e. forces $w = 0$ a.e. on $[r_1, r_2]$, hence $w' = 0$ in $L^2(r_1, r_2)$, and then $\Phi (\phi' + (U w' + V w)/\Phi)^2 = \Phi (\phi')^2 = 0$ a.e. forces $\phi_{1, m_K} \equiv \mathrm{const}$ on $(0, \infty)$.

Thus $\ker Q$ is contained in the 6-dimensional space spanned by the three translations $\partial_j U_0$ and three relative rotations/isorotations $v_{\mathrm{rot}, j}$ ($j = 1, 2, 3$).

Conversely, along each fixed profile $U_0$ ($m = 0.526$ or $m = 0$), all six symmetry fields lie in $H^1(\mathbb{R}^3; T_{U_0} S^3) \subset \mathcal{H}$:
- **Three translations:** $\partial_j U_0 \in C^\infty(\mathbb{R}^3; \mathbb{R}^4)$ satisfies $\partial_j U_0(x) \in T_{U_0(x)} S^3$ everywhere. By Proposition \ref{prop:asymp}, $|\partial_j U_0|$ and $|\nabla \partial_j U_0|$ decay like $O(r^{-1} e^{-mr})$ for $m = 0.526$, and like $O(r^{-3})$ and $O(r^{-4})$ for $m = 0$; hence $\partial_j U_0 \in H^1(\mathbb{R}^3; T_{U_0} S^3) \subset \mathcal{H}$.
- **Three relative rotations/isorotations:** $v_{\mathrm{rot}, j}(x) = -i \sin F(r)\,(\hat{e}_j \times \hat{x})\cdot\tau$, equivalently the real tangent pair $(0, -\sin F(r)(\hat{e}_j \times \hat{x})) \in C^\infty(\mathbb{R}^3; \mathbb{R}^4)$ (smooth at $r = 0$ since $\sin F(r) = b r + O(r^3)$), decays like $O(r^{-1} e^{-mr})$ for $m = 0.526$, while for $m = 0$ it satisfies $|v_{\mathrm{rot}, j}| = O(r^{-2})$ and $|\nabla v_{\mathrm{rot}, j}| = O(r^{-3})$. Since $\int_1^\infty r^{-4} r^2\, dr < \infty$ and $\int_1^\infty r^{-6} r^2\, dr < \infty$, $v_{\mathrm{rot}, j} \in H^1(\mathbb{R}^3; T_{U_0} S^3) \subset \mathcal{H}$ for both masses.

For each of these six symmetry fields $v_{\mathrm{sym}}$, the radial cutoff sequence $\eta_{\varepsilon, R} v_{\mathrm{sym}} \in C_c^\infty(\mathbb{R}^3 \setminus \{0\}; T_{U_0} S^3)$ converges strongly to $v_{\mathrm{sym}}$ within $\mathcal{H}$ by Lemma \ref{lem:density} and lies inside the $K = 1$ sector with $Q[\eta_{\varepsilon, R} v_{\mathrm{sym}}] = c \int_0^\infty P_2 S^2 (\eta_{\varepsilon, R}')^2\, dr$ (rotations) or $c \int_0^\infty \Phi (\eta_{\varepsilon, R}')^2\, dr$ (translations), both tending to $0$ as $\varepsilon \to 0$ and $R \to \infty$ (equivalently, differentiating the constant energy $E[U_\varepsilon] \equiv E[U_0]$ along the smooth symmetry orbits using full stationarity $\delta E[U_0] = 0$). Hence all six linearly independent fields lie in $\ker Q$, proving $\dim \ker Q = 6$. $\square$

# Certified numerical margins and trust boundary {#sec.cert}

## Interval step enclosure, wrapping control, and box coverage {#sec.interval}

To make the analytic link between the theorems above and the archived receipts auditable without reading source code, we summarize the rigorous enclosure scheme shared by both production verifiers (`code/skprofile.py` + `code/certify_arb.py` in 400-bit Arb, and `code/skyrmion_cert.c` + `code/iv.h` in standalone C99):

1. **Origin contraction on $[0, 1/4]$ ($M = r^2 \in [0, 1/16]$):** Both codes compute the exact polynomial jet of degree $N_O - 1$ ($N_O = 40$ in Arb, $N_O = 20$ in C99), assert that every residual coefficient of degree $< N_O$ encloses $0$, and iterate a box $E \subset \mathbb{R}^3$ until $T_b(E) \subset \mathrm{int}(E)$ and the $\ell^\infty$ row-sum Jacobian contraction factor $\mathrm{contr} < 1$ hold uniformly over the shooting interval $b$. Origin stability checks cover $[0, 1/16]$ with $64$ contiguous uniform subintervals evaluated via the mean-value form intersected with Horner evaluation.
2. **Core Taylor step enclosure and remainder on $[1/4, R_{\mathrm{tail}}]$:** Given an enclosure $Y_0$ of $(S, C, G)(r_0)$ and a dyadic step $h$ (automatically halved if verification fails), each step first finds an a-priori Picard box $Z \subset \mathrm{int}(Y)$ satisfying $Y_0 + [0, h] f([r_0, r_0 + h], Y) \subset \mathrm{int}(Y)$ with $P_1 = r^2 + 2 S^2 > 0$ on the box. By the Picard-Lindelof operator inclusion, every exact trajectory starting in $Y_0$ remains in $Z$ across $[r_0, r_0 + h]$. Automatic differentiation computes interval enclosures of the Taylor coefficients $c_0, \dots, c_{N-1}$ at $(r_0, Y_0)$ and of the $N$-th Lagrange remainder coefficient $c_N$ over $([r_0, r_0 + h], Z)$ ($N = 56$ in Arb, $N = 20$ in C99), yielding the rigorous enclosure $y(r_0 + s) \in \sum_{k=0}^{N-1} c_k s^k + [0, s_{\max}]^N c_N$ for $s \in [s_a, s_b] \subseteq [0, h]$ (evaluated via mean-value form).
3. **Wrapping control and nested bracket propagation:** In 400-bit Arb, the narrow inner bracket $I_{\mathrm{Arb}}$ (width $2^{-55}$ massive, $2^{-50}$ massless) is propagated directly as a single interval trajectory in $96$ steps. In binary64 C99, the wider enclosing outer bracket $I_{\mathrm{C99}}$ (width $2^{-32}$ massive, $2^{-23}$ massless) is partitioned into exact contiguous subintervals (`16` massive, `32` massless, setting each `slice_lo = prev_hi` with zero gaps), and each slice is propagated using a Lohner QR parallelepiped state $y = y_{\mathrm{mid}} + Q z$: a dual-number variational Taylor step encloses the step Jacobian $J_M$ over the a-priori box, modified Gram-Schmidt selects a well-conditioned heuristic frame $Q_{\mathrm{new}}$, and soundness is guaranteed strictly by exact interval matrix inversion $Q_{\mathrm{new}}^{-1}$ (reverting to the identity frame if $Q_{\mathrm{new}}$ is ill-conditioned).
4. **Adaptive box coverage of $[1/4, R_{\mathrm{tail}}]$ and $[R_{\mathrm{tail}}, \infty)$:** Every Taylor step $[r_0, r_0 + h]$ is intersected with each overlapping dyadic witness piece $[r_j, r_{j+1}]$; each overlap is partitioned into $8$ base subintervals and adaptively bisected (up to depth $8$, preserving exact contiguous endpoints) until every required inequality ($J > 0$, $G^2 < 4(1 + \xi)$, $\alpha, \beta > 1$, $A + 6\alpha > 0$, $B + 6\beta > 0$, $\det M_6 > 0$, $q'(6) > 0$, $E_1 > 0$) passes on every leaf subbox. On $[R_{\mathrm{tail}}, \infty)$, the massive corridor $t = 1/r \in [0, 1/16]$, $T \in [0, 10^{-8}]$, $|g - g_0(t)| \le 10^{-3}$ is covered by $32$ contiguous subintervals in $t$, and the massless corridor $T \in [0, 10^{-5}]$, $\xi \in [0, 10^{-5}/64^2]$, $|u - 2| \le 10^{-3}$ is covered in one compact box.

Because every partition uses exact contiguous endpoints with outward rounding at every operation, the union of verified boxes covers the entire radial half-line $[0, \infty)$ for every regular nonexiting trajectory in the propagated bracket.

## Independent interval certificates (400-bit Arb and standalone C99) {#sec.tables}

Both verifiers read the single canonical exact dyadic specification in `code/witness_data.json`:

1. **400-bit Arb ball arithmetic (`code/certify_arb.py`, `code/skprofile.py`, using Arb [Joh17]):** Verifies strict rational nesting $b_-^{\mathrm{C99}} < b_-^{\mathrm{Arb}} < b_+^{\mathrm{Arb}} < b_+^{\mathrm{C99}}$, certifies opposite shooting exits for both endpoint pairs, propagates the narrower inner bracket $I_{\mathrm{Arb}}$ for all stability margins using exact internal Arb aggregation (no intermediate float conversion), enforces finite-ball guards, and exports outward-verified decimals and binary64 `%a` hexadecimal bounds.
2. **Standalone zero-libm C99 binary64 directed-rounding interval arithmetic (`code/skyrmion_cert.c`, `code/iv.h`):** Requires GCC/Clang on x86-64 with SSE2 for MXCSR upward-rounding control (`ldmxcsr`/`stmxcsr`, enforced at compile time via `#if !defined(__GNUC__) || !defined(__x86_64__) || !defined(__SSE2__)` and at runtime via `assert_round_up_mxcsr()`). Certifies opposite shooting exits for $(b_-^{\mathrm{C99}}, b_+^{\mathrm{C99}})$ and covers the entire wider outer bracket $I_{\mathrm{C99}}$ by contiguous slices, printing every lower bound (`>=`) rounded strictly downward, every upper bound (`<=`) rounded strictly upward, and exact `%a` binary64 hexadecimal values.

Consequently, every regular nonexiting shot in the nested inner bracket $I_{\mathrm{Arb}} \Subset I_{\mathrm{C99}}$ has its full stability certified independently by both verifiers (satisfying the tighter Arb margins as well as the C99 margins), whereas on the outer complement $I_{\mathrm{C99}} \setminus I_{\mathrm{Arb}}$ only the C99 floors follow.

For $m = 0.526 = 263/500$, the exact JSON dyadic brackets are
$$I_{\mathrm{Arb}} = \left[ 2867511643978114577426429780247 \cdot 2^{-100},\; 2867511643978114612610801869079 \cdot 2^{-100} \right],$$
$$I_{\mathrm{C99}} = \left[ 5093723920578235 \cdot 2^{-51},\; 5093723921102523 \cdot 2^{-51} \right] = [\texttt{0x1.218b704deb6bbp+1},\; \texttt{0x1.218b704e6b6bbp+1}],$$
and Table 1 reports the archived certificate margins (with decimal endpoints for display only).

| Quantity | 400-bit Arb on $I_{\mathrm{Arb}}$ (outward dec.; `%a` hex) | Standalone C99 on $I_{\mathrm{C99}}$ (outward dec.; `%a` hex) |
|:--|:--|:--|
| Inner bracket $I_{\mathrm{Arb}}$ ($2^{-55}$) | Display $[2.26206783120036719,$ $2.26206783120036722]$ (`G_tail`, `S_tail` at $29.75$) | Enclosed inside $I_{\mathrm{C99}}$ |
| Outer bracket $I_{\mathrm{C99}}$ ($2^{-32}$) | Endpoints cross-checked (`G_tail`, `S_tail` at $16.0$) | Display [`2.262067831083951`, `2.262067831316783`]; [`0x1.218b704deb6bbp+1`, `0x1.218b704e6b6bbp+1`] |
| Origin contraction | `<= 7.131721e-02` (`0x1.241d81a566667p-4`) | `<= 1.392983e-01` (`0x1.1d486574b9e36p-3`) |
| Tail $T(R_{\mathrm{tail}})$ | `<= 2.428396e-10` (`0x1.0b01425c7d1c6p-32`) | `<= 2.448395e-10` (`0x1.0d342fe286759p-32`) |
| $K = 0$ origin $J/r^2$ | `>= 2.474625` (`0x1.3cc089eb48f7bp+1`) | `>= 2.474701` (`0x1.3cc300fe402f7p+1`) |
| $K = 0$ core $J/S^2$ | `>= 0.544362` (`0x1.16b6a997a0000p-1`) | `>= 0.531422` (`0x1.101698e22e74bp-1`) |
| $K = 0$ tail $J/S^2$ | `>= 0.552277` (`0x1.1ac42789bc431p-1`) | `>= 0.552297` (`0x1.1ac6b24d42174p-1`) |
| $K \ge 2$ $\max G^2/(4(1+\xi))$ | `<= 0.272743` (`0x1.1749c97000000p-2`) | `<= 0.272903` (`0x1.1773ab0bf994p-2`) |
| $K \ge 2$ $\min \lambda_{\min}(M_6)$ | `>= 3.358507` (`0x1.ade3917dfd65bp+1`) | `>= 3.333029` (`0x1.aaa0b4a124212p+1`) |
| $K \ge 2$ $\max L_{\mathrm{crit}}$ (orig+core) | `<= 3.442089` (`0x1.b896576800000p+1`) | `<= 3.441145` (`0x1.b8776aef93156p+1`) |
| $K = 1$ origin $E_1$ | `>= 24.924322` (`0x1.8eca061a4fff1p+4`) | `>= 24.926088` (`0x1.8ed141b116f3ep+4`) |
| $K = 1$ core $E_1$ (48 pieces) | `>= 3.500000` (`0x1.c00000229c4c4p+1`) | `>= 3.400012` (`0x1.b3339cebcd4bdp+1`) |
| $K = 1$ tail $E_1$ | `>= 118.395295` (`0x1.d994c85e11ddbp+6`) | `>= 118.614364` (`0x1.da751c091f794p+6`) |
| **Global $K = 1$ $\mu_1$** | **`>= 3.500000`** (`0x1.c00000229c4c4p+1`) | **`>= 3.400012`** (`0x1.b3339cebcd4bdp+1`) |

: Certified margins for the massive pion mass $m = 0.526 = 263/500$ ($R_{\mathrm{tail}} = 16$). Arb certifies margins on $I_{\mathrm{Arb}}$; C99 certifies margins on $I_{\mathrm{C99}} \supset I_{\mathrm{Arb}}$. All decimals are rounded strictly outward (bracket decimals for display only); `%a` hex values are exact binary64 bounds.

For $m = 0$, the exact JSON dyadic brackets are
$$I_{\mathrm{Arb}} = \left[ 2544844356497127292708480886918 \cdot 2^{-100},\; 2544844356497128418608387729542 \cdot 2^{-100} \right],$$
$$I_{\mathrm{C99}} = \left[ 4520551543655074 \cdot 2^{-51},\; 4520551812090530 \cdot 2^{-51} \right] = [\texttt{0x1.00f6aecf2caa2p+1},\; \texttt{0x1.00f6afcf2caa2p+1}],$$
and Table 2 gives the corresponding archived bounds for the massless limit.

| Quantity | 400-bit Arb on $I_{\mathrm{Arb}}$ (outward dec.; `%a` hex) | Standalone C99 on $I_{\mathrm{C99}}$ (outward dec.; `%a` hex) |
|:--|:--|:--|
| Inner bracket $I_{\mathrm{Arb}}$ ($2^{-50}$) | Display $[2.00752822271290711,$ $2.00752822271290800]$ (`G_tail`, `S_tail` at $18432$) | Enclosed inside $I_{\mathrm{C99}}$ |
| Outer bracket $I_{\mathrm{C99}}$ ($2^{-23}$) | Endpoints cross-checked (`G_tail`, `S_tail` at $64.0$) | Display [`2.007528163108262`, `2.007528282317553`]; [`0x1.00f6aecf2caa2p+1`, `0x1.00f6afcf2caa2p+1`] |
| Origin contraction | `<= 6.763724e-02` (`0x1.150ac6f300000p-4`) | `<= 1.333648e-01` (`0x1.112187bfc67c8p-3`) |
| Tail $T(R_{\mathrm{tail}})$ | `<= 2.780463e-07` (`0x1.2a8cc4fc94626p-22`) | `<= 2.792838e-07` (`0x1.2be0ecb1d2e07p-22`) |
| $K = 0$ origin $J/r^2$ | `>= 1.715669` (`0x1.b73621229ce86p+0`) | `>= 1.715699` (`0x1.b7381277e727fp+0`) |
| $K = 0$ core $r^2 J/S^2$ | `>= 0.029562` (`0x1.e45a1da2069c9p-6`) | `>= 0.029562` (`0x1.e45a3adaadc1dp-6`) |
| $K = 0$ tail $r^2 J/S^2$ | `>= 8.993973` (`0x1.1fcea25bf1000p+3`) | `>= 8.993975` (`0x1.1fcea6b21b956p+3`) |
| $K \ge 2$ $\max G^2/(4(1+\xi))$ | `<= 0.227461` (`0x1.d1d6a27800000p-3`) | `<= 0.227568` (`0x1.d20eb199315eep-3`) |
| $K \ge 2$ $\min \lambda_{\min}(M_6)$ | `>= 1.961212` (`0x1.f611ffeee9ee1p+0`) | `>= 1.955909` (`0x1.f4b67fdec17bcp+0`) |
| $K \ge 2$ $\max L_{\mathrm{crit}}$ (orig+core) | `<= 3.312995` (`0x1.a810362000000p+1`) | `<= 3.312430` (`0x1.a7fdb1911145bp+1`) |
| $K = 1$ origin $E_1$ | `>= 5.466596` (`0x1.5ddcb83bbd7f7p+2`) | `>= 5.468599` (`0x1.5dfd8a6d8a8dp+2`) |
| $K = 1$ core $E_1$ (64 pieces) | `>= 0.280656` (`0x1.1f646ee3bddbap-2`) | `>= 0.250000` (`0x1.000008bcadcbp-2`) |
| $K = 1$ tail $E_1$ | `>= 0.269813` (`0x1.144a16f1c1a17p-2`) | `>= 0.269855` (`0x1.145519662c42p-2`) |
| **Global $K = 1$ $\mu_1$** | **`>= 0.269813`** (`0x1.144a16f1c1a17p-2`) | **`>= 0.250000`** (`0x1.000008bcadcbp-2`) |

: Certified margins for the massless limit $m = 0$ ($R_{\mathrm{tail}} = 64$). Arb certifies margins on $I_{\mathrm{Arb}}$; C99 certifies margins on $I_{\mathrm{C99}} \supset I_{\mathrm{Arb}}$. All decimals are rounded strictly outward (bracket decimals for display only); `%a` hex values are exact binary64 bounds.

In both Table 1 and Table 2, $L_{\mathrm{crit}}$ is computed over the origin and core (returning $-1$ when an interval discriminant is strictly negative, and clamping a negative lower endpoint of a zero-straddling discriminant to $0$ before taking the square root), while on the infinite tail $[R_{\mathrm{tail}}, \infty)$ the scaled determinant $\det M_6$ and slope $q'(6)$ are certified directly (scaled by $t^4$ and $t^2$ for $m = 0.526$).

## Explicit trust boundary and Lean 4 formalization {#sec.trust}

Our proof combines three distinct verification layers with an explicit trust boundary:

1. **Lean 4.36.0 algebraic formalization (`lean/SkyrmionStability.lean`):** Eighteen pointwise real-variable theorems are kernel-checked by `lake build` and `lake env leanchecker SkyrmionStability` with zero `sorry` and strictly standard axioms `[propext, Classical.choice, Quot.sound]`. Starting from the radial sector expressions (not deriving them from the three-dimensional functional $E[U]$), these theorems cover toroidal nonnegativity and pointwise kernel equivalences (`toroidal_nonneg`, `toroidal_kernel_ge2`, `toroidal_kernel_k1`), $\alpha \ge 1$ and $\beta \ge 1$, Sylvester determinant $L$-monotonicity from $L = 6$ to all $L \ge 6$ (`k2_det_monotonicity`, `k2_matrix_pos_def_all_L`), the $K \ge 2$ completion of squares and $M_L$ entries (`k2_completion_of_squares`, `k2_M_L_entries`), the $K = 0$ dilation and Jacobi completion identities (`k0_dilation_identity`, `k0_jacobi_completion`), the exact assembled $K = 0$ core interface (`k0_core_J_over_T_identity`), the $K = 1$ translation factorization (keeping the mixed $-2(UV/\Phi) w w'$ term explicit prior to integration by parts), Riccati completion, and pointwise Hardy kernel implication (`k1_translation_factorization`, `k1_riccati_completion`, `k1_hardy_bound_and_kernel`), the massive $g_0$ Riccati and tail corridor difference identities (`massive_g0_riccati_identity`, `massive_tail_corridor_identity`), and the pointwise assembly theorem under explicit real positivity hypotheses (`full_nonradial_stability_assembly`). **Not formalized in Lean:** derivation of the sector forms from $E[U]$ (checked symbolically in `code/identities.py`), the massless tail difference identity (checked symbolically in `code/identities2.py`), linkage from C99 or Arb interval outputs to Lean hypotheses, differentiation and integration by parts, ODE shooting and asymptotics, vector spherical harmonic completeness, Sobolev density, or a 6-dimensional kernel theorem on function spaces.
2. **Independent computer-assisted interval certificates:** Origin contraction, core Taylor enclosures, outward-pointing tail corridors, first-exit shooting brackets, and all global pointwise inequalities are certified by 400-bit Arb (propagating $I_{\mathrm{Arb}}$ and checking both shooting endpoint pairs) and standalone zero-libm C99 (covering $I_{\mathrm{C99}} \supset I_{\mathrm{Arb}}$ by slices), cross-checked by two unsabotaged C99 positive controls (`massive` and `massless`) and a 27-mode reason-specific sabotage suite (`code/sabotage.py`: 13 C99 and 14 Arb modes).
3. **Analytic prose proofs:** Full 3D stationarity, $SO(3)_{\mathrm{diag}}$ equivariance, $H^1$ harmonic convergence, zonal coordinate reduction, and the five angular integrals (Section \ref{sec.so3}); local holomorphic germ regularity at $M = 0$, circle conservation, global continuation, corridor exits, connectedness, and backward-integrated tail asymptotics (Section \ref{sec.profile}); form boundedness, Gårding coercivity, 3D Hardy cutoff density, strong local annulus convergence, monotone exhaustion for $K = 1$, and $H^1(\mathbb{R}^3; T_{U_0} S^3)$ inclusion of the six symmetry fields (Section \ref{sec.density}); and the sharp exterior massless limit $1/3$ (Proposition \ref{prop:ceiling}) and rescaled $K = 0$ spectral test sequence. All unformalized analytic steps are inventoried in `PROVENANCE.md`.

Taken together, these three layers isolate the numerical stability bounds on the nested inner bracket behind two independent directed-rounding implementations while keeping the sector algebraic identities kernel-checked and every analytic step self-contained.

# Scope and consequences {#sec.scope}

Theorem \ref{thm:main} resolves the linear (energetic) stability of the $B = 1$ Skyrmion hedgehog against arbitrary three-dimensional perturbations at both the conventional physical pion mass $m = 0.526 = 263/500$ and the massless limit $m = 0$. The mechanism is fully explicit: full stationarity and symmetry separate the grand-spin and parity blocks; the completion of squares with affine diagonals and quadratic determinant in $L$ closes infinitely many modes $K \ge 2$ with one finite check at $L = 6$; the Jacobi dilation identity settles $K = 0$; and factoring out the translation zero modes reduces $K = 1$ to a one-dimensional scalar form certified by a dyadic piecewise-cubic Riccati witness.

The result extends previous rigorous linear stability work in the corotational $K = 0$ sector [CDSS17] to all nonradial modes and to the physical pion mass $m = 0.526$, and provides a rigorous basis for the absence of negative modes around the $B = 1$ hedgehog, complementing numerical harmonic-mode studies (such as [GH18] at $m = 1$). Three boundaries of the theorem remain explicitly outside its scope. First, Theorem \ref{thm:main} proves linear energetic stability of the extended second variation $Q$ on $\mathcal{H}$, not nonlinear orbital or asymptotic stability for the hyperbolic Skyrme wave equation. Second, for $m = 0$, zero is a 6-dimensional $L^2$ eigenvalue of the Friedrichs realization and is not isolated (by the rescaled $K = 0$ test sequence in Section \ref{sec.main}), so the $K = 1$ bound is Hardy-weighted ($\int \sin^2 F(r)\, w^2\, dr$) rather than an unweighted $L^2(\mathbb{R}^3)$ gap. Third, the shooting certificate establishes profile existence in $(b_-^{\mathrm{Arb}}, b_+^{\mathrm{Arb}})$ and stability for every regular nonexiting shot in $I_{\mathrm{C99}}$ (with tighter Arb bounds on $I_{\mathrm{Arb}}$), without claiming bracket uniqueness or global uniqueness across all initial slopes (global uniqueness at $m = 0$ is proved separately by McLeod and Troy [MT91]).

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/skyrmion-nonradial-stability (DOI: 10.5281/zenodo.25677140).

Run from the repository root, the standalone C99 verifier (`code/skyrmion_cert.c`, `code/iv.h`, `code/witness_data.h`) builds and audits under POSIX `/bin/sh` via `sh code/replay.sh build_c99` (which resolves the build directory to an absolute path before entering `code/`) using
```
gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror \
    -fno-fast-math -ffp-contract=off -frounding-math \
    -mno-fma -fno-builtin
```
at `-O2`, `-O0`, and `-O1 -fsanitize=undefined -fno-sanitize-recover=all` on x86-64 Linux with SSE2. The replay script checks regex positive controls before auditing the `-O0` and `-O2` disassemblies and dynamic library lists (`fma=0 hwsqrt=0 x87=0 libm=0`), verifies runtime `MXCSR = 0x5f80`, and confirms empty stderr and byte-identical stdout across `-O0`, `-O2`, and UBSan (archived in `results/c99_replay_record.txt` and `results/c99_ubsan_record.txt`), with exact verified payload SHA-256 digest:

```
ae8195e29b0432c2c8ca5fcbd6e6fd0222ce31879148ad84cc4e3f438a6bcb4e
```

From the repository root, `make check` runs the full clean-checkout verification pipeline without modifying archived checksums: symbolic checks (`cd code && python3 identities.py && python3 identities2.py`), the C99 replay (`sh code/replay.sh "$(pwd)/build_c99"`), 400-bit Arb verification (`make check-arb`, which invokes `certify_arb.py` from `code/` with `--witness witness_data.json`, writes fresh output into a separate `build_arb` directory, and compares every deterministic field against `results/arb_cert_results.json`), the two unsabotaged C99 positive controls and 27-mode sabotage suite (`make check-sabotage`, which builds the C99 binary if needed and runs `sabotage.py` from `code/` against `../build_c99/skyrmion_cert_O2`), and `sha256sum -c results/SHA256SUMS`. Lean 4.36.0 verification runs via `make lean` (`results/lean_verification.txt`), and figures regenerate via `python3 code/generate_figures.py`.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AN84]** G. S. Adkins, C. R. Nappi, *The Skyrme model with pion masses*, Nucl. Phys. B **233** (1984), no. 1, 109-115, doi:10.1016/0550-3213(84)90172-X.
- **[ANW83]** G. S. Adkins, C. R. Nappi, E. Witten, *Static properties of nucleons in the Skyrme model*, Nucl. Phys. B **228** (1983), no. 3, 552-566, doi:10.1016/0550-3213(83)90559-X.
- **[BCR07]** P. Bizoń, T. Chmaj, A. Rostworowski, *Asymptotic stability of the Skyrmion*, Phys. Rev. D **75** (2007), 121702, doi:10.1103/PhysRevD.75.121702, arXiv:math-ph/0701037.
- **[CDSS17]** M. Creek, R. Donninger, W. Schlag, S. Snelson, *Linear stability of the Skyrmion*, Int. Math. Res. Not. IMRN **2017**, no. 8, 2497-2537, doi:10.1093/imrn/rnw114, arXiv:1603.03662.
- **[Est86]** M. J. Esteban, *A direct variational approach to Skyrme's model for meson fields*, Comm. Math. Phys. **105** (1986), no. 4, 571-591, doi:10.1007/BF01238934.
- **[Est04]** M. J. Esteban, *Erratum: Existence of 3D Skyrmions*, Comm. Math. Phys. **251** (2004), no. 1, 209-210, doi:10.1007/s00220-004-1139-y, arXiv:math-ph/0401042.
- **[GH18]** S. B. Gudnason, C. Halcrow, *Vibrational modes of Skyrmions*, Phys. Rev. D **98** (2018), 125010, doi:10.1103/PhysRevD.98.125010, arXiv:1811.00562.
- **[Joh17]** F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Comput. **66** (2017), no. 8, 1281-1292, doi:10.1109/TC.2017.2690633.
- **[MS04]** N. Manton, P. Sutcliffe, *Topological Solitons*, Cambridge Monographs on Mathematical Physics, Cambridge University Press, 2004, doi:10.1017/CBO9780511617034.
- **[MT91]** J. B. McLeod, W. C. Troy, *The Skyrme model for nucleons under spherical symmetry*, Proc. Roy. Soc. Edinburgh Sect. A **118** (1991), no. 3-4, 271-288, doi:10.1017/S0308210500029085.
- **[Sky61]** T. H. R. Skyrme, *A non-linear field theory*, Proc. Roy. Soc. London Ser. A **260** (1961), no. 1300, 127-138, doi:10.1098/rspa.1961.0018.
- **[Sky62]** T. H. R. Skyrme, *A unified field theory of mesons and baryons*, Nucl. Phys. **31** (1962), 556-569, doi:10.1016/0029-5582(62)90775-7.
