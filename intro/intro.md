---
title: "Can a knotted pion wobble without unravelling?"
description: "A plain-language introduction to full nonradial linear stability of the unit-charge Skyrmion hedgehog at physical and zero pion mass."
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
header_title: "Can a knotted pion wobble without unravelling?"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** In 1961 Tony Skyrme proposed that protons and neutrons could be understood not as tiny point particles, but as stable, knot-like twists in a smooth field of pions filling three-dimensional space. The simplest twist has baryon number one and takes the shape of a spherically symmetric "hedgehog": its field points outward in every direction from the centre, winding once around the three-dimensional sphere of internal pion states. For more than sixty years, numerical calculations have indicated that this hedgehog sits at the bottom of an energy valley, resisting every small deformation except rigid shifts and rotations. Earlier rigorous proofs handled only spherical breathing deformations that preserve the hedgehog symmetry, leaving open whether an asymmetric pinch, bend, or twist could lower the energy. This note explains in plain language how a computer-assisted proof settles linear energetic stability against all small three-dimensional deformations, both at the conventional physical pion mass calibration $m = 0.526$ and in the massless limit $m = 0$. It accompanies the research paper *Full Nonradial Linear Stability of the B=1 Skyrmion Hedgehog at Physical and Zero Pion Mass*.

**Keywords.** Skyrmion, hedgehog soliton, linear stability, energy valley, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-27. DOI: [10.5281/zenodo.25677140](https://doi.org/10.5281/zenodo.25677140). Introductory text. The text and figures are licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# A knot made of waves {#sec.knot}

Take a long ribbon, put one full twist in it, and glue the two ends together. You can shake the loop, bend it, or slide it across a table, yet you cannot undo the twist without cutting the ribbon. In the early 1960s, Tony Skyrme [Sky61, Sky62] suggested a three-dimensional version of this idea for nuclear physics. Instead of a ribbon, space is filled with a smooth field that assigns to every point in three-dimensional space a point on a three-dimensional sphere (mathematically, the group $SU(2)$ of unit quaternions). Far away from the centre, the field settles down to a single constant resting state, the vacuum.

Because the field approaches one resting point in every far-away direction, three-dimensional space effectively wraps up into a three-dimensional sphere as well. A smooth map from one three-dimensional sphere to another carries a whole-number winding count, called the topological degree or baryon number $B$. Just as a single twist in a closed ribbon cannot be smoothed away continuously, a field with $B = 1$ cannot relax continuously to the flat vacuum.

In the simplest $B = 1$ configuration, known as the hedgehog, the field turns smoothly from the south pole of the target sphere at the centre ($r = 0$, profile angle $F(0) = \pi$) to the north pole at infinity ($F(\infty) = 0$), with the twist pointing radially outward like the quills of a curled hedgehog. A single curve $F(r)$, depending only on the distance $r$ from the origin, determines the entire three-dimensional field.

# Why stability is harder than it looks {#sec.hard}

Having a topological twist guarantees that the hedgehog cannot vanish into the vacuum, because the winding count $B = 1$ is conserved. It does not, however, guarantee that the hedgehog is the right shape for a $B = 1$ knot. Imagine a rubber band looped once around a waisted vase: the band cannot come off, yet if it sits on a wide bulge it will slip sideways to a narrower neck.

Mathematically, the Skyrme energy functional measures the total stretching and bending cost of the field, plus a pion-mass term that penalizes staying away from the vacuum at large distances. Adkins, Nappi and Witten [ANW83] quantized the massless hedgehog ($m = 0$) to model nucleons, and following Adkins and Nappi [AN84] the value $m = 0.526$ became the conventional rounded physical pion mass calibration in dimensionless Skyrme units (treated as the exact fraction $263/500$ in the theorem). Esteban [Est86, Est04] proved by variational methods that a lowest-energy massless $B = 1$ configuration exists, and McLeod and Troy [MT91] proved that the radial hedgehog equation has a unique smooth solution in the massless case.

Still, a crucial gap remained. If you nudge the hedgehog by a small three-dimensional perturbation, does the energy always go up, or is there some subtle asymmetric wiggle that lowers the energy? For purely spherical breathing wobbles that keep the hedgehog symmetry intact, Creek, Donninger, Schlag and Snelson [CDSS17] proved linear stability in the massless case, building on numerical evidence for relaxation by Bizoń, Chmaj and Rostworowski [BCR07]. Yet general perturbations do not stay spherical: they can bend, squash, shear, and twist the hedgehog in infinitely many angular shapes simultaneously.

# Pinning down the exact hedgehog curve {#sec.shooting}

Before testing every wobble around the hedgehog, one must pin down the profile curve $F(r)$ itself with complete mathematical certainty, since no closed-form formula for $F(r)$ is known. The profile satisfies a nonlinear second-order differential equation that is singular at the centre $r = 0$ and stretches all the way out to infinity.

The proof divides the half-line $r \in [0, \infty)$ into three joined pieces: an origin interval $[0, 1/4]$ handled by a rigorous power-series fixed point, a validated core $[1/4, R_{\mathrm{tail}}]$ ($R_{\mathrm{tail}} = 16$ for $m = 0.526$ and $R_{\mathrm{tail}} = 64$ for $m = 0$) tracked by high-order Taylor arithmetic, and an infinite tail $[R_{\mathrm{tail}}, \infty)$ governed by an explicit outward-pointing corridor.

![Illustrative $B = 1$ hedgehog profiles and shooting mechanics (DOP853 numerical plots). Left: profiles $F(r)$ for $m = 0.526$ (solid blue, $R_{\mathrm{tail}} = 16$) and $m = 0$ (dashed vermilion, $R_{\mathrm{tail}} = 64$), with separate shading for the shared origin $[0, 1/4]$, shared core $[1/4, 16]$, intermediate band $[16, 64]$ (massive tail; massless core), and shared tail region $[64, \infty)$. Right: illustrative numerical trajectories at $m = 0.526$ displaced by $\pm 0.006$ from a reference slope $b_0$ (well outside the narrow certified brackets) showing the two transverse exit types: turning upward ($F' = 0$, orange circle) versus crossing zero ($F = 0$, purple square).](../figures/fig1_profiles_and_shooting.pdf){#sec.fig-intro-profile width=98%}

Figure 1 illustrates the two ways a trial curve starting at the centre with steepness $b = -F'(0)$ can fail to be a valid Skyrmion: one exit turns upward ($F' = 0$) while $F$ is still positive, and the other plunges straight through zero ($F = 0$) into negative angles. Inside a narrow certified interval $[b_-, b_+]$, these two failure sets are disjoint and open in $b$. Proving that the left endpoint $b_-$ exits by turning upward while the right endpoint $b_+$ exits by crossing zero guarantees by connectedness that a genuine nonexiting profile lies strictly inside $(b_-, b_+)$. Every regular nonexiting profile inside the enclosing bracket stays inside the certified enclosures all the way to infinity, decaying exponentially like a Yukawa field when $m = 0.526$ and algebraically like an inverse square when $m = 0$.

# Sorting infinitely many wobbles into four drawers {#sec.drawers}

Any small deformation of the hedgehog can be decomposed into orthogonal angular patterns, indexed by an integer grand spin $K = 0, 1, 2, \dots$ and a parity (twisting or stretching). Symmetry under simultaneous rotations of space and pion field guarantees that different angular patterns never mix in the second variation of the energy. Even better, infinitely many patterns collapse into just four mathematical checks:

1. **Twisting wobbles (toroidal modes, $K \ge 1$).** An explicit algebraic formula shows immediately that their energy cost is nonnegative. For $K \ge 2$ it is strictly positive for every nonzero wobble, while for $K = 1$ it vanishes only for the three rigid relative rotations of the hedgehog.
2. **Spherical breathing ($K = 0$).** Using the scaling derivative $-r F'(r)$ as a comparison function reduces positivity to a single pointwise function $J(r) > 0$ on $(0, \infty)$, certified across origin, core, and tail.
3. **All high-angular deformations at once ($K \ge 2$).** Completing the square in the coupled radial equations produces a $2 \times 2$ matrix whose diagonal entries grow linearly (affinely) with $L = K(K+1)$ and whose off-diagonal entries grow as $\sqrt{L}$, so its determinant is an upward-curving quadratic in $L$. Because the leading diagonal entry, the determinant, and the slope of the determinant in $L$ are all strictly positive at $L = 6$ ($K = 2$) with positive upward curvature in $L$, a single finite check certifies positive definiteness for every $K \ge 2$ simultaneously, all the way to infinity.
4. **Dipole deformations ($K = 1$).** This is the hardest sector, because shifting the entire hedgehog slightly in the $x$, $y$, or $z$ direction costs zero energy. Factoring out these three translation zero modes leaves a one-dimensional scalar energy form that must be proved strictly positive for every genuine distortion.

With the twisting, breathing, and high-angular drawers settled, the entire stability problem reduces to constructing a rigorous certificate for that one remaining dipole energy form.

# A piecewise-cubic witness and the 1/3 ceiling {#sec.witness}

To prove that the remaining dipole energy form is strictly positive, the proof completes one final square using a carefully designed helper function $z(r)$, called a Riccati witness. Rather than using any floating-point approximations or transcendental logarithms, $z(r)$ is built from exact binary-fraction cubic polynomials joined continuously across $48$ intervals in the massive case and $64$ intervals in the massless case.

![Exact dyadic cubic witness and illustrative core dipole residual. Left: the piecewise-cubic Riccati witness $z(r)$ transitions continuously from a constant near the origin to $1/2$ on the tail for both $m = 0.526$ (solid blue) and $m = 0$ (dashed vermilion). Right: the pointwise core residual $E_1(r)$ compared with the proved sharp asymptotic ceiling $1/3$ (dotted green) for any uniform global massless constant $\mu_1$ (Arb certifies global $\mu_1 \ge 3.500$ for $m = 0.526$ and $\mu_1 \ge 0.269813$ for $m = 0$ on the inner bracket).](../figures/fig3_k1_witness_and_hardy.pdf){#sec.fig-intro-witness width=98%}

Figure 2 displays the witness $z(r)$ and the resulting pointwise core residual $E_1(r)$. When $m = 0.526$, the massive pion field exponentially confines the Skyrmion, and the global dipole margin stays strictly above $3.500$ on the inner bracket (and above $3.400$ on the wider outer bracket). When $m = 0$, arbitrarily wide spherical ripples cost arbitrarily little energy per unit $L^2$ norm, so no uniform unweighted energy gap exists. Instead, the proof certifies a weighted Hardy lower bound with constant at least $0.269813$ (on the inner bracket; at least $0.250000$ on the wider outer bracket). A matching asymptotic calculation at large radius shows that no uniform global massless constant $\mu_1$ can exceed $1/3 \approx 0.3333$, so the certified bound reaches more than $80\%$ of the best constant mathematically possible.

Putting all four drawers together on the full tangent energy space proves that the extended second variation of the Skyrme energy is nonnegative for every small three-dimensional perturbation, and vanishes exclusively along the six expected rigid motions: three spatial translations and three relative rotations.

# How the computation is trusted {#sec.trust}

Because ordinary floating-point arithmetic can lose accuracy or hide rounding errors, the proof never relies on ordinary numerical simulation. Every numerical enclosure is computed with outward-rounded interval arithmetic, where every real number is trapped inside a guaranteed bracket $[a, b]$ that widens whenever rounding occurs. To eliminate single-implementation risk, the stability theorem on the nested inner bracket is certified independently by two completely separate programs: a 400-bit arbitrary-precision ball-arithmetic verifier (Arb [Joh17], which propagates the narrow inner bracket and checks both shooting endpoint pairs) and a standalone C99 program (which covers the wider enclosing outer bracket by slices, uses no external math library, bans fused multiply-add, hardware square-root, and x87 instructions in its audited `-O0` and `-O2` builds, and matches them byte-for-byte with empty stderr under undefined-behavior checks).

The verifiers are tested against two unsabotaged C99 positive controls and a 27-case sabotage suite that intentionally corrupts the shooting bracket, breaks witness continuity, or injects known counterexamples; every sabotage is caught with its exact failure code. Finally, 18 core pointwise algebraic identities and monotonicity steps (starting from the radial sector expressions) are checked by the Lean 4 proof assistant with zero unproven holes, while the three-dimensional energy reduction, calculus, harmonic convergence, and Sobolev density steps are proved in full detail in the companion research paper.

# What is proved and what is not {#sec.scope}

The theorem proved here establishes full nonradial linear, or energetic, stability of the $B = 1$ hedgehog at both $m = 0.526$ and $m = 0$: the extended second variation of the Skyrme energy is nonnegative on the full three-dimensional tangent space, and its kernel consists solely of the six rigid symmetry modes.

Two boundaries of the result should be kept clearly in view. First, linear energetic stability describes the local curvature of the energy landscape around the hedgehog; it does not by itself prove nonlinear dynamical stability of solutions to the time-dependent Skyrme wave equation over all time. Second, the proof certifies that a smooth hedgehog profile exists inside each narrow inner shooting bracket and that every regular nonexiting profile inside the enclosing bracket is linearly stable, without proving that the hedgehog is unique across all possible initial slopes.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.paper .unnumbered}

For the full theorem statements, analytic proofs of stationarity, origin regularity, first-exit shooting, tail asymptotics, harmonic reduction, Sobolev density, exact binary-hexadecimal certificate tables, and Lean 4 trust boundary, see the research paper *Full Nonradial Linear Stability of the B=1 Skyrmion Hedgehog at Physical and Zero Pion Mass* (`paper.md`), prepared for archival together with all verification code and certificates at https://github.com/mik-tf/skyrmion-nonradial-stability.

# References {#sec.refs .unnumbered}

- **[AN84]** G. S. Adkins, C. R. Nappi, *The Skyrme model with pion masses*, Nucl. Phys. B **233** (1984), no. 1, 109-115, doi:10.1016/0550-3213(84)90172-X.
- **[ANW83]** G. S. Adkins, C. R. Nappi, E. Witten, *Static properties of nucleons in the Skyrme model*, Nucl. Phys. B **228** (1983), no. 3, 552-566, doi:10.1016/0550-3213(83)90559-X.
- **[BCR07]** P. Bizoń, T. Chmaj, A. Rostworowski, *Asymptotic stability of the Skyrmion*, Phys. Rev. D **75** (2007), 121702, doi:10.1103/PhysRevD.75.121702, arXiv:math-ph/0701037.
- **[CDSS17]** M. Creek, R. Donninger, W. Schlag, S. Snelson, *Linear stability of the Skyrmion*, Int. Math. Res. Not. IMRN **2017**, no. 8, 2497-2537, doi:10.1093/imrn/rnw114, arXiv:1603.03662.
- **[Est86]** M. J. Esteban, *A direct variational approach to Skyrme's model for meson fields*, Comm. Math. Phys. **105** (1986), no. 4, 571-591, doi:10.1007/BF01238934.
- **[Est04]** M. J. Esteban, *Erratum: Existence of 3D Skyrmions*, Comm. Math. Phys. **251** (2004), no. 1, 209-210, doi:10.1007/s00220-004-1139-y, arXiv:math-ph/0401042.
- **[Joh17]** F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Comput. **66** (2017), no. 8, 1281-1292, doi:10.1109/TC.2017.2690633.
- **[MT91]** J. B. McLeod, W. C. Troy, *The Skyrme model for nucleons under spherical symmetry*, Proc. Roy. Soc. Edinburgh Sect. A **118** (1991), no. 3-4, 271-288, doi:10.1017/S0308210500029085.
- **[Sky61]** T. H. R. Skyrme, *A non-linear field theory*, Proc. Roy. Soc. London Ser. A **260** (1961), no. 1300, 127-138, doi:10.1098/rspa.1961.0018.
- **[Sky62]** T. H. R. Skyrme, *A unified field theory of mesons and baryons*, Nucl. Phys. **31** (1962), 556-569, doi:10.1016/0029-5582(62)90775-7.
