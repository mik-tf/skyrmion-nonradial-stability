import Mathlib.Tactic

/-!
# Pointwise Algebraic Identities and Positivity Assembly for the B=1 Skyrmion Stability Proof

## Exact Honest Scope

**What this file formalizes (18 theorems, zero `sorry`, standard Lean axioms `[propext, Classical.choice, Quot.sound]` only):**
1. Pointwise real-variable algebraic identities and completions of squares for the radial
   quadratic-form densities (`K >= 1` toroidal, `K = 0` breathing/dilation, `K = 1` translation
   factorization and 1D Riccati completion, and `K >= 2` `W`-multiplier completion and `L`-affine
   entries `M_L`), taking explicit symbolic derivative expressions (e.g., `Gp`, `Gpp`, `T1p`, `T2p`)
   and the trigonometric hypothesis `S^2 + C^2 = 1` as inputs.
   - Note: `k1_translation_factorization` leaves the mixed `-2 * (U * V / Ph) * w * wp` term
     explicit; in the analytical proof, integrating `-2 * (U * V / Ph) * w * w'` by parts folds
     `(U * V / Ph)'` into `q` (with boundary term `-(U * V / Ph) * w^2`) prior to applying
     `k1_riccati_completion`.
2. Exact assembled `K = 0` interface identity `k0_core_J_over_T_identity`, proving
   `core_k0(m^2 * r^2, S^2 / r^2, C, -r * G / S) / r^2 + m^2 * r^2 / (2 * S^2) = J / S^2`.
3. Exact `L`-monotonicity (`k2_det_monotonicity`, `k2_matrix_pos_def_all_L`) proving positive
   definiteness of `M_L` for all `L >= 6` from the `L = 6` inequalities and `alpha >= 1, beta >= 1`.
4. Exact zero-cancellation massive tail corridor difference identities (`massive_g0_riccati_identity`,
   `massive_tail_corridor_identity`).
5. Pointwise real-variable positivity and vanishing assembly (`full_nonradial_stability_assembly`),
   taking explicit real positivity hypotheses on `(r, S, G, A, B, d, Ph, p, U, V, W, E1, mu1, J)`.

**What this file does NOT formalize (handled externally in the manuscript and interval verifiers):**
- It does NOT link its real-variable hypotheses to the C99 or 400-bit Arb interval computations.
- It does NOT formalize calculus (differentiation or integration by parts), ODE existence/shooting,
  tail asymptotics, vector spherical harmonic completeness/orthogonality, Sobolev form-domain
  density, or a 6-dimensional kernel theorem on function spaces.
-/

namespace SkyrmionStability

/-! ## Section 1: Toroidal Sector (K >= 1) -/

/-- The toroidal quadratic-form density `L * (A2 * S^2 * Ctp^2 + (L - 2) * (1 + G^2) * S^2 * Ct^2)`
is nonnegative for all `L >= 2` (i.e. all grand spins `K >= 1`). -/
theorem toroidal_nonneg {r S G L Ct Ctp : ℝ} (hL : 2 ≤ L) :
    0 ≤ L * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) := by
  have h1 : 0 ≤ (r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 := by positivity
  have h2 : 0 ≤ (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2 := by
    have hL2 : 0 ≤ L - 2 := by linarith
    positivity
  have hL0 : 0 ≤ L := by linarith
  nlinarith

/-- For `K >= 2` (`L >= 6`), the toroidal density vanishes (where `r ≠ 0`, `S ≠ 0`)
if and only if `Ct = 0` and `Ctp = 0`. -/
theorem toroidal_kernel_ge2 {r S G L Ct Ctp : ℝ} (hr : r ≠ 0) (hS : S ≠ 0) (hL : 6 ≤ L) :
    L * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) = 0 ↔
      Ct = 0 ∧ Ctp = 0 := by
  constructor
  · intro h
    have hLpos : 0 < L := by linarith
    have hinner : (r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2 = 0 := by
      exact (mul_eq_zero.mp h).resolve_left (ne_of_gt hLpos)
    have hc1 : 0 < (r ^ 2 + S ^ 2) * S ^ 2 := by positivity
    have hL2 : 0 < L - 2 := by linarith
    have hc2 : 0 < (L - 2) * (1 + G ^ 2) * S ^ 2 := by positivity
    have h1 : 0 ≤ (r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 := by positivity
    have h2 : 0 ≤ (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2 := by positivity
    have hz1 : (r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 = 0 := by linarith
    have hz2 : (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2 = 0 := by linarith
    have hCtp2 : Ctp ^ 2 = 0 := (mul_eq_zero.mp hz1).resolve_left (ne_of_gt hc1)
    have hCt2 : Ct ^ 2 = 0 := (mul_eq_zero.mp hz2).resolve_left (ne_of_gt hc2)
    exact ⟨sq_eq_zero_iff.mp hCt2, sq_eq_zero_iff.mp hCtp2⟩
  · rintro ⟨rfl, rfl⟩
    ring

/-- For `K = 1` (`L = 2`), the toroidal density vanishes (where `r ≠ 0`, `S ≠ 0`)
if and only if `Ctp = 0`, characterizing the exact 3 rotation/isorotation zero modes. -/
theorem toroidal_kernel_k1 {r S G Ct Ctp : ℝ} (hr : r ≠ 0) (hS : S ≠ 0) :
    (2 : ℝ) * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (2 - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) = 0 ↔
      Ctp = 0 := by
  constructor
  · intro h
    have hc : 0 < (r ^ 2 + S ^ 2) * S ^ 2 := by positivity
    have hz : (r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 = 0 := by linarith
    exact sq_eq_zero_iff.mp ((mul_eq_zero.mp hz).resolve_left (ne_of_gt hc))
  · intro h
    rw [h]
    ring

/-! ## Section 2: K >= 2 Tail Bounds, Completion of Squares, and L-Monotonicity -/

/-- Exact non-canceling factorization of `beta` showing `beta >= 1` unconditionally. -/
theorem beta_ge_one {r S G : ℝ} (hr : r ≠ 0) :
    let x := S ^ 2 / r ^ 2
    let A1 := r ^ 2 + 2 * S ^ 2
    1 ≤ 1 + G ^ 2 + x - G ^ 2 * S ^ 2 / (4 * A1) := by
  intro x A1
  have hA1 : 0 < A1 := by positivity
  have hdiff : 1 + G ^ 2 + x - G ^ 2 * S ^ 2 / (4 * A1) - 1 =
      S ^ 2 / r ^ 2 + G ^ 2 * (4 * r ^ 2 + 7 * S ^ 2) / (4 * A1) := by
    dsimp only [x, A1]
    field_simp
    ring
  have hnonneg : 0 ≤ S ^ 2 / r ^ 2 + G ^ 2 * (4 * r ^ 2 + 7 * S ^ 2) / (4 * A1) := by
    positivity
  linarith

/-- Exact non-canceling factorization of `alpha` showing `alpha >= 1` whenever `G^2 <= 4(1 + x)`. -/
theorem alpha_ge_one {r S G : ℝ} (hr : r ≠ 0) (hG : G ^ 2 ≤ 4 * (1 + S ^ 2 / r ^ 2)) :
    let x := S ^ 2 / r ^ 2
    let A2 := r ^ 2 + S ^ 2
    1 ≤ 1 + x - G ^ 2 * S ^ 2 / (4 * A2) := by
  intro x A2
  have hA2 : 0 < A2 := by positivity
  have hfac : 0 ≤ 4 * (r ^ 2 + S ^ 2) - G ^ 2 * r ^ 2 := by
    have hr2 : 0 < r ^ 2 := by positivity
    have h1 : G ^ 2 * r ^ 2 ≤ 4 * (1 + S ^ 2 / r ^ 2) * r ^ 2 := by nlinarith
    have h2 : 4 * (1 + S ^ 2 / r ^ 2) * r ^ 2 = 4 * (r ^ 2 + S ^ 2) := by
      field_simp
    linarith
  have hdiff : 1 + x - G ^ 2 * S ^ 2 / (4 * A2) - 1 =
      S ^ 2 * (4 * (r ^ 2 + S ^ 2) - G ^ 2 * r ^ 2) / (4 * r ^ 2 * A2) := by
    dsimp only [x, A2]
    field_simp
    ring
  have hnonneg : 0 ≤ S ^ 2 * (4 * (r ^ 2 + S ^ 2) - G ^ 2 * r ^ 2) / (4 * r ^ 2 * A2) := by
    positivity
  linarith

/-- Quadratic determinant monotonicity for `M_L = [[A + L*al, k*d], [k*d, B + L*be]]`:
positivity of `det(M_6)` and `q'(6)` with `al > 0, be > 0` implies `det(M_L) > 0` for ALL `L >= 6`. -/
theorem k2_det_monotonicity {A B d al be L : ℝ}
    (hal : 0 < al) (hbe : 0 < be)
    (hdet6 : 0 < (A + 6 * al) * (B + 6 * be) - 6 * d ^ 2)
    (hqp6 : 0 < 12 * al * be + A * be + B * al - d ^ 2)
    (hL : 6 ≤ L) :
    0 < (A + L * al) * (B + L * be) - L * d ^ 2 := by
  have hid : (A + L * al) * (B + L * be) - L * d ^ 2 =
      ((A + 6 * al) * (B + 6 * be) - 6 * d ^ 2) +
      (L - 6) * (12 * al * be + A * be + B * al - d ^ 2) +
      (L - 6) ^ 2 * (al * be) := by ring
  rw [hid]
  have h1 : 0 ≤ (L - 6) * (12 * al * be + A * be + B * al - d ^ 2) := by nlinarith
  have h2 : 0 ≤ (L - 6) ^ 2 * (al * be) := by positivity
  linarith

/-- Positive definiteness of `M_L` for EVERY `L >= 6` simultaneously, from the single `L = 6` check. -/
theorem k2_matrix_pos_def_all_L {A B d al be L k y1 y2 : ℝ}
    (hal : 0 < al) (hbe : 0 < be)
    (hA6 : 0 < A + 6 * al)
    (hdet6 : 0 < (A + 6 * al) * (B + 6 * be) - 6 * d ^ 2)
    (hqp6 : 0 < 12 * al * be + A * be + B * al - d ^ 2)
    (hL : 6 ≤ L) (hk : k ^ 2 = L) :
    0 ≤ (A + L * al) * y1 ^ 2 + 2 * k * d * y1 * y2 + (B + L * be) * y2 ^ 2 ∧
    ((A + L * al) * y1 ^ 2 + 2 * k * d * y1 * y2 + (B + L * be) * y2 ^ 2 = 0 ↔
      y1 = 0 ∧ y2 = 0) := by
  have hAL : 0 < A + L * al := by nlinarith
  have hdetL : 0 < (A + L * al) * (B + L * be) - L * d ^ 2 :=
    k2_det_monotonicity hal hbe hdet6 hqp6 hL
  have hcomp : (A + L * al) * ((A + L * al) * y1 ^ 2 + 2 * k * d * y1 * y2 + (B + L * be) * y2 ^ 2) =
      ((A + L * al) * y1 + k * d * y2) ^ 2 +
      ((A + L * al) * (B + L * be) - L * d ^ 2) * y2 ^ 2 := by
    linear_combination -d ^ 2 * y2 ^ 2 * hk
  have hnonneg : 0 ≤ (A + L * al) * y1 ^ 2 + 2 * k * d * y1 * y2 + (B + L * be) * y2 ^ 2 := by
    have hsq : 0 ≤ ((A + L * al) * y1 + k * d * y2) ^ 2 +
        ((A + L * al) * (B + L * be) - L * d ^ 2) * y2 ^ 2 := by positivity
    nlinarith
  refine ⟨hnonneg, ?_⟩
  constructor
  · intro hz
    rw [hz, mul_zero] at hcomp
    have hzero : ((A + L * al) * y1 + k * d * y2) ^ 2 +
        ((A + L * al) * (B + L * be) - L * d ^ 2) * y2 ^ 2 = 0 := hcomp.symm
    have hsq1 : 0 ≤ ((A + L * al) * y1 + k * d * y2) ^ 2 := sq_nonneg _
    have hsq2 : 0 ≤ ((A + L * al) * (B + L * be) - L * d ^ 2) * y2 ^ 2 := by positivity
    have hy2_term : ((A + L * al) * (B + L * be) - L * d ^ 2) * y2 ^ 2 = 0 := by linarith
    have hy2_sq : y2 ^ 2 = 0 := (mul_eq_zero.mp hy2_term).resolve_left (ne_of_gt hdetL)
    have hy2 : y2 = 0 := sq_eq_zero_iff.mp hy2_sq
    subst hy2
    have hterm : ((A + L * al) * y1) ^ 2 = 0 := by simpa using hzero
    have hy1 : (A + L * al) * y1 = 0 := sq_eq_zero_iff.mp hterm
    exact ⟨(mul_eq_zero.mp hy1).resolve_left (ne_of_gt hAL), rfl⟩
  · rintro ⟨rfl, rfl⟩
    ring

/-- General 2x2 completion of squares modulo a total derivative `(y^T W y)'`. -/
theorem k2_completion_of_squares
    {A1 A2 R11 R12 R21 R22 S11 S12 S22 W11 W12 W22 W11p W12p W22p y1 y2 z1 z2 : ℝ}
    (hA1 : A1 ≠ 0) (hA2 : A2 ≠ 0) :
    let M11 := S11 - W11p - (W11 - R11) ^ 2 / A1 - (W12 - R21) ^ 2 / A2
    let M12 := S12 - W12p - (W11 - R11) * (W12 - R12) / A1 - (W12 - R21) * (W22 - R22) / A2
    let M22 := S22 - W22p - (W12 - R12) ^ 2 / A1 - (W22 - R22) ^ 2 / A2
    (A1 * z1 ^ 2 + A2 * z2 ^ 2 +
      2 * (z1 * (R11 * y1 + R12 * y2) + z2 * (R21 * y1 + R22 * y2)) +
      S11 * y1 ^ 2 + 2 * S12 * y1 * y2 + S22 * y2 ^ 2) -
    (2 * W11 * y1 * z1 + 2 * W12 * (y1 * z2 + y2 * z1) + 2 * W22 * y2 * z2 +
      W11p * y1 ^ 2 + 2 * W12p * y1 * y2 + W22p * y2 ^ 2) =
    (A1 * z1 + (R11 - W11) * y1 + (R12 - W12) * y2) ^ 2 / A1 +
    (A2 * z2 + (R21 - W12) * y1 + (R22 - W22) * y2) ^ 2 / A2 +
    (M11 * y1 ^ 2 + 2 * M12 * y1 * y2 + M22 * y2 ^ 2) := by
  intro M11 M12 M22
  dsimp only [M11, M12, M22]
  field_simp
  ring

/-- Exact verification that the multiplier `W = [[4CGS, -(3/2)kGS], [-(3/2)kGS, -CG A2/S]]`
produces the exact `L`-affine matrix `M_L = [[A + L*al, k*d], [k*d, B + L*be]]`. -/
theorem k2_M_L_entries {r S C G Gp m L k : ℝ}
    (hr : r ≠ 0) (hS : S ≠ 0) (hk : k ^ 2 = L) :
    let A1 := r ^ 2 + 2 * S ^ 2
    let A2 := r ^ 2 + S ^ 2
    let x := S ^ 2 / r ^ 2
    let br := m ^ 2 * r ^ 2 * C + 2 * G ^ 2 - 4 * G ^ 2 * S ^ 2 + 2 + 6 * x - 4 * S ^ 2 - 8 * S ^ 4 / r ^ 2
    let R11 := 4 * C * G * S
    let R12 := -2 * G * k * S
    let R21 := -G * k * S
    let R22 := -C * G * A2 / S
    let S11 := br + L * (1 + x)
    let S12 := -C * k * (G ^ 2 + 4 * x + 2)
    let S22 := (L - 2) * (1 + G ^ 2) + L * x + C ^ 2 * G ^ 2 * A2 / S ^ 2
    let W11 := 4 * C * G * S
    let W12 := -(3 / 2 : ℝ) * k * G * S
    let W22 := -C * G * A2 / S
    let W11p := 4 * (-S * G * G * S + C * Gp * S + C * G * C * G)
    let W12p := -(3 / 2 : ℝ) * k * (Gp * S + G * C * G)
    let W22p := -((-S * G * G * A2 + C * Gp * A2 + C * G * (2 * r + 2 * S * C * G)) * S -
                  C * G * A2 * (C * G)) / S ^ 2
    let al := 1 + x - G ^ 2 * S ^ 2 / (4 * A2)
    let be := 1 + G ^ 2 + x - G ^ 2 * S ^ 2 / (4 * A1)
    let A := br - W11p
    let B := -2 * (1 + G ^ 2) + C ^ 2 * G ^ 2 * A2 / S ^ 2 - W22p
    let d := -C * (G ^ 2 + 4 * x + 2) + (3 / 2 : ℝ) * (Gp * S + G * C * G)
    (S11 - W11p - (W11 - R11) ^ 2 / A1 - (W12 - R21) ^ 2 / A2 = A + L * al) ∧
    (S12 - W12p - (W11 - R11) * (W12 - R12) / A1 - (W12 - R21) * (W22 - R22) / A2 = k * d) ∧
    (S22 - W22p - (W12 - R12) ^ 2 / A1 - (W22 - R22) ^ 2 / A2 = B + L * be) := by
  intro A1 A2 x br R11 R12 R21 R22 S11 S12 S22 W11 W12 W22 W11p W12p W22p al be A B d
  have hA1 : A1 ≠ 0 := by positivity
  have hA2 : A2 ≠ 0 := by positivity
  refine ⟨?_, ?_, ?_⟩
  · dsimp only [S11, W11p, W11, R11, W12, R21, A, al, A1, A2, x]
    rw [← hk]
    field_simp
    ring
  · dsimp only [S12, W12p, W11, R11, W12, R12, R21, W22, R22, d, A1, A2, x]
    field_simp
    ring
  · dsimp only [S22, W22p, W12, R12, W22, R22, B, be, A1, A2, x]
    rw [← hk]
    field_simp
    ring

/-! ## Section 3: K = 0 Breathing Mode Identity and Jacobi Completion of Squares -/

/-- Exact dilation identity `H_0(-r F') = 4 S J` modulo `S^2 + C^2 = 1` and the profile ODE. -/
theorem k0_dilation_identity {r S C G m : ℝ}
    (hr : r ≠ 0) (htrig : S ^ 2 + C ^ 2 = 1) :
    let A1 := r ^ 2 + 2 * S ^ 2
    let x := S ^ 2 / r ^ 2
    let br := m ^ 2 * r ^ 2 * C + 2 * G ^ 2 - 4 * G ^ 2 * S ^ 2 + 2 + 6 * x - 4 * S ^ 2 - 8 * S ^ 4 / r ^ 2
    let Gp := (m ^ 2 * r ^ 2 * S - 2 * r * G - 2 * S * C * (G ^ 2 - 1 - x)) / A1
    let A1p := 2 * r + 4 * S * C * G
    let xp := (2 * S * C * G * r - 2 * S ^ 2) / r ^ 3
    let Gpp := (2 * m ^ 2 * r * S + m ^ 2 * r ^ 2 * C * G - 2 * G - 2 * r * Gp
                - 2 * (C ^ 2 * G - S ^ 2 * G) * (G ^ 2 - 1 - x)
                - 2 * S * C * (2 * G * Gp - xp) - A1p * Gp) / A1
    let h := -r * G
    let hp := -G - r * Gp
    let hpp := -2 * Gp - r * Gpp
    let R11 := 4 * C * G * S
    let R11p := 4 * (-S * G ^ 2 * S + C * Gp * S + C ^ 2 * G ^ 2)
    let H0h := -(A1p * hp + A1 * hpp + R11p * h + R11 * hp) + R11 * hp + br * h
    let J := S * Gp + C * (G ^ 2 - x) + m ^ 2 * r ^ 2 / 2
    H0h = 4 * S * J := by
  intro A1 x br Gp A1p xp Gpp h hp hpp R11 R11p H0h J
  have hA1 : A1 ≠ 0 := by positivity
  have hC2 : C ^ 2 = 1 - S ^ 2 := by linarith
  dsimp only [H0h, J, A1p, xp, Gpp, h, hp, hpp, R11, R11p, br, Gp, x, A1]
  field_simp
  ring_nf
  rw [hC2]
  ring

/-- Pointwise Jacobi completion of squares for `K = 0`. -/
theorem k0_jacobi_completion {A1 A1p R11 R11p br h hp hpp psi psip : ℝ} :
    let a := h * psi
    let ap := hp * psi + h * psip
    let H0h := -(A1p * hp + A1 * hpp + R11p * h + R11 * hp) + R11 * hp + br * h
    let bdry_deriv := (A1p * hp + A1 * hpp + R11p * h + R11 * hp) * h * psi ^ 2 +
                      (A1 * hp + R11 * h) * (hp * psi ^ 2 + 2 * h * psi * psip)
    A1 * ap ^ 2 + 2 * R11 * a * ap + br * a ^ 2 - bdry_deriv =
      A1 * h ^ 2 * psip ^ 2 + H0h * h * psi ^ 2 := by
  intro a ap H0h bdry_deriv
  dsimp only [a, ap, H0h, bdry_deriv]
  ring

/-- Exact assembled `K = 0` core interface identity:
`core_k0(m^2 * r^2, S^2 / r^2, C, -r * G / S) / r^2 + m^2 * r^2 / (2 * S^2) = J / S^2`. -/
theorem k0_core_J_over_T_identity {r S C G m : ℝ}
    (hr : r ≠ 0) (hS : S ≠ 0) :
    let A1 := r ^ 2 + 2 * S ^ 2
    let x := S ^ 2 / r ^ 2
    let mM := m ^ 2 * r ^ 2
    let g := -r * G / S
    let Gp := (m ^ 2 * r ^ 2 * S - 2 * r * G - 2 * S * C * (G ^ 2 - 1 - x)) / A1
    let J := S * Gp + C * (G ^ 2 - x) + m ^ 2 * r ^ 2 / 2
    let v := 1 + x - g ^ 2 * x
    let H := (2 * g + 2 * C * v + mM) / (1 + 2 * x) + C * (g ^ 2 - 1)
    H / r ^ 2 + mM / (2 * S ^ 2) = J / S ^ 2 := by
  intro A1 x mM g Gp J v H
  have hA1 : A1 ≠ 0 := by positivity
  have hden : 1 + 2 * x ≠ 0 := by positivity
  dsimp only [H, v, J, Gp, g, mM, x, A1]
  field_simp [hr, hS, hA1, hden]
  ring

/-! ## Section 4: K = 1 Translation Factorization and Riccati Completion -/

/-- Exact `K = 1` (`L = 2`) pointwise translation factorization (taking explicit symbolic
derivatives `Gp`, `T1p`, `T2p` and `S^2 + C^2 = 1`): substituting `a = G * phi`, `B = phi/r + w`
splits `Q_1` into a perfect square in `phip`, a reduced quadratic in `(w, wp)` (retaining the
mixed `-2 * (U * V / Ph) * w * wp` term, which integrates by parts into `q` before applying
`k1_riccati_completion`), and the total-derivative expression `bdry`. -/
theorem k1_translation_factorization {r S C G m phi phip w wp : ℝ}
    (hr : r ≠ 0) (htrig : S ^ 2 + C ^ 2 = 1) :
    let A1 := r ^ 2 + 2 * S ^ 2
    let A2 := r ^ 2 + S ^ 2
    let x := S ^ 2 / r ^ 2
    let br := m ^ 2 * r ^ 2 * C + 2 * G ^ 2 - 4 * G ^ 2 * S ^ 2 + 2 + 6 * x - 4 * S ^ 2 - 8 * S ^ 4 / r ^ 2
    let Gp := (m ^ 2 * r ^ 2 * S - 2 * r * G - 2 * S * C * (G ^ 2 - 1 - x)) / A1
    let a := G * phi
    let ap := Gp * phi + G * phip
    let B := phi / r + w
    let Bp := phip / r - phi / r ^ 2 + wp
    let Q1 := A1 * ap ^ 2 + 8 * C * G * S * a * ap + (br + 2 * (1 + x)) * a ^ 2 +
              2 * (A2 * S ^ 2 * Bp ^ 2 + 2 * S ^ 2 * x * B ^ 2
                   - 4 * G * S ^ 2 * ap * B - 2 * G * S ^ 2 * a * Bp
                   - (4 * C * S * G ^ 2 + 4 * C * S + 8 * C * S ^ 3 / r ^ 2) * a * B)
    let Ph := A1 * G ^ 2 + 2 * A2 * x
    let U := 2 * A2 * S ^ 2 / r
    let V := 2 * S ^ 2 * (1 + x - G ^ 2)
    let T1 := (2 * C * G ^ 3 * S * r ^ 3 + 2 * C * G * S ^ 3 * r + 2 * C * G * S * r ^ 3
               - 6 * G ^ 2 * S ^ 2 * r ^ 2 - 2 * G ^ 2 * r ^ 4 + G * S * m ^ 2 * r ^ 5
               - 2 * S ^ 4 - 2 * S ^ 2 * r ^ 2) / r ^ 3
    let T2 := -4 * S ^ 2 * (G ^ 2 * r ^ 2 + S ^ 2 + r ^ 2) / r ^ 2
    let T1p :=
      ((-2 * S ^ 2 * G ^ 4 * r ^ 3 + 6 * C * G ^ 2 * Gp * S * r ^ 3 + 2 * C ^ 2 * G ^ 4 * r ^ 3 + 6 * C * G ^ 3 * S * r ^ 2
        - 2 * S ^ 4 * G ^ 2 * r + 2 * C * Gp * S ^ 3 * r + 6 * C ^ 2 * G ^ 2 * S ^ 2 * r + 2 * C * G * S ^ 3
        - 2 * S ^ 2 * G ^ 2 * r ^ 3 + 2 * C * Gp * S * r ^ 3 + 2 * C ^ 2 * G ^ 2 * r ^ 3 + 6 * C * G * S * r ^ 2
        - 12 * G * Gp * S ^ 2 * r ^ 2 - 12 * G ^ 3 * S * C * r ^ 2 - 12 * G ^ 2 * S ^ 2 * r
        - 4 * G * Gp * r ^ 4 - 8 * G ^ 2 * r ^ 3
        + Gp * S * m ^ 2 * r ^ 5 + G ^ 2 * C * m ^ 2 * r ^ 5 + 5 * G * S * m ^ 2 * r ^ 4
        - 8 * S ^ 3 * C * G - 4 * S * C * G * r ^ 2 - 4 * S ^ 2 * r) * r ^ 3
       - 3 * r ^ 2 * (2 * C * G ^ 3 * S * r ^ 3 + 2 * C * G * S ^ 3 * r + 2 * C * G * S * r ^ 3
               - 6 * G ^ 2 * S ^ 2 * r ^ 2 - 2 * G ^ 2 * r ^ 4 + G * S * m ^ 2 * r ^ 5
               - 2 * S ^ 4 - 2 * S ^ 2 * r ^ 2)) / r ^ 6
    let T2p :=
      ((-8 * S * C * G * (G ^ 2 * r ^ 2 + S ^ 2 + r ^ 2)
        - 4 * S ^ 2 * (2 * G * Gp * r ^ 2 + 2 * G ^ 2 * r + 2 * S * C * G + 2 * r)) * r ^ 2
       - 2 * r * (-4 * S ^ 2 * (G ^ 2 * r ^ 2 + S ^ 2 + r ^ 2))) / r ^ 4
    let bdry := T1p * phi ^ 2 + 2 * T1 * phi * phip + T2p * phi * w + T2 * (phip * w + phi * wp)
    Ph ≠ 0 →
      Q1 - bdry =
        Ph * (phip + (U * wp + V * w) / Ph) ^ 2 +
        (2 * A2 * S ^ 2 * A1 * G ^ 2 / Ph) * wp ^ 2 +
        (4 * S ^ 4 / r ^ 2 - V ^ 2 / Ph) * w ^ 2 -
        2 * (U * V / Ph) * w * wp := by
  intro A1 A2 x br Gp a ap B Bp Q1 Ph U V T1 T2 T1p T2p bdry hPh
  have hA1 : A1 ≠ 0 := by positivity
  -- Split into (1) algebraic completion of square in phip, and (2) polynomial identity for Q1 - bdry
  have hcomp :
      Ph * (phip + (U * wp + V * w) / Ph) ^ 2 +
      (2 * A2 * S ^ 2 * A1 * G ^ 2 / Ph) * wp ^ 2 +
      (4 * S ^ 4 / r ^ 2 - V ^ 2 / Ph) * w ^ 2 -
      2 * (U * V / Ph) * w * wp =
      Ph * phip ^ 2 + 2 * U * phip * wp + 2 * V * phip * w +
      2 * A2 * S ^ 2 * wp ^ 2 + 4 * S ^ 4 / r ^ 2 * w ^ 2 := by
    have hU2_mul : 2 * A2 * S ^ 2 * Ph - U ^ 2 = 2 * A2 * S ^ 2 * A1 * G ^ 2 := by
      dsimp only [Ph, U, A1, A2, x]
      field_simp [hr]
      ring
    have hU2 : 2 * A2 * S ^ 2 - U ^ 2 / Ph = 2 * A2 * S ^ 2 * A1 * G ^ 2 / Ph := by
      field_simp [hPh]
      exact hU2_mul
    have hstep :
        Ph * (phip + (U * wp + V * w) / Ph) ^ 2 +
        (2 * A2 * S ^ 2 - U ^ 2 / Ph) * wp ^ 2 +
        (4 * S ^ 4 / r ^ 2 - V ^ 2 / Ph) * w ^ 2 -
        2 * (U * V / Ph) * w * wp =
        Ph * phip ^ 2 + 2 * U * phip * wp + 2 * V * phip * w +
        2 * A2 * S ^ 2 * wp ^ 2 + 4 * S ^ 4 / r ^ 2 * w ^ 2 := by
      field_simp [hPh]
      ring
    rw [← hU2]
    exact hstep
  rw [hcomp]
  -- Now prove Q1 - bdry = Ph*phip^2 + 2*U*phip*wp + 2*V*phip*w + 2*A2*S^2*wp^2 + 4*S^4/r^2*w^2
  -- Notice this has ZERO Ph in the denominator, only r and A1!
  have hC2 : C ^ 2 = 1 - S ^ 2 := by linarith
  dsimp only [Q1, bdry, a, ap, B, Bp, Ph, U, V, T1, T2, T1p, T2p, br, Gp, x, A1, A2]
  field_simp [hr, hA1]
  ring_nf
  rw [hC2]
  ring

/-! ## Section 5: Riccati Completion of Squares and Massive Tail Corridor Identity -/

/-- Exact 1D Riccati completion of squares: for any `p ≠ 0`,
`p * wp^2 + q * w^2 + (W * w^2)' = p * (wp + (W / p) * w)^2 + (q + Wp - W^2 / p) * w^2`. -/
theorem k1_riccati_completion {p q W Wp w wp : ℝ} (hp : p ≠ 0) :
    p * wp ^ 2 + q * w ^ 2 + (Wp * w ^ 2 + 2 * W * w * wp) =
      p * (wp + W / p * w) ^ 2 + (q + Wp - W ^ 2 / p) * w ^ 2 := by
  field_simp
  ring

/-- Positivity and exact 3D translation kernel characterization for the reduced `K = 1` density. -/
theorem k1_hardy_bound_and_kernel {Ph p U V W S E1 mu1 phip w wp : ℝ}
    (hPh : 0 < Ph) (hp : 0 < p) (hS : S ≠ 0) (hmu : 0 < mu1) (hE1 : mu1 ≤ E1) :
    let dens := Ph * (phip + (U * wp + V * w) / Ph) ^ 2 +
                p * (wp + W / p * w) ^ 2 + S ^ 2 * E1 * w ^ 2
    mu1 * S ^ 2 * w ^ 2 ≤ dens ∧
    (dens = 0 ↔ w = 0 ∧ wp = 0 ∧ phip = 0) := by
  intro dens
  have h1 : 0 ≤ Ph * (phip + (U * wp + V * w) / Ph) ^ 2 := by positivity
  have h2 : 0 ≤ p * (wp + W / p * w) ^ 2 := by positivity
  have hSw : 0 ≤ S ^ 2 * w ^ 2 := by positivity
  have h3 : mu1 * S ^ 2 * w ^ 2 ≤ S ^ 2 * E1 * w ^ 2 := by nlinarith
  refine ⟨by dsimp only [dens]; linarith, ?_⟩
  constructor
  · intro hz
    have hmuS2 : 0 < mu1 * S ^ 2 := by positivity
    have hzero_le : mu1 * S ^ 2 * w ^ 2 ≤ 0 := by dsimp only [dens] at hz; linarith
    have hzero_ge : 0 ≤ mu1 * S ^ 2 * w ^ 2 := by positivity
    have hw_term : mu1 * S ^ 2 * w ^ 2 = 0 := by linarith
    have hw2 : w ^ 2 = 0 := (mul_eq_zero.mp hw_term).resolve_left (ne_of_gt hmuS2)
    have hw : w = 0 := sq_eq_zero_iff.mp hw2
    subst hw
    have hwp_term : p * (wp + W / p * 0) ^ 2 = 0 := by
      dsimp only [dens] at hz
      have : 0 ≤ Ph * (phip + (U * wp + V * 0) / Ph) ^ 2 := by positivity
      have : 0 ≤ p * (wp + W / p * 0) ^ 2 := by positivity
      linarith
    have hwp2 : wp ^ 2 = 0 := by
      have hsq : (wp + W / p * 0) ^ 2 = 0 := (mul_eq_zero.mp hwp_term).resolve_left (ne_of_gt hp)
      simpa using hsq
    have hwp : wp = 0 := sq_eq_zero_iff.mp hwp2
    subst hwp
    have hphip_term : Ph * (phip + (U * 0 + V * 0) / Ph) ^ 2 = 0 := by
      dsimp only [dens] at hz
      simpa using hz
    have hphip2 : phip ^ 2 = 0 := by
      have hsq : (phip + (U * 0 + V * 0) / Ph) ^ 2 = 0 :=
        (mul_eq_zero.mp hphip_term).resolve_left (ne_of_gt hPh)
      simpa using hsq
    exact ⟨rfl, rfl, sq_eq_zero_iff.mp hphip2⟩
  · rintro ⟨rfl, rfl, rfl⟩
    dsimp only [dens]
    ring

/-- Exact Riccati identity for the massive Yukawa dipole logarithmic derivative `g0(t) = m + t + t^2/(m+t)`. -/
theorem massive_g0_riccati_identity {m t : ℝ} (hmt : m + t ≠ 0) :
    let g0 := m + t + t ^ 2 / (m + t);
    (-(t ^ 2) * (m ^ 2 + 4 * m * t + 2 * t ^ 2) / (m + t) ^ 2) =
      g0 ^ 2 - 2 * t * g0 - m ^ 2 - 2 * t ^ 2 := by
  intro g0
  dsimp only [g0]
  field_simp
  ring

/-- Exact zero-cancellation difference identity for the massive tail trapping corridor. -/
theorem massive_tail_corridor_identity {m t C T_s sig : ℝ}
    (hmt : m + t ≠ 0) (hC1 : 1 + C ≠ 0) (hden : 1 + 2 * (T_s * t ^ 2) ≠ 0)
    (hT : T_s = 1 - C ^ 2) :
    let g0 := m + t + t ^ 2 / (m + t)
    let g0_dr := -(t ^ 2) * (m ^ 2 + 4 * m * t + 2 * t ^ 2) / (m + t) ^ 2
    let gv := g0 + sig
    let xv := T_s * t ^ 2
    let dg_raw := C * gv ^ 2 - (2 * t * gv + 2 * C * (1 + xv - gv ^ 2 * T_s) * t ^ 2 + m ^ 2) / (1 + 2 * xv)
    let dg_diff :=
      sig * (2 * (g0 - t) + sig)
      - (T_s / (1 + C)) * gv ^ 2
      + 2 * xv * (m ^ 2 + 2 * t * gv) / (1 + 2 * xv)
      + 2 * t ^ 2 / (1 + 2 * xv) * (T_s / (1 + C) + (2 - C) * xv + C * gv ^ 2 * T_s)
    dg_raw - g0_dr = dg_diff := by
  intro g0 g0_dr gv xv dg_raw dg_diff
  have hric : g0_dr = g0 ^ 2 - 2 * t * g0 - m ^ 2 - 2 * t ^ 2 := massive_g0_riccati_identity hmt
  dsimp only [dg_raw, dg_diff, gv]
  rw [hric]
  have hden' : 1 + 2 * xv ≠ 0 := hden
  field_simp [hC1, hden']
  dsimp only [xv]
  rw [hT]
  ring

/-! ## Section 6: Master Nonradial Stability Assembly Theorem -/

/-- Pointwise real-variable assembly theorem across ALL grand spins `K >= 0`.
Concludes pointwise real-variable positivity and vanishing equivalences from explicit
real-variable positivity hypotheses (external to interval arithmetic and function spaces). -/
theorem full_nonradial_stability_assembly
    {r S G A B d Ph p U V W E1 mu1 J : ℝ}
    (hr : 0 < r) (hS : 0 < S) (hG : G < 0)
    (hPh : 0 < Ph) (hp : 0 < p) (hmu : 0 < mu1)
    (hJ : 0 < J)
    (hE1 : mu1 ≤ E1)
    (hGbound : G ^ 2 ≤ 4 * (1 + S ^ 2 / r ^ 2))
    (hA6 : 0 < A + 6 * (1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2))))
    (hdet6 : 0 < (A + 6 * (1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2)))) *
                 (B + 6 * (1 + G ^ 2 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + 2 * S ^ 2)))) -
                 6 * d ^ 2)
    (hqp6 : 0 < 12 * (1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2))) *
                    (1 + G ^ 2 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + 2 * S ^ 2))) +
                A * (1 + G ^ 2 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + 2 * S ^ 2))) +
                B * (1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2))) - d ^ 2) :
    -- (1) K = 0 breathing mode: strictly positive
    (∀ psi psip : ℝ,
      let h := -r * G
      let A1 := r ^ 2 + 2 * S ^ 2
      0 ≤ A1 * h ^ 2 * psip ^ 2 + (4 * S * J) * h * psi ^ 2 ∧
      (A1 * h ^ 2 * psip ^ 2 + (4 * S * J) * h * psi ^ 2 = 0 ↔ psi = 0 ∧ psip = 0)) ∧
    -- (2) K = 1 radial-spheroidal: Hardy lower bound mu1 * S^2 * w^2 and exact 3D translation kernel
    (∀ phip w wp : ℝ,
      let dens := Ph * (phip + (U * wp + V * w) / Ph) ^ 2 +
                  p * (wp + W / p * w) ^ 2 + S ^ 2 * E1 * w ^ 2
      mu1 * S ^ 2 * w ^ 2 ≤ dens ∧ (dens = 0 ↔ w = 0 ∧ wp = 0 ∧ phip = 0)) ∧
    -- (3) K = 1 toroidal: nonnegative with exact 3D rotation/isorotation kernel C_t' = 0
    (∀ Ct Ctp : ℝ,
      0 ≤ (2 : ℝ) * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (2 - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) ∧
      ((2 : ℝ) * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (2 - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) = 0 ↔ Ctp = 0)) ∧
    -- (4) ALL K >= 2 (L >= 6): BOTH radial-spheroidal M_L AND toroidal strictly positive
    (∀ L k y1 y2 Ct Ctp : ℝ, 6 ≤ L → k ^ 2 = L →
      let al := 1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2))
      let be := 1 + G ^ 2 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + 2 * S ^ 2))
      0 ≤ (A + L * al) * y1 ^ 2 + 2 * k * d * y1 * y2 + (B + L * be) * y2 ^ 2 ∧
      ((A + L * al) * y1 ^ 2 + 2 * k * d * y1 * y2 + (B + L * be) * y2 ^ 2 = 0 ↔ y1 = 0 ∧ y2 = 0) ∧
      0 ≤ L * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) ∧
      (L * ((r ^ 2 + S ^ 2) * S ^ 2 * Ctp ^ 2 + (L - 2) * (1 + G ^ 2) * S ^ 2 * Ct ^ 2) = 0 ↔ Ct = 0 ∧ Ctp = 0)) := by
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hS0 : S ≠ 0 := ne_of_gt hS
  have hal1 : 1 ≤ 1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2)) :=
    alpha_ge_one hr0 hGbound
  have hbe1 : 1 ≤ 1 + G ^ 2 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + 2 * S ^ 2)) :=
    beta_ge_one hr0
  have hal0 : 0 < 1 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + S ^ 2)) := by linarith
  have hbe0 : 0 < 1 + G ^ 2 + S ^ 2 / r ^ 2 - G ^ 2 * S ^ 2 / (4 * (r ^ 2 + 2 * S ^ 2)) := by linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro psi psip h A1
    have hh : 0 < h := by dsimp only [h]; nlinarith
    have hA1 : 0 < A1 := by dsimp only [A1]; positivity
    have hc1 : 0 < A1 * h ^ 2 := by positivity
    have hc2 : 0 < (4 * S * J) * h := by positivity
    refine ⟨by positivity, ?_⟩
    constructor
    · intro hz
      have h1 : 0 ≤ A1 * h ^ 2 * psip ^ 2 := by positivity
      have h2 : 0 ≤ (4 * S * J) * h * psi ^ 2 := by positivity
      have hz1 : A1 * h ^ 2 * psip ^ 2 = 0 := by linarith
      have hz2 : (4 * S * J) * h * psi ^ 2 = 0 := by linarith
      have hpsip2 : psip ^ 2 = 0 := (mul_eq_zero.mp hz1).resolve_left (ne_of_gt hc1)
      have hpsi2 : psi ^ 2 = 0 := (mul_eq_zero.mp hz2).resolve_left (ne_of_gt hc2)
      exact ⟨sq_eq_zero_iff.mp hpsi2, sq_eq_zero_iff.mp hpsip2⟩
    · rintro ⟨rfl, rfl⟩
      ring
  · intro phip w wp
    exact k1_hardy_bound_and_kernel hPh hp hS0 hmu hE1
  · intro Ct Ctp
    exact ⟨toroidal_nonneg (by norm_num), toroidal_kernel_k1 hr0 hS0⟩
  · intro L k y1 y2 Ct Ctp hL hk al be
    have hk2 := k2_matrix_pos_def_all_L (y1 := y1) (y2 := y2) hal0 hbe0 hA6 hdet6 hqp6 hL hk
    exact ⟨hk2.1, hk2.2, toroidal_nonneg (by linarith), toroidal_kernel_ge2 hr0 hS0 hL⟩

end SkyrmionStability
