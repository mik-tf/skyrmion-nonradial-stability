"""Generate non-rigorous high-accuracy K=1 piecewise-cubic witnesses z(r) in r
(exact dyadic knots, exact rational continuous Hermite/power-basis coefficients)
for both massive (m = 0.526) and massless (m = 0) B=1 Skyrmion hedgehogs.

Output witness_data.json is treated strictly as an untrusted hint by the
rigorous Arb, C99, and mpmath verifiers.
"""
import json
import math
import numpy as np
from fractions import Fraction
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

# 100-bit guesses from quad-precision locate.c (will be rigorously bracketed in Arb/C99)
B_MASSIVE_NUM = 2867511643978114595018615824663
B_MASSLESS_NUM = 2544844356497127855658434308230
B_SHIFT = 100

M2_MASSIVE = (263 * 263) / 250000.0
M_MASSIVE = 263 / 500.0


def integrate_profile_float(b, m2, r_max):
    """Integrate (S, C, G) from r0=1e-4 to r_max in float64 using origin series."""
    r0 = 1e-4
    # Origin series to M^2
    M = r0 * r0
    # q = b + q1*M + ..., s = b + s1*M + ..., c = 1 - b^2/2 M + ...
    # At r0 = 1e-4, M = 1e-8; compute 4 terms accurately
    q = [b]
    s = [b]
    c = [1.0]
    for k in range(1, 8):
        # c_k = -(sum_{i=0}^{k-1} s_i q_{k-1-i}) / (2k)
        ck = -sum(s[i] * q[k - 1 - i] for i in range(k)) / (2 * k)
        c.append(ck)
        # use temporary zeros for q_k, s_k
        q.append(0.0)
        s.append(0.0)
        # Compute series up to k
        def conv(a, bb, n):
            return sum(a[i] * bb[n - i] for i in range(n + 1))
        ss = [conv(s, s, j) for j in range(k + 1)]
        qq = [conv(q, q, j) for j in range(k + 1)]
        sc = [conv(s, c, j) for j in range(k + 1)]
        K = [qq[j] - ss[j] - (1.0 if j == 0 else 0.0) for j in range(k + 1)]
        den = [2.0 * ss[j] + (1.0 if j == 0 else 0.0) for j in range(k + 1)]
        nu = []
        for j in range(k + 1):
            num_j = -2.0 * q[j] - 2.0 * conv(sc, K, j) - (m2 * s[j - 1] if j > 0 else 0.0)
            val = (num_j - sum(den[i] * nu[j - i] for i in range(1, j + 1))) / den[0]
            nu.append(val)
        rq = nu[k]
        rs = conv(c, q, k) - s[k]
        det = 2.0 * k * (2.0 * k + 3.0)
        q[k] = ((2.0 * k + 1.0) * rq + 2.0 * rs) / det
        s[k] = (rq + (2.0 * k + 2.0) * rs) / det

    qv = sum(q[k] * (M ** k) for k in range(len(q)))
    sv = sum(s[k] * (M ** k) for k in range(len(s)))
    cv = sum(c[k] * (M ** k) for k in range(len(c)))
    y0 = [r0 * sv, -cv, -qv]

    def ode(t, y):
        r = math.exp(t)
        S, C, G = y
        r2 = r * r
        S2 = S * S
        Gp = (m2 * r2 * S - 2.0 * r * G - 2.0 * S * C * (G * G - 1.0 - S2 / r2)) / (r2 + 2.0 * S2)
        return [r * C * G, -r * S * G, r * Gp]

    sol = solve_ivp(
        ode,
        (math.log(r0), math.log(r_max)),
        y0,
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert sol.success, sol.message
    return sol


def eval_k1_coeffs(r, S, C, G, m2):
    """Evaluate E1(z, Dz) = c0 + c1*z + c2*z^2 + pi1*Dz where E1 is certfun.core_k1."""
    # Use Dual-like exact formula via certfun
    import certfun as cf
    mM = m2 * r * r
    T = S * S
    x = T / (r * r)
    g = -r * G / S
    V = cf.core_vars(mM, T, x, C, g)
    # E1 is quadratic in z and linear in Dz:
    # E1(z, Dz) = E1(0, 0) + z * d/dz + z^2 * (-pi1) + Dz * pi1
    e00 = cf.core_k1(V, 0.0, 0.0)
    e10 = cf.core_k1(V, 1.0, 0.0)
    em10 = cf.core_k1(V, -1.0, 0.0)
    e01 = cf.core_k1(V, 0.0, 1.0)
    pi1 = e01 - e00
    c1 = 0.5 * (e10 - em10)
    c2 = 0.5 * (e10 + em10) - e00  # should be -pi1
    return e00, c1, c2, pi1


def build_dyadic_knots(r0, r_tail, n_per_octave=4):
    """Build exact dyadic knots from r0 (power of 2) to r_tail (power of 2)."""
    knots = []
    r = Fraction(r0)
    r_end = Fraction(r_tail)
    while r < r_end:
        step = r / n_per_octave
        for j in range(n_per_octave):
            knots.append(r + j * step)
        r *= 2
    knots.append(r_end)
    return knots


def construct_witness(name, b_num, m2, r_tail, lam_target, quad_coeff, z_left, z_right, n_per_octave):
    b = b_num / (2.0 ** B_SHIFT)
    sol = integrate_profile_float(b, m2, r_tail * 1.05)

    # Check profile at r_tail
    S_end, C_end, G_end = sol.sol(math.log(r_tail))
    T_end = S_end * S_end
    g_end = -G_end / S_end
    u_end = -r_tail * G_end / S_end
    print(f"[{name}] at R={r_tail}: S={S_end:.6e}, T={T_end:.6e}, g={g_end:.6f}, u={u_end:.6f}")

    # Solve Riccati ODE: E1(z, Dz) = lam(r) => dz/dt = (lam(r) - (c0 + c1*z + c2*z^2)) / pi1
    r0 = 0.25
    t0 = math.log(r0)
    t1 = math.log(r_tail)

    def ricc_ode(t, y, lam0, qc):
        r = math.exp(t)
        S, C, G = sol.sol(t)
        c0, c1, c2, pi1 = eval_k1_coeffs(r, S, C, G, m2)
        z = y[0]
        lam = lam0 + qc * m2 * (max(0.0, r - 5.0) ** 2)
        return [(lam - (c0 + c1 * z + c2 * z * z)) / pi1]

    # Backward from t1 with z(t1) = z_right (decaying branch)
    sb = solve_ivp(
        lambda t, y: ricc_ode(t, y, lam_target, quad_coeff),
        (t1, t0),
        [z_right],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
        dense_output=True,
    )
    assert sb.success, f"Backward Riccati failed at lam={lam_target}: {sb.message}"
    z_at_r0 = float(sb.sol(t0)[0])
    print(f"[{name}] z_bwd(r0) = {z_at_r0:.6f}, z_bwd(R) = {z_right:.6f}")

    knots = build_dyadic_knots(Fraction(1, 4), Fraction(r_tail), n_per_octave=n_per_octave)

    QSCALE = 1 << 16
    def to_dyadic(x):
        return Fraction(int(round(x * QSCALE)), QSCALE)

    z_vals = []
    d_vals = []
    for k, rk in enumerate(knots):
        rf = float(rk)
        tk = math.log(rf)
        if k == len(knots) - 1:
            zk = Fraction(z_right).limit_denominator(1024)
            dzdt = ricc_ode(tk, [float(zk)], lam_target, quad_coeff)[0]
            dk = to_dyadic(dzdt / rf)
        else:
            zv = float(sb.sol(tk)[0])
            zk = to_dyadic(zv)
            dzdt = ricc_ode(tk, [zv], lam_target, quad_coeff)[0]
            dk = to_dyadic(dzdt / rf)
        z_vals.append(zk)
        d_vals.append(dk)

    # Evaluate E1 on fine grid across [0.001, r_tail] using these exact dyadic cubics!
    min_E1_orig = 1e99
    min_E1_core = 1e99
    worst_r = 0.0
    z_orig = float(z_vals[0])
    # Origin check [1e-4, 0.25]
    for r in np.linspace(1e-3, 0.25, 500):
        S, C, G = sol.sol(math.log(r))
        c0, c1, c2, pi1 = eval_k1_coeffs(r, S, C, G, m2)
        e1 = c0 + c1 * z_orig + c2 * z_orig * z_orig
        if e1 < min_E1_orig:
            min_E1_orig = e1

    # Core check
    for j in range(len(knots) - 1):
        ra = float(knots[j])
        rb = float(knots[j + 1])
        h = rb - ra
        zj = float(z_vals[j])
        zj1 = float(z_vals[j + 1])
        dj = float(d_vals[j])
        dj1 = float(d_vals[j + 1])
        a0 = zj
        a1 = h * dj
        a2 = 3.0 * (zj1 - zj) - h * (2.0 * dj + dj1)
        a3 = 2.0 * (zj - zj1) + h * (dj + dj1)
        for u in np.linspace(0.0, 1.0, 41):
            r = ra + h * u
            z = a0 + u * (a1 + u * (a2 + u * a3))
            dzdr = (a1 + u * (2.0 * a2 + u * 3.0 * a3)) / h
            Dz = r * dzdr
            S, C, G = sol.sol(math.log(r))
            c0, c1, c2, pi1 = eval_k1_coeffs(r, S, C, G, m2)
            e1 = c0 + c1 * z + c2 * z * z + pi1 * Dz
            if e1 < min_E1_core:
                min_E1_core = e1
                worst_r = r

    print(f"[{name}] {len(knots)-1} dyadic cubic pieces: min E1(origin)={min_E1_orig:.6f}, min E1(core)={min_E1_core:.6f} at r={worst_r:.6f}")

    # Store as exact (num, den) pairs
    return {
        "name": name,
        "b_guess_num": str(b_num),
        "b_guess_shift": B_SHIFT,
        "r0": [1, 4],
        "r_tail": [r_tail, 1],
        "z_left": [z_vals[0].numerator, z_vals[0].denominator],
        "z_right": [z_vals[-1].numerator, z_vals[-1].denominator],
        "knots": [[k.numerator, k.denominator] for k in knots],
        "z_vals": [[v.numerator, v.denominator] for v in z_vals],
        "d_vals": [[v.numerator, v.denominator] for v in d_vals],
        "float_min_E1_origin": min_E1_orig,
        "float_min_E1_core": min_E1_core,
    }


def main():
    out = {}
    # Massive: R_tail = 16, smooth target lam(r) = 3.60 + 1.2*m^2*max(0, r-5)^2, z_right = 0.5
    out["massive"] = construct_witness(
        "massive", B_MASSIVE_NUM, M2_MASSIVE, r_tail=16, lam_target=3.60, quad_coeff=1.2, z_left=0.5, z_right=0.5, n_per_octave=8
    )
    # Massless: R_tail = 64, target lam = 0.325, z_right = 0.5
    out["massless"] = construct_witness(
        "massless", B_MASSLESS_NUM, 0.0, r_tail=64, lam_target=0.325, quad_coeff=0.0, z_left=0.5, z_right=0.5, n_per_octave=8
    )
    with open("witness_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote witness_data.json")


if __name__ == "__main__":
    main()
