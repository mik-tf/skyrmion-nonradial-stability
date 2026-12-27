"""Rigorous 400-bit Arb (python-flint) certification of full nonradial linear stability
of the B=1 Skyrmion hedgehog for both m = 0.526 (massive) and m = 0 (massless).

Every mathematical step is verified with outward-rounded ball arithmetic:
  1. Tail trapping corridor theorem on [R_tail, infinity) (strict outward exits + convexity).
  2. Shooting brackets read from the single canonical witness_data.json definition
     (exact Arb widths 2^-55 massive, 2^-50 massless; plus exact binary64 C99 endpoints).
  3. Origin power-series contraction on [0, 1/4] and validated Taylor enclosure on [1/4, R_tail].
  4. K = 0 pointwise dilation positivity J(r) > 0 on ALL of (0, infinity), using the
     symbolically verified assembled interface J/T = core_k0(mM, x, C, g)/M + mM/(2T).
  5. K >= 2 pointwise matrix positivity M_L > 0 for EVERY L >= 6 on ALL of (0, infinity).
  6. K = 1 reduced scalar Riccati positivity E_1(r) >= mu_1 > 0 on ALL of (0, infinity),
     using an exact dyadic-rational globally C^0 piecewise-C^1 cubic witness z(r).

Rejects optimized execution (-O/-OO) and uses explicit reason-specific exit codes.
Supports --sabotage <mode> for zero-trust negative testing.
"""
import argparse
import json
import math
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("CERT_FAIL[17]: optimized execution (-O/-OO) is forbidden\n")
    sys.exit(17)

from flint import arb, arb_poly, fmpq, ctx

import certfun as cf
import skprofile as sk

ctx.prec = sk.PREC

# Reason-specific failure exit codes matching skyrmion_cert.c
ERR_GENERIC = 1
ERR_BAD_BRACKET = 10
ERR_TAIL_CORRIDOR = 11
ERR_K0_FAILED = 12
ERR_K1_DISCONT = 13
ERR_K1_FAILED = 14
ERR_K2_FAILED = 15
ERR_NONFINITE = 16


def require(cond, code, msg):
    if not cond:
        sys.stderr.write(f"CERT_FAIL[{code}]: {msg}\n")
        sys.exit(code)


def Q(p, q=1):
    return arb(fmpq(p, q))


def Qf(frac):
    return arb(fmpq(frac.numerator, frac.denominator))


def ball(lo, hi):
    return arb(lo).union(arb(hi))


def require_finite(x, what):
    require(x.is_finite(), ERR_NONFINITE, f"nonfinite Arb ball in {what}: {x}")


def nonneg_sqrt(x, what):
    """Rigorous finite Arb enclosure of sqrt([max(0, x.lower()), max(0, x.upper())]).
    Evaluates sqrt on exact nonnegative endpoint arfs so a ball straddling 0 (or
    whose union midpoint-radius dips 1 ulp below 0) never yields NaN."""
    require_finite(x, what)
    require(x.upper() >= 0, ERR_NONFINITE, f"strictly negative sqrt argument in {what}: {x}")
    lo_s = arb(0) if x.lower() <= 0 else arb(x.lower()).sqrt()
    hi_s = arb(0) if x.upper() <= 0 else arb(x.upper()).sqrt()
    res = ball(lo_s.lower(), hi_s.upper())
    require_finite(res, f"{what} sqrt")
    return res


def agg_min_lo(acc, val, what):
    """Exact Arb aggregation of lower bounds (no intermediate float rounding)."""
    require_finite(val, what)
    lo_b = arb(val.lower())
    if acc is None:
        return lo_b
    return lo_b if lo_b < acc else acc


def agg_max_hi(acc, val, what):
    """Exact Arb aggregation of upper bounds (no intermediate float rounding)."""
    require_finite(val, what)
    hi_b = arb(val.upper())
    if acc is None:
        return hi_b
    return hi_b if hi_b > acc else acc


def arb_down_dec(x, digits=6):
    """Rigorously outward-rounded decimal string <= x (verified in Arb via fmpq)."""
    require_finite(x, "arb_down_dec")
    require(x.lower() >= 0, ERR_NONFINITE, f"arb_down_dec negative: {x}")
    scale = 10 ** digits
    # Start from integer estimate via float, then adjust strictly inside Arb
    q = max(0, int(math.floor(float(x.lower()) * scale)))
    while q > 0 and Q(q, scale) > x:
        q -= 1
    while Q(q + 1, scale) <= x:
        q += 1
    require(Q(q, scale) <= x, ERR_NONFINITE, "arb_down_dec verification failed")
    return f"{q // scale}.{q % scale:0{digits}d}"


def arb_up_dec(x, digits=6):
    """Rigorously outward-rounded decimal string >= x (verified in Arb via fmpq)."""
    require_finite(x, "arb_up_dec")
    require(x.upper() >= 0, ERR_NONFINITE, f"arb_up_dec negative: {x}")
    scale = 10 ** digits
    q = max(0, int(math.ceil(float(x.upper()) * scale)))
    while Q(q, scale) < x:
        q += 1
    while q > 0 and Q(q - 1, scale) >= x:
        q -= 1
    require(Q(q, scale) >= x, ERR_NONFINITE, "arb_up_dec verification failed")
    return f"{q // scale}.{q % scale:0{digits}d}"


def arb_up_sci(x, digits=6):
    """Rigorously outward-rounded scientific notation string >= x (verified in Arb)."""
    require_finite(x, "arb_up_sci")
    require(x.upper() > 0, ERR_NONFINITE, f"arb_up_sci nonpositive: {x}")
    v = float(x.upper())
    e = int(math.floor(math.log10(v)))
    scale = 10 ** digits
    q = int(math.ceil(v * (10.0 ** (digits - e))))
    if q < scale:
        q = scale
    def rat_val(qv, ev):
        p = ev - digits
        return Q(qv * (10 ** p), 1) if p >= 0 else Q(qv, 10 ** (-p))
    while rat_val(q, e) < x:
        q += 1
        if q >= 10 * scale:
            q = scale
            e += 1
    while q > scale and rat_val(q - 1, e) >= x:
        q -= 1
    require(rat_val(q, e) >= x, ERR_NONFINITE, "arb_up_sci verification failed")
    return f"{q // scale}.{q % scale:0{digits}d}e{e:+03d}"


def arb_down_f64(x):
    """Rigorously outward-rounded binary64 float <= x (verified via Fraction in Arb)."""
    require_finite(x, "arb_down_f64")
    f = float(x.lower())
    while Qf(Fraction.from_float(f)) > x:
        f = math.nextafter(f, -math.inf)
    require(Qf(Fraction.from_float(f)) <= x, ERR_NONFINITE, "arb_down_f64 verification failed")
    return f


def arb_up_f64(x):
    """Rigorously outward-rounded binary64 float >= x (verified via Fraction in Arb)."""
    require_finite(x, "arb_up_f64")
    f = float(x.upper())
    while Qf(Fraction.from_float(f)) < x:
        f = math.nextafter(f, math.inf)
    require(Qf(Fraction.from_float(f)) >= x, ERR_NONFINITE, "arb_up_f64 verification failed")
    return f


def export_lb(x, digits=6):
    f = arb_down_f64(x)
    return {"dec_lo": arb_down_dec(x, digits), "f64_lo": f, "hex_lo": f.hex()}


def export_ub(x, digits=6, sci=False):
    f = arb_up_f64(x)
    s = arb_up_sci(x, digits) if sci else arb_up_dec(x, digits)
    return {"dec_hi": s, "f64_hi": f, "hex_hi": f.hex()}


def min_eig_2x2(p, q, o):
    """Rigorous ball enclosing smaller eigenvalue of [[p, o], [o, q]]."""
    half = Q(1, 2)
    diff = (p - q) * half
    rad = nonneg_sqrt(diff * diff + o * o, "min_eig_2x2 rad_arg")
    res = (p + q) * half - rad
    require_finite(res, "min_eig_2x2 result")
    return res


def lcrit_upper(A, al, B, be, d):
    """Rigorous ball enclosing the largest real root L_crit of (A+L*al)(B+L*be) - L*d^2 = 0."""
    a2 = al * be
    a1 = A * be + B * al - d * d
    a0 = A * B
    disc = a1 * a1 - arb(4) * a2 * a0
    require_finite(disc, "lcrit_upper disc")
    if disc.upper() < 0:
        return arb(-1)
    res = (-a1 + nonneg_sqrt(disc, "lcrit_upper disc")) / (arb(2) * a2)
    require_finite(res, "lcrit_upper result")
    return res


def verify_tail_corridor_massive(m, m2, R_tail, T0, delta_g, sabotage=None):
    """Certify the massive outward-pointing tail corridor on [R_tail, infinity):
       T in [0, T0], g(r) in [g0(1/r) - delta_g, g0(1/r) + delta_g],
       where g0(t) = m + t + t^2/(m + t).
    """
    t_max = Q(1, R_tail)
    T_box = ball(0, T0)
    C_box = (arb(1) - T_box).sqrt()
    nsub = 32
    min_top_exit = None
    min_top_dg = None
    max_bot_exit = None
    max_bot_gp = None
    max_zero_gp = None
    min_g_minus_t = None

    for i in range(nsub):
        ta = t_max * i / nsub
        tb = t_max * (i + 1) / nsub
        t = ball(ta, tb)
        g0_a = m + ta + ta * ta / (m + ta)
        g0_b = m + tb + tb * tb / (m + tb)
        g0 = ball(g0_a, g0_b)
        g0_dr = -(t * t) * (m2 + arb(4) * m * t + arb(2) * t * t) / ((m + t) * (m + t))

        def dg_minus_g0dr(sig):
            g_val = g0 + sig
            x = T_box * t * t
            one_m_C = T_box / (arb(1) + C_box)
            return (
                sig * (arb(2) * (g0 - t) + sig)
                - one_m_C * g_val * g_val
                + arb(2) * x * (m2 + arb(2) * t * g_val) / (arb(1) + arb(2) * x)
                + arb(2) * t * t / (arb(1) + arb(2) * x) * (one_m_C + (arb(2) - C_box) * x + C_box * g_val * g_val * T_box)
            )

        def dg_rhs(g_val):
            x = T_box * t * t
            v = arb(1) + x - g_val * g_val * T_box
            return C_box * g_val * g_val - (arb(2) * t * g_val + arb(2) * C_box * v * t * t + m2) / (arb(1) + arb(2) * x)

        def d_dg_dg(g_val):
            x = T_box * t * t
            return arb(2) * C_box * (arb(1) + arb(2) * x / (arb(1) + arb(2) * x)) * g_val - arb(2) * t / (arb(1) + arb(2) * x)

        sig_d = delta_g * Q(1, 10**10) if sabotage == "tail_corridor_too_small" else delta_g
        top_exit = dg_minus_g0dr(sig_d)
        top_dg = d_dg_dg(g0 + sig_d)
        bot_exit = dg_minus_g0dr(-sig_d)
        bot_gp = g0_dr + bot_exit
        zero_gp = dg_rhs(arb(0))
        g_minus_t = (g0 - sig_d) - t

        require(top_exit.lower() > 0, ERR_TAIL_CORRIDOR, f"Massive tail top exit failed at sub {i}: {top_exit}")
        require(top_dg.lower() > 0, ERR_TAIL_CORRIDOR, f"Massive tail convexity slope failed at sub {i}: {top_dg}")
        require(bot_exit.upper() < 0, ERR_TAIL_CORRIDOR, f"Massive tail bot exit failed at sub {i}: {bot_exit}")
        require(bot_gp.upper() < 0, ERR_TAIL_CORRIDOR, f"Massive tail bot g'<0 failed at sub {i}: {bot_gp}")
        require(zero_gp.upper() < 0, ERR_TAIL_CORRIDOR, f"Massive tail zero g'<0 failed at sub {i}: {zero_gp}")
        require(g_minus_t.lower() > 0, ERR_TAIL_CORRIDOR, f"Massive tail g_minus > t failed at sub {i}: {g_minus_t}")

        min_top_exit = agg_min_lo(min_top_exit, top_exit, "top_exit")
        min_top_dg = agg_min_lo(min_top_dg, top_dg, "top_dg")
        max_bot_exit = agg_max_hi(max_bot_exit, bot_exit, "bot_exit")
        max_bot_gp = agg_max_hi(max_bot_gp, bot_gp, "bot_gp")
        max_zero_gp = agg_max_hi(max_zero_gp, zero_gp, "zero_gp")
        min_g_minus_t = agg_min_lo(min_g_minus_t, g_minus_t, "g_minus_t")

    return {
        "min_top_exit": arb_down_f64(min_top_exit),
        "min_top_dg": arb_down_f64(min_top_dg),
        "max_bot_exit": arb_up_f64(max_bot_exit),
        "max_bot_gp": arb_up_f64(max_bot_gp),
        "max_zero_gp": arb_up_f64(max_zero_gp),
        "min_g_minus_t": arb_down_f64(min_g_minus_t),
    }


def verify_tail_corridor_massless(R_tail, T0, delta_u, sabotage=None):
    """Certify the massless outward-pointing tail corridor on [R_tail, infinity):
       T in [0, T0], x = T/r^2 in [0, T0/R_tail^2], u = -r F'/S in [2 - delta_u, 2 + delta_u].
    """
    T_box = ball(0, T0)
    x_box = ball(0, T0 / (arb(R_tail) * arb(R_tail)))
    C_box = (arb(1) - T_box).sqrt()

    if sabotage == "tail_corridor_too_small":
        delta_u = delta_u * Q(1, 10**10)

    up = arb(2) + delta_u
    um = arb(2) - delta_u

    def Du_rhs(u_val):
        v = arb(1) + x_box - u_val * u_val * x_box
        return u_val * (C_box * u_val + arb(1)) - (arb(2) * u_val + arb(2) * C_box * v) / (arb(1) + arb(2) * x_box)

    def d_Du_du(u_val):
        return arb(2) * C_box * (arb(1) + arb(2) * x_box / (arb(1) + arb(2) * x_box)) * u_val + (arb(1) - arb(2) / (arb(1) + arb(2) * x_box))

    top_exit = Du_rhs(up)
    top_du = d_Du_du(up)
    bot_exit = Du_rhs(um)
    zero_du = Du_rhs(arb(0))

    require(um.lower() > 1, ERR_TAIL_CORRIDOR, f"Massless tail u_minus > 1 failed: {um}")
    require(top_exit.lower() > 0, ERR_TAIL_CORRIDOR, f"Massless tail top exit failed: {top_exit}")
    require(top_du.lower() > 0, ERR_TAIL_CORRIDOR, f"Massless tail convexity slope failed: {top_du}")
    require(bot_exit.upper() < 0, ERR_TAIL_CORRIDOR, f"Massless tail bot exit failed: {bot_exit}")
    require(zero_du.upper() < 0, ERR_TAIL_CORRIDOR, f"Massless tail zero Du<0 failed: {zero_du}")

    return {
        "top_exit_lo": arb_down_f64(arb(top_exit.lower())),
        "top_du_lo": arb_down_f64(arb(top_du.lower())),
        "bot_exit_hi": arb_up_f64(arb(bot_exit.upper())),
        "zero_du_hi": arb_up_f64(arb(zero_du.upper())),
    }


def verify_shooting_exit(b_val, m, m2, R_tail, T0, delta, is_massive, R_max):
    """Strict 3-state first-exit shooter:
    Returns 'S_direct', 'S_tail', 'G_direct', 'G_tail', or None.
    Never continues blindly after an unresolved substep; tail corridor checks are
    only permitted while BOTH S>0 and G<0 have been certified on all of (0, r].
    """
    o, y = sk.start(b_val, m2)
    r = sk.R0
    n = 32
    for i in range(n):
        q, s, _ = o.at(ball(sk.R0 * sk.R0 * i / n, sk.R0 * sk.R0 * (i + 1) / n))
        require(q.lower() > 0 and s.lower() > 0, ERR_BAD_BRACKET, "origin sign failed in shooting")
    state = 0  # 0=BOTH_OK; +1=SEEK_S (G<0 verified); -1=SEEK_G (S>0 verified)
    while r < R_max:
        h = sk.hstep(r, m2)
        st = sk.step(r, y, h, m2)
        e = st.end()
        k = 8
        for i in range(k):
            S, C, G = st.at(st.h * i / k, st.h * (i + 1) / k)
            Ej = st.at(st.h * (i + 1) / k, st.h * (i + 1) / k)
            sS = bool(S.lower() > 0)
            sG = bool(G.upper() < 0)
            if state == 0:
                if sS and sG:
                    continue
                if sG:
                    state = +1
                    if Ej[0].upper() < 0:
                        return "S_direct", float(r + st.h * (i + 1) / k)
                elif sS:
                    state = -1
                    if Ej[2].lower() > 0:
                        return "G_direct", float(r + st.h * (i + 1) / k)
                else:
                    return None, float(r)
            elif state == +1:
                if not sG:
                    return None, float(r)
                if Ej[0].upper() < 0:
                    return "S_direct", float(r + st.h * (i + 1) / k)
            else:
                if not sS:
                    return None, float(r)
                if Ej[2].lower() > 0:
                    return "G_direct", float(r + st.h * (i + 1) / k)
        y = e
        r = r + st.h
        if state == 0 and r >= R_tail and y[0].lower() > 0 and y[1].lower() > 0 and y[2].upper() < 0:
            T = y[0] * y[0]
            if T.upper() < T0:
                if is_massive:
                    t = arb(1) / r
                    g0 = m + t + t * t / (m + t)
                    g = -y[2] / y[0]
                    if g.upper() < (g0 - delta).lower():
                        return "G_tail", float(r)
                    if g.lower() > (g0 + delta).upper():
                        return "S_tail", float(r)
                else:
                    u = -r * y[2] / y[0]
                    if u.upper() < (arb(2) - delta).lower():
                        return "G_tail", float(r)
                    if u.lower() > (arb(2) + delta).upper():
                        return "S_tail", float(r)
    return None, float(r)


def build_witness_pieces(w):
    """Build exact rational Hermite cubic pieces from witness_data.json."""
    knots = [Fraction(n, d) for n, d in w["knots"]]
    z_vals = [Fraction(n, d) for n, d in w["z_vals"]]
    d_vals = [Fraction(n, d) for n, d in w["d_vals"]]
    z_left = Fraction(*w["z_left"])
    z_right = Fraction(*w["z_right"])
    r0 = Fraction(*w["r0"])
    r_tail = Fraction(*w["r_tail"])

    pieces = []
    for j in range(len(knots) - 1):
        ra, rb = knots[j], knots[j + 1]
        h = rb - ra
        zj, zj1 = z_vals[j], z_vals[j + 1]
        dj, dj1 = d_vals[j], d_vals[j + 1]
        a0 = zj
        a1 = h * dj
        a2 = 3 * (zj1 - zj) - h * (2 * dj + dj1)
        a3 = 2 * (zj - zj1) + h * (dj + dj1)
        pieces.append((ra, rb, h, a0, a1, a2, a3))
    return pieces, knots, z_vals, d_vals, z_left, z_right, r0, r_tail


def verify_witness_continuity(pieces, knots, z_vals, d_vals, z_left, z_right, r0, r_tail):
    """Production exact rational check that the piecewise cubic z(r) is globally C^0
    (and C^1 across all interior core knots), matching z_left at r_0 and z_right at r_tail.
    """
    require(len(pieces) >= 1, ERR_K1_DISCONT, "empty witness pieces")
    require(knots[0] == r0, ERR_K1_DISCONT, f"knots[0]={knots[0]} != r0={r0}")
    require(knots[-1] == r_tail, ERR_K1_DISCONT, f"knots[-1]={knots[-1]} != r_tail={r_tail}")
    require(z_vals[0] == z_left, ERR_K1_DISCONT, f"z_vals[0]={z_vals[0]} != z_left={z_left}")
    require(z_vals[-1] == z_right, ERR_K1_DISCONT, f"z_vals[-1]={z_vals[-1]} != z_right={z_right}")

    for j, (ra, rb, h, a0, a1, a2, a3) in enumerate(pieces):
        require(rb > ra and h == rb - ra, ERR_K1_DISCONT, f"non-increasing knots at piece {j}")
        require(a0 == z_vals[j], ERR_K1_DISCONT, f"witness continuity left endpoint mismatch at piece {j}")
        require(a0 + a1 + a2 + a3 == z_vals[j + 1], ERR_K1_DISCONT, f"witness continuity right endpoint mismatch at piece {j}")
        require(a1 == h * d_vals[j], ERR_K1_DISCONT, f"witness left slope mismatch at piece {j}")
        require(a1 + 2 * a2 + 3 * a3 == h * d_vals[j + 1], ERR_K1_DISCONT, f"witness right slope mismatch at piece {j}")
        if j > 0:
            prev = pieces[j - 1]
            require(prev[1] == ra, ERR_K1_DISCONT, f"knot gap between pieces {j-1} and {j}")
            require(prev[3] + prev[4] + prev[5] + prev[6] == a0, ERR_K1_DISCONT, f"C^0 continuity jump at knot {j}")


def eval_piece_z(piece, r_box):
    """Rigorous Arb enclosure of (z(r), r*z'(r)) on r_box subset [ra, rb]."""
    ra, rb, h, a0, a1, a2, a3 = piece
    ra_a, h_a = Qf(ra), Qf(h)
    u = (r_box - ra_a) / h_a
    p = arb_poly([Qf(a0), Qf(a1), Qf(a2), Qf(a3)])
    dp = p.derivative()
    ddp = dp.derivative()
    um = arb(u.mid())
    du = u - um
    z_box = (p(um) + dp(u) * du).intersection(p(u))
    dp_box = (dp(um) + ddp(u) * du).intersection(dp(u))
    Dz_box = r_box * dp_box / h_a
    return z_box, Dz_box


def certify_case(name, w, sabotage=None):
    t0 = time.time()
    is_massive = (name == "massive")
    if is_massive:
        m = Q(263, 500)
        m2 = Q(263 * 263, 250000)
        R_tail = 16
        T0 = Q(1, 10**8)
        delta = Q(1, 1000)
        R_shoot_arb = 60
        R_shoot_c99 = 40
    else:
        m = arb(0)
        m2 = arb(0)
        R_tail = 64
        T0 = Q(1, 10**5)
        delta = Q(1, 1000)
        R_shoot_arb = 100000
        R_shoot_c99 = 4096

    if sabotage == "k0_jet_counterexample":
        # Audit #2 ODE jet counterexample: r = S = 1/2, C = -sqrt(3)/2, g = 2, m = 263/500.
        r_j = Q(1, 2)
        M_j = r_j * r_j
        T_j = Q(1, 4)
        x_j = T_j / M_j
        C_j = -Q(3, 4).sqrt()
        g_j = arb(2)
        mM_j = m2 * M_j
        old_buggy = cf.core_k0(mM_j, x_j, C_j, g_j) + mM_j / (arb(2) * T_j)
        true_J_S2 = cf.core_k0_J_over_T(M_j, mM_j, T_j, x_j, C_j, g_j)
        require(old_buggy.lower() > 0, ERR_GENERIC, "jet counterexample sanity: old formula not > 0")
        require(true_J_S2.lower() > 0, ERR_K0_FAILED, f"Core K=0 failed on ODE jet counterexample (true J/T = {true_J_S2})")
        require(False, ERR_GENERIC, "jet counterexample unexpectedly passed")

    # Read BOTH brackets from the single canonical witness_data.json specification (Item #11)
    ab = w["arb_bracket"]
    cb = w["c99_bracket"]
    b_lo_num, b_hi_num, b_shift = int(ab["lo_num"]), int(ab["hi_num"]), int(ab["shift"])
    b53_lo_num, b53_hi_num, b53_shift = int(cb["lo_num"]), int(cb["hi_num"]), int(cb["shift"])

    # Exact rational ordering check: c99_lo < arb_lo < arb_hi < c99_hi
    arb_lo_f = Fraction(b_lo_num, 1 << b_shift)
    arb_hi_f = Fraction(b_hi_num, 1 << b_shift)
    c99_lo_f = Fraction(b53_lo_num, 1 << b53_shift)
    c99_hi_f = Fraction(b53_hi_num, 1 << b53_shift)
    require(c99_lo_f < arb_lo_f < arb_hi_f < c99_hi_f, ERR_BAD_BRACKET, "canonical bracket ordering violated")

    if sabotage == "bad_bracket":
        b_lo_num += 1 << (b_shift - 10)
        b_hi_num += 1 << (b_shift - 10)

    # 1. Build pieces and run PRODUCTION witness continuity check (Item #10 & #16)
    pieces, knots, z_vals, d_vals, z_left_f, z_right_f, r0_f, r_tail_f = build_witness_pieces(w)
    if sabotage == "k1_discontinuous":
        ra, rb, h, a0, a1, a2, a3 = pieces[0]
        pieces[0] = (ra, rb, h, a0, a1, a2, a3 + Fraction(1, 10))
    verify_witness_continuity(pieces, knots, z_vals, d_vals, z_left_f, z_right_f, r0_f, r_tail_f)

    # 2. Verify outward-pointing tail corridor
    if is_massive:
        tail_corr = verify_tail_corridor_massive(m, m2, R_tail, T0, delta, sabotage=sabotage)
    else:
        tail_corr = verify_tail_corridor_massless(R_tail, T0, delta, sabotage=sabotage)
    print(f"[{name}] Tail corridor CERTIFIED: {tail_corr}", flush=True)

    # 3. Verify tight Arb shooting bracket AND exact binary64 C99 shooting bracket
    b_lo = Q(b_lo_num, 1 << b_shift)
    b_hi = Q(b_hi_num, 1 << b_shift)
    exit_lo, r_ex_lo = verify_shooting_exit(b_lo, m, m2, R_tail, T0, delta, is_massive, R_shoot_arb)
    exit_hi, r_ex_hi = verify_shooting_exit(b_hi, m, m2, R_tail, T0, delta, is_massive, R_shoot_arb)
    require(exit_lo is not None and exit_hi is not None, ERR_BAD_BRACKET, f"shooting bracket failed (undecided: {exit_lo}_at_{r_ex_lo}, {exit_hi}_at_{r_ex_hi})")
    require(exit_lo[0] != exit_hi[0], ERR_BAD_BRACKET, f"shooting bracket failed (same side: {exit_lo}_at_{r_ex_lo}, {exit_hi}_at_{r_ex_hi})")
    print(f"[{name}] Arb bracket CERTIFIED (width 2^{ab['width_pow2']}): b in [{b_lo.str(32)}, {b_hi.str(32)}], exits=({exit_lo}_at_{r_ex_lo:.2f}, {exit_hi}_at_{r_ex_hi:.2f})", flush=True)

    b53_lo = Q(b53_lo_num, 1 << b53_shift)
    b53_hi = Q(b53_hi_num, 1 << b53_shift)
    e53_lo, r53_lo = verify_shooting_exit(b53_lo, m, m2, R_tail, T0, delta, is_massive, R_shoot_c99)
    e53_hi, r53_hi = verify_shooting_exit(b53_hi, m, m2, R_tail, T0, delta, is_massive, R_shoot_c99)
    require(e53_lo is not None and e53_hi is not None and e53_lo[0] != e53_hi[0], ERR_BAD_BRACKET, f"C99 binary64 bracket failed: {e53_lo}_at_{r53_lo}, {e53_hi}_at_{r53_hi}")
    print(f"[{name}] Binary64 C99 bracket CERTIFIED (width 2^{cb['width_pow2']}): exits=({e53_lo}_at_{r53_lo:.2f}, {e53_hi}_at_{r53_hi:.2f})", flush=True)

    # 4. Integrate the FULL Arb bracket [b_lo, b_hi] on [0, R_tail]
    b_box = ball(b_lo, b_hi)
    orig, steps, y_end = sk.integrate(b_box, m2, Q(R_tail))
    require(y_end[0].lower() > 0 and y_end[1].lower() > 0 and y_end[2].upper() < 0, ERR_GENERIC, "R_tail sign failed")
    T_end = y_end[0] * y_end[0]
    require_finite(T_end, "T_end")
    require(T_end.upper() < T0, ERR_TAIL_CORRIDOR, f"T(R_tail)={T_end} >= T0={T0}")
    print(f"[{name}] Core enclosure [0, {R_tail}] CERTIFIED in {len(steps)} Taylor steps; contr<={arb_up_sci(orig.contr)}, T(R) <= {arb_up_sci(arb(T_end.upper()))}", flush=True)

    # Track exact Arb margins (NO intermediate float rounding!)
    L_test = 3 if sabotage == "k2_L3" else 6
    k0_min_orig = None
    k0_min_core = None
    k0_min_tail = None
    k2_max_ratio = None
    k2_min_A6 = None
    k2_min_B6 = None
    k2_min_det6 = None
    k2_min_qp6 = None
    k2_min_eig6 = None
    k2_max_lcrit_oc = None
    k1_min_orig = None
    k1_min_core = None
    k1_min_tail = None

    z_left = Qf(z_left_f)
    z_right = Qf(z_right_f)
    if sabotage == "k1_bad_z":
        z_left = arb(0)
        z_right = arb(2)

    # 5a. ORIGIN [0, 1/4] -> M = r^2 in [0, 1/16]
    n_orig = 64
    M0 = sk.R0 * sk.R0
    for i in range(n_orig):
        I = ball(M0 * i / n_orig, M0 * (i + 1) / n_orig)
        (q, s, c), eta, kap = orig.at(I, shift=True)
        require(q.lower() > 0 and s.lower() > 0, ERR_GENERIC, f"Origin sign failed at {i}")
        x = s * s
        C = -c
        T = I * x
        g = q / s
        mM = m2 * I
        V = cf.core_vars(mM, T, x, C, g)

        # K=0: J / r^2
        J_over_r2 = cf.origin_k0(m2, I, x, C, eta, kap)
        if sabotage == "k0_shift":
            J_over_r2 = J_over_r2 - arb(50)
        require_finite(J_over_r2, "origin J_over_r2")
        require(J_over_r2.lower() > 0, ERR_K0_FAILED, f"Origin K=0 failed at {i}: {J_over_r2}")
        k0_min_orig = agg_min_lo(k0_min_orig, J_over_r2, "origin J_over_r2")

        # K>=2:
        G2 = q * q
        ratio = G2 / (arb(4) * (arb(1) + x))
        require_finite(ratio, "origin ratio")
        require(ratio.upper() < 1, ERR_K2_FAILED, f"Origin G^2 < 4(1+x) failed at {i}: {ratio}")
        A, al, B, be, d = cf.core_k2(V)
        A6 = A + L_test * al
        B6 = B + L_test * be
        det6 = A6 * B6 - arb(L_test) * d * d
        qp6 = arb(2 * L_test) * al * be + A * be + B * al - d * d
        eig6 = min_eig_2x2(A6, B6, arb(L_test).sqrt() * d)
        lc = lcrit_upper(A, al, B, be, d)
        require(al.lower() > 1 and be.lower() > 1, ERR_K2_FAILED, f"Origin alpha/beta <= 1 at {i}")
        require(A6.lower() > 0 and B6.lower() > 0 and det6.lower() > 0 and qp6.lower() > 0, ERR_K2_FAILED, f"Origin K>=2 failed at {i}: A6={A6}, B6={B6}, det6={det6}, qp6={qp6}")
        k2_max_ratio = agg_max_hi(k2_max_ratio, ratio, "origin ratio")
        k2_min_A6 = agg_min_lo(k2_min_A6, A6, "origin A6")
        k2_min_B6 = agg_min_lo(k2_min_B6, B6, "origin B6")
        k2_min_det6 = agg_min_lo(k2_min_det6, det6, "origin det6")
        k2_min_qp6 = agg_min_lo(k2_min_qp6, qp6, "origin qp6")
        k2_min_eig6 = agg_min_lo(k2_min_eig6, eig6, "origin eig6")
        k2_max_lcrit_oc = agg_max_hi(k2_max_lcrit_oc, lc, "origin lcrit")

        # K=1: constant z = z_left (Dz = 0)
        E1 = cf.core_k1(V, z_left, arb(0))
        require_finite(E1, "origin E1")
        require(E1.lower() > 0, ERR_K1_FAILED, f"Origin K=1 failed at {i}: {E1}")
        k1_min_orig = agg_min_lo(k1_min_orig, E1, "origin E1")

    # 5b. CORE [1/4, R_tail] with exact rational split targets inside Arb
    piece_idx = 0
    total_subboxes = 0
    k1_target_lb = Q(35, 10) if is_massive else Q(3, 10)
    k2_eig_target = Q(3, 1) if is_massive else Q(9, 5)
    lc_target = Q(4, 1)

    def check_core_sub(st, pc, r_start, sa, sb, depth=0):
        nonlocal k0_min_core, k2_max_ratio, k2_min_A6, k2_min_B6, k2_min_det6
        nonlocal k2_min_qp6, k2_min_eig6, k2_max_lcrit_oc, k1_min_core, total_subboxes
        r_box = r_start + ball(sa, sb)
        S, C, G = st.at(sa, sb)
        require(S.lower() > 0 and G.upper() < 0, ERR_GENERIC, f"Core sign failed on {r_box}: S={S}, G={G}")
        r2 = r_box * r_box
        T = S * S
        x = T / r2
        g = -r_box * G / S
        mM = m2 * r2
        V = cf.core_vars(mM, T, x, C, g)

        # K=0: exact assembled J/T = core_k0(mM, x, C, g)/r^2 + m^2 r^2/(2 S^2)
        J_S2 = cf.core_k0_J_over_T(r2, mM, T, x, C, g)
        if sabotage == "k0_shift":
            J_S2 = J_S2 - arb(50)
        k0_rep = J_S2 if is_massive else (r2 * J_S2)

        # K>=2
        G2 = G * G
        ratio = G2 / (arb(4) * (arb(1) + x))
        A, al, B, be, d = cf.core_k2(V)
        A6 = A + L_test * al
        B6 = B + L_test * be
        det6 = A6 * B6 - arb(L_test) * d * d
        qp6 = arb(2 * L_test) * al * be + A * be + B * al - d * d
        eig6 = min_eig_2x2(A6, B6, arb(L_test).sqrt() * d)
        lc = lcrit_upper(A, al, B, be, d)

        # K=1
        if sabotage == "k1_bad_z":
            zb, Dzb = arb(0), arb(0)
        else:
            zb, Dzb = eval_piece_z(pc, r_box)
        E1 = cf.core_k1(V, zb, Dzb)

        need_split = (
            J_S2.lower() <= 0
            or ratio.upper() >= 1
            or al.lower() <= 1
            or be.lower() <= 1
            or A6.lower() <= 0
            or B6.lower() <= 0
            or det6.lower() <= 0
            or qp6.lower() <= 0
            or E1.lower() < k1_target_lb
            or eig6.lower() < k2_eig_target
            or lc.upper() > lc_target
        )
        if need_split and depth < 8:
            sm = (sa + sb) * Q(1, 2)
            check_core_sub(st, pc, r_start, sa, sm, depth + 1)
            check_core_sub(st, pc, r_start, sm, sb, depth + 1)
            return

        require_finite(J_S2, "core J_S2")
        require_finite(k0_rep, "core k0_rep")
        require_finite(ratio, "core ratio")
        require_finite(E1, "core E1")
        require(J_S2.lower() > 0, ERR_K0_FAILED, f"Core K=0 failed at {r_box}: {J_S2}")
        require(ratio.upper() < 1, ERR_K2_FAILED, f"Core G^2 < 4(1+x) failed at {r_box}: {ratio}")
        require(al.lower() > 1 and be.lower() > 1, ERR_K2_FAILED, f"Core alpha/beta <= 1 at {r_box}")
        require(A6.lower() > 0 and B6.lower() > 0 and det6.lower() > 0 and qp6.lower() > 0, ERR_K2_FAILED, f"Core K>=2 failed at {r_box}: A6={A6}, B6={B6}, det6={det6}, qp6={qp6}")
        require(E1.lower() > 0, ERR_K1_FAILED, f"Core K=1 failed at {r_box}: E1={E1}")

        k0_min_core = agg_min_lo(k0_min_core, k0_rep, "core k0_rep")
        k2_max_ratio = agg_max_hi(k2_max_ratio, ratio, "core ratio")
        k2_min_A6 = agg_min_lo(k2_min_A6, A6, "core A6")
        k2_min_B6 = agg_min_lo(k2_min_B6, B6, "core B6")
        k2_min_det6 = agg_min_lo(k2_min_det6, det6, "core det6")
        k2_min_qp6 = agg_min_lo(k2_min_qp6, qp6, "core qp6")
        k2_min_eig6 = agg_min_lo(k2_min_eig6, eig6, "core eig6")
        k2_max_lcrit_oc = agg_max_hi(k2_max_lcrit_oc, lc, "core lcrit")
        k1_min_core = agg_min_lo(k1_min_core, E1, "core E1")
        total_subboxes += 1

    for st in steps:
        r_start = st.r0
        r_end = st.r0 + st.h
        while piece_idx < len(pieces) and Qf(pieces[piece_idx][1]) <= r_start:
            piece_idx += 1
        j = piece_idx
        while j < len(pieces) and Qf(pieces[j][0]) < r_end:
            pc = pieces[j]
            pa = max(r_start, Qf(pc[0]))
            pb = min(r_end, Qf(pc[1]))
            nsub = 8
            for k in range(nsub):
                sa = (pa - r_start) + (pb - pa) * k / nsub
                sb = (pa - r_start) + (pb - pa) * (k + 1) / nsub
                check_core_sub(st, pc, r_start, sa, sb, 0)
            j += 1

    # 5c. TAIL [R_tail, infinity)
    if is_massive:
        t_max = Q(1, R_tail)
        T_box = ball(0, T0)
        C_box = (arb(1) - T_box).sqrt()
        nsub = 32
        tail_e1_t2 = None
        R2_arb = arb(R_tail * R_tail)
        for i in range(nsub):
            ta = t_max * i / nsub
            tb = t_max * (i + 1) / nsub
            t = ball(ta, tb)
            g0_a = m + ta + ta * ta / (m + ta)
            g0_b = m + tb + tb * tb / (m + tb)
            g = ball(g0_a - delta, g0_b + delta)
            V = cf.tail_vars(m2, t, T_box, C_box, g)
            x = T_box * t * t

            # K=0: exact tail lower bound J/S^2 - m^2/(2 T t^2)
            J_S2_lb = cf.tail_k0_lb(m2, t, T_box, C_box, g)
            if sabotage == "k0_shift":
                J_S2_lb = J_S2_lb - arb(50)
            require_finite(J_S2_lb, "massive tail J_S2_lb")
            require(J_S2_lb.lower() > 0, ERR_K0_FAILED, f"Massive tail K=0 failed at {i}: {J_S2_lb}")
            k0_min_tail = agg_min_lo(k0_min_tail, J_S2_lb, "massive tail J_S2_lb")

            # K>=2:
            G2 = g * g * T_box
            ratio = G2 / (arb(4) * (arb(1) + x))
            require_finite(ratio, "massive tail ratio")
            require(ratio.upper() < 1, ERR_K2_FAILED, f"Massive tail G^2 < 4(1+x) failed at {i}")
            At2, alt2, Bt2, bet2, dt = cf.tail_k2(m2, V)
            al = arb(1) + x * (arb(4) * (arb(1) + x) - G2) / (arb(4) * (arb(1) + x))
            be = arb(1) + x + G2 * (arb(4) + arb(7) * x) / (arb(4) * (arb(1) + arb(2) * x))
            al_fac = arb(4) * (arb(1) + x) - G2
            require(al_fac.lower() > 0 and al.lower() > Q(999, 1000) and be.lower() > Q(999, 1000), ERR_K2_FAILED, f"Massive tail al/be failed at {i}")
            A6t2 = At2 + L_test * alt2
            B6t2 = Bt2 + L_test * bet2
            det6_t4 = A6t2 * B6t2 - arb(L_test) * dt * dt * t * t
            qp6_t2 = arb(2 * L_test) * al * be * t * t + At2 * be + Bt2 * al - dt * dt
            eig6_t2 = min_eig_2x2(A6t2, B6t2, arb(L_test).sqrt() * dt * t)
            require(A6t2.lower() > 0 and B6t2.lower() > 0 and det6_t4.lower() > 0 and qp6_t2.lower() > 0, ERR_K2_FAILED, f"Massive tail K>=2 failed at {i}")
            k2_max_ratio = agg_max_hi(k2_max_ratio, ratio, "massive tail ratio")
            k2_min_eig6 = agg_min_lo(k2_min_eig6, eig6_t2 * R2_arb, "massive tail eig6")

            # K=1: tail_k1 returns E_1 * t^2
            E1_t2 = cf.tail_k1(m2, V, z_right)
            require_finite(E1_t2, "massive tail E1_t2")
            require(E1_t2.lower() > 0, ERR_K1_FAILED, f"Massive tail K=1 failed at {i}: {E1_t2}")
            tail_e1_t2 = agg_min_lo(tail_e1_t2, E1_t2, "massive tail E1_t2")
        k1_min_tail = arb((tail_e1_t2 * R2_arb).lower())
    else:
        T_box = ball(0, T0)
        x_box = ball(0, T0 / (arb(R_tail) * arb(R_tail)))
        C_box = (arb(1) - T_box).sqrt()
        u_box = ball(arb(2) - delta, arb(2) + delta)
        V = cf.core_vars(arb(0), T_box, x_box, C_box, u_box)

        # K=0: r^2 J / S^2 = core_k0(0, x, C, u)
        r2_J_S2 = cf.core_k0(arb(0), x_box, C_box, u_box)
        if sabotage == "k0_shift":
            r2_J_S2 = r2_J_S2 - arb(50)
        require_finite(r2_J_S2, "massless tail r2_J_S2")
        require(r2_J_S2.lower() > 0, ERR_K0_FAILED, f"Massless tail K=0 failed: {r2_J_S2}")
        k0_min_tail = agg_min_lo(k0_min_tail, r2_J_S2, "massless tail r2_J_S2")

        # K>=2:
        G2 = u_box * u_box * x_box
        ratio = G2 / (arb(4) * (arb(1) + x_box))
        require_finite(ratio, "massless tail ratio")
        require(ratio.upper() < 1, ERR_K2_FAILED, "Massless tail G^2 < 4(1+x) failed")
        A, al, B, be, d = cf.core_k2(V)
        A6 = A + L_test * al
        B6 = B + L_test * be
        det6 = A6 * B6 - arb(L_test) * d * d
        qp6 = arb(2 * L_test) * al * be + A * be + B * al - d * d
        eig6 = min_eig_2x2(A6, B6, arb(L_test).sqrt() * d)
        al_fac = arb(4) * (arb(1) + x_box) - G2
        require(al_fac.lower() > 0 and al.lower() > Q(999, 1000) and be.lower() > Q(999, 1000), ERR_K2_FAILED, "Massless tail al/be failed")
        require(A6.lower() > 0 and B6.lower() > 0 and det6.lower() > 0 and qp6.lower() > 0, ERR_K2_FAILED, "Massless tail K>=2 failed")
        k2_max_ratio = agg_max_hi(k2_max_ratio, ratio, "massless tail ratio")
        k2_min_A6 = agg_min_lo(k2_min_A6, A6, "massless tail A6")
        k2_min_B6 = agg_min_lo(k2_min_B6, B6, "massless tail B6")
        k2_min_det6 = agg_min_lo(k2_min_det6, det6, "massless tail det6")
        k2_min_qp6 = agg_min_lo(k2_min_qp6, qp6, "massless tail qp6")
        k2_min_eig6 = agg_min_lo(k2_min_eig6, eig6, "massless tail eig6")

        # K=1: constant z = z_right = 1/2
        E1 = cf.core_k1(V, z_right, arb(0))
        require_finite(E1, "massless tail E1")
        require(E1.lower() > 0, ERR_K1_FAILED, f"Massless tail K=1 failed: {E1}")
        k1_min_tail = agg_min_lo(k1_min_tail, E1, "massless tail E1")

    # Exact Arb minimum across origin, core, tail
    k1_global_margin = k1_min_orig
    if k1_min_core < k1_global_margin:
        k1_global_margin = k1_min_core
    if k1_min_tail < k1_global_margin:
        k1_global_margin = k1_min_tail

    # Verify exact rational target milestones inside Arb
    if is_massive:
        require(k1_global_margin > Q(35, 10), ERR_K1_FAILED, "Massive global mu1 <= 3.5")
    else:
        require(k1_global_margin > Q(26, 100), ERR_K1_FAILED, "Massless global mu1 <= 0.26")

    elapsed = time.time() - t0
    res = {
        "case": name,
        "mass": "0.526 (263/500)" if is_massive else "0",
        "R_tail": R_tail,
        "arb_bracket": {
            "lo_num": str(b_lo_num),
            "hi_num": str(b_hi_num),
            "shift": b_shift,
            "width_pow2": ab["width_pow2"],
            "b_lo_str": b_lo.str(32),
            "b_hi_str": b_hi.str(32),
            "exit_lo": exit_lo,
            "exit_lo_r": r_ex_lo,
            "exit_hi": exit_hi,
            "exit_hi_r": r_ex_hi,
        },
        "binary64_bracket": {
            "lo_num": str(b53_lo_num),
            "hi_num": str(b53_hi_num),
            "shift": b53_shift,
            "width_pow2": cb["width_pow2"],
            "b_lo_hex": float(c99_lo_f).hex(),
            "b_hi_hex": float(c99_hi_f).hex(),
            "exit_lo": e53_lo,
            "exit_lo_r": r53_lo,
            "exit_hi": e53_hi,
            "exit_hi_r": r53_hi,
        },
        "origin_contraction": export_ub(orig.contr, sci=True),
        "core_taylor_steps": len(steps),
        "core_subboxes": total_subboxes,
        "tail_T_upper": export_ub(arb(T_end.upper()), sci=True),
        "tail_corridor": tail_corr,
        "K0_certified": {
            "origin_min_J_over_r2": export_lb(k0_min_orig),
            "core_min": export_lb(k0_min_core),
            "core_quantity": "J/S^2 = core_k0/r^2 + m^2 r^2/(2 S^2)" if is_massive else "r^2 J/S^2",
            "tail_min": export_lb(k0_min_tail),
            "tail_quantity": "J/S^2 (dropping m^2 r^2/(2 S^2))" if is_massive else "r^2 J/S^2",
        },
        "Kge2_certified": {
            "max_G2_over_4_1px": export_ub(k2_max_ratio),
            "min_A_plus_6al_orig_core": export_lb(k2_min_A6),
            "min_B_plus_6be_orig_core": export_lb(k2_min_B6),
            "min_det_M6_orig_core": export_lb(k2_min_det6),
            "min_qprime_6_orig_core": export_lb(k2_min_qp6),
            "global_min_eig_M6": export_lb(k2_min_eig6),
            "max_L_crit_orig_core": export_ub(k2_max_lcrit_oc),
        },
        "K1_certified": {
            "cubic_pieces": len(pieces),
            "origin_min_E1": export_lb(k1_min_orig),
            "core_min_E1": export_lb(k1_min_core),
            "tail_min_E1": export_lb(k1_min_tail),
            "global_Hardy_margin_mu1": export_lb(k1_global_margin),
        },
        "elapsed_sec": round(elapsed, 2),
    }
    print(
        f"[{name}] ALL CERTIFICATES PASSED in {elapsed:.1f}s! "
        f"K0 core >= {res['K0_certified']['core_min']['dec_lo']}, "
        f"K1 mu1 >= {res['K1_certified']['global_Hardy_margin_mu1']['dec_lo']}, "
        f"K>=2 eig(M6) >= {res['Kge2_certified']['global_min_eig_M6']['dec_lo']}, "
        f"L_crit(orig+core) <= {res['Kge2_certified']['max_L_crit_orig_core']['dec_hi']}",
        flush=True,
    )
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", default="witness_data.json")
    ap.add_argument("--out", default="arb_cert_results.json")
    ap.add_argument("--case", choices=["massive", "massless", "both"], default="both")
    ap.add_argument(
        "--sabotage",
        default=None,
        choices=[
            None,
            "bad_bracket",
            "tail_corridor_too_small",
            "k0_shift",
            "k0_jet_counterexample",
            "k1_discontinuous",
            "k1_bad_z",
            "k2_L3",
        ],
    )
    args = ap.parse_args()

    wdata = json.load(open(args.witness))
    cases = ["massive", "massless"] if args.case == "both" else [args.case]
    results = {}
    for c in cases:
        results[c] = certify_case(c, wdata[c], sabotage=args.sabotage)
    if args.sabotage is None:
        with open(args.out, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
