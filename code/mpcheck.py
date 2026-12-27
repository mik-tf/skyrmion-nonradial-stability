"""Independent arbitrary-precision interval verifier using mpmath.iv (50 decimal digits).

Completely independent implementation from both python-flint (Arb) and C99 (iv.h):
does NOT import skprofile.py or certfun.py. Re-verifies from scratch for both
m = 0.526 (263/500) and m = 0:
  1. Exact continuity of the piecewise-cubic K=1 witness z(r).
  2. Tail trapping corridor on [R_tail, infinity).
  3. Shooting bracket [b_lo, b_hi] with opposite exits.
  4. Origin contraction on [0, 1/4] and Picard-validated Taylor steps on [1/4, R_tail].
  5. Pointwise K=0 (J > 0), K>=2 (M_L > 0 for all L >= 6), and K=1 (E_1 >= mu_1 > 0)
     across all of (0, infinity).
"""
import argparse
import json
import time
from fractions import Fraction
from mpmath import iv

iv.dps = 50


def Q(p, q=1):
    return iv.mpf(p) / iv.mpf(q)


def Qf(frac):
    return iv.mpf(frac.numerator) / iv.mpf(frac.denominator)


def box(lo, hi):
    return iv.mpf([lo, hi])


def lo(x):
    return x.a


def hi(x):
    return x.b


def mag(x):
    return max(abs(x.a), abs(x.b))


def inside(a, b):
    return a.a > b.a and a.b < b.b


def join(a, b):
    return iv.mpf([min(a.a, b.a), max(a.b, b.b)])


def meet(a, b):
    la = max(a.a, b.a)
    hb = min(a.b, b.b)
    assert la <= hb, f"Empty intersection: {a} & {b}"
    return iv.mpf([la, hb])


def conv(a, b, k):
    s = a[0] * b[k]
    for i in range(1, k + 1):
        s = s + a[i] * b[k - i]
    return s


def conv1(a, b, k):
    if k < 1:
        if isinstance(a[0], Dual3):
            return DC3(iv.mpf(0))
        return DC(iv.mpf(0)) if isinstance(a[0], Dual) else iv.mpf(0)
    s = a[1] * b[k - 1]
    for i in range(2, k + 1):
        s = s + a[i] * b[k - i]
    return s


def poly_eval_mv(coeffs, x):
    """Centered mean-value form intersected with Horner evaluation."""
    deg = len(coeffs) - 1
    acc = coeffs[deg]
    for k in range(deg - 1, -1, -1):
        acc = acc * x + coeffs[k]
    if deg <= 0:
        return acc
    xm = iv.mpf(x.mid)
    dx = x - xm
    pm = coeffs[deg]
    for k in range(deg - 1, -1, -1):
        pm = pm * xm + coeffs[k]
    dacc = iv.mpf(deg) * coeffs[deg]
    for k in range(deg - 1, 0, -1):
        dacc = dacc * x + iv.mpf(k) * coeffs[k]
    return meet(pm + dacc * dx, acc)


class Dual:
    __slots__ = ("v", "d")

    def __init__(self, v, d):
        self.v = v
        self.d = d

    def __add__(self, o):
        return Dual(self.v + o.v, self.d + o.d) if isinstance(o, Dual) else Dual(self.v + o, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, o):
        return Dual(self.v - o.v, self.d - o.d) if isinstance(o, Dual) else Dual(self.v - o, self.d)

    def __rsub__(self, o):
        return Dual(o - self.v, -self.d)

    def __mul__(self, o):
        if isinstance(o, Dual):
            return Dual(self.v * o.v, self.v * o.d + self.d * o.v)
        return Dual(self.v * o, self.d * o)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Dual):
            return Dual(self.v / o, self.d / o)
        q = self.v / o.v
        return Dual(q, (self.d - q * o.d) / o.v)


class Dual3:
    """3-column tangent propagation for vectorized Lohner QR Jacobian computation."""

    __slots__ = ("v", "d0", "d1", "d2")

    def __init__(self, v, d0, d1, d2):
        self.v, self.d0, self.d1, self.d2 = v, d0, d1, d2

    def __add__(self, o):
        if isinstance(o, Dual3):
            return Dual3(self.v + o.v, self.d0 + o.d0, self.d1 + o.d1, self.d2 + o.d2)
        return Dual3(self.v + o, self.d0, self.d1, self.d2)

    __radd__ = __add__

    def __neg__(self):
        return Dual3(-self.v, -self.d0, -self.d1, -self.d2)

    def __sub__(self, o):
        if isinstance(o, Dual3):
            return Dual3(self.v - o.v, self.d0 - o.d0, self.d1 - o.d1, self.d2 - o.d2)
        return Dual3(self.v - o, self.d0, self.d1, self.d2)

    def __rsub__(self, o):
        return Dual3(o - self.v, -self.d0, -self.d1, -self.d2)

    def __mul__(self, o):
        if isinstance(o, Dual3):
            return Dual3(
                self.v * o.v,
                self.v * o.d0 + self.d0 * o.v,
                self.v * o.d1 + self.d1 * o.v,
                self.v * o.d2 + self.d2 * o.v,
            )
        return Dual3(self.v * o, self.d0 * o, self.d1 * o, self.d2 * o)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Dual3):
            return Dual3(self.v / o, self.d0 / o, self.d1 / o, self.d2 / o)
        q = self.v / o.v
        return Dual3(
            q,
            (self.d0 - q * o.d0) / o.v,
            (self.d1 - q * o.d1) / o.v,
            (self.d2 - q * o.d2) / o.v,
        )


def DC3(c):
    z = iv.mpf(0)
    return Dual3(c, z, z, z)


# ---- Independent Origin contraction & Lohner QR Taylor (50-digit mpmath.iv) ----
NO = 24
N_TAY = 20


def poly_mul(a, b):
    out = [iv.mpf(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


class MPOrigin:
    def __init__(self, b, m2, M0):
        self.M0 = M0
        q = [b] + [iv.mpf(0)] * (NO - 1)
        s = [b] + [iv.mpf(0)] * (NO - 1)
        c = [iv.mpf(1)] + [iv.mpf(0)] * (NO - 1)
        ss = [iv.mpf(0)] * NO
        qq = [iv.mpf(0)] * NO
        sc = [iv.mpf(0)] * NO
        K = [iv.mpf(0)] * NO
        den = [iv.mpf(0)] * NO
        nu = [iv.mpf(0)] * NO
        for k in range(NO):
            if k > 0:
                c[k] = -conv(s, q, k - 1) / iv.mpf(2 * k)
            ss[k] = conv(s, s, k)
            qq[k] = conv(q, q, k)
            sc[k] = conv(s, c, k)
            K[k] = qq[k] - ss[k] - (iv.mpf(1) if k == 0 else iv.mpf(0))
            den[k] = iv.mpf(2) * ss[k] + (iv.mpf(1) if k == 0 else iv.mpf(0))
            num = -iv.mpf(2) * q[k] - iv.mpf(2) * conv(sc, K, k) - (m2 * s[k - 1] if k > 0 else iv.mpf(0))
            nu[k] = (num - conv1(den, nu, k)) / den[0]
            if k == 0:
                continue
            rq = nu[k]
            rs = conv(c, q, k) - s[k]
            det = iv.mpf(2 * k * (2 * k + 3))
            q[k] = (iv.mpf(2 * k + 1) * rq + iv.mpf(2) * rs) / det
            s[k] = (rq + iv.mpf(2 * k + 2) * rs) / det
            ss[k] = conv(s, s, k)
            qq[k] = conv(q, q, k)
            sc[k] = conv(s, c, k)
            K[k] = qq[k] - ss[k]
            den[k] = iv.mpf(2) * ss[k]
            num = -iv.mpf(2) * q[k] - iv.mpf(2) * conv(sc, K, k) - m2 * s[k - 1]
            nu[k] = (num - conv1(den, nu, k)) / den[0]

        self.q, self.s, self.c = q, s, c
        Dq = [iv.mpf(2 * k) * q[k] for k in range(NO)]
        Ds = [iv.mpf(2 * k) * s[k] for k in range(NO)]
        Dc = [iv.mpf(2 * k) * c[k] for k in range(NO)]

        sp2 = poly_mul(s, s)
        qp2 = poly_mul(q, q)
        spcp = poly_mul(s, c)
        Kp = [qp2[k] - sp2[k] - (iv.mpf(1) if k == 0 else iv.mpf(0)) for k in range(len(sp2))]
        prod = poly_mul(spcp, Kp)
        denp = [iv.mpf(2) * sp2[k] + (iv.mpf(1) if k == 0 else iv.mpf(0)) for k in range(len(sp2))]
        denDq = poly_mul(denp, Dq)
        L0 = max(len(prod), len(denDq), NO + 1)
        res0 = [iv.mpf(0)] * L0
        for k in range(L0):
            v = iv.mpf(0)
            if k < len(prod):
                v -= iv.mpf(2) * prod[k]
            if k < NO:
                v -= iv.mpf(2) * q[k]
            if 1 <= k <= NO:
                v -= m2 * s[k - 1]
            if k < len(denDq):
                v -= denDq[k]
            res0[k] = v

        res1 = poly_mul(c, q)
        for k in range(NO):
            res1[k] -= s[k] + Ds[k]

        sqp = poly_mul(s, q)
        res2 = [iv.mpf(0)] + [-v for v in sqp]
        for k in range(NO):
            res2[k] -= Dc[k]

        for k in range(NO):
            assert res0[k].a <= 0 <= res0[k].b
            assert res1[k].a <= 0 <= res1[k].b
            assert res2[k].a <= 0 <= res2[k].b

        Ibox = box(0, M0)
        sI = poly_eval_mv(s, Ibox)
        rho = [
            poly_eval_mv(res0[NO:], Ibox) / (iv.mpf(1) + iv.mpf(2) * sI * sI),
            poly_eval_mv(res1[NO:], Ibox),
            poly_eval_mv(res2[NO:], Ibox),
        ]
        E = [box(-2, 2) * (mag(r) / (2 * NO) + iv.mpf("1e-40")) for r in rho]
        M0_NO = M0 ** NO
        u01 = box(0, 1)
        qI = poly_eval_mv(q, Ibox)
        cI = poly_eval_mv(c, Ibox)

        for _ in range(200):
            q_ = qI + M0_NO * u01 * E[0]
            s_ = sI + M0_NO * u01 * E[1]
            c_ = cI + M0_NO * u01 * E[2]
            d = iv.mpf(1) + iv.mpf(2) * s_ * s_
            K_ = q_ * q_ - iv.mpf(1) - s_ * s_
            num = -iv.mpf(2) * q_ - iv.mpf(2) * s_ * c_ * K_ - m2 * Ibox * s_
            J = [
                [
                    (-iv.mpf(2) - iv.mpf(4) * s_ * c_ * q_) / d,
                    (-iv.mpf(2) * c_ * K_ + iv.mpf(4) * s_ * s_ * c_ - m2 * Ibox) / d - num * iv.mpf(4) * s_ / (d * d),
                    -iv.mpf(2) * s_ * K_ / d,
                ],
                [c_, iv.mpf(-1), q_],
                [-Ibox * s_, -Ibox * q_, iv.mpf(0)],
            ]
            nw = [
                (rho[i] + sum((J[i][j] * E[j] for j in range(3)), iv.mpf(0))) * u01 / iv.mpf(2 * NO)
                for i in range(3)
            ]
            contr = max(float((sum((mag(J[i][j]) for j in range(3)), iv.mpf(0)) / iv.mpf(2 * NO)).b) for i in range(3))
            if all(inside(a, e) for a, e in zip(nw, E)) and contr < 1.0:
                self.E = E
                self.contr = contr
                return
            E = [join(e, a) * Q(3, 2) for a, e in zip(nw, E)]
        raise RuntimeError("mpmath origin contraction failed")

    def at(self, Ibox, shift=False):
        r = (Ibox ** NO) * box(0, 1)
        v = [
            poly_eval_mv(self.q, Ibox) + r * self.E[0],
            poly_eval_mv(self.s, Ibox) + r * self.E[1],
            poly_eval_mv(self.c, Ibox) + r * self.E[2],
        ]
        if not shift:
            return v
        r1 = (self.M0 ** (NO - 1)) * box(0, 1)
        dq = [self.q[k] - self.s[k] for k in range(1, NO)]
        dc = [-self.c[k] for k in range(1, NO)]
        eta = (poly_eval_mv(dq, Ibox) + r1 * (self.E[0] - self.E[1])) / v[1]
        kap = poly_eval_mv(dc, Ibox) - r1 * self.E[2]
        return v, eta, kap


def rhs(r, S, C, G, m2):
    r2 = r * r
    S2 = S * S
    return [C * G, -S * G, (m2 * r2 * S - (r * G) * iv.mpf(2) - (S * C * (G * G - iv.mpf(1) - S2 / r2)) * iv.mpf(2)) / (r2 + S2 * iv.mpf(2))]


def taylor_mp(r0, y, m2, n):
    if isinstance(y[0], Dual3):
        z0 = DC3(iv.mpf(0))
        one = DC3(iv.mpf(1))
    elif isinstance(y[0], Dual):
        z0 = DC(iv.mpf(0))
        one = DC(iv.mpf(1))
    else:
        z0 = iv.mpf(0)
        one = iv.mpf(1)
    c = [[y[i]] + [z0] * n for i in range(3)]
    r2 = [r0 * r0, r0 * iv.mpf(2), one] + [z0] * max(0, n - 2)
    s2 = [z0] * n
    g2 = [z0] * n
    SC = [z0] * n
    X = [z0] * n
    KK = [z0] * n
    P = [z0] * n
    num = [z0] * n
    for k in range(n):
        s2[k] = conv(c[0], c[0], k)
        g2[k] = conv(c[2], c[2], k)
        SC[k] = conv(c[0], c[1], k)
        rr = s2[k]
        for i in range(1, min(3, k + 1)):
            rr = rr - r2[i] * X[k - i]
        X[k] = rr / r2[0]
        KK[k] = g2[k] - X[k] - (one if k == 0 else z0)
        P[k] = r2[k] + s2[k] * iv.mpf(2)
        m2r2S = z0
        for i in range(min(3, k + 1)):
            m2r2S = m2r2S + r2[i] * c[0][k - i]
        m2r2S = m2r2S * m2
        rG = r0 * c[2][k] + (c[2][k - 1] if k > 0 else z0)
        rk = m2r2S - rG * iv.mpf(2) - conv(SC, KK, k) * iv.mpf(2)
        num[k] = (rk - conv1(P, num, k)) / P[0]
        c[0][k + 1] = conv(c[1], c[2], k) / iv.mpf(k + 1)
        c[1][k + 1] = -conv(c[0], c[2], k) / iv.mpf(k + 1)
        c[2][k + 1] = num[k] / iv.mpf(k + 1)
    return c


class MPStep:
    def __init__(self, r0, h, p, rem, box_Z):
        self.r0, self.h, self.p, self.rem, self.box_Z = r0, h, p, rem, box_Z

    def at(self, sa, sb):
        sbox = box(sa, sb)
        rfac = (sb ** N_TAY) * box(0, 1)
        return [poly_eval_mv(self.p[i], sbox) + rfac * self.rem[i] for i in range(3)]

    def end(self):
        hN = self.h ** N_TAY
        return [poly_eval_mv(self.p[i], self.h) + hN * self.rem[i] for i in range(3)]


def make_step_mp(r0, y, h, m2):
    while True:
        H = box(0, h)
        R = r0 + H
        f0 = rhs(r0, y[0], y[1], y[2], m2)
        Y = [y[i] + box(-1, 1) * (mag(f0[i]) * h.b * 2 + iv.mpf("1e-40")) for i in range(3)]
        good = False
        for _ in range(8):
            if lo(R * R + iv.mpf(2) * Y[0] * Y[0]) > 0:
                fY = rhs(R, Y[0], Y[1], Y[2], m2)
                Z = [y[i] + H * fY[i] for i in range(3)]
                if all(inside(Z[i], Y[i]) for i in range(3)):
                    good = True
                    break
                Y = [join(Z[i], Y[i]) + box(-1, 1) * ((join(Z[i], Y[i]).b - join(Z[i], Y[i]).a) * 0.2 + iv.mpf("1e-40")) for i in range(3)]
        if good:
            break
        h = h / iv.mpf(2)
    c0 = taylor_mp(r0, y, m2, N_TAY - 1)
    cR = taylor_mp(R, Z, m2, N_TAY)
    return MPStep(r0, h, c0, [cR[i][N_TAY] for i in range(3)], Z)


def mat3_inv_mp(Q):
    c00 = Q[1][1] * Q[2][2] - Q[1][2] * Q[2][1]
    c01 = Q[1][2] * Q[2][0] - Q[1][0] * Q[2][2]
    c02 = Q[1][0] * Q[2][1] - Q[1][1] * Q[2][0]
    det = Q[0][0] * c00 + Q[0][1] * c01 + Q[0][2] * c02
    if not (lo(det) > 0 or hi(det) < 0):
        return None
    c10 = Q[0][2] * Q[2][1] - Q[0][1] * Q[2][2]
    c11 = Q[0][0] * Q[2][2] - Q[0][2] * Q[2][0]
    c12 = Q[0][1] * Q[2][0] - Q[0][0] * Q[2][1]
    c20 = Q[0][1] * Q[1][2] - Q[0][2] * Q[1][1]
    c21 = Q[0][2] * Q[1][0] - Q[0][0] * Q[1][2]
    c22 = Q[0][0] * Q[1][1] - Q[0][1] * Q[1][0]
    return [
        [c00 / det, c10 / det, c20 / det],
        [c01 / det, c11 / det, c21 / det],
        [c02 / det, c12 / det, c22 / det],
    ]


def gs_qr3_mp(A_flt, z):
    w = [max(float(z[j].delta), 1e-300) for j in range(3)]
    norms = [(A_flt[0][j] ** 2 + A_flt[1][j] ** 2 + A_flt[2][j] ** 2) * (w[j] ** 2) for j in range(3)]
    order = sorted(range(3), key=lambda j: norms[j], reverse=True)
    Q = [[0.0] * 3 for _ in range(3)]
    for k, col in enumerate(order):
        u = [A_flt[i][col] for i in range(3)]
        for j in range(k):
            dot = sum(u[i] * Q[i][j] for i in range(3))
            for i in range(3):
                u[i] -= dot * Q[i][j]
        n2 = sum(u[i] * u[i] for i in range(3))
        if n2 < 1e-24:
            return [[iv.mpf(1 if i == j else 0) for j in range(3)] for i in range(3)]
        nrm = n2 ** 0.5
        for i in range(3):
            Q[i][k] = u[i] / nrm
    return [[iv.mpf(Q[i][j]) for j in range(3)] for i in range(3)]


class LohnerMP:
    def __init__(self, y):
        self.reinit(y)

    def reinit(self, y):
        self.ymid = [iv.mpf(y[i].mid) for i in range(3)]
        self.z = [y[i] - self.ymid[i] for i in range(3)]
        self.Q = [[iv.mpf(1 if i == j else 0) for j in range(3)] for i in range(3)]

    def hull(self):
        return [
            self.ymid[i] + sum((self.Q[i][j] * self.z[j] for j in range(3)), iv.mpf(0))
            for i in range(3)
        ]

    def step(self, r0, h, m2):
        Y0 = self.hull()
        st_hull = make_step_mp(r0, Y0, h, m2)
        hs = st_hull.h
        st_pt = make_step_mp(r0, self.ymid, hs, m2)
        if st_pt.h != hs:
            self.reinit(st_hull.end())
            return st_hull
        phi_pt = st_pt.end()
        H = box(0, hs)
        R = r0 + H
        hN = hs ** N_TAY
        y_d0 = [Dual3(Y0[i], self.Q[i][0], self.Q[i][1], self.Q[i][2]) for i in range(3)]
        f0d = rhs(DC3(r0), y_d0[0], y_d0[1], y_d0[2], DC3(m2))
        W = [
            [
                self.Q[i][0] + box(-1, 1) * (mag(f0d[i].d0) * hs.b * 2 + iv.mpf("1e-12")),
                self.Q[i][1] + box(-1, 1) * (mag(f0d[i].d1) * hs.b * 2 + iv.mpf("1e-12")),
                self.Q[i][2] + box(-1, 1) * (mag(f0d[i].d2) * hs.b * 2 + iv.mpf("1e-12")),
            ]
            for i in range(3)
        ]
        ok = False
        for _ in range(16):
            y_Z = [Dual3(st_hull.box_Z[i], W[i][0], W[i][1], W[i][2]) for i in range(3)]
            fZ = rhs(DC3(R), y_Z[0], y_Z[1], y_Z[2], DC3(m2))
            Wnew = [
                [
                    self.Q[i][0] + H * fZ[i].d0,
                    self.Q[i][1] + H * fZ[i].d1,
                    self.Q[i][2] + H * fZ[i].d2,
                ]
                for i in range(3)
            ]
            if all(inside(Wnew[i][j], W[i][j]) for i in range(3) for j in range(3)):
                ok = True
                break
            W = [
                [
                    join(Wnew[i][j], W[i][j]) + box(-1, 1) * ((join(Wnew[i][j], W[i][j]).b - join(Wnew[i][j], W[i][j]).a) * 0.3 + iv.mpf("1e-12"))
                    for j in range(3)
                ]
                for i in range(3)
            ]
        if not ok:
            self.reinit(st_hull.end())
            return st_hull
        c0 = taylor_mp(DC3(r0), y_d0, DC3(m2), N_TAY - 1)
        cR = taylor_mp(DC3(R), [Dual3(st_hull.box_Z[i], Wnew[i][0], Wnew[i][1], Wnew[i][2]) for i in range(3)], DC3(m2), N_TAY)
        JM = [
            [
                poly_eval_mv([c0[i][k].d0 for k in range(N_TAY)], hs) + hN * cR[i][N_TAY].d0,
                poly_eval_mv([c0[i][k].d1 for k in range(N_TAY)], hs) + hN * cR[i][N_TAY].d1,
                poly_eval_mv([c0[i][k].d2 for k in range(N_TAY)], hs) + hN * cR[i][N_TAY].d2,
            ]
            for i in range(3)
        ]
        A_flt = [[float(JM[i][j].mid) for j in range(3)] for i in range(3)]
        Q_new = gs_qr3_mp(A_flt, self.z)
        Q_inv = mat3_inv_mp(Q_new)
        if Q_inv is None:
            Q_new = [[iv.mpf(1 if i == j else 0) for j in range(3)] for i in range(3)]
            Q_inv = Q_new
        ymid_new = [iv.mpf(phi_pt[i].mid) for i in range(3)]
        dphi = [phi_pt[i] - ymid_new[i] for i in range(3)]
        Rmat = [
            [sum((Q_inv[i][k] * JM[k][j] for k in range(3)), iv.mpf(0)) for j in range(3)]
            for i in range(3)
        ]
        z_new = [
            sum((Q_inv[i][k] * dphi[k] for k in range(3)), iv.mpf(0))
            + sum((Rmat[i][j] * self.z[j] for j in range(3)), iv.mpf(0))
            for i in range(3)
        ]
        self.ymid, self.Q, self.z = ymid_new, Q_new, z_new
        return st_hull


def hstep_mp(r, is_massive):
    h = Q(1, 64)
    if is_massive:
        while iv.mpf(2) * h.b <= r.a / 12 and h.b < Q(1, 4).a:
            h = h * iv.mpf(2)
    else:
        while iv.mpf(2) * h.b <= r.a / 12 and h.b < iv.mpf(1).a:
            h = h * iv.mpf(2)
    return h


# ---- Independent operator evaluations ----
def mp_core_vars(mM, T, x, C, g):
    v = iv.mpf(1) + x - g * g * x
    Dg = g * (C * g + iv.mpf(1)) - (iv.mpf(2) * g + iv.mpf(2) * C * v + mM) / (iv.mpf(1) + iv.mpf(2) * x)
    return Dual(mM, iv.mpf(2) * mM), Dual(T, -iv.mpf(2) * C * g * T), Dual(x, -iv.mpf(2) * x * (C * g + iv.mpf(1))), Dual(C, T * g), Dual(g, Dg)


def DC(c):
    return Dual(c, iv.mpf(0))


def mp_core_k2(V):
    mM, T, x, C, g = V
    y = C * g * x
    h = C * g * (x + iv.mpf(1))
    z = g * x
    G2 = g.v * g.v * x.v
    A = mM.v * C.v + iv.mpf(2) * G2 - iv.mpf(4) * G2 * T.v + iv.mpf(2) + iv.mpf(6) * x.v - iv.mpf(4) * T.v - iv.mpf(8) * T.v * x.v + iv.mpf(4) * (y.v + y.d)
    B = C.v * C.v * g.v * g.v * (iv.mpf(1) + x.v) - iv.mpf(2) * (iv.mpf(1) + G2) - (h.v + h.d)
    d = -C.v * (G2 + iv.mpf(4) * x.v + iv.mpf(2)) - Q(3, 2) * (z.v + z.d)
    al = iv.mpf(1) + x.v * (iv.mpf(4) * (iv.mpf(1) + x.v) - G2) / (iv.mpf(4) * (iv.mpf(1) + x.v))
    be = iv.mpf(1) + x.v + G2 * (iv.mpf(4) + iv.mpf(7) * x.v) / (iv.mpf(4) * (iv.mpf(1) + iv.mpf(2) * x.v))
    return A, al, B, be, d


def mp_core_k1(V, z, Dz):
    mM, T, x, C, g = V
    one_px = x + iv.mpf(1)
    one_p2x = x * iv.mpf(2) + iv.mpf(1)
    v = one_px - g * g * x
    Pi = one_p2x * g * g + one_px * iv.mpf(2)
    Y = (one_px * v * iv.mpf(4)) / Pi
    pi1 = (one_px * one_p2x * g * g * iv.mpf(2)) / Pi
    om = Dual(z, Dz) - C * g
    Z = pi1 * om
    f = iv.mpf(1) - iv.mpf(2) * C.v * g.v
    return iv.mpf(4) * x.v - iv.mpf(4) * v.v * v.v / Pi.v + f * (Y.v + Z.v) + Y.d + Z.d - pi1.v * om.v * om.v


def mp_core_k0(mM, x, C, g):
    v = iv.mpf(1) + x - g * g * x
    return (iv.mpf(2) * g + iv.mpf(2) * C * v + mM) / (iv.mpf(1) + iv.mpf(2) * x) + C * (g * g - iv.mpf(1))


def mp_origin_k0(m2, M, x, C, eta, kap):
    e2 = eta * (iv.mpf(2) + M * eta)
    return x * ((iv.mpf(2) * eta + iv.mpf(2) * kap + iv.mpf(2) * x * e2 * (iv.mpf(1) - M * kap) + m2) / (iv.mpf(1) + iv.mpf(2) * x) + C * e2) + m2 / iv.mpf(2)


def mp_tail_vars(m2, t, T, C, g):
    x = T * t * t
    v = iv.mpf(1) + x - g * g * T
    dg = C * g * g - (iv.mpf(2) * t * g + iv.mpf(2) * C * v * t * t + m2) / (iv.mpf(1) + iv.mpf(2) * x)
    return Dual(t, -t * t), Dual(T, -iv.mpf(2) * C * g * T), Dual(C, T * g), Dual(g, dg)


def mp_tail_k2(m2, V):
    t, T, C, g = V
    x = T * t * t
    G2 = g.v * g.v * T.v
    y = C * g * T
    h = C * g * (x + iv.mpf(1))
    z = g * T
    t2 = t.v * t.v
    A = m2 * C.v + t2 * (iv.mpf(2) * G2 - iv.mpf(4) * G2 * T.v + iv.mpf(2) + iv.mpf(6) * x.v - iv.mpf(4) * T.v - iv.mpf(8) * T.v * x.v + iv.mpf(4) * y.d)
    B = C.v * C.v * g.v * g.v * (iv.mpf(1) + x.v) - iv.mpf(2) * t2 * (iv.mpf(1) + G2) - (iv.mpf(2) * t.v * h.v + h.d)
    d = -C.v * (G2 + iv.mpf(4) * x.v + iv.mpf(2)) - Q(3, 2) * z.d
    al = iv.mpf(1) + x.v * (iv.mpf(4) * (iv.mpf(1) + x.v) - G2) / (iv.mpf(4) * (iv.mpf(1) + x.v))
    be = iv.mpf(1) + x.v + G2 * (iv.mpf(4) + iv.mpf(7) * x.v) / (iv.mpf(4) * (iv.mpf(1) + iv.mpf(2) * x.v))
    return A, al * t2, B, be * t2, d * t.v, al, be


def mp_tail_k1(m2, V, z):
    t, T, C, g = V
    x = T * t * t
    one_px = x + iv.mpf(1)
    one_p2x = x * iv.mpf(2) + iv.mpf(1)
    v = one_px - g * g * T
    Pi = one_p2x * g * g + one_px * t * t * iv.mpf(2)
    Y = (one_px * v * t * t * iv.mpf(4)) / Pi
    pi1 = (one_px * one_p2x * g * g * iv.mpf(2)) / Pi
    om = t * z - C * g
    Z = pi1 * om
    tv = t.v
    f = tv - iv.mpf(2) * C.v * g.v
    return iv.mpf(4) * x.v * tv * tv - iv.mpf(4) * v.v * v.v * (tv ** 4) / Pi.v + tv * f * Y.v + tv * Y.d + f * Z.v + Z.d + tv * Z.v - pi1.v * om.v * om.v


def sq_nonneg(x):
    r = x * x
    return iv.mpf([max(r.a, iv.mpf(0).a), r.b])


def min_eig_2x2_mp(p, q, o):
    half = Q(1, 2)
    diff = (p - q) * half
    return (p + q) * half - iv.sqrt(sq_nonneg(diff) + sq_nonneg(o))


def check_case_mp(name, w):
    t0 = time.time()
    is_massive = (name == "massive")
    m = Q(263, 500) if is_massive else iv.mpf(0)
    m2 = Q(69169, 250000) if is_massive else iv.mpf(0)
    R_tail = 16 if is_massive else 64
    T0 = Q(1, 10**8) if is_massive else Q(1, 10**5)
    delta = Q(1, 1000)
    # Read shared canonical c99_bracket from witness_data.json
    cb = w["c99_bracket"]
    b_lo = Q(int(cb["lo_num"]), 1 << int(cb["shift"]))
    b_hi = Q(int(cb["hi_num"]), 1 << int(cb["shift"]))

    # 1. Exact rational witness continuity
    knots = [Fraction(n, d) for n, d in w["knots"]]
    z_vals = [Fraction(n, d) for n, d in w["z_vals"]]
    d_vals = [Fraction(n, d) for n, d in w["d_vals"]]
    z_left_f = Fraction(*w["z_left"])
    z_right_f = Fraction(*w["z_right"])
    assert knots[0] == Fraction(1, 4) and knots[-1] == Fraction(R_tail, 1)
    assert z_vals[0] == z_left_f and z_vals[-1] == z_right_f
    pieces = []
    for j in range(len(knots) - 1):
        ra, rb = knots[j], knots[j + 1]
        h = rb - ra
        zj, zj1, dj, dj1 = z_vals[j], z_vals[j + 1], d_vals[j], d_vals[j + 1]
        a0 = zj
        a1 = h * dj
        a2 = 3 * (zj1 - zj) - h * (2 * dj + dj1)
        a3 = 2 * (zj - zj1) + h * (dj + dj1)
        assert a0 + a1 + a2 + a3 == zj1
        pieces.append((ra, rb, h, [Qf(a0), Qf(a1), Qf(a2), Qf(a3)]))

    # 2. Tail corridor
    if is_massive:
        T_box = box(0, hi(T0))
        C_box = iv.sqrt(iv.mpf(1) - T_box)
        tmax = Q(1, R_tail)
        for i in range(32):
            ta = tmax * i / 32
            tb = tmax * (i + 1) / 32
            t = box(lo(ta), hi(tb))
            g0 = box(lo(m + ta + ta * ta / (m + ta)), hi(m + tb + tb * tb / (m + tb)))
            g0_dr = -(t * t) * (m2 + iv.mpf(4) * m * t + iv.mpf(2) * t * t) / ((m + t) * (m + t))
            x = T_box * t * t
            one_m_C = T_box / (iv.mpf(1) + C_box)
            den = iv.mpf(1) + iv.mpf(2) * x
            for sgn, is_top in [(delta, True), (-delta, False)]:
                gv = g0 + sgn
                diff = (
                    sgn * (iv.mpf(2) * (g0 - t) + sgn)
                    - one_m_C * gv * gv
                    + iv.mpf(2) * x * (m2 + iv.mpf(2) * t * gv) / den
                    + iv.mpf(2) * t * t / den * (one_m_C + (iv.mpf(2) - C_box) * x + C_box * gv * gv * T_box)
                )
                if is_top:
                    assert lo(diff) > 0
                    dg_slope = iv.mpf(2) * C_box * (iv.mpf(1) + iv.mpf(2) * x / den) * gv - iv.mpf(2) * t / den
                    assert lo(dg_slope) > 0
                else:
                    assert hi(diff) < 0
                    assert hi(g0_dr + diff) < 0
                    assert lo(gv - t) > 0
            zero_gp = -(iv.mpf(2) * C_box * (iv.mpf(1) + x) * t * t + m2) / den
            assert hi(zero_gp) < 0
    else:
        T_box = box(0, hi(T0))
        x_box = box(0, hi(T0 / iv.mpf(R_tail * R_tail)))
        C_box = iv.sqrt(iv.mpf(1) - T_box)
        den = iv.mpf(1) + iv.mpf(2) * x_box
        up = iv.mpf(2) + delta
        um = iv.mpf(2) - delta
        vp = iv.mpf(1) + x_box - up * up * x_box
        vm = iv.mpf(1) + x_box - um * um * x_box
        assert lo(um) > 1
        assert lo(up * (C_box * up + iv.mpf(1)) - (iv.mpf(2) * up + iv.mpf(2) * C_box * vp) / den) > 0
        assert lo(iv.mpf(2) * C_box * (iv.mpf(1) + iv.mpf(2) * x_box / den) * up + iv.mpf(1) - iv.mpf(2) / den) > 0
        assert hi(um * (C_box * um + iv.mpf(1)) - (iv.mpf(2) * um + iv.mpf(2) * C_box * vm) / den) < 0
        assert hi(-(iv.mpf(2) * C_box * (iv.mpf(1) + x_box)) / den) < 0

    # 3. Shooting bracket verification (strict 3-state first-exit machine)
    def shoot_mp(b_pt, Rmax):
        o = MPOrigin(b_pt, m2, Q(1, 16))
        for i in range(16):
            q, s, _ = o.at(box(Q(i, 256), Q(i + 1, 256)))
            assert lo(q) > 0 and lo(s) > 0
        q0, s0, c0 = o.at(Q(1, 16))
        L = LohnerMP([Q(1, 4) * s0, -c0, -q0])
        r = Q(1, 4)
        state = 0  # 0=both S>0,G<0; +1=seek S<0 with G<0; -1=seek G>0 with S>0
        while lo(r) < Rmax:
            st = L.step(r, hstep_mp(r, is_massive), m2)
            e = L.hull()
            for i in range(8):
                S, C, G = st.at(st.h * i / 8, st.h * (i + 1) / 8)
                Ej = st.at(st.h * (i + 1) / 8, st.h * (i + 1) / 8)
                sS = bool(lo(S) > 0)
                sG = bool(hi(G) < 0)
                if state == 0:
                    if sS and sG:
                        continue
                    if sG:
                        state = +1
                        if hi(Ej[0]) < 0:
                            return "S_direct", float((r + st.h * (i + 1) / 8).a)
                    elif sS:
                        state = -1
                        if lo(Ej[2]) > 0:
                            return "G_direct", float((r + st.h * (i + 1) / 8).a)
                    else:
                        return None, float(r.a)
                elif state == +1:
                    if not sG:
                        return None, float(r.a)
                    if hi(Ej[0]) < 0:
                        return "S_direct", float((r + st.h * (i + 1) / 8).a)
                else:
                    if not sS:
                        return None, float(r.a)
                    if lo(Ej[2]) > 0:
                        return "G_direct", float((r + st.h * (i + 1) / 8).a)
            y = e
            r = r + st.h
            if state == 0 and lo(r) >= R_tail and lo(y[0]) > 0 and lo(y[1]) > 0 and hi(y[2]) < 0:
                if hi(y[0] * y[0]) < lo(T0):
                    if is_massive:
                        t = iv.mpf(1) / r
                        g0 = m + t + t * t / (m + t)
                        g = -y[2] / y[0]
                        if hi(g) < lo(g0 - delta):
                            return "G_tail", float(r.a)
                        if lo(g) > hi(g0 + delta):
                            return "S_tail", float(r.a)
                    else:
                        u = -r * y[2] / y[0]
                        if hi(u) < lo(iv.mpf(2) - delta):
                            return "G_tail", float(r.a)
                        if lo(u) > hi(iv.mpf(2) + delta):
                            return "S_tail", float(r.a)
        return None, float(r.a)

    R_shoot = 60 if is_massive else 300
    ex_lo, r_ex_lo = shoot_mp(b_lo, R_shoot)
    ex_hi, r_ex_hi = shoot_mp(b_hi, R_shoot)
    assert ex_lo is not None and ex_hi is not None and ex_lo[0] != ex_hi[0], f"mpmath shoot failed: {ex_lo}@{r_ex_lo}, {ex_hi}@{r_ex_hi}"

    # 4. Full bracket integration & pointwise verification
    b_box = box(lo(b_lo), hi(b_hi))
    orig = MPOrigin(b_box, m2, Q(1, 16))
    z_left = Qf(z_left_f)
    z_right = Qf(z_right_f)
    k0_orig_min, k0_core_min, k0_tail_min = 1e99, 1e99, 1e99
    k2_eig_min, k2_ratio_max = 1e99, 0.0
    k1_orig_min, k1_core_min, k1_tail_min = 1e99, 1e99, 1e99

    # Origin [0, 1/4]
    for i in range(64):
        I = box(Q(i, 1024), Q(i + 1, 1024))
        (q, s, c), eta, kap = orig.at(I, shift=True)
        assert lo(q) > 0 and lo(s) > 0
        x = s * s
        C = -c
        T = I * x
        g = q / s
        V = mp_core_vars(m2 * I, T, x, C, g)
        J_r2 = mp_origin_k0(m2, I, x, C, eta, kap)
        assert lo(J_r2) > 0
        k0_orig_min = min(k0_orig_min, float(lo(J_r2)))

        rat = (q * q) / (iv.mpf(4) * (iv.mpf(1) + x))
        assert hi(rat) < 1
        k2_ratio_max = max(k2_ratio_max, float(hi(rat)))
        A, al, B, be, d = mp_core_k2(V)
        A6, B6 = A + iv.mpf(6) * al, B + iv.mpf(6) * be
        det6 = A6 * B6 - iv.mpf(6) * d * d
        qp6 = iv.mpf(12) * al * be + A * be + B * al - d * d
        eig6 = min_eig_2x2_mp(A6, B6, iv.sqrt(iv.mpf(6)) * d)
        assert lo(al) >= 1 and lo(be) >= 1 and lo(A6) > 0 and lo(B6) > 0 and lo(det6) > 0 and lo(qp6) > 0
        k2_eig_min = min(k2_eig_min, float(lo(eig6)))

        E1 = mp_core_k1(V, z_left, iv.mpf(0))
        assert lo(E1) > 0
        k1_orig_min = min(k1_orig_min, float(lo(E1)))

    # Core [1/4, R_tail] with Lohner QR
    q0, s0, c0 = orig.at(Q(1, 16))
    Lcore = LohnerMP([Q(1, 4) * s0, -c0, -q0])
    r = Q(1, 4)
    pidx = 0
    nsteps = 0
    while lo(r) < R_tail:
        h = hstep_mp(r, is_massive)
        if hi(r + h) > R_tail:
            h = iv.mpf(R_tail) - r
        st = Lcore.step(r, h, m2)
        nsteps += 1
        r_start = st.r0
        r_end = st.r0 + st.h
        while pidx < len(pieces) and float(pieces[pidx][1]) <= float(lo(r_start)):
            pidx += 1
        j = pidx
        while j < len(pieces) and float(pieces[j][0]) < float(hi(r_end)):
            ra, rb, hp, poly = pieces[j]
            pa = max(lo(r_start), lo(Qf(ra)))
            pb = min(hi(r_end), hi(Qf(rb)))
            nsub = 4
            dp = [poly[1], iv.mpf(2) * poly[2], iv.mpf(3) * poly[3]]
            ra_m, hp_m = Qf(ra), Qf(hp)
            k1_target = 3.40 if is_massive else 0.25

            def check_sub_mp(sa, sb, depth=0):
                nonlocal k0_core_min, k2_ratio_max, k2_eig_min, k1_core_min
                rbox = r_start + box(lo(sa), hi(sb))
                S, C, G = st.at(sa, sb)
                assert lo(S) > 0 and hi(G) < 0
                r2 = rbox * rbox
                T = S * S
                x = T / r2
                g = -rbox * G / S
                mM = m2 * r2
                V = mp_core_vars(mM, T, x, C, g)
                J_S2 = mp_core_k0(mM, x, C, g) / r2 + mM / (iv.mpf(2) * T)
                k0_rep = J_S2 if is_massive else (r2 * J_S2)
                rat = (G * G) / (iv.mpf(4) * (iv.mpf(1) + x))
                A, al, B, be, d = mp_core_k2(V)
                A6, B6 = A + iv.mpf(6) * al, B + iv.mpf(6) * be
                det6 = A6 * B6 - iv.mpf(6) * d * d
                qp6 = iv.mpf(12) * al * be + A * be + B * al - d * d
                eig6 = min_eig_2x2_mp(A6, B6, iv.sqrt(iv.mpf(6)) * d)
                u = (rbox - ra_m) / hp_m
                zb = poly_eval_mv(poly, u)
                Dzb = rbox * poly_eval_mv(dp, u) / hp_m
                E1 = mp_core_k1(V, zb, Dzb)
                if (lo(J_S2) <= 0 or hi(rat) >= 1 or lo(al) <= 1 or lo(be) <= 1 or lo(A6) <= 0 or lo(B6) <= 0 or lo(det6) <= 0 or lo(qp6) <= 0 or lo(E1) <= k1_target) and depth < 10:
                    sm = (sa + sb) / iv.mpf(2)
                    check_sub_mp(sa, sm, depth + 1)
                    check_sub_mp(sm, sb, depth + 1)
                    return
                assert lo(J_S2) > 0 and hi(rat) < 1 and lo(al) > 1 and lo(be) > 1, f"K0/al/be fail at r={rbox}"
                assert lo(A6) > 0 and lo(B6) > 0 and lo(det6) > 0 and lo(qp6) > 0 and lo(E1) > 0, f"K2/K1 fail at r={rbox} A6={A6} B6={B6} det6={det6} qp6={qp6} E1={E1} S={S} G={G}"
                k0_core_min = min(k0_core_min, float(lo(k0_rep)))
                k2_ratio_max = max(k2_ratio_max, float(hi(rat)))
                k2_eig_min = min(k2_eig_min, float(lo(eig6)))
                k1_core_min = min(k1_core_min, float(lo(E1)))

            for k in range(nsub):
                sa = (iv.mpf(pa) - r_start) + (iv.mpf(pb) - iv.mpf(pa)) * k / nsub
                sb = (iv.mpf(pa) - r_start) + (iv.mpf(pb) - iv.mpf(pa)) * (k + 1) / nsub
                check_sub_mp(sa, sb, 0)
            j += 1
        y = Lcore.hull()
        r = r + st.h
    assert lo(y[0]) > 0 and lo(y[1]) > 0 and hi(y[2]) < 0
    T_end = y[0] * y[0]
    assert hi(T_end) < lo(T0)

    # Tail [R_tail, infinity)
    if is_massive:
        T_box = box(0, hi(T0))
        C_box = iv.sqrt(iv.mpf(1) - T_box)
        tmax = Q(1, R_tail)
        min_e1_t2 = 1e99
        for i in range(32):
            ta = tmax * i / 32
            tb = tmax * (i + 1) / 32
            t = box(lo(ta), hi(tb))
            g = box(lo(m + ta + ta * ta / (m + ta) - delta), hi(m + tb + tb * tb / (m + tb) + delta))
            V = mp_tail_vars(m2, t, T_box, C_box, g)
            x = T_box * t * t
            v_val = iv.mpf(1) + x - g * g * T_box
            J_lb = (m2 + iv.mpf(2) * t * g + iv.mpf(2) * C_box * v_val * t * t) / (iv.mpf(1) + iv.mpf(2) * x) + C_box * (g * g - t * t)
            assert lo(J_lb) > 0
            k0_tail_min = min(k0_tail_min, float(lo(J_lb)))

            At2, alt2, Bt2, bet2, dt, al, be = mp_tail_k2(m2, V)
            A6t2, B6t2 = At2 + iv.mpf(6) * alt2, Bt2 + iv.mpf(6) * bet2
            det6_t4 = A6t2 * B6t2 - iv.mpf(6) * dt * dt * t * t
            qp6_t2 = iv.mpf(12) * al * be * t * t + At2 * be + Bt2 * al - dt * dt
            eig6_t2 = min_eig_2x2_mp(A6t2, B6t2, iv.sqrt(iv.mpf(6)) * dt * t)
            assert lo(al) >= 1 and lo(be) >= 1 and lo(A6t2) > 0 and lo(B6t2) > 0 and lo(det6_t4) > 0 and lo(qp6_t2) > 0
            k2_eig_min = min(k2_eig_min, float(lo(eig6_t2)) * R_tail * R_tail)

            E1_t2 = mp_tail_k1(m2, V, z_right)
            assert lo(E1_t2) > 0
            min_e1_t2 = min(min_e1_t2, float(lo(E1_t2)))
        k1_tail_min = min_e1_t2 * R_tail * R_tail
    else:
        T_box = box(0, hi(T0))
        x_box = box(0, hi(T0 / iv.mpf(R_tail * R_tail)))
        C_box = iv.sqrt(iv.mpf(1) - T_box)
        u_box = box(lo(iv.mpf(2) - delta), hi(iv.mpf(2) + delta))
        V = mp_core_vars(iv.mpf(0), T_box, x_box, C_box, u_box)
        r2_J = mp_core_k0(iv.mpf(0), x_box, C_box, u_box)
        assert lo(r2_J) > 0
        k0_tail_min = float(lo(r2_J))
        A, al, B, be, d = mp_core_k2(V)
        A6, B6 = A + iv.mpf(6) * al, B + iv.mpf(6) * be
        det6 = A6 * B6 - iv.mpf(6) * d * d
        qp6 = iv.mpf(12) * al * be + A * be + B * al - d * d
        eig6 = min_eig_2x2_mp(A6, B6, iv.sqrt(iv.mpf(6)) * d)
        assert lo(al) >= 1 and lo(be) >= 1 and lo(A6) > 0 and lo(B6) > 0 and lo(det6) > 0 and lo(qp6) > 0
        k2_eig_min = min(k2_eig_min, float(lo(eig6)))
        E1 = mp_core_k1(V, z_right, iv.mpf(0))
        assert lo(E1) > 0
        k1_tail_min = float(lo(E1))

    mu1 = min(k1_orig_min, k1_core_min, k1_tail_min)
    dt_sec = time.time() - t0
    print(f"[mpmath {name}] CERTIFIED in {dt_sec:.1f}s: bracket=[{float(b_lo.a):.16f}, {float(b_hi.b):.16f}] exits=({ex_lo}@{r_ex_lo:.2f}, {ex_hi}@{r_ex_hi:.2f}), steps={nsteps}, T(R_tail)<={float(hi(T_end)):.6e}, K0=({k0_orig_min:.6f},{k0_core_min:.6f},{k0_tail_min:.6f}), K>=2 min_eig(M6)>={k2_eig_min:.6f}, K1=({k1_orig_min:.6f},{k1_core_min:.6f},{k1_tail_min:.6f}) GLOBAL_MU1>={mu1:.6f}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", default="witness_data.json")
    ap.add_argument("--case", choices=["massive", "massless", "both"], default="both")
    args = ap.parse_args()
    wdata = json.load(open(args.witness))
    cases = ("massive", "massless") if args.case == "both" else (args.case,)
    for name in cases:
        check_case_mp(name, wdata[name])
    print("ALL_MPMATH_CERTIFICATES_PASSED")


if __name__ == "__main__":
    main()
