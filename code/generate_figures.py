"""Generate publication-grade Okabe-Ito figures for the B=1 Skyrmion stability paper.

Reads the canonical dyadic shooting brackets and piecewise-cubic K=1 witnesses from
code/witness_data.json and evaluates the exact pointwise certificate functions from
code/certfun.py along illustrative DOP853 numerical solutions. Saves PDF and PNG
(300 DPI) into figures/ and checks for text bounding-box overlaps before writing.
"""
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
FIG_DIR = os.path.join(ROOT_DIR, "figures")
sys.path.insert(0, CODE_DIR)

import certfun as cf  # noqa: E402

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_GREY = "#666666"
OI_DARK = "#222222"


def setup_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Latin Modern Roman", "CMU Serif", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "font.size": 9.5,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.6,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def frac(pair):
    return float(pair[0]) / float(pair[1])


def origin_taylor_state(b, m2, r0=0.25):
    """Evaluate regular origin series (q, s, c) at M = r0^2 for initial data."""
    M0 = r0 * r0
    N = 14
    q = [b]
    s = [b]
    c = [1.0]
    for k in range(1, N):
        ck = -sum(s[j] * q[k - 1 - j] for j in range(k)) / (2.0 * k)
        c.append(ck)

        def conv(a, b_arr, deg):
            return sum(a[j] * b_arr[deg - j] for j in range(deg + 1))

        q.append(0.0)
        s.append(0.0)
        s2 = [conv(s, s, j) for j in range(k + 1)]
        q2 = [conv(q, q, j) for j in range(k + 1)]
        sc = [conv(s, c, j) for j in range(k + 1)]
        br = [q2[j] - (1.0 if j == 0 else 0.0) - s2[j] for j in range(k + 1)]
        num = [
            -2.0 * q[j]
            - 2.0 * sum(sc[i] * br[j - i] for i in range(j + 1))
            - (m2 * s[j - 1] if j >= 1 else 0.0)
            for j in range(k + 1)
        ]
        den = [(1.0 if j == 0 else 0.0) + 2.0 * s2[j] for j in range(k + 1)]
        w = []
        for j in range(k + 1):
            val = num[j] - sum(den[i] * w[j - i] for i in range(1, j + 1))
            w.append(val / den[0])
        rq = w[k]
        rs = sum(c[j] * q[k - j] for j in range(1, k + 1))
        det = 2.0 * k * (2.0 * k + 3.0)
        qk = ((2.0 * k + 1.0) * rq + 2.0 * rs) / det
        sk_v = (rq + (2.0 * k + 2.0) * rs) / det
        q[k] = qk
        s[k] = sk_v
    M_pows = [M0 ** k for k in range(N)]
    qv = sum(q[k] * M_pows[k] for k in range(N))
    sv = sum(s[k] * M_pows[k] for k in range(N))
    cv = sum(c[k] * M_pows[k] for k in range(N))
    return r0 * sv, -cv, -qv, q, s, c


def integrate_profile(b, m2, r_end, n_pts=800):
    """Integrate (F, G) = (F, F') on [1e-4, r_end] from the origin series (DOP853)."""
    r0 = 0.25
    S0, C0, G0, q_c, s_c, c_c = origin_taylor_state(b, m2, r0=r0)
    F0 = math.atan2(S0, C0)
    if F0 < 0.0:
        F0 += math.pi

    def rhs(r, y):
        F_v, G_v = y
        S_v = math.sin(F_v)
        C_v = math.cos(F_v)
        P1 = r * r + 2.0 * S_v * S_v
        x = (S_v * S_v) / (r * r)
        Gp = (m2 * r * r * S_v - 2.0 * r * G_v - 2.0 * S_v * C_v * (G_v * G_v - 1.0 - x)) / P1
        return [G_v, Gp]

    r_orig = np.linspace(1e-4, r0, 120)
    F_orig = []
    G_orig = []
    for rv in r_orig:
        M = rv * rv
        sv = sum(s_c[k] * (M ** k) for k in range(len(s_c)))
        cv = sum(c_c[k] * (M ** k) for k in range(len(c_c)))
        qv = sum(q_c[k] * (M ** k) for k in range(len(q_c)))
        fv = math.atan2(rv * sv, -cv)
        if fv < 0.0:
            fv += math.pi
        F_orig.append(fv)
        G_orig.append(-qv)

    r_core = np.geomspace(r0, r_end, n_pts)
    sol = solve_ivp(rhs, (r0, r_end), [F0, G0], t_eval=r_core, method="DOP853", rtol=1e-13, atol=1e-15)
    r_all = np.concatenate([r_orig[:-1], sol.t])
    F_all = np.concatenate([np.array(F_orig[:-1]), sol.y[0]])
    G_all = np.concatenate([np.array(G_orig[:-1]), sol.y[1]])
    return r_all, F_all, G_all


def eval_witness(wcase, r_arr):
    """Evaluate globally C0, piecewise-C1 Hermite cubic witness z(r) and r*z'(r)."""
    knots = [frac(k) for k in wcase["knots"]]
    z_vals = [frac(v) for v in wcase["z_vals"]]
    d_vals = [frac(v) for v in wcase["d_vals"]]
    z_left = frac(wcase["z_left"])
    z_right = frac(wcase["z_right"])
    n_pieces = len(knots) - 1
    z_out = np.empty_like(r_arr)
    Dz_out = np.empty_like(r_arr)
    for idx, rv in enumerate(r_arr):
        if rv <= knots[0]:
            z_out[idx] = z_left
            Dz_out[idx] = 0.0
        elif rv >= knots[-1]:
            z_out[idx] = z_right
            Dz_out[idx] = 0.0
        else:
            j = int(np.searchsorted(knots, rv, side="right")) - 1
            j = max(0, min(j, n_pieces - 1))
            rL = knots[j]
            h = knots[j + 1] - rL
            u = (rv - rL) / h
            z0, z1 = z_vals[j], z_vals[j + 1]
            d0, d1 = d_vals[j], d_vals[j + 1]
            c0 = z0
            c1 = h * d0
            c2 = 3.0 * (z1 - z0) - h * (2.0 * d0 + d1)
            c3 = 2.0 * (z0 - z1) + h * (d0 + d1)
            z_out[idx] = c0 + u * (c1 + u * (c2 + u * c3))
            dz_du = c1 + u * (2.0 * c2 + 3.0 * u * c3)
            Dz_out[idx] = rv * (dz_du / h)
    return z_out, Dz_out, knots


def check_text_overlaps(fig, name):
    """Fail if any two visible annotation/title texts inside the same axes overlap."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax_i, ax in enumerate(fig.axes):
        boxes = []
        for txt in ax.texts:
            if not txt.get_visible() or not txt.get_text().strip():
                continue
            bb = txt.get_window_extent(renderer=renderer)
            bb_in = bb.expanded(0.96, 0.92)
            for prev_t, prev_bb in boxes:
                if bb_in.overlaps(prev_bb):
                    raise RuntimeError(
                        f"Text overlap in {name} ax {ax_i}: '{txt.get_text()}' vs '{prev_t}'"
                    )
            boxes.append((txt.get_text(), bb_in))


def make_fig1(wdata):
    """Fig 1: Hedgehog profiles with accurate per-mass regime shading & illustrative shots."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2), constrained_layout=True)

    b_ms = int(wdata["massive"]["b_guess_num"]) / (2.0 ** wdata["massive"]["b_guess_shift"])
    b_ml = int(wdata["massless"]["b_guess_num"]) / (2.0 ** wdata["massless"]["b_guess_shift"])
    m2_ms = (263.0 / 500.0) ** 2

    r_ms, F_ms, _ = integrate_profile(b_ms, m2_ms, 22.0, n_pts=700)
    r_ml, F_ml, _ = integrate_profile(b_ml, 0.0, 140.0, n_pts=900)

    # Panel A: Profiles F(r) on log r axis with per-mass certification regimes
    ax1.axvspan(0.05, 0.25, color=OI_SKY, alpha=0.14, lw=0)
    ax1.axvspan(0.25, 16.0, color=OI_ORANGE, alpha=0.09, lw=0)
    ax1.axvspan(16.0, 64.0, color=OI_BLUE, alpha=0.07, lw=0)
    ax1.axvspan(64.0, 140.0, color=OI_GREEN, alpha=0.12, lw=0)

    ax1.plot(r_ms, F_ms, color=OI_BLUE, lw=1.8, label=r"Massive ($m = 0.526$)")
    ax1.plot(r_ml, F_ml, color=OI_VERMILION, lw=1.8, ls="--", label=r"Massless ($m = 0$)")
    ax1.axvline(0.25, color=OI_GREY, lw=0.8, ls=":")
    ax1.axvline(16.0, color=OI_BLUE, lw=0.9, ls=":")
    ax1.axvline(64.0, color=OI_VERMILION, lw=0.9, ls=":")

    ax1.set_xscale("log")
    ax1.set_xlim(0.05, 140.0)
    ax1.set_ylim(-0.08, math.pi + 0.30)
    ax1.set_yticks([0, math.pi / 4, math.pi / 2, 3 * math.pi / 4, math.pi])
    ax1.set_yticklabels([r"$0$", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])
    ax1.set_xlabel(r"Radius $r$")
    ax1.set_ylabel(r"Hedgehog profile $F(r)$")
    ax1.set_title(r"(a) Profiles $F(r)$ and certification regimes")
    ax1.text(0.11, 0.20, "Origin\n$[0,1/4]$", ha="center", va="bottom", fontsize=7.2, color=OI_DARK)
    ax1.text(2.4, 1.35, "Core\n(both)", ha="center", va="center", fontsize=7.4, color=OI_DARK)
    ax1.text(32.0, 1.35, "Massive\ntail;\nmassless\ncore", ha="center", va="center", fontsize=6.6, color=OI_DARK)
    ax1.text(95.0, 0.65, "Both\ntails", ha="center", va="center", fontsize=7.0, color=OI_DARK)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    # Panel B: Illustrative DOP853 shooting trajectories displaced by +/- 0.006 from binary64 b_0
    def shoot_curve(b_val, r_max=9.5):
        r0 = 0.25
        S0, C0, G0, _, _, _ = origin_taylor_state(b_val, m2_ms, r0=r0)
        F0 = math.atan2(S0, C0)
        if F0 < 0.0:
            F0 += math.pi

        def rhs(r, y):
            F_v, G_v = y
            S_v = math.sin(F_v)
            C_v = math.cos(F_v)
            P1 = r * r + 2.0 * S_v * S_v
            x = (S_v * S_v) / (r * r)
            return [G_v, (m2_ms * r * r * S_v - 2.0 * r * G_v - 2.0 * S_v * C_v * (G_v * G_v - 1.0 - x)) / P1]

        t_ev = np.linspace(r0, r_max, 400)
        sol = solve_ivp(rhs, (r0, r_max), [F0, G0], t_eval=t_ev, method="DOP853", rtol=1e-12, atol=1e-14)
        return sol.t, sol.y[0], sol.y[1]

    t_c, F_c, _ = shoot_curve(b_ms, r_max=9.5)
    t_lo, F_lo, _ = shoot_curve(b_ms - 0.006, r_max=9.5)
    t_hi, F_hi, _ = shoot_curve(b_ms + 0.006, r_max=9.5)

    idx_g = np.where(np.diff(F_lo) > 0)[0]
    cut_lo = min(len(t_lo), (idx_g[0] + 65) if len(idx_g) else len(t_lo))
    idx_s = np.where(F_hi < 0)[0]
    cut_hi = min(len(t_hi), (idx_s[0] + 40) if len(idx_s) else len(t_hi))

    ax2.axhline(0.0, color=OI_DARK, lw=0.7, ls="-", alpha=0.5)
    ax2.plot(t_lo[:cut_lo], F_lo[:cut_lo], color=OI_ORANGE, lw=1.6, ls="-.", label=r"$b_0 - 0.006$ (turns up)")
    ax2.plot(t_hi[:cut_hi], F_hi[:cut_hi], color=OI_PURPLE, lw=1.6, ls=":", label=r"$b_0 + 0.006$ (crosses $0$)")
    ax2.plot(t_c, F_c, color=OI_BLUE, lw=1.8, label=r"Reference shot $b_0$ (DOP853)")

    if len(idx_g):
        rg, Fg = t_lo[idx_g[0]], F_lo[idx_g[0]]
        ax2.plot([rg], [Fg], "o", color=OI_ORANGE, ms=5.0, zorder=5)
        ax2.annotate(
            r"First exit: $F'=0$",
            xy=(rg, Fg),
            xytext=(rg + 0.9, Fg + 0.24),
            fontsize=7.6,
            color=OI_DARK,
            arrowprops=dict(arrowstyle="->", color=OI_ORANGE, lw=1.0),
        )
    if len(idx_s):
        rs, Fs = t_hi[idx_s[0]], 0.0
        ax2.plot([rs], [Fs], "s", color=OI_PURPLE, ms=5.0, zorder=5)
        ax2.annotate(
            r"First exit: $F=0$",
            xy=(rs, Fs),
            xytext=(rs + 0.7, -0.22),
            fontsize=7.6,
            color=OI_DARK,
            arrowprops=dict(arrowstyle="->", color=OI_PURPLE, lw=1.0),
        )

    ax2.set_xlim(1.5, 9.5)
    ax2.set_ylim(-0.34, 0.92)
    ax2.set_xlabel(r"Radius $r$")
    ax2.set_ylabel(r"Profile $F(r; b)$")
    ax2.set_title(r"(b) Illustrative DOP853 shots ($m=0.526$)")
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92, edgecolor="#cccccc")

    check_text_overlaps(fig, "fig1")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig1_profiles_and_shooting.{ext}"), bbox_inches="tight")
    plt.close(fig)


def make_fig2(wdata):
    """Fig 2: Core K=0 breathing positivity and K>=2 grand-spin barrier (DOP853 visual)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2), constrained_layout=True)

    b_ms = int(wdata["massive"]["b_guess_num"]) / (2.0 ** wdata["massive"]["b_guess_shift"])
    b_ml = int(wdata["massless"]["b_guess_num"]) / (2.0 ** wdata["massless"]["b_guess_shift"])
    m2_ms = (263.0 / 500.0) ** 2

    r_ms, F_ms, G_ms = integrate_profile(b_ms, m2_ms, 16.0, n_pts=700)
    r_ml, F_ml, G_ml = integrate_profile(b_ml, 0.0, 64.0, n_pts=800)

    def eval_k0_k2(r_arr, F_arr, G_arr, m2):
        k0_vals = []
        eig6_vals = []
        lcrit_vals = []
        for rv, fv, gv in zip(r_arr, F_arr, G_arr):
            if rv < 0.25:
                continue
            S = math.sin(fv)
            C = math.cos(fv)
            T = S * S
            M = rv * rv
            x = T / M
            g = -rv * gv / S
            mM = m2 * M
            if m2 > 0.0:
                k0v = cf.core_k0_J_over_T(M, mM, T, x, C, g)
            else:
                k0v = cf.core_k0(0.0, x, C, g)
            V = cf.core_vars(mM, T, x, C, g)
            A, al, B, be, d = cf.core_k2(V)
            A6 = A + 6.0 * al
            B6 = B + 6.0 * be
            tr = A6 + B6
            disc = math.sqrt((A6 - B6) ** 2 + 24.0 * d * d)
            eig6 = 0.5 * (tr - disc)
            c2 = al * be
            c1 = A * be + B * al - d * d
            c0 = A * B
            dd = c1 * c1 - 4.0 * c2 * c0
            if dd < 0.0:
                lcrit = -1.0
            else:
                lcrit = (-c1 + math.sqrt(dd)) / (2.0 * c2)
            k0_vals.append((rv, k0v))
            eig6_vals.append((rv, eig6))
            lcrit_vals.append((rv, lcrit))
        return (
            np.array([p[0] for p in k0_vals]),
            np.array([p[1] for p in k0_vals]),
            np.array([p[1] for p in eig6_vals]),
            np.array([p[1] for p in lcrit_vals]),
        )

    rk_ms, k0_ms, eig_ms, lc_ms = eval_k0_k2(r_ms, F_ms, G_ms, m2_ms)
    rk_ml, k0_ml, eig_ml, lc_ml = eval_k0_k2(r_ml, F_ml, G_ml, 0.0)

    print(
        f"FIG2 ranges: k0_ms=[{k0_ms.min():.6f}, {k0_ms.max():.3e}], "
        f"k0_ml=[{k0_ml.min():.6f}, {k0_ml.max():.3f}], "
        f"eig_ms=[{eig_ms.min():.4f}, {eig_ms.max():.3f}], "
        f"eig_ml=[{eig_ml.min():.4f}, {eig_ml.max():.3f}], "
        f"lc_ms=[{lc_ms.min():.4f}, {lc_ms.max():.4f}], "
        f"lc_ml=[{lc_ml.min():.4f}, {lc_ml.max():.4f}]"
    )

    # Panel A: K=0 scaled Jacobi quantity on core [1/4, R_tail]
    ax1.plot(rk_ms, k0_ms, color=OI_BLUE, lw=1.8, label=r"Massive: $J/S^2$ ($m=0.526$)")
    ax1.plot(rk_ml, k0_ml, color=OI_VERMILION, lw=1.8, ls="--", label=r"Massless: $r^2 J/S^2$ ($m=0$)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.25, 64.0)
    ax1.set_ylim(0.015, 250.0)
    ax1.set_xlabel(r"Radius $r$ (core $[1/4, R_{\mathrm{tail}}]$)")
    ax1.set_ylabel(r"Scaled Jacobi quantity")
    ax1.set_title(r"(a) Breathing sector ($K=0$) on core")

    im_ms = int(np.argmin(k0_ms))
    im_ml = int(np.argmin(k0_ml))
    ax1.plot([rk_ms[im_ms]], [k0_ms[im_ms]], "o", color=OI_BLUE, ms=4.5, zorder=5)
    ax1.plot([rk_ml[im_ml]], [k0_ml[im_ml]], "s", color=OI_VERMILION, ms=4.5, zorder=5)
    ax1.annotate(
        r"core min $\geq 0.544$",
        xy=(rk_ms[im_ms], k0_ms[im_ms]),
        xytext=(0.30, 6.0),
        fontsize=7.8,
        color=OI_BLUE,
        arrowprops=dict(arrowstyle="->", color=OI_BLUE, lw=1.0),
    )
    ax1.annotate(
        r"core min $\geq 0.02956$",
        xy=(rk_ml[im_ml], k0_ml[im_ml]),
        xytext=(0.82, 0.026),
        fontsize=7.8,
        color=OI_VERMILION,
        arrowprops=dict(arrowstyle="->", color=OI_VERMILION, lw=1.0),
    )
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    # Panel B: K>=2 grand-spin barrier on core [1/4, R_tail]
    ax2.axhline(6.0, color=OI_DARK, lw=1.2, ls=":", label=r"Threshold $L = 6$ ($K = 2$)")
    ax2.axhline(0.0, color=OI_GREY, lw=0.6, ls="-", alpha=0.5)
    ax2.plot(rk_ms, lc_ms, color=OI_BLUE, lw=1.8, label=r"$L_{\mathrm{crit}}(r)$ ($m=0.526$)")
    ax2.plot(rk_ml, lc_ml, color=OI_VERMILION, lw=1.8, ls="--", label=r"$L_{\mathrm{crit}}(r)$ ($m=0$)")
    ax2.plot(rk_ms, eig_ms, color=OI_GREEN, lw=1.4, ls="-.", label=r"$\lambda_{\min}(M_6)$ ($m=0.526$)")
    ax2.plot(rk_ml, eig_ml, color=OI_ORANGE, lw=1.4, ls=(0, (3, 1, 1, 1)), label=r"$\lambda_{\min}(M_6)$ ($m=0$)")

    ax2.set_xscale("log")
    ax2.set_xlim(0.25, 64.0)
    ax2.set_ylim(-1.25, 10.6)
    ax2.set_xlabel(r"Radius $r$ (core $[1/4, R_{\mathrm{tail}}]$)")
    ax2.set_ylabel(r"Spectral / barrier value")
    ax2.set_title(r"(b) Grand-spin tail ($K \geq 2$) on core")
    ax2.text(0.30, 6.26, r"$L = 6$ barrier", fontsize=7.8, color=OI_DARK)
    ax2.legend(loc="upper right", ncol=1, fontsize=7.2, frameon=True, framealpha=0.92, edgecolor="#cccccc")

    check_text_overlaps(fig, "fig2")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig2_k0_k2_margins.{ext}"), bbox_inches="tight")
    plt.close(fig)


def make_fig3(wdata):
    """Fig 3: Dyadic piecewise-cubic K=1 witness z(r) and pointwise residual E_1(r)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2), constrained_layout=True)

    b_ms = int(wdata["massive"]["b_guess_num"]) / (2.0 ** wdata["massive"]["b_guess_shift"])
    b_ml = int(wdata["massless"]["b_guess_num"]) / (2.0 ** wdata["massless"]["b_guess_shift"])
    m2_ms = (263.0 / 500.0) ** 2

    r_ms, F_ms, G_ms = integrate_profile(b_ms, m2_ms, 16.0, n_pts=700)
    r_ml, F_ml, G_ml = integrate_profile(b_ml, 0.0, 64.0, n_pts=800)

    r_plot_ms = np.geomspace(0.08, 22.0, 700)
    r_plot_ml = np.geomspace(0.08, 75.0, 800)
    z_ms, _, knots_ms = eval_witness(wdata["massive"], r_plot_ms)
    z_ml, _, knots_ml = eval_witness(wdata["massless"], r_plot_ml)

    # Panel A: Dyadic cubic witness z(r)
    ax1.plot(r_plot_ms, z_ms, color=OI_BLUE, lw=1.8, label=r"Massive ($m=0.526$, 48 pieces)")
    ax1.plot(r_plot_ml, z_ml, color=OI_VERMILION, lw=1.8, ls="--", label=r"Massless ($m=0$, 64 pieces)")
    ax1.axhline(0.5, color=OI_GREY, lw=0.8, ls=":")
    ax1.axvline(0.25, color=OI_GREY, lw=0.8, ls=":")
    zk_ms, _, _ = eval_witness(wdata["massive"], np.array(knots_ms))
    zk_ml, _, _ = eval_witness(wdata["massless"], np.array(knots_ml))
    ax1.plot(knots_ms[::4], zk_ms[::4], "o", color=OI_BLUE, ms=2.8, alpha=0.8)
    ax1.plot(knots_ml[::5], zk_ml[::5], "s", color=OI_VERMILION, ms=2.6, alpha=0.8)

    ax1.set_xscale("log")
    ax1.set_xlim(0.08, 75.0)
    ax1.set_ylim(-1.9, 7.2)
    ax1.set_xlabel(r"Radius $r$")
    ax1.set_ylabel(r"Riccati witness $z(r)$")
    ax1.set_title(r"(a) Exact dyadic cubic $K=1$ witness")
    ax1.text(38.0, 0.92, r"$z_{\mathrm{right}} = 1/2$", fontsize=8.0, color=OI_DARK, ha="center")
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92, edgecolor="#cccccc")

    # Panel B: Pointwise Riccati residual E_1(r) on core vs uniform ceiling 1/3 on mu_1
    def eval_E1(r_arr, F_arr, G_arr, m2, wcase, r_tail):
        mask = (r_arr > 0.2505) & (r_arr < r_tail - 1e-3)
        r_keep = r_arr[mask]
        F_keep = F_arr[mask]
        G_keep = G_arr[mask]
        z_v, Dz_v, _ = eval_witness(wcase, r_keep)
        e1_vals = []
        for rv, fv, gv, zv, dzv in zip(r_keep, F_keep, G_keep, z_v, Dz_v):
            S = math.sin(fv)
            C = math.cos(fv)
            T = S * S
            M = rv * rv
            x = T / M
            g = -rv * gv / S
            V = cf.core_vars(m2 * M, T, x, C, g)
            e1_vals.append(cf.core_k1(V, zv, dzv))
        return r_keep, np.array(e1_vals)

    re_ms, e1_ms = eval_E1(r_ms, F_ms, G_ms, m2_ms, wdata["massive"], 16.0)
    re_ml, e1_ml = eval_E1(r_ml, F_ml, G_ml, 0.0, wdata["massless"], 64.0)

    print(
        f"FIG3 ranges: e1_ms=[{e1_ms.min():.4f}, {e1_ms.max():.3f}], "
        f"e1_ml=[{e1_ml.min():.6f}, {e1_ml.max():.3f}]"
    )

    ax2.plot(re_ms, e1_ms, color=OI_BLUE, lw=1.8, label=r"Massive $E_1(r)$ (Arb $\mu_1 \geq 3.500$)")
    ax2.plot(re_ml, e1_ml, color=OI_VERMILION, lw=1.8, ls="--", label=r"Massless $E_1(r)$ (Arb $\mu_1 \geq 0.2698$)")
    ax2.axhline(1.0 / 3.0, color=OI_GREEN, lw=1.2, ls=":", label=r"Uniform ceiling $1/3$ (for $\mu_1$, $m=0$)")
    ax2.axhline(0.269813, color=OI_VERMILION, lw=0.8, ls=":", alpha=0.6)

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.25, 64.0)
    ax2.set_ylim(0.18, 220.0)
    ax2.set_xlabel(r"Radius $r$ (core $(1/4, R_{\mathrm{tail}})$)")
    ax2.set_ylabel(r"Pointwise residual $E_1(r)$")
    ax2.set_title(r"(b) Core $E_1(r)$ vs. uniform ceiling $1/3$")
    ax2.text(20.0, 0.44, r"ceiling $1/3$ on $\mu_1$", fontsize=7.4, color=OI_GREEN, ha="center")
    ax2.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.92, edgecolor="#cccccc")

    check_text_overlaps(fig, "fig3")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig3_k1_witness_and_hardy.{ext}"), bbox_inches="tight")
    plt.close(fig)


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    setup_style()
    with open(os.path.join(CODE_DIR, "witness_data.json"), "r", encoding="utf-8") as f:
        wdata = json.load(f)
    make_fig1(wdata)
    make_fig2(wdata)
    make_fig3(wdata)
    print("Generated 3 Okabe-Ito publication figures in figures/ (0 text overlaps).")


if __name__ == "__main__":
    main()
