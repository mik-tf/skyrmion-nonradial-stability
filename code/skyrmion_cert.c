/* skyrmion_cert.c : Standalone zero-libm C99 binary64 directed-rounding interval
   verifier for full nonradial linear stability of the B=1 Skyrmion hedgehog at
   both m = 0.526 (263/500) and m = 0.

   Platform assumption (explicit): GNU/x86-64 SSE2 MXCSR rounding control via
   iv.h (ldmxcsr/stmxcsr).

   Compile with:
     gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror \
         -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin \
         -O2 skyrmion_cert.c -o skyrmion_cert_O2
     gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror \
         -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin \
         -O0 skyrmion_cert.c -o skyrmion_cert_O0
   (No -lm! Zero libm, zero FMA, zero hwsqrt, zero x87; -O0 == -O2 == UBSan.)
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "iv.h"
#include "witness_data.h"

#define NO 20
#define N_TAY 20
#define MAX_DEG (4 * NO + 4)

static int g_sabotage = 0;
enum {
  SAB_NONE = 0,
  SAB_BAD_BRACKET = 1,
  SAB_TAIL_SMALL = 2,
  SAB_K0_SHIFT = 3,
  SAB_K1_DISCONT = 4,
  SAB_K1_BAD_Z = 5,
  SAB_K2_L3 = 6,
  SAB_K0_JET = 7
};

/* Reason-specific failure exit codes (never collide with 0 or crash signals). */
enum {
  ERR_GENERIC = 1,
  ERR_BAD_BRACKET = 10,
  ERR_TAIL_CORRIDOR = 11,
  ERR_K0_FAILED = 12,
  ERR_K1_DISCONT = 13,
  ERR_K1_FAILED = 14,
  ERR_K2_FAILED = 15,
  ERR_NONFINITE = 16
};

static void die_code(int code, const char *msg) {
  setcsr(ROUND_NEAR);
  fprintf(stderr, "CERT_FAIL[%d]: %s\n", code, msg);
  exit(code);
}
static void die(const char *msg) { die_code(ERR_GENERIC, msg); }

static void require_fin_iv(I x, const char *what) {
  if (!is_fin_iv(x)) die_code(ERR_NONFINITE, what);
}
static void require_fin_d(double x, const char *what) {
  if (!is_fin(x)) die_code(ERR_NONFINITE, what);
}

/* ------------------------------------------- Outward decimal formatting --- */
/* Format nonnegative finite double x to 6 decimal places, rigorously rounded
   DOWN (output decimal <= x as a real number). Requires ROUND_UP active on entry
   and restores ROUND_UP on exit. */
static void fmt_down6(double x, char *buf, size_t n) {
  long long q;
  assert_round_up_mxcsr();
  if (!is_fin(x) || x < 0.0) die_code(ERR_NONFINITE, "fmt_down6 invalid value");
  setcsr(ROUND_NEAR);
  q = (long long)(x * 1000000.0);
  if (q < 0) q = 0;
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
  while (q > 0 && hi(iv_rat((double)q, 1000000.0)) > x) q--;
  while (hi(iv_rat((double)(q + 1), 1000000.0)) <= x) q++;
  setcsr(ROUND_NEAR);
  snprintf(buf, n, "%lld.%06lld", q / 1000000LL, q % 1000000LL);
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

/* Format nonnegative finite double x to 6 decimal places, rigorously rounded
   UP (output decimal >= x as a real number). */
static void fmt_up6(double x, char *buf, size_t n) {
  long long q;
  assert_round_up_mxcsr();
  if (!is_fin(x) || x < 0.0) die_code(ERR_NONFINITE, "fmt_up6 invalid value");
  setcsr(ROUND_NEAR);
  q = (long long)(x * 1000000.0);
  if (q < 0) q = 0;
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
  while (lo(iv_rat((double)q, 1000000.0)) < x) q++;
  while (q > 0 && lo(iv_rat((double)(q - 1), 1000000.0)) >= x) q--;
  setcsr(ROUND_NEAR);
  snprintf(buf, n, "%lld.%06lld", q / 1000000LL, q % 1000000LL);
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

/* Format finite double x in [0, 9) to 15 decimal places, rigorously rounded
   DOWN (output decimal <= x as a real number). 9 * 10^15 < 2^53, so both
   (double)q and 10^15 are bit-exact binary64 integers. */
static void fmt_down15(double x, char *buf, size_t n) {
  long long q;
  assert_round_up_mxcsr();
  if (!is_fin(x) || x < 0.0 || x >= 9.0) die_code(ERR_NONFINITE, "fmt_down15 invalid value");
  setcsr(ROUND_NEAR);
  q = (long long)(x * 1000000000000000.0);
  if (q < 0) q = 0;
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
  while (q > 0 && hi(iv_rat((double)q, 1000000000000000.0)) > x) q--;
  while (hi(iv_rat((double)(q + 1), 1000000000000000.0)) <= x) q++;
  setcsr(ROUND_NEAR);
  snprintf(buf, n, "%lld.%015lld", q / 1000000000000000LL, q % 1000000000000000LL);
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

/* Format finite double x in [0, 9) to 15 decimal places, rigorously rounded
   UP (output decimal >= x as a real number). */
static void fmt_up15(double x, char *buf, size_t n) {
  long long q;
  assert_round_up_mxcsr();
  if (!is_fin(x) || x < 0.0 || x >= 9.0) die_code(ERR_NONFINITE, "fmt_up15 invalid value");
  setcsr(ROUND_NEAR);
  q = (long long)(x * 1000000000000000.0);
  if (q < 0) q = 0;
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
  while (lo(iv_rat((double)q, 1000000000000000.0)) < x) q++;
  while (q > 0 && lo(iv_rat((double)(q - 1), 1000000000000000.0)) >= x) q--;
  setcsr(ROUND_NEAR);
  snprintf(buf, n, "%lld.%015lld", q / 1000000000000000LL, q % 1000000000000000LL);
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

static I ipow_nonneg(I x, int n);

/* Format positive finite double x in scientific notation (6 digits after decimal),
   rigorously rounded UP (output decimal >= x as a real number). */
static void fmt_up6e(double x, char *buf, size_t n) {
  int e = 0;
  double y;
  long long q;
  assert_round_up_mxcsr();
  if (!is_fin(x) || x <= 0.0) die_code(ERR_NONFINITE, "fmt_up6e invalid value");
  setcsr(ROUND_NEAR);
  y = x;
  while (y >= 10.0) { y *= 0.1; e++; }
  while (y < 1.0) { y *= 10.0; e--; }
  q = (long long)(y * 1000000.0);
  if (q < 1000000LL) q = 1000000LL;
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
  /* Compare (q / 10^6) * 10^e = q * 10^(e-6) against x using outward interval arithmetic */
  for (;;) {
    I val;
    int p = e - 6;
    if (p >= 0) val = mul(mk((double)q), ipow_nonneg(mk(10.0), p));
    else val = divi(mk((double)q), ipow_nonneg(mk(10.0), -p));
    if (lo(val) >= x) break;
    q++;
    if (q >= 10000000LL) { q = 1000000LL; e++; }
  }
  while (q > 1000000LL) {
    I val;
    int p = e - 6;
    if (p >= 0) val = mul(mk((double)(q - 1)), ipow_nonneg(mk(10.0), p));
    else val = divi(mk((double)(q - 1)), ipow_nonneg(mk(10.0), -p));
    if (lo(val) >= x) q--;
    else break;
  }
  setcsr(ROUND_NEAR);
  snprintf(buf, n, "%lld.%06llde%+03d", q / 1000000LL, q % 1000000LL, e);
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

/* ----------------------------------------------------------- Dual numbers --- */
typedef struct { I v, d; } D;
static inline D d_mk(I v, I d) { D r; r.v = v; r.d = d; return r; }
static inline D d_c(I c) { D r; r.v = c; r.d = mk(0.0); return r; }
static inline D d_add(D a, D b) { return d_mk(add(a.v, b.v), add(a.d, b.d)); }
static inline D d_sub(D a, D b) { return d_mk(sub(a.v, b.v), sub(a.d, b.d)); }
static inline D d_neg(D a) { return d_mk(neg(a.v), neg(a.d)); }
static inline D d_mul(D a, D b) { return d_mk(mul(a.v, b.v), add(mul(a.v, b.d), mul(a.d, b.v))); }
static inline D d_scl(D a, double s) { return d_mk(mul(a.v, mk(s)), mul(a.d, mk(s))); }
static inline D d_div(D a, D b) {
  I q = div_any(a.v, b.v);
  return d_mk(q, div_any(sub(a.d, mul(q, b.d)), b.v));
}

/* -------------------------------------------------------- Polynomial ops --- */
static void poly_zero(I *p, int n) {
  int i; for (i = 0; i < n; i++) p[i] = mk(0.0);
}
static void poly_mul(const I *a, int na, const I *b, int nb, I *out, int nout) {
  int i, j;
  poly_zero(out, nout);
  for (i = 0; i < na; i++) {
    for (j = 0; j < nb && i + j < nout; j++) {
      out[i + j] = add(out[i + j], mul(a[i], b[j]));
    }
  }
}
static I poly_eval_horner(const I *p, int deg, I x) {
  int k;
  I acc = p[deg];
  for (k = deg - 1; k >= 0; k--) acc = add(mul(acc, x), p[k]);
  return acc;
}
static I poly_eval_mv(const I *p, int deg, I x) {
  I direct = poly_eval_horner(p, deg, x);
  double xm = mid_pt(x);
  I dx = sub(x, mk(xm));
  I pm = poly_eval_horner(p, deg, mk(xm));
  I dp[MAX_DEG];
  int k;
  if (deg <= 0) return direct;
  for (k = 1; k <= deg; k++) dp[k - 1] = mul(mk((double)k), p[k]);
  I dpx = poly_eval_horner(dp, deg - 1, x);
  return meet(add(pm, mul(dpx, dx)), direct);
}
static I ipow_nonneg(I x, int n) {
  I r = mk(1.0), b = x;
  while (n > 0) {
    if (n & 1) r = mul(r, b);
    b = mul(b, b);
    n >>= 1;
  }
  return r;
}

/* ----------------------------------------------------- Origin contraction --- */
typedef struct {
  double M0;
  I q[NO], s[NO], c[NO];
  I E[3];
  double contr;
} Origin;

static I conv_series(const I *a, const I *b, int k) {
  I sum = mk(0.0);
  int i;
  for (i = 0; i <= k; i++) sum = add(sum, mul(a[i], b[k - i]));
  return sum;
}
static I conv_series1(const I *a, const I *b, int k) {
  I sum = mk(0.0);
  int i;
  for (i = 1; i <= k; i++) sum = add(sum, mul(a[i], b[k - i]));
  return sum;
}

static void origin_init(Origin *o, I b, I m2, double M0) {
  I ss[NO], qq[NO], sc[NO], K[NO], den[NO], nu[NO];
  int k, it, i, j;
  o->M0 = M0;
  for (k = 0; k < NO; k++) {
    o->q[k] = mk(0.0);
    o->s[k] = mk(0.0);
    o->c[k] = mk(0.0);
  }
  o->q[0] = b; o->s[0] = b; o->c[0] = mk(1.0);
  for (k = 0; k < NO; k++) {
    if (k > 0) {
      o->c[k] = divi(neg(conv_series(o->s, o->q, k - 1)), mk(2.0 * k));
    }
    ss[k] = conv_series(o->s, o->s, k);
    qq[k] = conv_series(o->q, o->q, k);
    sc[k] = conv_series(o->s, o->c, k);
    K[k] = sub(sub(qq[k], ss[k]), mk(k == 0 ? 1.0 : 0.0));
    I P = conv_series(sc, K, k);
    den[k] = add(mul(mk(2.0), ss[k]), mk(k == 0 ? 1.0 : 0.0));
    I num = sub(neg(mul(mk(2.0), o->q[k])), mul(mk(2.0), P));
    if (k > 0) num = sub(num, mul(m2, o->s[k - 1]));
    nu[k] = divi(sub(num, conv_series1(den, nu, k)), den[0]);
    if (k == 0) continue;
    I rq = nu[k];
    I rs = sub(conv_series(o->c, o->q, k), o->s[k]);
    I det = mk((double)(2 * k * (2 * k + 3)));
    o->q[k] = divi(add(mul(mk((double)(2 * k + 1)), rq), mul(mk(2.0), rs)), det);
    o->s[k] = divi(add(rq, mul(mk((double)(2 * k + 2)), rs)), det);
    ss[k] = conv_series(o->s, o->s, k);
    qq[k] = conv_series(o->q, o->q, k);
    sc[k] = conv_series(o->s, o->c, k);
    K[k] = sub(qq[k], ss[k]);
    den[k] = mul(mk(2.0), ss[k]);
    num = sub(sub(neg(mul(mk(2.0), o->q[k])), mul(mk(2.0), conv_series(sc, K, k))), mul(m2, o->s[k - 1]));
    nu[k] = divi(sub(num, conv_series1(den, nu, k)), den[0]);
  }

  I Dq[NO], Ds[NO], Dc[NO];
  for (k = 0; k < NO; k++) {
    Dq[k] = mul(mk(2.0 * k), o->q[k]);
    Ds[k] = mul(mk(2.0 * k), o->s[k]);
    Dc[k] = mul(mk(2.0 * k), o->c[k]);
  }
  I sp2[MAX_DEG], qp2[MAX_DEG], spcp[MAX_DEG], Kpoly[MAX_DEG], prod[MAX_DEG];
  I denp[MAX_DEG], denDq[MAX_DEG], res0[MAX_DEG], res1[MAX_DEG], res2[MAX_DEG];
  poly_mul(o->s, NO, o->s, NO, sp2, MAX_DEG);
  poly_mul(o->q, NO, o->q, NO, qp2, MAX_DEG);
  poly_mul(o->s, NO, o->c, NO, spcp, MAX_DEG);
  poly_zero(Kpoly, MAX_DEG);
  for (k = 0; k < 2 * NO; k++) Kpoly[k] = sub(qp2[k], sp2[k]);
  Kpoly[0] = sub(Kpoly[0], mk(1.0));
  poly_mul(spcp, 2 * NO, Kpoly, 2 * NO, prod, MAX_DEG);
  poly_zero(denp, MAX_DEG);
  for (k = 0; k < 2 * NO; k++) denp[k] = mul(mk(2.0), sp2[k]);
  denp[0] = add(denp[0], mk(1.0));
  poly_mul(denp, 2 * NO, Dq, NO, denDq, MAX_DEG);

  poly_zero(res0, MAX_DEG);
  for (k = 0; k < MAX_DEG; k++) {
    I v = neg(mul(mk(2.0), prod[k]));
    if (k < NO) v = sub(v, mul(mk(2.0), o->q[k]));
    if (k >= 1 && k <= NO) v = sub(v, mul(m2, o->s[k - 1]));
    v = sub(v, denDq[k]);
    res0[k] = v;
  }
  poly_mul(o->c, NO, o->q, NO, res1, MAX_DEG);
  for (k = 0; k < NO; k++) res1[k] = sub(sub(res1[k], o->s[k]), Ds[k]);

  I sqp[MAX_DEG];
  poly_mul(o->s, NO, o->q, NO, sqp, MAX_DEG);
  poly_zero(res2, MAX_DEG);
  for (k = 1; k < 2 * NO; k++) res2[k] = neg(sqp[k - 1]);
  for (k = 0; k < NO; k++) res2[k] = sub(res2[k], Dc[k]);

  for (k = 0; k < NO; k++) {
    if (!(lo(res0[k]) <= 0.0 && hi(res0[k]) >= 0.0)) die("origin res0[k<NO] omits 0");
    if (!(lo(res1[k]) <= 0.0 && hi(res1[k]) >= 0.0)) die("origin res1[k<NO] omits 0");
    if (!(lo(res2[k]) <= 0.0 && hi(res2[k]) >= 0.0)) die("origin res2[k<NO] omits 0");
  }

  I Ibox = iv_lh(0.0, M0);
  I rho[3];
  rho[0] = divi(poly_eval_horner(res0 + NO, MAX_DEG - 1 - NO, Ibox),
                add(mk(1.0), mul(mk(2.0), sqr(poly_eval_horner(o->s, NO - 1, Ibox)))));
  rho[1] = poly_eval_horner(res1 + NO, 2 * NO - 1 - NO, Ibox);
  rho[2] = poly_eval_horner(res2 + NO, 2 * NO - 1 - NO, Ibox);

  I E[3];
  for (i = 0; i < 3; i++) {
    double rmag = mag(rho[i]) / (double)(2 * NO) + 1e-30;
    E[i] = hull0(2.0 * rmag);
  }
  I M0_NO = ipow_nonneg(mk(M0), NO);
  I u01 = iv_lh(0.0, 1.0);
  I qI = poly_eval_horner(o->q, NO - 1, Ibox);
  I sI = poly_eval_horner(o->s, NO - 1, Ibox);
  I cI = poly_eval_horner(o->c, NO - 1, Ibox);

  int ok = 0;
  double contr = 1.0;
  for (it = 0; it < 200; it++) {
    I q_ = add(qI, mul(mul(M0_NO, u01), E[0]));
    I s_ = add(sI, mul(mul(M0_NO, u01), E[1]));
    I c_ = add(cI, mul(mul(M0_NO, u01), E[2]));
    I s2 = sqr(s_), q2 = sqr(q_);
    I d = add(mk(1.0), mul(mk(2.0), s2));
    I K_ = sub(sub(q2, mk(1.0)), s2);
    I num = sub(sub(neg(mul(mk(2.0), q_)), mul(mul(mk(2.0), mul(s_, c_)), K_)), mul(m2, mul(Ibox, s_)));
    I J[3][3];
    J[0][0] = divi(sub(mk(-2.0), mul(mk(4.0), mul(mul(s_, c_), q_))), d);
    J[0][1] = sub(divi(sub(add(neg(mul(mk(2.0), mul(c_, K_))), mul(mk(4.0), mul(s2, c_))), mul(m2, Ibox)), d),
                  divi(mul(num, mul(mk(4.0), s_)), sqr(d)));
    J[0][2] = divi(neg(mul(mk(2.0), mul(s_, K_))), d);
    J[1][0] = c_; J[1][1] = mk(-1.0); J[1][2] = q_;
    J[2][0] = neg(mul(Ibox, s_)); J[2][1] = neg(mul(Ibox, q_)); J[2][2] = mk(0.0);

    I nw[3];
    contr = 0.0;
    for (i = 0; i < 3; i++) {
      I ssum = rho[i];
      double row = 0.0;
      for (j = 0; j < 3; j++) {
        ssum = add(ssum, mul(J[i][j], E[j]));
        row = row + mag(J[i][j]); /* round-up safe */
      }
      double crow = row / (double)(2 * NO);
      if (crow > contr) contr = crow;
      nw[i] = divi(mul(ssum, u01), mk((double)(2 * NO)));
    }
    if (inside(nw[0], E[0]) && inside(nw[1], E[1]) && inside(nw[2], E[2]) && contr < 1.0) {
      ok = 1;
      break;
    }
    for (i = 0; i < 3; i++) E[i] = mul(join(E[i], nw[i]), mk(1.5));
  }
  if (!ok) die("origin contraction failed");
  require_fin_d(contr, "origin contr nonfinite");
  for (i = 0; i < 3; i++) o->E[i] = E[i];
  o->contr = contr;
}

static void origin_at(const Origin *o, I Mbox, I *qv, I *sv, I *cv, I *eta, I *kap) {
  I u01 = iv_lh(0.0, 1.0);
  I rem_fac = mul(ipow_nonneg(Mbox, NO), u01);
  *qv = add(poly_eval_mv(o->q, NO - 1, Mbox), mul(rem_fac, o->E[0]));
  *sv = add(poly_eval_mv(o->s, NO - 1, Mbox), mul(rem_fac, o->E[1]));
  *cv = add(poly_eval_mv(o->c, NO - 1, Mbox), mul(rem_fac, o->E[2]));
  if (eta && kap) {
    I dq[NO - 1], dc[NO - 1];
    int k;
    for (k = 1; k < NO; k++) {
      dq[k - 1] = sub(o->q[k], o->s[k]);
      dc[k - 1] = neg(o->c[k]);
    }
    I r1 = mul(ipow_nonneg(mk(o->M0), NO - 1), u01);
    *eta = divi(add(poly_eval_mv(dq, NO - 2, Mbox), mul(r1, sub(o->E[0], o->E[1]))), *sv);
    *kap = sub(poly_eval_mv(dc, NO - 2, Mbox), mul(r1, o->E[2]));
  }
}

/* -------------------------------------------------- Validated Taylor step --- */
typedef struct {
  double r0, h;
  I p[3][N_TAY];
  I rem[3];
  I box[3];
} Step;

static void rhs_iv(I r, I S, I C, I G, I m2, I out[3]) {
  I r2 = sqr(r), S2 = sqr(S);
  I P1 = add(r2, mul(mk(2.0), S2));
  I x = divi(S2, r2);
  I K = sub(sub(sqr(G), mk(1.0)), x);
  I num = sub(sub(mul(m2, mul(r2, S)), mul(mk(2.0), mul(r, G))), mul(mk(2.0), mul(mul(S, C), K)));
  out[0] = mul(C, G);
  out[1] = neg(mul(S, G));
  out[2] = divi(num, P1);
}

static void rhs_dual(D r, D S, D C, D G, I m2, D out[3]) {
  D r2 = d_mul(r, r), S2 = d_mul(S, S);
  D P1 = d_add(r2, d_scl(S2, 2.0));
  D x = d_div(S2, r2);
  D K = d_sub(d_sub(d_mul(G, G), d_c(mk(1.0))), x);
  D num = d_sub(d_sub(d_mul(d_c(m2), d_mul(r2, S)), d_scl(d_mul(r, G), 2.0)),
                d_scl(d_mul(d_mul(S, C), K), 2.0));
  out[0] = d_mul(C, G);
  out[1] = d_neg(d_mul(S, G));
  out[2] = d_div(num, P1);
}

static D conv_d(const D *a, const D *b, int k) {
  D s = d_c(mk(0.0));
  int i;
  for (i = 0; i <= k; i++) s = d_add(s, d_mul(a[i], b[k - i]));
  return s;
}
static D conv_d1(const D *a, const D *b, int k) {
  D s = d_c(mk(0.0));
  int i;
  for (i = 1; i <= k; i++) s = d_add(s, d_mul(a[i], b[k - i]));
  return s;
}

static void taylor_dual(I r0, const D y[3], I m2, int n, D c[3][N_TAY + 1]) {
  D s2[N_TAY], g2[N_TAY], SC[N_TAY], X[N_TAY], KK[N_TAY], P[N_TAY], num[N_TAY], r2[N_TAY];
  int k, i;
  for (k = 0; k < N_TAY; k++) r2[k] = d_c(mk(0.0));
  r2[0] = d_c(sqr(r0));
  r2[1] = d_c(mul(mk(2.0), r0));
  r2[2] = d_c(mk(1.0));
  c[0][0] = y[0]; c[1][0] = y[1]; c[2][0] = y[2];
  for (k = 0; k < n; k++) {
    s2[k] = conv_d(c[0], c[0], k);
    g2[k] = conv_d(c[2], c[2], k);
    SC[k] = conv_d(c[0], c[1], k);
    D rr = s2[k];
    for (i = 1; i <= 2 && i <= k; i++) rr = d_sub(rr, d_mul(r2[i], X[k - i]));
    X[k] = d_div(rr, r2[0]);
    KK[k] = d_sub(d_sub(g2[k], X[k]), d_c(mk(k == 0 ? 1.0 : 0.0)));
    P[k] = d_add(r2[k], d_scl(s2[k], 2.0));
    D m2r2S = d_c(mk(0.0));
    for (i = 0; i <= 2 && i <= k; i++) m2r2S = d_add(m2r2S, d_mul(r2[i], c[0][k - i]));
    m2r2S = d_mul(d_c(m2), m2r2S);
    D rG = d_mul(d_c(r0), c[2][k]);
    if (k > 0) rG = d_add(rG, c[2][k - 1]);
    D rhs_k = d_sub(d_sub(m2r2S, d_scl(rG, 2.0)), d_scl(conv_d(SC, KK, k), 2.0));
    num[k] = d_div(d_sub(rhs_k, conv_d1(P, num, k)), P[0]);
    I inv_kp1 = divi(mk(1.0), mk((double)(k + 1)));
    c[0][k + 1] = d_mul(conv_d(c[1], c[2], k), d_c(inv_kp1));
    c[1][k + 1] = d_neg(d_mul(conv_d(c[0], c[2], k), d_c(inv_kp1)));
    c[2][k + 1] = d_mul(num[k], d_c(inv_kp1));
  }
}

static void taylor_iv(I r0, const I y[3], I m2, int n, I c[3][N_TAY + 1]) {
  I s2[N_TAY], g2[N_TAY], SC[N_TAY], X[N_TAY], KK[N_TAY], P[N_TAY], num[N_TAY], r2[N_TAY];
  int k, i;
  for (k = 0; k < N_TAY; k++) r2[k] = mk(0.0);
  r2[0] = sqr(r0);
  r2[1] = mul(mk(2.0), r0);
  r2[2] = mk(1.0);
  c[0][0] = y[0]; c[1][0] = y[1]; c[2][0] = y[2];
  for (k = 0; k < n; k++) {
    s2[k] = conv_series(c[0], c[0], k);
    g2[k] = conv_series(c[2], c[2], k);
    SC[k] = conv_series(c[0], c[1], k);
    I rr = s2[k];
    for (i = 1; i <= 2 && i <= k; i++) rr = sub(rr, mul(r2[i], X[k - i]));
    X[k] = divi(rr, r2[0]);
    KK[k] = sub(sub(g2[k], X[k]), mk(k == 0 ? 1.0 : 0.0));
    P[k] = add(r2[k], mul(mk(2.0), s2[k]));
    I m2r2S = mk(0.0);
    for (i = 0; i <= 2 && i <= k; i++) m2r2S = add(m2r2S, mul(r2[i], c[0][k - i]));
    m2r2S = mul(m2, m2r2S);
    I rG = mul(r0, c[2][k]);
    if (k > 0) rG = add(rG, c[2][k - 1]);
    I rhs_k = sub(sub(m2r2S, mul(mk(2.0), rG)), mul(mk(2.0), conv_series(SC, KK, k)));
    num[k] = divi(sub(rhs_k, conv_series1(P, num, k)), P[0]);
    I inv_kp1 = divi(mk(1.0), mk((double)(k + 1)));
    c[0][k + 1] = mul(conv_series(c[1], c[2], k), inv_kp1);
    c[1][k + 1] = neg(mul(conv_series(c[0], c[2], k), inv_kp1));
    c[2][k + 1] = mul(num[k], inv_kp1);
  }
}

static void make_step(double r0, const I y[3], double h, I m2, Step *st) {
  I Y[3], Z[3], f0[3], fY[3], Rbox, Hbox;
  int it, i, good;
  while (1) {
    Hbox = iv_lh(0.0, h);
    Rbox = add(mk(r0), Hbox);
    rhs_iv(mk(r0), y[0], y[1], y[2], m2, f0);
    for (i = 0; i < 3; i++) {
      double rad = mag(f0[i]) * h * 2.0 + 1e-30;
      Y[i] = add(y[i], hull0(rad));
    }
    good = 0;
    for (it = 0; it < 8; it++) {
      I P1 = add(sqr(Rbox), mul(mk(2.0), sqr(Y[0])));
      if (lo(P1) > 0.0) {
        rhs_iv(Rbox, Y[0], Y[1], Y[2], m2, fY);
        for (i = 0; i < 3; i++) Z[i] = add(y[i], mul(Hbox, fY[i]));
        if (inside(Z[0], Y[0]) && inside(Z[1], Y[1]) && inside(Z[2], Y[2])) {
          good = 1;
          break;
        }
        for (i = 0; i < 3; i++) {
          I u = join(Z[i], Y[i]);
          double inflate = 0.2 * (hi(u) - lo(u)) + 1e-30;
          Y[i] = add(u, hull0(inflate));
        }
      }
    }
    if (good) break;
    h *= 0.5;
    if (h < 1e-12) die("step size underflow in Picard");
  }
  I c0[3][N_TAY + 1], cR[3][N_TAY + 1];
  taylor_iv(mk(r0), y, m2, N_TAY - 1, c0);
  taylor_iv(Rbox, Z, m2, N_TAY, cR);
  st->r0 = r0;
  st->h = h;
  for (i = 0; i < 3; i++) {
    int k;
    for (k = 0; k < N_TAY; k++) st->p[i][k] = c0[i][k];
    st->rem[i] = cR[i][N_TAY];
    st->box[i] = Z[i];
  }
}

static void step_end(const Step *st, I out[3]);

/* ------------------------------------------- Lohner QR state propagation --- */
/* Struct wrapper avoids ISO C99 nested-array const-qualifier constraint issues. */
typedef struct { double m[3][3]; } Mat3;

typedef struct {
  double ymid[3];
  Mat3 Q;
  I z[3];
} Lohner;

static void lohner_init(Lohner *L, const I y[3]) {
  int i, j;
  for (i = 0; i < 3; i++) {
    L->ymid[i] = mid_pt(y[i]);
    L->z[i] = sub(y[i], mk(L->ymid[i]));
    for (j = 0; j < 3; j++) L->Q.m[i][j] = (i == j) ? 1.0 : 0.0;
  }
}

static void lohner_hull(const Lohner *L, I out[3]) {
  int i, j;
  for (i = 0; i < 3; i++) {
    I acc = mk(L->ymid[i]);
    for (j = 0; j < 3; j++) acc = add(acc, mul(mk(L->Q.m[i][j]), L->z[j]));
    out[i] = acc;
  }
}

static int mat3_inv_iv(const Mat3 *M, I invM[3][3]) {
  I a[3][3];
  int i, j;
  for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) a[i][j] = mk(M->m[i][j]);
  I c00 = sub(mul(a[1][1], a[2][2]), mul(a[1][2], a[2][1]));
  I c01 = sub(mul(a[1][2], a[2][0]), mul(a[1][0], a[2][2]));
  I c02 = sub(mul(a[1][0], a[2][1]), mul(a[1][1], a[2][0]));
  I det = add(add(mul(a[0][0], c00), mul(a[0][1], c01)), mul(a[0][2], c02));
  if (!(lo(det) > 0.0 || hi(det) < 0.0)) return 0;
  I c10 = sub(mul(a[0][2], a[2][1]), mul(a[0][1], a[2][2]));
  I c11 = sub(mul(a[0][0], a[2][2]), mul(a[0][2], a[2][0]));
  I c12 = sub(mul(a[0][1], a[2][0]), mul(a[0][0], a[2][1]));
  I c20 = sub(mul(a[0][1], a[1][2]), mul(a[0][2], a[1][1]));
  I c21 = sub(mul(a[0][2], a[1][0]), mul(a[0][0], a[1][2]));
  I c22 = sub(mul(a[0][0], a[1][1]), mul(a[0][1], a[1][0]));
  invM[0][0] = div_any(c00, det); invM[0][1] = div_any(c10, det); invM[0][2] = div_any(c20, det);
  invM[1][0] = div_any(c01, det); invM[1][1] = div_any(c11, det); invM[1][2] = div_any(c21, det);
  invM[2][0] = div_any(c02, det); invM[2][1] = div_any(c12, det); invM[2][2] = div_any(c22, det);
  return 1;
}

static void gs_qr3(const Mat3 *A, const I z[3], Mat3 *Q) {
  /* Lohner QR heuristic: order columns by ||A_j|| * diam(z_j) before modified Gram-Schmidt.
     Soundness comes strictly from exact interval inverse mat3_inv_iv(Q). */
  double v[3][3], w[3];
  int i, j, k;
  assert_round_up_mxcsr();
  setcsr(ROUND_NEAR);
  for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) v[i][j] = A->m[i][j];
  for (j = 0; j < 3; j++) {
    double d = hi(z[j]) - lo(z[j]);
    w[j] = d > 1e-300 ? d : 1e-300;
  }
  double norms[3];
  int ord[3] = {0, 1, 2};
  for (j = 0; j < 3; j++) norms[j] = (v[0][j]*v[0][j] + v[1][j]*v[1][j] + v[2][j]*v[2][j]) * (w[j] * w[j]);
  for (i = 0; i < 2; i++) for (j = i + 1; j < 3; j++) {
    if (norms[ord[j]] > norms[ord[i]]) { int tmp = ord[i]; ord[i] = ord[j]; ord[j] = tmp; }
  }
  for (k = 0; k < 3; k++) {
    int col = ord[k];
    double u[3] = { v[0][col], v[1][col], v[2][col] };
    for (j = 0; j < k; j++) {
      double dot = u[0]*Q->m[0][j] + u[1]*Q->m[1][j] + u[2]*Q->m[2][j];
      for (i = 0; i < 3; i++) u[i] -= dot * Q->m[i][j];
    }
    double n2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
    if (n2 < 1e-24) {
      for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) Q->m[i][j] = (i == j) ? 1.0 : 0.0;
      setcsr(ROUND_UP);
      assert_round_up_mxcsr();
      return;
    }
    double nrm = sqrtf64(n2);
    for (i = 0; i < 3; i++) Q->m[i][k] = u[i] / nrm;
  }
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

static void lohner_step(double r0, Lohner *L, double h, I m2, Step *st_hull) {
  I Y0[3], ypt[3];
  int i, j, k;
  lohner_hull(L, Y0);
  make_step(r0, Y0, h, m2, st_hull);
  double hs = st_hull->h;
  for (i = 0; i < 3; i++) ypt[i] = mk(L->ymid[i]);
  Step st_pt;
  make_step(r0, ypt, hs, m2, &st_pt);
  if (st_pt.h != hs) {
    I e[3];
    step_end(st_hull, e);
    lohner_init(L, e);
    return;
  }
  I phi_pt[3];
  step_end(&st_pt, phi_pt);

  I Rbox = iv_lh(r0, r0 + hs);
  I Hbox = iv_lh(0.0, hs);
  I hN = ipow_nonneg(mk(hs), N_TAY);
  I JM[3][3];
  for (j = 0; j < 3; j++) {
    I w0[3], W[3], Wnew[3];
    D y0d[3], f0d[3];
    for (i = 0; i < 3; i++) {
      w0[i] = mk(L->Q.m[i][j]);
      y0d[i] = d_mk(Y0[i], w0[i]);
    }
    rhs_dual(d_c(mk(r0)), y0d[0], y0d[1], y0d[2], m2, f0d);
    for (i = 0; i < 3; i++) {
      W[i] = add(w0[i], hull0(mag(f0d[i].d) * hs * 2.0 + 1e-12));
    }
    int ok = 0, it;
    for (it = 0; it < 16; it++) {
      D yZ[3], fZ[3];
      for (i = 0; i < 3; i++) yZ[i] = d_mk(st_hull->box[i], W[i]);
      rhs_dual(d_c(Rbox), yZ[0], yZ[1], yZ[2], m2, fZ);
      for (i = 0; i < 3; i++) Wnew[i] = add(w0[i], mul(Hbox, fZ[i].d));
      if (inside(Wnew[0], W[0]) && inside(Wnew[1], W[1]) && inside(Wnew[2], W[2])) {
        ok = 1;
        break;
      }
      for (i = 0; i < 3; i++) {
        I u = join(Wnew[i], W[i]);
        W[i] = add(u, hull0(0.3 * (hi(u) - lo(u)) + 1e-12));
      }
    }
    if (!ok) {
      I e[3];
      step_end(st_hull, e);
      lohner_init(L, e);
      return;
    }
    D y_init[3], y_box[3], c0[3][N_TAY + 1], cR[3][N_TAY + 1];
    for (i = 0; i < 3; i++) {
      y_init[i] = d_mk(Y0[i], w0[i]);
      y_box[i] = d_mk(st_hull->box[i], Wnew[i]);
    }
    taylor_dual(mk(r0), y_init, m2, N_TAY - 1, c0);
    taylor_dual(Rbox, y_box, m2, N_TAY, cR);
    I hb = mk(hs);
    for (i = 0; i < 3; i++) {
      I acc = c0[i][N_TAY - 1].d;
      for (k = N_TAY - 2; k >= 0; k--) acc = add(mul(acc, hb), c0[i][k].d);
      JM[i][j] = add(acc, mul(hN, cR[i][N_TAY].d));
    }
  }

  Mat3 JM_mid, Q_new;
  for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) JM_mid.m[i][j] = mid_pt(JM[i][j]);
  gs_qr3(&JM_mid, L->z, &Q_new);
  I Q_inv[3][3];
  if (!mat3_inv_iv(&Q_new, Q_inv)) {
    for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) Q_new.m[i][j] = (i == j) ? 1.0 : 0.0;
    if (!mat3_inv_iv(&Q_new, Q_inv)) die("identity inv failed");
  }

  double ymid_new[3];
  I dphi[3], Rmat[3][3], z_new[3];
  for (i = 0; i < 3; i++) {
    ymid_new[i] = mid_pt(phi_pt[i]);
    dphi[i] = sub(phi_pt[i], mk(ymid_new[i]));
  }
  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      I s = mk(0.0);
      for (k = 0; k < 3; k++) s = add(s, mul(Q_inv[i][k], JM[k][j]));
      Rmat[i][j] = s;
    }
  }
  for (i = 0; i < 3; i++) {
    I s = mk(0.0);
    for (k = 0; k < 3; k++) s = add(s, mul(Q_inv[i][k], dphi[k]));
    for (j = 0; j < 3; j++) s = add(s, mul(Rmat[i][j], L->z[j]));
    z_new[i] = s;
  }
  for (i = 0; i < 3; i++) {
    L->ymid[i] = ymid_new[i];
    L->z[i] = z_new[i];
    for (j = 0; j < 3; j++) L->Q.m[i][j] = Q_new.m[i][j];
  }
}

static void step_at(const Step *st, double sa, double sb, I out[3]) {
  I sbox = iv_lh(sa, sb);
  I rem_fac = mul(ipow_nonneg(mk(sb), N_TAY), iv_lh(0.0, 1.0));
  int i;
  for (i = 0; i < 3; i++) {
    out[i] = add(poly_eval_mv(st->p[i], N_TAY - 1, sbox), mul(rem_fac, st->rem[i]));
  }
}

static void step_end(const Step *st, I out[3]) {
  I hN = ipow_nonneg(mk(st->h), N_TAY);
  I hb = mk(st->h);
  int i;
  for (i = 0; i < 3; i++) {
    out[i] = add(poly_eval_horner(st->p[i], N_TAY - 1, hb), mul(hN, st->rem[i]));
  }
}

static double choose_hstep(double r, int is_massive) {
  double h = 1.0 / 64.0;
  double cap = is_massive ? 0.25 : 1.0;
  while (2.0 * h <= r / 12.0 && h < cap) h *= 2.0;
  return h;
}

/* ------------------------------------------- certfun.py 1-to-1 C99 port --- */
typedef struct { D mM, T, x, C, g; } CoreV;
typedef struct { D t, T, C, g; } TailV;

static CoreV core_vars(I mM, I T, I x, I C, I g) {
  I g2 = sqr(g);
  I v = sub(add(mk(1.0), x), mul(g2, x));
  I Cg = mul(C, g);
  I Dg = sub(mul(g, add(Cg, mk(1.0))),
             divi(add(add(mul(mk(2.0), g), mul(mk(2.0), mul(C, v))), mM),
                  add(mk(1.0), mul(mk(2.0), x))));
  CoreV V;
  V.mM = d_mk(mM, mul(mk(2.0), mM));
  V.T = d_mk(T, neg(mul(mk(2.0), mul(Cg, T))));
  V.x = d_mk(x, neg(mul(mk(2.0), mul(x, add(Cg, mk(1.0))))));
  V.C = d_mk(C, mul(T, g));
  V.g = d_mk(g, Dg);
  return V;
}

static void core_k2(CoreV V, I *A, I *al, I *B, I *be, I *d) {
  D y = d_mul(d_mul(V.C, V.g), V.x);
  D one_px = d_add(d_c(mk(1.0)), V.x);
  D h = d_mul(d_mul(V.C, V.g), one_px);
  D z = d_mul(V.g, V.x);
  I G2 = mul(sqr(V.g.v), V.x.v);
  I T = V.T.v, x = V.x.v, C = V.C.v, mM = V.mM.v;

  *A = add(add(add(add(add(sub(add(mul(mM, C), mul(mk(2.0), G2)),
                               mul(mk(4.0), mul(G2, T))),
                           mk(2.0)),
                       mul(mk(6.0), x)),
                   neg(mul(mk(4.0), T))),
               neg(mul(mk(8.0), mul(T, x)))),
           mul(mk(4.0), add(y.v, y.d)));
  *B = sub(sub(mul(mul(sqr(C), sqr(V.g.v)), add(mk(1.0), x)),
               mul(mk(2.0), add(mk(1.0), G2))),
           add(h.v, h.d));
  *d = sub(neg(mul(C, add(add(G2, mul(mk(4.0), x)), mk(2.0)))),
           mul(mk(1.5), add(z.v, z.d)));
  *al = add(mk(1.0), divi(mul(x, sub(mul(mk(4.0), add(mk(1.0), x)), G2)),
                          mul(mk(4.0), add(mk(1.0), x))));
  *be = add(add(mk(1.0), x), divi(mul(G2, add(mk(4.0), mul(mk(7.0), x))),
                                  mul(mk(4.0), add(mk(1.0), mul(mk(2.0), x)))));
}

static I core_k1(CoreV V, I z, I Dz) {
  D one = d_c(mk(1.0));
  D one_px = d_add(one, V.x);
  D one_p2x = d_add(one, d_scl(V.x, 2.0));
  D g2 = d_mul(V.g, V.g);
  D v = d_sub(one_px, d_mul(g2, V.x));
  D Pi = d_add(d_mul(one_p2x, g2), d_scl(one_px, 2.0));
  D Y = d_div(d_scl(d_mul(one_px, v), 4.0), Pi);
  D pi1 = d_div(d_scl(d_mul(d_mul(one_px, one_p2x), g2), 2.0), Pi);
  D om = d_sub(d_mk(z, Dz), d_mul(V.C, V.g));
  D Z = d_mul(pi1, om);
  I f = sub(mk(1.0), mul(mk(2.0), mul(V.C.v, V.g.v)));
  I term1 = sub(mul(mk(4.0), V.x.v), divi(mul(mk(4.0), sqr(v.v)), Pi.v));
  I term2 = mul(f, add(Y.v, Z.v));
  I term3 = add(Y.d, Z.d);
  I term4 = neg(mul(pi1.v, sqr(om.v)));
  return add(add(add(term1, term2), term3), term4);
}

/* H = (J - m^2 M / 2) / x where M = r^2, T = S^2, x = T / M */
static I core_k0(I mM, I x, I C, I g) {
  I g2 = sqr(g);
  I v = sub(add(mk(1.0), x), mul(g2, x));
  return add(divi(add(add(mul(mk(2.0), g), mul(mk(2.0), mul(C, v))), mM),
                  add(mk(1.0), mul(mk(2.0), x))),
             mul(C, sub(g2, mk(1.0))));
}

/* Exact assembled J/T = J/S^2 = core_k0(mM, x, C, g) / M + mM / (2 T). */
static I core_k0_J_over_T(I M, I mM, I T, I x, I C, I g) {
  return add(divi(core_k0(mM, x, C, g), M), divi(mM, mul(mk(2.0), T)));
}

/* Exact massive tail lower bound J/S^2 - m^2 r^2/(2 S^2). */
static I tail_k0_lb(I m2, I t, I T, I C, I g) {
  I t2 = sqr(t), x = mul(T, t2), g2 = sqr(g);
  I v_val = sub(add(mk(1.0), x), mul(g2, T));
  return add(divi(add(add(m2, mul(mk(2.0), mul(t, g))), mul(mk(2.0), mul(mul(C, v_val), t2))),
                  add(mk(1.0), mul(mk(2.0), x))),
             mul(C, sub(g2, t2)));
}

static I origin_k0(I m2, I M, I x, I C, I eta, I kap) {
  I e2 = mul(eta, add(mk(2.0), mul(M, eta)));
  I num = add(add(add(mul(mk(2.0), eta), mul(mk(2.0), kap)),
                  mul(mul(mk(2.0), mul(x, e2)), sub(mk(1.0), mul(M, kap)))),
              m2);
  I inner = add(divi(num, add(mk(1.0), mul(mk(2.0), x))), mul(C, e2));
  return add(mul(x, inner), mul(mk(0.5), m2));
}

static TailV tail_vars(I m2, I t, I T, I C, I g) {
  I t2 = sqr(t), x = mul(T, t2), g2 = sqr(g);
  I v = sub(add(mk(1.0), x), mul(g2, T));
  I dg = sub(mul(C, g2),
             divi(add(add(mul(mk(2.0), mul(t, g)), mul(mk(2.0), mul(mul(C, v), t2))), m2),
                  add(mk(1.0), mul(mk(2.0), x))));
  TailV V;
  V.t = d_mk(t, neg(t2));
  V.T = d_mk(T, neg(mul(mk(2.0), mul(mul(C, g), T))));
  V.C = d_mk(C, mul(T, g));
  V.g = d_mk(g, dg);
  return V;
}

static void tail_k2(I m2, TailV V, I *At2, I *alt2, I *Bt2, I *bet2, I *dt, I *al_out, I *be_out) {
  D x = d_mul(V.T, d_mul(V.t, V.t));
  D one_px = d_add(d_c(mk(1.0)), x);
  D y = d_mul(d_mul(V.C, V.g), V.T);
  D h = d_mul(d_mul(V.C, V.g), one_px);
  D z = d_mul(V.g, V.T);
  I t2 = sqr(V.t.v), T = V.T.v, C = V.C.v, xv = x.v;
  I G2 = mul(sqr(V.g.v), T);

  I A_inner = add(add(add(add(sub(add(mul(mk(2.0), G2), neg(mul(mk(4.0), mul(G2, T)))),
                                  mk(-2.0)),
                              mul(mk(6.0), xv)),
                          neg(mul(mk(4.0), T))),
                      neg(mul(mk(8.0), mul(T, xv)))),
                  mul(mk(4.0), y.d));
  *At2 = add(mul(m2, C), mul(t2, A_inner));
  *Bt2 = sub(sub(mul(mul(sqr(C), sqr(V.g.v)), add(mk(1.0), xv)),
                 mul(mul(mk(2.0), t2), add(mk(1.0), G2))),
             add(mul(mk(2.0), mul(V.t.v, h.v)), h.d));
  I d_unscaled = sub(neg(mul(C, add(add(G2, mul(mk(4.0), xv)), mk(2.0)))), mul(mk(1.5), z.d));
  *dt = mul(d_unscaled, V.t.v);
  I al = add(mk(1.0), divi(mul(xv, sub(mul(mk(4.0), add(mk(1.0), xv)), G2)),
                           mul(mk(4.0), add(mk(1.0), xv))));
  I be = add(add(mk(1.0), xv), divi(mul(G2, add(mk(4.0), mul(mk(7.0), xv))),
                                    mul(mk(4.0), add(mk(1.0), mul(mk(2.0), xv)))));
  *al_out = al; *be_out = be;
  *alt2 = mul(al, t2);
  *bet2 = mul(be, t2);
}

static I tail_k1(I m2, TailV V, I z) {
  (void)m2;
  D x = d_mul(V.T, d_mul(V.t, V.t));
  D one = d_c(mk(1.0));
  D one_px = d_add(one, x);
  D one_p2x = d_add(one, d_scl(x, 2.0));
  D g2 = d_mul(V.g, V.g);
  D t2 = d_mul(V.t, V.t);
  D v = d_sub(one_px, d_mul(g2, V.T));
  D Pi = d_add(d_mul(one_p2x, g2), d_scl(d_mul(one_px, t2), 2.0));
  D Y = d_div(d_scl(d_mul(d_mul(one_px, v), t2), 4.0), Pi);
  D pi1 = d_div(d_scl(d_mul(d_mul(one_px, one_p2x), g2), 2.0), Pi);
  D om = d_sub(d_mul(d_c(z), V.t), d_mul(V.C, V.g));
  D Z = d_mul(pi1, om);
  I tv = V.t.v, tv2 = sqr(tv), tv4 = sqr(tv2);
  I f = sub(tv, mul(mk(2.0), mul(V.C.v, V.g.v)));
  I res = sub(mul(mk(4.0), mul(x.v, tv2)), divi(mul(mk(4.0), mul(sqr(v.v), tv4)), Pi.v));
  res = add(res, mul(tv, mul(f, Y.v)));
  res = add(res, mul(tv, Y.d));
  res = add(res, mul(f, Z.v));
  res = add(res, Z.d);
  res = add(res, mul(tv, Z.v));
  res = sub(res, mul(pi1.v, sqr(om.v)));
  return res;
}

static I min_eig_2x2(I p, I q, I o) {
  I half = mk(0.5);
  I diff = mul(sub(p, q), half);
  I rad_arg = add(sqr(diff), sqr(o));
  require_fin_iv(rad_arg, "min_eig_2x2 rad_arg nonfinite");
  I rad = iv_sqrt(rad_arg);
  I res = sub(mul(add(p, q), half), rad);
  require_fin_iv(res, "min_eig_2x2 result nonfinite");
  return res;
}

static I lcrit_upper(I A, I al, I B, I be, I d) {
  I a2 = mul(al, be);
  I a1 = sub(add(mul(A, be), mul(B, al)), sqr(d));
  I a0 = mul(A, B);
  I disc = sub(sqr(a1), mul(mk(4.0), mul(a2, a0)));
  require_fin_iv(disc, "lcrit_upper disc nonfinite");
  if (hi(disc) < 0.0) return mk(-1.0);
  double dl = lo(disc) > 0.0 ? lo(disc) : 0.0;
  I d_nn = iv_lh(dl, hi(disc));
  I res = divi(add(neg(a1), iv_sqrt(d_nn)), mul(mk(2.0), a2));
  require_fin_iv(res, "lcrit_upper result nonfinite");
  return res;
}

/* ------------------------------------------- Tail corridor verification --- */
static void verify_tail_corridor_massive(I m, I m2, double R_tail, I T0, I delta_g) {
  I Tbox = iv_lh(0.0, hi(T0));
  I Cbox = iv_sqrt(sub(mk(1.0), Tbox));
  int nsub = 32, i;
  double tmax = 1.0 / R_tail;
  I sig_d = (g_sabotage == SAB_TAIL_SMALL) ? mul(delta_g, iv_rat(1.0, 1e10)) : delta_g;

  for (i = 0; i < nsub; i++) {
    I ta = iv_rat((double)i * tmax, (double)nsub);
    I tb = iv_rat((double)(i + 1) * tmax, (double)nsub);
    I t = iv_lh(lo(ta), hi(tb));
    I g0a = add(add(m, ta), divi(sqr(ta), add(m, ta)));
    I g0b = add(add(m, tb), divi(sqr(tb), add(m, tb)));
    I g0 = iv_lh(lo(g0a), hi(g0b));
    I g0_dr = neg(divi(mul(sqr(t), add(add(m2, mul(mk(4.0), mul(m, t))), mul(mk(2.0), sqr(t)))),
                       sqr(add(m, t))));
    I x = mul(Tbox, sqr(t));
    I one_m_C = divi(Tbox, add(mk(1.0), Cbox));
    I den = add(mk(1.0), mul(mk(2.0), x));

    I gp = add(g0, sig_d);
    I gp2 = sqr(gp);
    I top_exit = add(add(sub(mul(sig_d, add(mul(mk(2.0), sub(g0, t)), sig_d)), mul(one_m_C, gp2)),
                         divi(mul(mk(2.0), mul(x, add(m2, mul(mk(2.0), mul(t, gp))))), den)),
                     mul(divi(mul(mk(2.0), sqr(t)), den),
                         add(add(one_m_C, mul(sub(mk(2.0), Cbox), x)), mul(Cbox, mul(gp2, Tbox)))));
    I top_dg = sub(mul(mul(mk(2.0), Cbox), mul(add(mk(1.0), divi(mul(mk(2.0), x), den)), gp)),
                   divi(mul(mk(2.0), t), den));

    I msig = neg(sig_d);
    I gm = sub(g0, sig_d);
    I gm2 = sqr(gm);
    I bot_exit = add(add(sub(mul(msig, add(mul(mk(2.0), sub(g0, t)), msig)), mul(one_m_C, gm2)),
                         divi(mul(mk(2.0), mul(x, add(m2, mul(mk(2.0), mul(t, gm))))), den)),
                     mul(divi(mul(mk(2.0), sqr(t)), den),
                         add(add(one_m_C, mul(sub(mk(2.0), Cbox), x)), mul(Cbox, mul(gm2, Tbox)))));
    I bot_gp = add(g0_dr, bot_exit);
    I zero_gp = neg(divi(add(mul(mk(2.0), mul(Cbox, mul(add(mk(1.0), x), sqr(t)))), m2), den));
    I g_minus_t = sub(gm, t);

    if (!(lo(top_exit) > 0.0)) die_code(ERR_TAIL_CORRIDOR, "massive tail top_exit <= 0");
    if (!(lo(top_dg) > 0.0)) die_code(ERR_TAIL_CORRIDOR, "massive tail top_dg <= 0");
    if (!(hi(bot_exit) < 0.0)) die_code(ERR_TAIL_CORRIDOR, "massive tail bot_exit >= 0");
    if (!(hi(bot_gp) < 0.0)) die_code(ERR_TAIL_CORRIDOR, "massive tail bot_gp >= 0");
    if (!(hi(zero_gp) < 0.0)) die_code(ERR_TAIL_CORRIDOR, "massive tail zero_gp >= 0");
    if (!(lo(g_minus_t) > 0.0)) die_code(ERR_TAIL_CORRIDOR, "massive tail gm <= t");
  }
}

static void verify_tail_corridor_massless(double R_tail, I T0, I delta_u) {
  I Tbox = iv_lh(0.0, hi(T0));
  I xbox = iv_lh(0.0, hi(divi(T0, mk(R_tail * R_tail))));
  I Cbox = iv_sqrt(sub(mk(1.0), Tbox));
  I du = (g_sabotage == SAB_TAIL_SMALL) ? mul(delta_u, iv_rat(1.0, 1e10)) : delta_u;
  I up = add(mk(2.0), du);
  I um = sub(mk(2.0), du);
  I den = add(mk(1.0), mul(mk(2.0), xbox));

  I vp = sub(add(mk(1.0), xbox), mul(sqr(up), xbox));
  I top_exit = sub(mul(up, add(mul(Cbox, up), mk(1.0))),
                   divi(add(mul(mk(2.0), up), mul(mk(2.0), mul(Cbox, vp))), den));
  I top_du = add(mul(mul(mk(2.0), Cbox), mul(add(mk(1.0), divi(mul(mk(2.0), xbox), den)), up)),
                 sub(mk(1.0), divi(mk(2.0), den)));

  I vm = sub(add(mk(1.0), xbox), mul(sqr(um), xbox));
  I bot_exit = sub(mul(um, add(mul(Cbox, um), mk(1.0))),
                   divi(add(mul(mk(2.0), um), mul(mk(2.0), mul(Cbox, vm))), den));
  I zero_du = neg(divi(mul(mk(2.0), mul(Cbox, add(mk(1.0), xbox))), den));

  if (!(lo(um) > 1.0)) die_code(ERR_TAIL_CORRIDOR, "massless tail um <= 1");
  if (!(lo(top_exit) > 0.0)) die_code(ERR_TAIL_CORRIDOR, "massless tail top_exit <= 0");
  if (!(lo(top_du) > 0.0)) die_code(ERR_TAIL_CORRIDOR, "massless tail top_du <= 0");
  if (!(hi(bot_exit) < 0.0)) die_code(ERR_TAIL_CORRIDOR, "massless tail bot_exit >= 0");
  if (!(hi(zero_du) < 0.0)) die_code(ERR_TAIL_CORRIDOR, "massless tail zero_du >= 0");
}

/* ----------------------------------------------------- Shooting exit check --- */
/* Strict 3-state first-exit shooter:
   Returns +1 (S_direct), +2 (S_tail), -1 (G_direct), -2 (G_tail), 0 (undecided).
   Never continues blindly after an unresolved substep; tail corridor checks are
   only permitted while BOTH S>0 and G<0 have been certified on all of (0, r]. */
enum {
  EXIT_UNDECIDED = 0,
  EXIT_S_DIRECT = 1,
  EXIT_S_TAIL = 2,
  EXIT_G_DIRECT = -1,
  EXIT_G_TAIL = -2
};

static const char *exit_name(int code) {
  switch (code) {
    case EXIT_S_DIRECT: return "S_direct";
    case EXIT_S_TAIL:   return "S_tail";
    case EXIT_G_DIRECT: return "G_direct";
    case EXIT_G_TAIL:   return "G_tail";
    default:            return "UNDECIDED";
  }
}

static int shoot_exit(I b, I m, I m2, double R_tail, I T0, I delta, int is_massive, double R_max, double *r_out) {
  Origin o;
  origin_init(&o, b, m2, 0.0625);
  int i;
  for (i = 0; i < 32; i++) {
    I q, s, c;
    I Ibox = iv_lh(0.0625 * i / 32.0, 0.0625 * (i + 1) / 32.0);
    origin_at(&o, Ibox, &q, &s, &c, NULL, NULL);
    if (!(lo(q) > 0.0 && lo(s) > 0.0)) die_code(ERR_BAD_BRACKET, "origin sign fail in shoot");
  }
  I q0, s0, c0;
  origin_at(&o, mk(0.0625), &q0, &s0, &c0, NULL, NULL);
  I y[3];
  y[0] = mul(mk(0.25), s0);
  y[1] = neg(c0);
  y[2] = neg(q0);
  Lohner L;
  lohner_init(&L, y);
  double r = 0.25;
  int state = 0; /* 0 = BOTH_OK; +1 = SEEK_S (G<0 verified); -1 = SEEK_G (S>0 verified) */
  while (r < R_max) {
    double h = choose_hstep(r, is_massive);
    Step st;
    lohner_step(r, &L, h, m2, &st);
    I e[3];
    lohner_hull(&L, e);
    int k = 8;
    for (i = 0; i < k; i++) {
      I v[3], ej[3];
      step_at(&st, st.h * i / k, st.h * (i + 1) / k, v);
      step_at(&st, st.h * (i + 1) / k, st.h * (i + 1) / k, ej);
      int sS = (lo(v[0]) > 0.0);
      int sG = (hi(v[2]) < 0.0);
      if (state == 0) {
        if (sS && sG) continue;
        if (sG) {
          state = +1;
          if (hi(ej[0]) < 0.0) { *r_out = r + st.h * (i + 1) / k; return EXIT_S_DIRECT; }
        } else if (sS) {
          state = -1;
          if (lo(ej[2]) > 0.0) { *r_out = r + st.h * (i + 1) / k; return EXIT_G_DIRECT; }
        } else {
          *r_out = r;
          return EXIT_UNDECIDED;
        }
      } else if (state == +1) {
        if (!sG) { *r_out = r; return EXIT_UNDECIDED; }
        if (hi(ej[0]) < 0.0) { *r_out = r + st.h * (i + 1) / k; return EXIT_S_DIRECT; }
      } else {
        if (!sS) { *r_out = r; return EXIT_UNDECIDED; }
        if (lo(ej[2]) > 0.0) { *r_out = r + st.h * (i + 1) / k; return EXIT_G_DIRECT; }
      }
    }
    y[0] = e[0]; y[1] = e[1]; y[2] = e[2];
    r += st.h;
    if (state == 0 && r >= R_tail && lo(y[0]) > 0.0 && lo(y[1]) > 0.0 && hi(y[2]) < 0.0) {
      I T = sqr(y[0]);
      if (hi(T) < lo(T0)) {
        if (is_massive) {
          I t = divi(mk(1.0), mk(r));
          I g0 = add(add(m, t), divi(sqr(t), add(m, t)));
          I g = divi(neg(y[2]), y[0]);
          if (hi(g) < lo(sub(g0, delta))) { *r_out = r; return EXIT_G_TAIL; }
          if (lo(g) > hi(add(g0, delta))) { *r_out = r; return EXIT_S_TAIL; }
        } else {
          I u = divi(mul(mk(r), neg(y[2])), y[0]);
          if (hi(u) < lo(sub(mk(2.0), delta))) { *r_out = r; return EXIT_G_TAIL; }
          if (lo(u) > hi(add(mk(2.0), delta))) { *r_out = r; return EXIT_S_TAIL; }
        }
      }
    }
  }
  *r_out = r;
  return EXIT_UNDECIDED;
}

/* ------------------------------------------- Witness cubic evaluation --- */
typedef struct {
  double ra, rb, h;
  I a0, a1, a2, a3;
} Piece;

static void build_pieces(int nknots, const double *knots, const double *zvals, const double *dvals,
                         double z_left, double z_right, double R_tail, Piece *pcs) {
  int j;
  if (!(knots[0] == 0.25 && knots[nknots - 1] == R_tail)) die_code(ERR_K1_DISCONT, "witness knot endpoints mismatch");
  if (!(zvals[0] == z_left && zvals[nknots - 1] == z_right)) die_code(ERR_K1_DISCONT, "witness z endpoints mismatch");
  for (j = 0; j < nknots - 1; j++) {
    double ra = knots[j], rb = knots[j + 1];
    if (!(rb > ra)) die_code(ERR_K1_DISCONT, "witness knots not strictly increasing");
    double h = rb - ra;
    I zj = mk(zvals[j]), zj1 = mk(zvals[j + 1]);
    I dj = mk(dvals[j]), dj1 = mk(dvals[j + 1]);
    I H = mk(h);
    pcs[j].ra = ra; pcs[j].rb = rb; pcs[j].h = h;
    pcs[j].a0 = zj;
    pcs[j].a1 = mul(H, dj);
    pcs[j].a2 = sub(mul(mk(3.0), sub(zj1, zj)), mul(H, add(mul(mk(2.0), dj), dj1)));
    pcs[j].a3 = add(mul(mk(2.0), sub(zj, zj1)), mul(H, add(dj, dj1)));
    if (g_sabotage == SAB_K1_DISCONT && j == 0) {
      pcs[j].a3 = add(pcs[j].a3, mk(0.1));
    }
    /* Production C^0 endpoint continuity check: p(1) must equal z_{j+1} with zero gap */
    I end_val = add(add(add(pcs[j].a0, pcs[j].a1), pcs[j].a2), pcs[j].a3);
    if (!(lo(end_val) == zvals[j + 1] && hi(end_val) == zvals[j + 1])) {
      die_code(ERR_K1_DISCONT, "witness cubic continuity check failed");
    }
  }
}

static void eval_piece_z(const Piece *pc, I rbox, I *z_out, I *Dz_out) {
  I u = divi(sub(rbox, mk(pc->ra)), mk(pc->h));
  I p[4] = { pc->a0, pc->a1, pc->a2, pc->a3 };
  I dp[3] = { pc->a1, mul(mk(2.0), pc->a2), mul(mk(3.0), pc->a3) };
  *z_out = poly_eval_mv(p, 3, u);
  *Dz_out = divi(mul(rbox, poly_eval_mv(dp, 2, u)), mk(pc->h));
}

/* ------------------------------------------- Adaptive core subbox check --- */
typedef struct {
  int is_massive;
  I m2, L_iv, sqrtL;
  double L_test, k1_target, k2_eig_target;
  double k0_min_core, k2_max_ratio, k2_min_eig6, k2_max_lcrit_oc, k1_min_core;
  int nsubboxes;
} CoreStats;

static void check_core_sub(const Step *st, const Piece *pc, double r_start, double sa, double sb, int depth, CoreStats *cs) {
  I rbox = add(mk(r_start), iv_lh(sa, sb));
  I v[3];
  step_at(st, sa, sb, v);
  I S = v[0], C = v[1], G = v[2];
  if (!(lo(S) > 0.0 && hi(G) < 0.0)) die("core sign fail");
  I r2 = sqr(rbox), T = sqr(S), x = divi(T, r2);
  I g = divi(mul(rbox, neg(G)), S);
  I mM = mul(cs->m2, r2);
  CoreV V = core_vars(mM, T, x, C, g);

  /* Exact assembled J/T = core_k0(mM, x, C, g) / r^2 + m^2 r^2 / (2 S^2) */
  I J_S2 = core_k0_J_over_T(r2, mM, T, x, C, g);
  if (g_sabotage == SAB_K0_SHIFT) J_S2 = sub(J_S2, mk(50.0));
  I k0_rep = cs->is_massive ? J_S2 : mul(r2, J_S2);

  I ratio = divi(sqr(G), mul(mk(4.0), add(mk(1.0), x)));
  I A, al, B, be, d;
  core_k2(V, &A, &al, &B, &be, &d);
  I A6 = add(A, mul(cs->L_iv, al));
  I B6 = add(B, mul(cs->L_iv, be));
  I det6 = sub(mul(A6, B6), mul(cs->L_iv, sqr(d)));
  I qp6 = sub(add(add(mul(mk(2.0 * cs->L_test), mul(al, be)), mul(A, be)), mul(B, al)), sqr(d));
  I eig6 = min_eig_2x2(A6, B6, mul(cs->sqrtL, d));
  I lc = lcrit_upper(A, al, B, be, d);

  I zb, Dzb;
  if (g_sabotage == SAB_K1_BAD_Z) { zb = mk(0.0); Dzb = mk(0.0); }
  else eval_piece_z(pc, rbox, &zb, &Dzb);
  I E1 = core_k1(V, zb, Dzb);

  int need_split = (
    lo(J_S2) <= 0.0 || hi(ratio) >= 1.0 || lo(al) <= 1.0 || lo(be) <= 1.0 ||
    lo(A6) <= 0.0 || lo(B6) <= 0.0 || lo(det6) <= 0.0 || lo(qp6) <= 0.0 ||
    lo(E1) < cs->k1_target || lo(eig6) < cs->k2_eig_target || hi(lc) > 4.5
  );
  if (need_split && depth < 8) {
    double sm = 0.5 * (sa + sb);
    check_core_sub(st, pc, r_start, sa, sm, depth + 1, cs);
    check_core_sub(st, pc, r_start, sm, sb, depth + 1, cs);
    return;
  }

  require_fin_iv(J_S2, "core J_S2 nonfinite");
  require_fin_iv(k0_rep, "core k0_rep nonfinite");
  require_fin_iv(ratio, "core ratio nonfinite");
  require_fin_iv(eig6, "core eig6 nonfinite");
  require_fin_iv(lc, "core lcrit nonfinite");
  require_fin_iv(E1, "core E1 nonfinite");

  if (!(lo(J_S2) > 0.0)) die_code(ERR_K0_FAILED, "core K=0 failed");
  if (!(hi(ratio) < 1.0)) die_code(ERR_K2_FAILED, "core G^2 < 4(1+x) failed");
  if (!(lo(al) > 1.0 && lo(be) > 1.0 && lo(A6) > 0.0 && lo(B6) > 0.0 && lo(det6) > 0.0 && lo(qp6) > 0.0)) {
    die_code(ERR_K2_FAILED, "core K>=2 failed");
  }
  if (!(lo(E1) > 0.0)) die_code(ERR_K1_FAILED, "core K=1 failed");

  if (lo(k0_rep) < cs->k0_min_core) cs->k0_min_core = lo(k0_rep);
  if (hi(ratio) > cs->k2_max_ratio) cs->k2_max_ratio = hi(ratio);
  if (lo(eig6) < cs->k2_min_eig6) cs->k2_min_eig6 = lo(eig6);
  if (hi(lc) > cs->k2_max_lcrit_oc) cs->k2_max_lcrit_oc = hi(lc);
  if (lo(E1) < cs->k1_min_core) cs->k1_min_core = lo(E1);
  cs->nsubboxes++;
}

/* ------------------------------------------- Full case certification --- */
static void certify_case(int is_massive) {
  const char *name = is_massive ? "massive" : "massless";
  I m = is_massive ? iv_rat(263.0, 500.0) : mk(0.0);
  I m2 = is_massive ? iv_rat(69169.0, 250000.0) : mk(0.0);
  double R_tail = is_massive ? MS_RTAIL : ML_RTAIL;
  I T0 = is_massive ? iv_rat(1.0, 1e8) : iv_rat(1.0, 1e5);
  I delta = iv_rat(1.0, 1000.0);
  double b_lo_d = is_massive ? MS_B_LO : ML_B_LO;
  double b_hi_d = is_massive ? MS_B_HI : ML_B_HI;
  double z_left_d = is_massive ? MS_Z_LEFT : ML_Z_LEFT;
  double z_right_d = is_massive ? MS_Z_RIGHT : ML_Z_RIGHT;
  int nknots = is_massive ? MS_NKNOTS : ML_NKNOTS;
  const double *knots = is_massive ? MS_KNOTS : ML_KNOTS;
  const double *zvals = is_massive ? MS_ZVALS : ML_ZVALS;
  const double *dvals = is_massive ? MS_DVALS : ML_DVALS;
  double R_shoot = is_massive ? 40.0 : 4096.0;

  if (g_sabotage == SAB_K0_JET) {
    /* Audit #2 ODE jet counterexample: r = S = 1/2, C = -sqrt(3)/2, g = 2, m = 263/500.
       Old buggy H + m^2 M/(2T) is > 0 (+0.05135), whereas true J/T = H/M + m^2 M/(2T) < 0 (-0.20961). */
    I r_j = mk(0.5), M_j = sqr(r_j), T_j = mk(0.25), x_j = divi(T_j, M_j);
    I C_j = neg(iv_sqrt(iv_rat(3.0, 4.0)));
    I g_j = mk(2.0), mM_j = mul(m2, M_j);
    I old_buggy = add(core_k0(mM_j, x_j, C_j, g_j), divi(mM_j, mul(mk(2.0), T_j)));
    I true_J_S2 = core_k0_J_over_T(M_j, mM_j, T_j, x_j, C_j, g_j);
    if (!(lo(old_buggy) > 0.0)) die("jet counterexample sanity: old formula not > 0");
    if (!(lo(true_J_S2) > 0.0)) die_code(ERR_K0_FAILED, "core K=0 failed on ODE jet counterexample (true J/T < 0)");
    die("jet counterexample unexpectedly passed");
  }

  if (g_sabotage == SAB_BAD_BRACKET) {
    b_lo_d += 0.01;
    b_hi_d += 0.01;
  }

  if (!(b_lo_d < b_hi_d)) die_code(ERR_BAD_BRACKET, "bracket ordering invalid");

  Piece pcs[128];
  build_pieces(nknots, knots, zvals, dvals, z_left_d, z_right_d, R_tail, pcs);

  /* 1. Tail corridor */
  if (is_massive) verify_tail_corridor_massive(m, m2, R_tail, T0, delta);
  else verify_tail_corridor_massless(R_tail, T0, delta);

  /* 2. Shooting bracket */
  double r_ex_lo = 0.0, r_ex_hi = 0.0;
  int ex_lo = shoot_exit(mk(b_lo_d), m, m2, R_tail, T0, delta, is_massive, R_shoot, &r_ex_lo);
  int ex_hi = shoot_exit(mk(b_hi_d), m, m2, R_tail, T0, delta, is_massive, R_shoot, &r_ex_hi);
  if (ex_lo == EXIT_UNDECIDED || ex_hi == EXIT_UNDECIDED || (ex_lo * ex_hi > 0)) {
    die_code(ERR_BAD_BRACKET, "shooting bracket failed");
  }

  /* 3. Cover full bracket [b_lo, b_hi] by exact contiguous sub-intervals */
  int n_bslices = is_massive ? 16 : 32, bs;
  double L_test = (g_sabotage == SAB_K2_L3) ? 3.0 : 6.0;
  I L_iv = mk(L_test);
  I sqrtL = iv_sqrt(L_iv);
  I z_left = (g_sabotage == SAB_K1_BAD_Z) ? mk(0.0) : mk(z_left_d);
  I z_right = (g_sabotage == SAB_K1_BAD_Z) ? mk(2.0) : mk(z_right_d);

  double k0_min_orig = 1e99, k0_min_core = 1e99, k0_min_tail = 1e99;
  double k2_max_ratio = 0.0, k2_min_eig6 = 1e99, k2_max_lcrit_oc = -1e99;
  double k1_min_orig = 1e99, k1_min_core = 1e99, k1_min_tail = 1e99;
  double max_contr = 0.0, max_T_end = 0.0;
  int total_steps = 0, total_subboxes = 0;

  double prev_hi = b_lo_d;
  for (bs = 0; bs < n_bslices; bs++) {
    double slice_lo = (bs == 0) ? b_lo_d : prev_hi;
    double slice_hi = (bs == n_bslices - 1) ? b_hi_d
      : b_lo_d + (b_hi_d - b_lo_d) * ((double)(bs + 1) / (double)n_bslices);
    prev_hi = slice_hi;
    I b_box = iv_lh(slice_lo, slice_hi);
    Origin orig;
    origin_init(&orig, b_box, m2, 0.0625);
    if (orig.contr > max_contr) max_contr = orig.contr;

    /* 4a. Origin [0, 1/4] */
    int n_orig = 64, i;
    for (i = 0; i < n_orig; i++) {
      I Mbox = iv_lh(0.0625 * i / n_orig, 0.0625 * (i + 1) / n_orig);
      I q, s, c, eta, kap;
      origin_at(&orig, Mbox, &q, &s, &c, &eta, &kap);
      if (!(lo(q) > 0.0 && lo(s) > 0.0)) die("origin sign fail");
      I x = sqr(s), C = neg(c), T = mul(Mbox, x), g = divi(q, s), mM = mul(m2, Mbox);
      CoreV V = core_vars(mM, T, x, C, g);

      I J_r2 = origin_k0(m2, Mbox, x, C, eta, kap);
      if (g_sabotage == SAB_K0_SHIFT) J_r2 = sub(J_r2, mk(50.0));
      require_fin_iv(J_r2, "origin J_r2 nonfinite");
      if (!(lo(J_r2) > 0.0)) die_code(ERR_K0_FAILED, "origin K=0 failed");
      if (lo(J_r2) < k0_min_orig) k0_min_orig = lo(J_r2);

      I ratio = divi(sqr(q), mul(mk(4.0), add(mk(1.0), x)));
      require_fin_iv(ratio, "origin ratio nonfinite");
      if (!(hi(ratio) < 1.0)) die_code(ERR_K2_FAILED, "origin G^2 < 4(1+x) failed");
      if (hi(ratio) > k2_max_ratio) k2_max_ratio = hi(ratio);

      I A, al, B, be, d;
      core_k2(V, &A, &al, &B, &be, &d);
      I A6 = add(A, mul(L_iv, al));
      I B6 = add(B, mul(L_iv, be));
      I det6 = sub(mul(A6, B6), mul(L_iv, sqr(d)));
      I qp6 = sub(add(add(mul(mk(2.0 * L_test), mul(al, be)), mul(A, be)), mul(B, al)), sqr(d));
      I eig6 = min_eig_2x2(A6, B6, mul(sqrtL, d));
      I lc = lcrit_upper(A, al, B, be, d);
      if (!(lo(al) > 1.0 && lo(be) > 1.0 && lo(A6) > 0.0 && lo(B6) > 0.0 && lo(det6) > 0.0 && lo(qp6) > 0.0)) {
        die_code(ERR_K2_FAILED, "origin K>=2 failed");
      }
      if (lo(eig6) < k2_min_eig6) k2_min_eig6 = lo(eig6);
      if (hi(lc) > k2_max_lcrit_oc) k2_max_lcrit_oc = hi(lc);

      I E1 = core_k1(V, z_left, mk(0.0));
      require_fin_iv(E1, "origin E1 nonfinite");
      if (!(lo(E1) > 0.0)) die_code(ERR_K1_FAILED, "origin K=1 failed");
      if (lo(E1) < k1_min_orig) k1_min_orig = lo(E1);
    }

    /* 4b. Core [1/4, R_tail] with Lohner QR + adaptive bisection */
    I q0, s0, c0, y[3];
    origin_at(&orig, mk(0.0625), &q0, &s0, &c0, NULL, NULL);
    y[0] = mul(mk(0.25), s0);
    y[1] = neg(c0);
    y[2] = neg(q0);

    CoreStats cs;
    cs.is_massive = is_massive;
    cs.m2 = m2; cs.L_iv = L_iv; cs.sqrtL = sqrtL; cs.L_test = L_test;
    cs.k1_target = is_massive ? 3.40 : 0.25;
    cs.k2_eig_target = is_massive ? 3.0 : 1.5;
    cs.k0_min_core = k0_min_core;
    cs.k2_max_ratio = k2_max_ratio;
    cs.k2_min_eig6 = k2_min_eig6;
    cs.k2_max_lcrit_oc = k2_max_lcrit_oc;
    cs.k1_min_core = k1_min_core;
    cs.nsubboxes = 0;

    Lohner Lcore;
    lohner_init(&Lcore, y);
    double r = 0.25;
    int nsteps = 0, pidx = 0;
    while (r < R_tail) {
      double h = choose_hstep(r, is_massive);
      if (r + h > R_tail) h = R_tail - r;
      Step st;
      lohner_step(r, &Lcore, h, m2, &st);
      nsteps++;
      double r_start = st.r0, r_end = st.r0 + st.h;
      while (pidx < nknots - 1 && pcs[pidx].rb <= r_start) pidx++;
      int j = pidx;
      while (j < nknots - 1 && pcs[j].ra < r_end) {
        double pa = r_start > pcs[j].ra ? r_start : pcs[j].ra;
        double pb = r_end < pcs[j].rb ? r_end : pcs[j].rb;
        int nsub = 8, k;
        for (k = 0; k < nsub; k++) {
          double sa = (pa - r_start) + (pb - pa) * k / nsub;
          double sb = (pa - r_start) + (pb - pa) * (k + 1) / nsub;
          check_core_sub(&st, &pcs[j], r_start, sa, sb, 0, &cs);
        }
        j++;
      }
      lohner_hull(&Lcore, y);
      r += st.h;
    }
    if (!(lo(y[0]) > 0.0 && lo(y[1]) > 0.0 && hi(y[2]) < 0.0)) die("R_tail endpoint sign fail");
    I T_end = sqr(y[0]);
    require_fin_iv(T_end, "T_end nonfinite");
    if (!(hi(T_end) < lo(T0))) die_code(ERR_TAIL_CORRIDOR, "T(R_tail) >= T0");
    if (hi(T_end) > max_T_end) max_T_end = hi(T_end);
    k0_min_core = cs.k0_min_core;
    k2_max_ratio = cs.k2_max_ratio;
    k2_min_eig6 = cs.k2_min_eig6;
    k2_max_lcrit_oc = cs.k2_max_lcrit_oc;
    k1_min_core = cs.k1_min_core;
    total_steps += nsteps;
    total_subboxes += cs.nsubboxes;
  }
  int nsteps = total_steps, nsubboxes = total_subboxes, i;

  /* 4c. Tail [R_tail, infinity) */
  if (is_massive) {
    I Tbox = iv_lh(0.0, hi(T0));
    I Cbox = iv_sqrt(sub(mk(1.0), Tbox));
    double tmax = 1.0 / R_tail;
    int nsub = 32;
    double min_e1_t2 = 1e99;
    for (i = 0; i < nsub; i++) {
      I ta = iv_rat((double)i * tmax, (double)nsub);
      I tb = iv_rat((double)(i + 1) * tmax, (double)nsub);
      I t = iv_lh(lo(ta), hi(tb));
      I g0a = add(add(m, ta), divi(sqr(ta), add(m, ta)));
      I g0b = add(add(m, tb), divi(sqr(tb), add(m, tb)));
      I g = iv_lh(lo(sub(g0a, delta)), hi(add(g0b, delta)));
      TailV V = tail_vars(m2, t, Tbox, Cbox, g);
      I t2 = sqr(t), x = mul(Tbox, t2), g2 = sqr(g);

      I J_lb = tail_k0_lb(m2, t, Tbox, Cbox, g);
      if (g_sabotage == SAB_K0_SHIFT) J_lb = sub(J_lb, mk(50.0));
      require_fin_iv(J_lb, "massive tail J_lb nonfinite");
      if (!(lo(J_lb) > 0.0)) die_code(ERR_K0_FAILED, "massive tail K=0 failed");
      if (lo(J_lb) < k0_min_tail) k0_min_tail = lo(J_lb);

      I ratio = divi(mul(g2, Tbox), mul(mk(4.0), add(mk(1.0), x)));
      require_fin_iv(ratio, "massive tail ratio nonfinite");
      if (!(hi(ratio) < 1.0)) die_code(ERR_K2_FAILED, "massive tail G^2 < 4(1+x) failed");
      if (hi(ratio) > k2_max_ratio) k2_max_ratio = hi(ratio);

      I At2, alt2, Bt2, bet2, dt, al, be;
      tail_k2(m2, V, &At2, &alt2, &Bt2, &bet2, &dt, &al, &be);
      I A6t2 = add(At2, mul(L_iv, alt2));
      I B6t2 = add(Bt2, mul(L_iv, bet2));
      I det6_t4 = sub(mul(A6t2, B6t2), mul(L_iv, mul(sqr(dt), t2)));
      I qp6_t2 = sub(add(add(mul(mk(2.0 * L_test), mul(mul(al, be), t2)), mul(At2, be)), mul(Bt2, al)), sqr(dt));
      I eig6_t2 = min_eig_2x2(A6t2, B6t2, mul(sqrtL, mul(dt, t)));
      if (!(lo(al) >= 1.0 && lo(be) >= 1.0 && lo(A6t2) > 0.0 && lo(B6t2) > 0.0 && lo(det6_t4) > 0.0 && lo(qp6_t2) > 0.0)) {
        die_code(ERR_K2_FAILED, "massive tail K>=2 failed");
      }
      /* Outward lower bound on eig(M_6) = eig(t^2 M_6) / t^2 >= R_tail^2 * eig6_t2 */
      double eig_scaled = lo(mul(eig6_t2, mk(R_tail * R_tail)));
      require_fin_d(eig_scaled, "massive tail eig_scaled nonfinite");
      if (eig_scaled < k2_min_eig6) k2_min_eig6 = eig_scaled;

      I E1_t2 = tail_k1(m2, V, z_right);
      require_fin_iv(E1_t2, "massive tail E1_t2 nonfinite");
      if (!(lo(E1_t2) > 0.0)) die_code(ERR_K1_FAILED, "massive tail K=1 failed");
      if (lo(E1_t2) < min_e1_t2) min_e1_t2 = lo(E1_t2);
    }
    k1_min_tail = lo(mul(mk(min_e1_t2), mk(R_tail * R_tail)));
    require_fin_d(k1_min_tail, "massive tail k1_min_tail nonfinite");
  } else {
    I Tbox = iv_lh(0.0, hi(T0));
    I xbox = iv_lh(0.0, hi(divi(T0, mk(R_tail * R_tail))));
    I Cbox = iv_sqrt(sub(mk(1.0), Tbox));
    I ubox = iv_lh(lo(sub(mk(2.0), delta)), hi(add(mk(2.0), delta)));
    CoreV V = core_vars(mk(0.0), Tbox, xbox, Cbox, ubox);

    I r2_J = core_k0(mk(0.0), xbox, Cbox, ubox);
    if (g_sabotage == SAB_K0_SHIFT) r2_J = sub(r2_J, mk(50.0));
    require_fin_iv(r2_J, "massless tail r2_J nonfinite");
    if (!(lo(r2_J) > 0.0)) die_code(ERR_K0_FAILED, "massless tail K=0 failed");
    k0_min_tail = lo(r2_J);

    I G2 = mul(sqr(ubox), xbox);
    I ratio = divi(G2, mul(mk(4.0), add(mk(1.0), xbox)));
    require_fin_iv(ratio, "massless tail ratio nonfinite");
    if (!(hi(ratio) < 1.0)) die_code(ERR_K2_FAILED, "massless tail G^2 < 4(1+x) failed");
    if (hi(ratio) > k2_max_ratio) k2_max_ratio = hi(ratio);

    I A, al, B, be, d;
    core_k2(V, &A, &al, &B, &be, &d);
    I A6 = add(A, mul(L_iv, al));
    I B6 = add(B, mul(L_iv, be));
    I det6 = sub(mul(A6, B6), mul(L_iv, sqr(d)));
    I qp6 = sub(add(add(mul(mk(2.0 * L_test), mul(al, be)), mul(A, be)), mul(B, al)), sqr(d));
    I eig6 = min_eig_2x2(A6, B6, mul(sqrtL, d));
    if (!(lo(al) >= 1.0 && lo(be) >= 1.0 && lo(A6) > 0.0 && lo(B6) > 0.0 && lo(det6) > 0.0 && lo(qp6) > 0.0)) {
      die_code(ERR_K2_FAILED, "massless tail K>=2 failed");
    }
    if (lo(eig6) < k2_min_eig6) k2_min_eig6 = lo(eig6);

    I E1 = core_k1(V, z_right, mk(0.0));
    require_fin_iv(E1, "massless tail E1 nonfinite");
    if (!(lo(E1) > 0.0)) die_code(ERR_K1_FAILED, "massless tail K=1 failed");
    k1_min_tail = lo(E1);
  }

  double mu1 = k1_min_orig;
  if (k1_min_core < mu1) mu1 = k1_min_core;
  if (k1_min_tail < mu1) mu1 = k1_min_tail;

  /* Verify MXCSR is still ROUND_UP before formatting/output (Item #15). */
  assert_round_up_mxcsr();

  /* Format all decimal bounds rigorously outward while ROUND_UP is active. */
  char s_blo[64], s_bhi[64], s_contr[64], s_Tend[64];
  char s_k0o[64], s_k0c[64], s_k0t[64];
  char s_rat[64], s_eig[64], s_lc[64];
  char s_k1o[64], s_k1c[64], s_k1t[64], s_mu1[64];
  fmt_down15(b_lo_d, s_blo, sizeof(s_blo));
  fmt_up15(b_hi_d, s_bhi, sizeof(s_bhi));
  fmt_up6e(max_contr, s_contr, sizeof(s_contr));
  fmt_up6e(max_T_end, s_Tend, sizeof(s_Tend));
  fmt_down6(k0_min_orig, s_k0o, sizeof(s_k0o));
  fmt_down6(k0_min_core, s_k0c, sizeof(s_k0c));
  fmt_down6(k0_min_tail, s_k0t, sizeof(s_k0t));
  fmt_up6(k2_max_ratio, s_rat, sizeof(s_rat));
  fmt_down6(k2_min_eig6, s_eig, sizeof(s_eig));
  fmt_up6(k2_max_lcrit_oc, s_lc, sizeof(s_lc));
  fmt_down6(k1_min_orig, s_k1o, sizeof(s_k1o));
  fmt_down6(k1_min_core, s_k1c, sizeof(s_k1c));
  fmt_down6(k1_min_tail, s_k1t, sizeof(s_k1t));
  fmt_down6(mu1, s_mu1, sizeof(s_mu1));

  assert_round_up_mxcsr();
  setcsr(ROUND_NEAR);
  printf("CASE %s CERTIFIED\n", name);
  printf("  bracket_out   : [%s, %s] exits=(%s_at_%.3f, %s_at_%.3f)\n",
         s_blo, s_bhi, exit_name(ex_lo), r_ex_lo, exit_name(ex_hi), r_ex_hi);
  printf("  bracket_hex   : [%a, %a]\n", b_lo_d, b_hi_d);
  printf("  origin_contr  : <=%s (%a)  bslices=%d  steps=%d  subboxes=%d  T(R_tail)<=%s (%a)\n",
         s_contr, max_contr, n_bslices, nsteps, nsubboxes, s_Tend, max_T_end);
  if (is_massive) {
    printf("  K0_margins    : orig_J/r2>=%s  core_J/S2>=%s  tail_J/S2>=%s\n", s_k0o, s_k0c, s_k0t);
    printf("  K0_hex        : orig_J/r2>=%a  core_J/S2>=%a  tail_J/S2>=%a\n", k0_min_orig, k0_min_core, k0_min_tail);
  } else {
    printf("  K0_margins    : orig_J/r2>=%s  core_r2J/S2>=%s  tail_r2J/S2>=%s\n", s_k0o, s_k0c, s_k0t);
    printf("  K0_hex        : orig_J/r2>=%a  core_r2J/S2>=%a  tail_r2J/S2>=%a\n", k0_min_orig, k0_min_core, k0_min_tail);
  }
  printf("  Kge2_margins  : max_G2/4(1+x)<=%s  min_eig(M6)>=%s  max_Lcrit_orig_core<=%s\n",
         s_rat, s_eig, s_lc);
  printf("  Kge2_hex      : max_G2/4(1+x)<=%a  min_eig(M6)>=%a  max_Lcrit_orig_core<=%a\n",
         k2_max_ratio, k2_min_eig6, k2_max_lcrit_oc);
  printf("  K1_margins    : pieces=%d  orig>=%s  core>=%s  tail>=%s  GLOBAL_MU1>=%s\n",
         nknots - 1, s_k1o, s_k1c, s_k1t, s_mu1);
  printf("  K1_hex        : orig>=%a  core>=%a  tail>=%a  GLOBAL_MU1>=%a\n",
         k1_min_orig, k1_min_core, k1_min_tail, mu1);
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
}

int main(int argc, char **argv) {
  int do_ms = 1, do_ml = 1, i;
  for (i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "massive")) { do_ms = 1; do_ml = 0; }
    else if (!strcmp(argv[i], "massless")) { do_ms = 0; do_ml = 1; }
    else if (!strcmp(argv[i], "--sabotage") && i + 1 < argc) {
      i++;
      if (!strcmp(argv[i], "bad_bracket")) g_sabotage = SAB_BAD_BRACKET;
      else if (!strcmp(argv[i], "tail_corridor_too_small")) g_sabotage = SAB_TAIL_SMALL;
      else if (!strcmp(argv[i], "k0_shift")) g_sabotage = SAB_K0_SHIFT;
      else if (!strcmp(argv[i], "k0_jet_counterexample")) g_sabotage = SAB_K0_JET;
      else if (!strcmp(argv[i], "k1_discontinuous")) g_sabotage = SAB_K1_DISCONT;
      else if (!strcmp(argv[i], "k1_bad_z")) g_sabotage = SAB_K1_BAD_Z;
      else if (!strcmp(argv[i], "k2_L3")) g_sabotage = SAB_K2_L3;
      else { fprintf(stderr, "unknown sabotage: %s\n", argv[i]); return 2; }
    }
  }
  setcsr(ROUND_UP);
  assert_round_up_mxcsr();
  {
    unsigned csr_up = getcsr();
    setcsr(ROUND_NEAR);
    printf("MXCSR_OK: 0x%04x (FTZ=%u, DAZ=%u, RC=%u)\n",
           csr_up, (csr_up >> 15) & 1u, (csr_up >> 6) & 1u, (csr_up >> 13) & 3u);
    setcsr(ROUND_UP);
    assert_round_up_mxcsr();
  }
  if (do_ms) certify_case(1);
  if (do_ml) certify_case(0);
  assert_round_up_mxcsr();
  setcsr(ROUND_NEAR);
  printf("ALL_C99_CERTIFICATES_PASSED\n");
  return 0;
}
