/* iv.h : binary64 interval arithmetic with the MXCSR rounding mode set to
   "up"; a lower end l is stored as -l, so one mode serves both ends.
   Zero libm, zero FMA, zero hwsqrt, zero x87.

   Platform assumption (explicit): requires GCC/Clang on x86-64 with SSE2
   for direct MXCSR rounding-mode control via GNU extended inline assembly
   (`ldmxcsr` / `stmxcsr`). Verified at compile time below and at runtime via
   `assert_round_up_mxcsr()`. */
#ifndef IV_H
#define IV_H
#include <stdio.h>
#include <stdlib.h>

#if !defined(__GNUC__) || !defined(__x86_64__) || !defined(__SSE2__)
#error "iv.h requires GCC/Clang on x86-64 with SSE2 for MXCSR rounding control"
#endif

/* ------------------------------------------------------------ rounding --- */
static void setcsr(unsigned v){ __asm__ __volatile__("ldmxcsr %0"::"m"(v):"memory"); }
static unsigned getcsr(void){ unsigned v = 0u; __asm__ __volatile__("stmxcsr %0":"=m"(v)); return v; }
#define ROUND_NEAR 0x1F80u
#define ROUND_UP   0x5F80u
/* Bit 15 = FTZ (0), Bit 6 = DAZ (0), Bits 14..13 = RC (0b10 = +inf for ROUND_UP). */
static void assert_round_up_mxcsr(void){
  unsigned v = getcsr();
  if ((v & 0x8040u) != 0u || (v & 0x6000u) != 0x4000u) {
    setcsr(ROUND_NEAR);
    fprintf(stderr, "MXCSR_FAIL: got 0x%04x (expected FTZ=0, DAZ=0, RC=UP)\n", v);
    exit(5);
  }
}

typedef struct { double n, h; } I;       /* n = -lower, h = upper */
static inline int is_fin(double x){ double d = x - x; return d == 0.0; }
static inline double mx(double a,double b){ return a>b?a:b; }
static inline double mn(double a,double b){ return a<b?a:b; }
static inline I mk(double a){ I r; r.n=-a; r.h=a; return r; }
static inline I iv_lh(double lo_v,double hi_v){ I r; r.n=-lo_v; r.h=hi_v; return r; }
static inline double lo(I a){ return -a.n; }
static inline double hi(I a){ return a.h; }
static inline int is_fin_iv(I a){ return is_fin(lo(a)) && is_fin(hi(a)) && lo(a) <= hi(a); }
static inline I add(I a,I b){ I r; r.n=a.n+b.n; r.h=a.h+b.h; return r; }
static inline I neg(I a){ I r; r.n=a.h; r.h=a.n; return r; }
static inline I sub(I a,I b){ return add(a,neg(b)); }
static inline I mul(I a,I b){
  double al=-a.n, ah2=-a.h, bl=-b.n;
  I r;
  r.h=mx(mx(a.n*b.n,a.h*b.h),mx(al*b.h,a.h*bl));
  r.n=mx(mx(a.n*b.h,a.h*b.n),mx(al*b.n,ah2*b.h));
  return r;
}
static inline I sqr(I a){
  I r = mul(a, a);
  if (r.n > 0.0) r.n = 0.0; /* x^2 >= 0 for all real x */
  return r;
}
static inline I scl(I a,double s){ I r; r.n=a.n*s; r.h=a.h*s; return r; } /* s>=0 */
static inline double mag(I a){ return mx(a.n,a.h); }                      /* upper bound of |a| */
static inline I hull0(double m){ I r; r.n=m; r.h=m; return r; }          /* [-m,m] */
static inline I join(I a,I b){ I r; r.n=mx(a.n,b.n); r.h=mx(a.h,b.h); return r; }
static inline I meet(I a,I b){
  I r; r.n=mn(a.n,b.n); r.h=mn(a.h,b.h);
  if(lo(r)>hi(r)){ fprintf(stderr,"meet: empty intersection\n"); exit(4); }
  return r;
}
static inline int inside(I a,I b){ return (lo(a)>lo(b)) && (hi(a)<hi(b)); }
static inline double mid_pt(I a){ return 0.5*(lo(a)+hi(a)); }
static inline I inv(I a){
  I r;
  if(!(lo(a)>0.0)){ fprintf(stderr,"inv: nonpositive [%.17g, %.17g]\n",lo(a),hi(a)); exit(3); }
  r.h=1.0/lo(a);
  r.n=(-1.0)/a.h;
  return r;
}
static inline I divi(I a,I b){ return mul(a,inv(b)); }
static inline I div_any(I a,I b){
  if(lo(b)>0.0) return mul(a,inv(b));
  if(hi(b)<0.0) return mul(neg(a),inv(neg(b)));
  fprintf(stderr,"div_any: zero in denom [%.17g, %.17g]\n",lo(b),hi(b));
  exit(3);
}
/* lower bound of x*y for doubles x,y>=0 in round-up mode */
static inline double mlo(double x,double y){ return -((-x)*y); }
static double sqrtf64(double x){
  double s=x>1.0?x:1.0; int i;
  if(x<=0.0) return 0.0;
  for(i=0;i<1100;i++){ double t=0.5*(s+x/s); if(t>=s) break; s=t; }
  return s;
}
static double sq_up(double x){
  double s=sqrtf64(x);
  if(x<=0.0) return 0.0;
  while(!(mlo(s,s)>=x)) s=s*1.0000000000000004;
  return s;
}
static double sq_lo(double x){
  double s=sqrtf64(x);
  if(x<=0.0) return 0.0;
  while(!(s*s<=x)) s=-((-s)*0.9999999999999996);
  return s;
}
static inline I iv_sqrt(I a){
  if(!is_fin_iv(a) || lo(a)<0.0){
    setcsr(ROUND_NEAR);
    fprintf(stderr,"iv_sqrt: invalid/negative [%.17g, %.17g]\n",lo(a),hi(a));
    exit(3);
  }
  return iv_lh(sq_lo(lo(a)), sq_up(hi(a)));
}
/* Exact rational p/q as an outward-rounded interval (works for any double-exact p, q>0) */
static inline I iv_rat(double p,double q){ return divi(mk(p), mk(q)); }

#endif
