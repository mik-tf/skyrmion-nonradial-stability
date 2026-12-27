"""certfun.py evaluated symbolically equals the operator coefficients defined by F(r)."""
import sympy as sp, sys
import certfun as cf
bad=0
def ok(n,c):
    global bad; bad+=not c; print(('OK   ' if c else 'FAIL ')+n,flush=True)
r,S,C,G,m,z,Dz=sp.symbols('r S C G m z Dz')
P1=r**2+2*S**2;P2=r**2+S**2;x=S**2/r**2
Gp=(-2*r*G-2*S*C*(G**2-1-x)+m**2*r**2*S)/P1
D=lambda f:sp.diff(f,r)+sp.diff(f,S)*C*G-sp.diff(f,C)*S*G+sp.diff(f,G)*Gp+sp.diff(f,z)*Dz/r
def zero(e):
    n=sp.numer(sp.together(e)); return sp.rem(sp.Poly(sp.expand(n),C),sp.Poly(C**2+S**2-1,C)).is_zero
A=m**2*r**2*C+2*G**2-4*G**2*S**2+2+6*x-4*S**2-8*S**4/r**2-D(4*C*G*S)
B=-2*(1+G**2)+C**2*G**2*P2/S**2+D(C*G*P2/S); d=-C*(G**2+4*x+2)+sp.Rational(3,2)*D(G*S)
al=1+x-G**2*S**2/(4*P2); be=1+G**2+x-G**2*S**2/(4*P1)
Ph=P1*G**2+2*P2*x;U=2*P2*S**2/r;V=2*S**2*(1+x-G**2);p=2*P2*S**2*P1*G**2/Ph
W=p*(C*G/S+z/r); q=4*S**4/r**2-V**2/Ph+D(U*V/Ph)
E1=(q+D(W)-W**2/p)/S**2
J=S*Gp+C*(G**2-x)+m**2*r**2/2
cv=cf.core_vars(m**2*r**2,S**2,x,C,-r*G/S)
true=[m**2*r**2,S**2,x,C,-r*G/S]
ok('core flow derivatives',all(zero(a.d-r*D(b)) for a,b in zip(cv,true)))
ok('core K>=2 entries',all(zero(a-b) for a,b in zip(cf.core_k2(cv),(A,al,B,be,d))))
ok('core K=1 residual',zero(cf.core_k1(cv,z,Dz)-E1))
ok('core K=0 H=(J-m^2 r^2/2)/x',zero(cf.core_k0(m**2*r**2,x,C,-r*G/S)-(J-m**2*r**2/2)/x))
ok('core K=0 assembled J/T = H/M + m^2 M/(2T)',zero(cf.core_k0_J_over_T(r**2,m**2*r**2,S**2,x,C,-r*G/S)-J/S**2))
ok('tail K=0 lower bound = J/S^2 - m^2 r^2/(2 S^2)',zero(cf.tail_k0_lb(m**2,1/r,S**2,C,-G/S)-(J-m**2*r**2/2)/S**2))
ok('origin K=0 J/r^2',zero(cf.origin_k0(m**2,r**2,x,C,(-r*G/S-1)/r**2,(1+C)/r**2)-J/r**2))
# Explicit ODE jet counterexample for the former unscaled core_k0 bug:
# r = S = 1/2, C = -sqrt(3)/2, g = -r G/S = 2, m = 263/500
_r, _S, _C, _g, _m = sp.Rational(1, 2), sp.Rational(1, 2), -sp.sqrt(3) / 2, sp.Integer(2), sp.Rational(263, 500)
_M, _T = _r**2, _S**2
_x, _mM = _T / _M, _m**2 * _M
_H_jet = cf.core_k0(_mM, _x, _C, _g)
_old_buggy = float((_H_jet + _mM / (2 * _T)).evalf())
_true_JT = float(cf.core_k0_J_over_T(_M, _mM, _T, _x, _C, _g).evalf())
ok('K=0 scaling counterexample distinguishes old (+0.05135) vs true J/T (-0.20961)', _old_buggy > 0.05 and _true_JT < -0.20)
tv=cf.tail_vars(m**2,1/r,S**2,C,-G/S)
ok('tail flow derivatives',all(zero(a.d-D(b)) for a,b in zip(tv,[1/r,S**2,C,-G/S])))
ok('tail K>=2 entries',all(zero(a-b) for a,b in zip(cf.tail_k2(m**2,tv),(A/r**2,al/r**2,B/r**2,be/r**2,d/r))))
ok('tail K=1 residual',zero(cf.tail_k1(m**2,tv,z)-E1.subs(Dz,0)/r**2))
# Tail trapping corridor exact algebraic identity (massive):
t, T_s, sig = sp.symbols('t T_s sig')
g0 = m + t + t**2 / (m + t)
g0_dr = -t**2 * sp.diff(g0, t)
ok('massive g0 Riccati identity', sp.simplify(g0_dr - (g0**2 - 2*t*g0 - m**2 - 2*t**2)) == 0)
gv = g0 + sig
xv = T_s * t**2
dg_raw = C * gv**2 - (2*t*gv + 2*C*(1 + xv - gv**2*T_s)*t**2 + m**2) / (1 + 2*xv)
# Using 1 - C = T_s / (1 + C) (i.e. T_s = 1 - C^2):
dg_diff_fact = (
    sig * (2*(g0 - t) + sig)
    - (T_s / (1 + C)) * gv**2
    + 2*xv*(m**2 + 2*t*gv)/(1 + 2*xv)
    + 2*t**2/(1 + 2*xv) * (T_s/(1 + C) + (2 - C)*xv + C*gv**2*T_s)
)
ok('massive tail corridor difference identity', sp.simplify((dg_raw - g0_dr - dg_diff_fact).subs(T_s, 1 - C**2)) == 0)
# Massless tail asymptotic e = u - 2 identity: r*u' = (3+e)*e + rho_0(T, x, C, u)
u_s = 2 + sig
x_ml = sp.Symbol('x_ml')
Du_raw = C * u_s**2 + u_s - (2 * u_s + 2 * C * (1 + x_ml - u_s**2 * x_ml)) / (1 + 2 * x_ml)
rho_ml = -(T_s / (1 + C)) * u_s**2 + 2 * (T_s / (1 + C)) + 2 * x_ml * (2 * u_s + C * (u_s**2 + 1)) / (1 + 2 * x_ml)
ok('massless tail e_tau = (3+e)*e + O(T) identity', sp.simplify((Du_raw - (3 + sig) * sig - rho_ml).subs(T_s, 1 - C**2)) == 0)
print('IDENTITIES2:','ALL OK' if not bad else 'FAILED'); sys.exit(bad!=0)
