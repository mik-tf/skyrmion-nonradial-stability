"""Pointwise certificate functions, written once for a generic number type.
A Dual carries (value, derivative along the profile flow).  The same source is
(1) checked symbolically against the operators (identities2.py) and
(2) evaluated in ball arithmetic (certify.py).

Core variables (derivation D = r d/dr):
  mM = m^2 r^2,  T = S^2 = sin^2 F,  x = S^2/r^2,  C = cos F,  g = -r F'/sin F
Tail variables (derivation d/dr):  t = 1/r,  g = -F'/sin F,  T = sin^2 F,  C = cos F"""

class Dual:
    __slots__=('v','d')
    def __init__(s,v,d): s.v=v; s.d=d
    def __add__(a,b): return Dual(a.v+b.v,a.d+b.d) if isinstance(b,Dual) else Dual(a.v+b,a.d)
    __radd__=__add__
    def __neg__(a): return Dual(-a.v,-a.d)
    def __sub__(a,b): return Dual(a.v-b.v,a.d-b.d) if isinstance(b,Dual) else Dual(a.v-b,a.d)
    def __rsub__(a,b): return Dual(b-a.v,-a.d)
    def __mul__(a,b): return Dual(a.v*b.v,a.v*b.d+a.d*b.v) if isinstance(b,Dual) else Dual(a.v*b,a.d*b)
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Dual): return Dual(a.v/b,a.d/b)
        q=a.v/b.v; return Dual(q,(a.d-q*b.d)/b.v)

def core_vars(mM,T,x,C,g):
    """attach the flow derivatives (r F'' is taken from the profile equation)"""
    v=1+x-g*g*x
    Dg=g*(C*g+1)-(2*g+2*C*v+mM)/(1+2*x)
    return Dual(mM,2*mM),Dual(T,-2*C*g*T),Dual(x,-2*x*(C*g+1)),Dual(C,T*g),Dual(g,Dg)

def core_k2(V):
    """entries (A, al, B, be, d) of M_L=[[A+L al, k d],[k d, B+L be]]"""
    mM,T,x,C,g=V
    y=C*g*x; h=C*g*(1+x); z=g*x; G2=g*g*x
    A=mM.v*C.v+2*G2.v-4*G2.v*T.v+2+6*x.v-4*T.v-8*T.v*x.v+4*(y.v+y.d)
    B=C.v*C.v*g.v*g.v*(1+x.v)-2*(1+G2.v)-(h.v+h.d)
    d=-C.v*(G2.v+4*x.v+2)-3*(z.v+z.d)/2
    al=1+x.v*(4*(1+x.v)-G2.v)/(4*(1+x.v))
    be=1+x.v+G2.v*(4+7*x.v)/(4*(1+2*x.v))
    return A,al,B,be,d

def core_k1(V,z,Dz):
    """E1 = (q + W' - W^2/p)/S^2 for W = p (C F'/S + z/r)"""
    mM,T,x,C,g=V
    v=1+x-g*g*x; Pi=(1+2*x)*g*g+2*(1+x)
    Y=4*(1+x)*v/Pi; pi1=2*(1+x)*(1+2*x)*g*g/Pi
    om=Dual(z,Dz)-C*g; Z=pi1*om; f=1-2*C.v*g.v
    return 4*x.v-4*v.v*v.v/Pi.v+f*(Y.v+Z.v)+Y.d+Z.d-pi1.v*om.v*om.v

def core_k0(mM,x,C,g):
    """(J - m^2 r^2/2)/x,  J = S F''+C(F'^2-x)+m^2 r^2/2"""
    v=1+x-g*g*x
    return (2*g+2*C*v+mM)/(1+2*x)+C*(g*g-1)

def core_k0_J_over_T(M,mM,T,x,C,g):
    """Exact assembled J/T = J/S^2 = core_k0(mM,x,C,g)/M + mM/(2*T), where M=r^2, T=S^2, x=T/M."""
    return core_k0(mM,x,C,g)/M + mM/(2*T)

def tail_k0_lb(m2,t,T,C,g):
    """Exact massive tail lower bound J/S^2 - m^2/(2*T*t^2) (omitting nonnegative m^2 r^2/(2 S^2))."""
    t2=t*t; x=T*t2; g2=g*g; v=1+x-g2*T
    return (m2+2*t*g+2*C*v*t2)/(1+2*x)+C*(g2-t2)

def origin_k0(m2,M,x,C,eta,kap):
    """J/r^2 with g=1+M eta, C=-1+M kap (no cancellation at r=0)"""
    e2=eta*(2+M*eta)
    return x*((2*eta+2*kap+2*x*e2*(1-M*kap)+m2)/(1+2*x)+C*e2)+m2/2

def tail_vars(m2,t,T,C,g):
    x=T*t*t; v=1+x-g*g*T
    dg=C*g*g-(2*t*g+2*C*v*t*t+m2)/(1+2*x)
    return Dual(t,-t*t),Dual(T,-2*C*g*T),Dual(C,T*g),Dual(g,dg)

def tail_k2(m2,V):
    """(A, al, B, be)*t^2 and d*t, so det scales by t^4 with d^2 t^4 = (d t)^2 t^2"""
    t,T,C,g=V; x=T*t*t; G2=g*g*T
    y=C*g*T; h=C*g*(1+x); z=g*T; t2=t.v*t.v
    A=m2*C.v+t2*(2*G2.v-4*G2.v*T.v+2+6*x.v-4*T.v-8*T.v*x.v+4*y.d)
    B=C.v*C.v*g.v*g.v*(1+x.v)-2*t2*(1+G2.v)-(2*t.v*h.v+h.d)
    d=-C.v*(G2.v+4*x.v+2)-3*z.d/2
    al=1+x.v*(4*(1+x.v)-G2.v)/(4*(1+x.v))
    be=1+x.v+G2.v*(4+7*x.v)/(4*(1+2*x.v))
    return A,al*t2,B,be*t2,d*t.v

def tail_k1(m2,V,z):
    """E1*t^2 with constant z"""
    t,T,C,g=V; x=T*t*t; v=1+x-g*g*T
    Pi=(1+2*x)*g*g+2*(1+x)*t*t
    Y=4*(1+x)*v*t*t/Pi; pi1=2*(1+x)*(1+2*x)*g*g/Pi
    om=z*t-C*g; Z=pi1*om; tv=t.v; f=tv-2*C.v*g.v
    return 4*x.v*tv*tv-4*v.v*v.v*tv**4/Pi.v+tv*f*Y.v+tv*Y.d+f*Z.v+Z.d+tv*Z.v-pi1.v*om.v*om.v
