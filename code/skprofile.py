"""Validated integration of the B=1 hedgehog profile in ball arithmetic (python-flint).

State (S,C,G)=(sin F,cos F,F').  Origin: power series in M=r^2 with a rigorous
remainder box.  Steps: Taylor polynomial at the left end plus Lagrange coefficient
over a Picard-verified a-priori box."""
from flint import arb,arb_series,arb_poly,fmpq,ctx
import sys
if not __debug__:
    sys.stderr.write("CERT_FAIL[17]: optimized execution (-O/-OO) is forbidden\n")
    sys.exit(17)
PREC=400; N=56; ctx.prec=PREC; ctx.cap=N+2
def Q(p,q=1): return arb(fmpq(p,q))
def ball(lo,hi):
    """ball containing [lo,hi]"""
    return arb(lo).union(arb(hi))
def lo(x): return arb(x.lower())
def hi(x): return arb(x.upper())
def inside(a,b):
    """a is contained in the interior of b (rigorous)"""
    return bool(a.lower()>b.lower()) and bool(a.upper()<b.upper())

# ---------------------------------------------------------------- origin
NO=40
class Origin:
    """q=-F', s=sin F/r, c=-cos F as functions of M=r^2 on [0,M0]:
    value = polynomial(M) (degree<NO) + M^NO * box"""
    def __init__(o,b,m2,M0):
        o.M0=M0
        q=[arb(b)];s=[arb(b)];c=[arb(1)]
        ser=lambda a,n:arb_series(a,prec=n)
        X=arb_series([0,1],prec=NO+2)
        for k in range(1,NO):
            qs,ss,cs=(ser(a+[arb(0)],k+1) for a in (q,s,c))
            c_k=(-X*ss*qs)[k]/(2*k)
            cs=ser(c+[c_k],k+1)
            rq=((-2*qs-2*ss*cs*(qs*qs-1-ss*ss)-m2*X*ss)/(1+2*ss*ss))[k]
            rs=(cs*qs-ss)[k]
            # (2k+2) q_k - 2 s_k = rq ;  -q_k + (2k+1) s_k = rs
            det=arb(2*k*(2*k+3))
            q.append(((2*k+1)*rq+2*rs)/det); s.append((rq+(2*k+2)*rs)/det); c.append(c_k)
        o.p=[arb_poly(a) for a in (q,s,c)]
        qp,sp,cp=o.p; Xp=arb_poly([0,1]); I=ball(0,M0); D=lambda f:2*Xp*f.derivative()
        den=1+2*sp*sp
        res=[-2*qp-2*sp*cp*(qp*qp-1-sp*sp)-m2*Xp*sp-den*D(qp), cp*qp-sp-D(sp), -Xp*sp*qp-D(cp)]
        # coefficients below NO vanish identically in b by construction: only the rest is kept
        rho=[]
        for f in res:
            co=f.coeffs()
            assert all(a.contains(0) for a in co[:NO])
            rho.append(arb_poly(co[NO:])(I))
        rho[0]=rho[0]/(1+2*sp(I)**2)
        E=[ball(-2,2)*(abs(a).upper()/(2*NO)+arb(2)**-300) for a in rho]
        for it in range(200):
            q_,s_,c_=(p(I)+M0**NO*ball(0,1)*e for p,e in zip(o.p,E))
            d=1+2*s_*s_; num=-2*q_-2*s_*c_*(q_*q_-1-s_*s_)-m2*I*s_
            J=[[(-2-4*s_*c_*q_)/d,(-2*c_*(q_*q_-1-s_*s_)+4*s_*s_*c_-m2*I)/d-num*4*s_/(d*d),-2*s_*(q_*q_-1-s_*s_)/d],
               [c_,arb(-1),q_],[-I*s_,-I*q_,arb(0)]]
            new=[(rho[i]+sum((J[i][j]*E[j] for j in range(3)),arb(0)))*ball(0,1)/(2*NO) for i in range(3)]
            row_ubs=[arb((sum((abs(J[i][j]) for j in range(3)),arb(0))/(2*NO)).upper()) for i in range(3)]
            contr=row_ubs[0]
            for r_ub in row_ubs[1:]:
                if r_ub>contr: contr=r_ub
            if all(inside(a,e) for a,e in zip(new,E)) and contr.is_finite() and contr<1: break
            E=[(e.union(a))*Q(3,2) for a,e in zip(new,E)]
        else: raise RuntimeError('origin remainder not verified')
        o.E=E; o.contr=contr
    def at(o,I,shift=False):
        """enclosures of (q,s,c) for M in ball I; with shift also eta, kappa"""
        r=I**NO*ball(0,1)
        if I.lower()<0: r=o.M0**NO*ball(0,1)
        mid=arb(I.mid())
        ev=lambda p:(p(mid)+p.derivative()(I)*(I-mid)).intersection(p(I))
        v=[ev(p)+r*e for p,e in zip(o.p,o.E)]
        if not shift: return v
        r1=o.M0**(NO-1)*ball(0,1)
        dq=(o.p[0]-o.p[1]).coeffs(); dc=(1-o.p[2]).coeffs()
        eta=(ev(arb_poly(dq[1:]))+r1*(o.E[0]-o.E[1]))/v[1]
        kap=ev(arb_poly(dc[1:]))-r1*o.E[2]
        return v,eta,kap

# ---------------------------------------------------------------- steps
def rhs(r,S,C,G,m2):
    r2=r*r; S2=S*S
    return C*G,-S*G,(m2*r2*S-2*r*G-2*S*C*(G*G-1-S2/r2))/(r2+2*S2)
def taylor(r0,y,m2,n):
    """Taylor coefficients 0..n of the solution through (r0,y)"""
    c=[[a] for a in y]
    for k in range(n):
        ctx.cap=k+1
        r=arb_series([r0,1],prec=k+1)
        f=rhs(r,*(arb_series(a,prec=k+1) for a in c),m2)
        for a,g in zip(c,f): a.append(g[k]/(k+1))
    ctx.cap=N+2
    return c
class Step:
    """solution on [r0,r0+h]: polynomial(s) + s^N*rem, s=r-r0"""
    def __init__(o,r0,h,p,rem,box): o.r0,o.h,o.p,o.rem,o.box=r0,h,p,rem,box; o.dp=[a.derivative() for a in p]
    def at(o,a,b):
        I=ball(a,b); mid=arb(I.mid()); w=I-mid; t=arb(b)**N*ball(0,1)
        return [p(mid)+dp(I)*w+t*e for p,dp,e in zip(o.p,o.dp,o.rem)]
    def end(o):
        t=o.h**N
        return [p(o.h)+t*e for p,e in zip(o.p,o.rem)]
def step(r0,y,h,m2):
    """r0,h exact arb (dyadic); y balls"""
    while True:
        I=ball(0,h); R=r0+I
        Y=[a+ball(-1,1)*(abs(g)*h*2+Q(1,10**30)).upper() for a,g in zip(y,rhs(arb(r0),*y,m2))]
        good=False
        for _ in range(6):
            if (R*R+2*Y[0]*Y[0]).lower()>0:
                Z=[a+I*g for a,g in zip(y,rhs(R,*Y,m2))]
                if all(inside(z,w) for z,w in zip(Z,Y)): good=True; break
                Y=[z.union(w)+ball(-1,1)*(z.rad()*Q(1,5)) for z,w in zip(Z,Y)]
        if good: break
        h=h/2
    c=taylor(r0,y,m2,N-1); rem=[a[N] for a in taylor(R,Z,m2,N)]
    return Step(r0,h,[arb_poly(a) for a in c],rem,Z)
def hstep(r, m2=None):
    """dyadic step size, about 1/12 of the local analyticity radius"""
    h = Q(1, 64)
    is_massive = (m2 is None or float(m2.upper()) > 0)
    if is_massive:
        while 2 * h <= r / 12 and h < Q(1, 4):
            h = 2 * h
    else:
        while 2 * h <= r / 12:
            h = 2 * h
    return h
R0=Q(1,4)
def start(b,m2):
    o=Origin(b,m2,R0*R0); q,s,c=o.at(R0*R0)
    return o,[R0*s,-c,-q]
def integrate(b,m2,R):
    o,y=start(b,m2); r=R0; out=[]
    while r<R:
        h = hstep(r, m2)
        if r + h > R:
            h = R - r
        st=step(r,y,h,m2); out.append(st); y=st.end(); r=r+st.h
    return o,out,y
def shoot(b,m2,Rmax):
    """First-exit shooter:
    'S_direct': first exit is S=0 while G<0 ; 'G_direct': first exit is G=0 while S>0 ; None: undecided.
    Uses a strict 3-state machine (0=both S>0,G<0; +1=seeking S<0 with G<0 verified; -1=seeking G>0 with S>0 verified)
    and never continues after an unresolved substep."""
    o,y=start(b,m2); r=R0; n=64
    for i in range(n):
        q,s,_=o.at(ball(R0*R0*i/n,R0*R0*(i+1)/n))
        if not (q.lower()>0 and s.lower()>0):
            raise RuntimeError("origin sign failed in shoot")
    state=0
    while r<Rmax:
        st=step(r,y,hstep(r,m2),m2); e=st.end(); k=8
        for i in range(k):
            S,C,G=st.at(st.h*i/k,st.h*(i+1)/k)
            E=st.at(st.h*(i+1)/k,st.h*(i+1)/k)
            sS=bool(S.lower()>0); sG=bool(G.upper()<0)
            if state==0:
                if sS and sG:
                    continue
                if sG:
                    state=+1
                    if E[0].upper()<0:
                        return "S_direct",float(r+st.h*(i+1)/k)
                elif sS:
                    state=-1
                    if E[2].lower()>0:
                        return "G_direct",float(r+st.h*(i+1)/k)
                else:
                    return None,float(r)
            elif state==+1:
                if not sG:
                    return None,float(r)
                if E[0].upper()<0:
                    return "S_direct",float(r+st.h*(i+1)/k)
            else:
                if not sS:
                    return None,float(r)
                if E[2].lower()>0:
                    return "G_direct",float(r+st.h*(i+1)/k)
        y=e; r=r+st.h
    return None,float(r)
