"""Exact symbolic checks (sympy) of every algebraic identity used in THEOREM.md.
All identities hold for symbolic m, L and k (k^2 = L).  Exit code 0 iff all hold."""
import sympy as sp, sys
bad=0
def ok(name,c):
    global bad
    c=bool(c); bad+=not c; print(('OK   ' if c else 'FAIL ')+name)
r,S,C,G,m,L,k=sp.symbols('r S C G m L k')
P1=r**2+2*S**2; P2=r**2+S**2; x=S**2/r**2
Gp=(-2*r*G-2*S*C*(G**2-1-x)+m**2*r**2*S)/P1                      # profile equation F''
D=lambda f:sp.diff(f,r)+sp.diff(f,S)*C*G-sp.diff(f,C)*S*G+sp.diff(f,G)*Gp
def zero(e):
    n=sp.numer(sp.together(e))
    return sp.rem(sp.Poly(sp.expand(n),C),sp.Poly(C**2+S**2-1,C)).is_zero

# ---- 0a. SU(2) Pauli matrix verification of D_ij = -Tr(L_i L_j)/2 and 1 - Tr(U)/2
f_sym, th_sym, ph_sym = sp.symbols('f_sym th_sym ph_sym', real=True)
Fp_sym = sp.Symbol('Fp_sym', real=True)
I2 = sp.eye(2)
tau1 = sp.Matrix([[0, 1], [1, 0]])
tau2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
tau3 = sp.Matrix([[1, 0], [0, -1]])
n1 = sp.sin(th_sym) * sp.cos(ph_sym)
n2 = sp.sin(th_sym) * sp.sin(ph_sym)
n3 = sp.cos(th_sym)
ndot = n1 * tau1 + n2 * tau2 + n3 * tau3
U_hh = sp.cos(f_sym) * I2 + sp.I * sp.sin(f_sym) * ndot
U_dag = sp.cos(f_sym) * I2 - sp.I * sp.sin(f_sym) * ndot
dU_r = (-sp.sin(f_sym) * I2 + sp.I * sp.cos(f_sym) * ndot) * Fp_sym
dU_th = sp.I * sp.sin(f_sym) * sp.diff(ndot, th_sym)
dU_ph = sp.I * sp.sin(f_sym) * sp.diff(ndot, ph_sym)
L_vec = [U_dag * dU_r, U_dag * dU_th, U_dag * dU_ph]
D_mat = [[sp.trigsimp(-sp.trace(L_vec[i] * L_vec[j]) / 2) for j in range(3)] for i in range(3)]
g_inv_s = [1, 1 / r**2, 1 / (r * sp.sin(th_sym))**2]
trD_hh = sp.trigsimp(sum(g_inv_s[i] * D_mat[i][i] for i in range(3)))
trD2_hh = sp.trigsimp(sum(g_inv_s[i] * g_inv_s[j] * D_mat[i][j]**2 for i in range(3) for j in range(3)))
pot_hh = sp.simplify(1 - sp.trace(U_hh) / 2)
e_su2 = sp.simplify(trD_hh / 2 + (trD_hh**2 - trD2_hh) / 4 + m**2 * pot_hh)
e_rad = (Fp_sym**2 + 2 * sp.sin(f_sym)**2 / r**2) / 2 + (2 * Fp_sym**2 * sp.sin(f_sym)**2 / r**2 + sp.sin(f_sym)**4 / r**4) / 2 + m**2 * (1 - sp.cos(f_sym))
ok('0a SU(2) D_ij=-Tr(L_i L_j)/2 & 1-Tr(U)/2 matches reduced energy', sp.simplify(e_su2 - e_rad) == 0)

# ---- 0b. profile equation is the Euler-Lagrange equation of the radial energy
F=sp.Function('F')(r); g=sp.Symbol('g'); f=sp.Symbol('f')
# reduced energy density r^2*[ (F'^2+2x)/2 + (2F'^2 x + x^2)/2 + m^2(1-cos F) ]
e0=r**2*((g**2+2*sp.sin(f)**2/r**2)/2+(2*g**2*sp.sin(f)**2/r**2+sp.sin(f)**4/r**4)/2+m**2*(1-sp.cos(f)))
F2=sp.Symbol('F2')
el=sp.diff(e0,g,r)+sp.diff(e0,g,f)*g+sp.diff(e0,g,2)*F2-sp.diff(e0,f)
el=el.subs({sp.sin(f):S,sp.cos(f):C}).subs(g,G).subs(F2,Gp)
ok('0b profile equation = Euler-Lagrange equation',zero(el))

# ---- 0c. Lyapunov decay identity for (1/2) P1 G^2 along the profile ODE
lyap = D(P1 * G**2 / 2) - (-r * G**2 + 2 * S * C * G * (1 + x) + m**2 * r**2 * S * G)
ok('0c Lyapunov identity (P1 G^2 / 2)\' = -r G^2 + 2SCG(1+x) + m^2 r^2 SG', zero(lyap))

# ---- 1. Hessian per grand spin, for symbolic L
a,b,c,ap,bp,cp,Y,Y1,Y2,e,q,s=sp.symbols('a b c ap bp cp Y Y1 Y2 e q s')   # q=cot th, s=sin th
t=q*s                                                             # cos th
Bt=b/S; Bp=bp/S-b*C*G/S**2; Ct=c/S; Cp=cp/S-c*C*G/S**2            # b=S B, c=S Ct
s2=S**2+2*S*C*e*a*Y+(C**2-S**2)*(e*a*Y)**2
sT2=s**2+2*s*t*e*Bt*Y1+(t**2-s**2)*(e*Bt*Y1)**2
dr=[G+e*ap*Y,e*Bp*Y1,e*Cp*Y1/s]; dt=[e*a*Y1,1+e*Bt*Y2,e*Ct*(Y2/s-Y1*t/s**2)]; dp=[0,0,1]
met=[1,s2,s2*sT2]; gi=[1,1/r**2,1/(r*s)**2]; V=[dr,dt,dp]
ip=lambda u,v:sum(z1*z2*z3 for z1,z2,z3 in zip(met,u,v))
DD=[[sp.expand(ip(V[i],V[j])) for j in range(3)] for i in range(3)]
tr=sum(gi[i]*DD[i][i] for i in range(3)); t2=sum(gi[i]*gi[j]*DD[i][j]**2 for i in range(3) for j in range(3))
f2=sp.expand(tr/2+(tr**2-t2)/4).coeff(e,2)+m**2*C*a**2*Y**2/2     # e^2 coefficient (m^2(1-cosF) included)
f2=sp.expand(2*f2*r**2)                                           # so Q = int f2 dr dOmega
f2=sp.expand(sp.expand(f2.subs(s,1/sp.Symbol('w'))))
w=sp.Symbol('w'); f2=sp.expand(f2)
pw=sp.Poly(f2,w); f2=sum(co*((1+q**2)**(mo[0]//2)) for mo,co in pw.terms())
ok('1a only even powers of 1/sin(theta)',all(mo[0]%2==0 for mo,_ in pw.terms()))
# angular integrals, normalised by int Y^2 = 1 (elementary integrations by parts, see THEOREM.md):
#  [Y^2]=1 [Y1^2]=L [q Y1 Y2]=L/2 [Y2^2+q^2 Y1^2]=L(L-1) [Y Y2 + q Y Y1]=-L
pol=sp.Poly(sp.expand(f2),Y,Y1,Y2,q); acc=0; left={}
for (i0,i1,i2,iq),co in pol.terms():
    key=(i0,i1,i2,iq)
    if key==(2,0,0,0): acc+=co
    elif key==(0,2,0,0): acc+=co*L
    elif key==(0,1,1,1): acc+=co*L/2
    else: left[key]=sp.expand(co)
A1=left.pop((0,0,2,0),0); A2=left.pop((0,2,0,2),0); B1=left.pop((1,0,1,0),0); B2=left.pop((1,1,0,1),0)
ok('1b angular structure closes on the listed integrals',zero(A1-A2) and zero(B1-B2) and all(zero(v) for v in left.values()))
acc+=A1*L*(L-1)-B1*L
br=m**2*r**2*C+2*G**2-4*G**2*S**2+2+6*x-4*S**2-8*S**4/r**2         # s0 (the L=0 part of s11)
B=b/S; Bq=bp/S-b*C*G/S**2; Tq=cp/S-c*C*G/S**2; T0=c/S
Qab=P1*ap**2+8*C*G*S*a*ap+(br+L*(1+x))*a**2+L*(P2*S**2*Bq**2+S**2*((L-2)*(1+G**2)+L*x)*B**2
    -4*G*S**2*ap*B-2*G*S**2*a*Bq-(4*C*S*G**2+4*C*S+8*C*S**3/r**2)*a*B)
Qc=L*(P2*S**2*Tq**2+(L-2)*(1+G**2)*S**2*T0**2)
dif=sp.Poly(sp.expand(acc-Qab-Qc),a,b,c,ap,bp,cp)
ok('1c Hessian = Q_ab + Q_c for symbolic L (F-independent of the profile eq.)',all(zero(v) for v in dif.coeffs()))
# matrix form, y=(a, k S B)
y1,y2,z1,z2=sp.symbols('y1 y2 z1 z2')
Rm=sp.Matrix([[4*C*G*S,-2*G*k*S],[-G*k*S,-C*G*P2/S]]); SL=sp.Matrix([[br+k**2*(1+x),-C*k*(G**2+4*x+2)],[-C*k*(G**2+4*x+2),(k**2-2)*(1+G**2)+k**2*x+C**2*G**2*P2/S**2]])
yv=sp.Matrix([y1,y2]); zv=sp.Matrix([z1,z2])
QM=(zv.T*sp.diag(P1,P2)*zv+2*zv.T*Rm*yv+yv.T*SL*yv)[0]
Bs=y2/(k*S); Bsp=z2/(k*S)-y2*C*G/(k*S**2)
Qs=Qab.subs({ap:z1,a:y1,bp:sp.Symbol('BP'),b:sp.Symbol('BB')}).subs({sp.Symbol('BP'):(Bsp*S+Bs*C*G),sp.Symbol('BB'):Bs*S}).subs(L,k**2)
ok('1d matrix form of Q_ab',all(zero(v) for v in sp.Poly(sp.expand(QM-Qs),y1,y2,z1,z2).coeffs()))

# ---- 2. M_L for the multiplier W
h32=sp.Rational(3,2)
W=sp.Matrix([[4*C*G*S,-h32*k*G*S],[-h32*k*G*S,-C*G*P2/S]]); E=W-Rm
M=SL-W.applyfunc(D)-E.T*sp.diag(1/P1,1/P2)*E
al=1+x-G**2*S**2/(4*P2); be=1+G**2+x-G**2*S**2/(4*P1)
A=br-D(4*C*G*S); BB=-2*(1+G**2)+C**2*G**2*P2/S**2+D(C*G*P2/S); d=-C*(G**2+4*x+2)+h32*D(G*S)
ok('2a M_L=[[A+L al,k d],[k d,B+L be]]',zero(M[0,0]-A-k**2*al) and zero(M[1,1]-BB-k**2*be) and zero(M[0,1]-k*d) and zero(M[1,0]-k*d))
ok('2b al = 1+(S^2/r^2)(1-...) form: 4 P2 (al-1) = S^2(4+4x-G^2)',zero(4*P2*(al-1)-S**2*(4+4*x-G**2)))

# ---- 3. K=0: H0(-rF') = 4 S J
h=-r*G; Hh=-D(P1*D(h)+4*C*G*S*h)+4*C*G*S*D(h)+br*h
Jj=S*Gp+C*(G**2-x)+m**2*r**2/2
ok("3  H_0(-r F') = 4 S J",zero(Hh-4*S*Jj))

# ---- 4. K=1 factorisation, a=G phi, B=phi/r+w
f1,f0,v1,v0=sp.symbols('f1 f0 v1 v0')
aa=G*f0; aap=Gp*f0+G*f1; B0=f0/r+v0; B1=f1/r-f0/r**2+v1
Q1=P1*aap**2+8*C*G*S*aa*aap+(br+2*(1+x))*aa**2+2*(P2*S**2*B1**2+2*S**2*x*B0**2-4*G*S**2*aap*B0-2*G*S**2*aa*B1-(4*C*S*G**2+4*C*S+8*C*S**3/r**2)*aa*B0)
p=sp.Poly(sp.expand(Q1),f1,f0,v1,v0); cc=lambda *i:p.coeff_monomial(f1**i[0]*f0**i[1]*v1**i[2]*v0**i[3])
Ph=P1*G**2+2*P2*x; U=2*P2*S**2/r; Vv=2*S**2*(1+x-G**2)
T1=cc(1,1,0,0)/2; T2=cc(0,1,1,0)
ok('4a phi^2 term is a total derivative',zero(cc(0,2,0,0)-D(T1)))
ok('4b phi w terms are a total derivative',zero(cc(0,1,0,1)-D(T2)))
ok('4c remaining coefficients (Ph, U, V)',zero(cc(2,0,0,0)-Ph) and zero(cc(1,0,1,0)-2*U) and zero(cc(1,0,0,1)-T2-2*Vv))
ok('4d w terms',zero(cc(0,0,2,0)-2*P2*S**2) and zero(cc(0,0,1,1)) and zero(cc(0,0,0,2)-4*S**4/r**2))
pp=2*P2*S**2*P1*G**2/Ph
ok('4e p = 2P2S^2 - U^2/Ph',zero(2*P2*S**2-U**2/Ph-pp))
print('T1 =',sp.factor(T1),' T2 =',sp.factor(T2))
print('IDENTITIES:', 'ALL OK' if not bad else '%d FAILED'%bad); sys.exit(bad!=0)
