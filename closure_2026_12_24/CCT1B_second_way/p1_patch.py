"""Question 1. Ripples on a small patch, all components, computer algebra.
Spatial coordinates fixed by h_ij = (1+2 zeta) delta_ij + 2 h_ij^TT (nothing left free for k != 0); time = the clock.
Unknowns: al (lapse), shift (3), zeta, two gravity waves, y-ripple eta, place of the calm charge (3), of ordinary dust (3).
Lagrangian times 16 pi G, second order, everything kept that a patch has:
 gravity      K_ij K^ij - (1+lam) K^2 + N sqrt(h) R3 + ca (d al)^2
 push         N sqrt(h) F(|D y|), F' = P, F'' = Kr (along flux), F'/E = Kt (across)
 charge       (1/2) rho (xi' + shift)^2 - rho xi.grad(al+eta), and P.grad(al) eta with div P = -rho used.
 Whether matter is truly at rest: a static body with its own gravity obeys G_ij = 8 pi G T_ij, so a tilt of the slices
 costs nothing in the covariant part.  sw=0: this cancellation put in.  sw=1: matter held by hand in flat space."""
import sympy as sp
I=sp.I
k,w,lam,ca,G8,rc,rb,P,E,Kr,Kt,F,s_,c_,sw,yb=sp.symbols('k w lam c_a G8 rho_c rho_b P E K_r K_t F s c sw yb',positive=True)
# G8 = 16 pi G ; wave vector along z; flux direction e=(s,0,c), c=cos(angle)
K=sp.Matrix([0,0,k]); e=sp.Matrix([s_,0,c_])
names='al b1 b2 b3 ze hp hx eta x1 x2 x3 z1 z2 z3'.split()
V=sp.symbols(names); Vs=sp.symbols([n+'_s' for n in names])   # amplitude and conjugate
A=dict(zip(names,V)); B=dict(zip(names,Vs))
def bil(f,g):
    """real average of product of two linear expressions: f*conj(g)+c.c. over 2, given as (amp) lists"""
    return (f[0]*g[1]+f[1]*g[0])/2
def lin(expr_fun):
    """build (amplitude, conjugate) from function of dict and sign of i"""
    return (expr_fun(A,I),expr_fun(B,-I))
def add(*t): return (sum(x[0] for x in t),sum(x[1] for x in t))
def mul(a,t): return (a*t[0],a*t[1])
def f(name): return lin(lambda d,i:d[name])
def dt(t): return (-I*w*t[0],I*w*t[1])
def dx(j,t): return (I*K[j]*t[0],-I*K[j]*t[1])
b=[f('b1'),f('b2'),f('b3')]
ep=sp.Matrix([[1,0,0],[0,-1,0],[0,0,0]]); ex=sp.Matrix([[0,1,0],[1,0,0],[0,0,0]])
h=[[add(mul(sp.KroneckerDelta(i,j),f('ze')),mul(ep[i,j],f('hp')),mul(ex[i,j],f('hx'))) for j in range(3)] for i in range(3)] # h_ij = 2*h
Kij=[[add(dt(h[i][j]),mul(-sp.Rational(1,2),add(dx(i,b[j]),dx(j,b[i])))) for j in range(3)] for i in range(3)]
trK=add(*[Kij[i][i] for i in range(3)])
L=sum(bil(Kij[i][j],Kij[i][j]) for i in range(3) for j in range(3))-(1+lam)*bil(trK,trK)
al=f('al'); ze=f('ze')
# sqrt(h)R3 : conformal part 2(d zeta)^2 - 4 al lap zeta ; TT part -(d_k h_ij)^2 (h_ij=2 h^TT -> -(1/4)(d 2h)^2)
L+= sum(2*bil(dx(j,ze),dx(j,ze)) for j in range(3)) +4*k**2*bil(al,ze)
L+= -sum(bil(dx(m,mul(ep[i,j],f('hp'))),dx(m,mul(ep[i,j],f('hp'))))+bil(dx(m,mul(ex[i,j],f('hx'))),dx(m,mul(ex[i,j],f('hx')))) for i in range(3) for j in range(3) for m in range(3))
L+= ca*sum(bil(dx(j,al),dx(j,al)) for j in range(3))
# push: |D y| to second order: v_i = -E e_i + d_i eta (y falls outward: e outward), h^ij = delta - 2h + 4hh
eta=f('eta'); de=[dx(j,eta) for j in range(3)]
de_e=add(*[mul(e[j],de[j]) for j in range(3)])
ehe=add(*[mul(e[i]*e[j],h[i][j]) for i in range(3) for j in range(3)])
hee=[add(*[mul(e[j],h[i][j]) for j in range(3)]) for i in range(3)]
# X=|Dy|^2 = E^2 + X1 + X2
X1=add(mul(-2*E,de_e),mul(-2*E**2,ehe))
X2=sum(bil(de[j],de[j]) for j in range(3))+4*E*sum(bil(de[i],hee[i]) for i in range(3))+4*E**2*sum(bil(hee[i],hee[i]) for i in range(3))
z1=mul(1/(2*E),X1); z2=X2/(2*E)-bil(X1,X1)/(8*E**3)
sqh1=mul(3,ze); sqh2=sp.Rational(9,2)*bil(ze,ze)-sum(bil(h[i][j],h[i][j]) for i in range(3) for j in range(3))
Lp=F*(sqh2+bil(al,sqh1))+P*bil(add(al,sqh1),z1)+P*z2+Kr/2*bil(z1,z1)
# remove from Lp the pure al-eta piece and write it with the background equation div P=-rho_c used:  +rho al eta - rho al eta
L+=G8*Lp
xi=[f('x1'),f('x2'),f('x3')]; zi=[f('z1'),f('z2'),f('z3')]
for r_,q in ((rc,xi),(rb,zi)):
    for j in range(3):
        v=add(dt(q[j]),b[j]); L+=G8*r_/2*bil(v,v)
        L-=G8*r_*bil(q[j],dx(j,al))
    if r_==rc:
        for j in range(3): L-=G8*rc*bil(xi[j],dx(j,eta))
# gravity of the matter at rest: covariant cancellation of the tilt energy (longitudinal shift only)
S=G8/2*(-(rc+rb)-rc*yb+P*E*c_**2)
L+=(1-sw)*S*bil(b[2],b[2])
M=sp.Matrix(len(V),len(V),lambda i,j:sp.diff(sp.expand(L),Vs[i],V[j]))
M=M.applyfunc(sp.simplify)
assert (M-M.H.subs({sp.conjugate(x):x for x in (k,w)})).applyfunc(sp.simplify)==sp.zeros(len(V))
def sub(names_on,rep):
    ix=[names.index(n) for n in names_on]; return M.extract(ix,ix).subs(rep)
geom={s_:sp.Rational(3,5),c_:sp.Rational(4,5)}
allf=list(names)
import random
random.seed(1)
def deg(fields,rep):
    m=sub(fields,rep)
    free=sorted(m.free_symbols-{w},key=str)
    m=m.subs({x:sp.Rational(random.randint(2,30),random.randint(2,30)) for x in free})
    d=sp.Poly(sp.factor(m.det(method='berkowitz')),w); return d
print("NUMBER OF MOTIONS (half the degree of the determinant in frequency), random numbers for all coefficients")
grav=['al','b1','b2','b3','ze','hp','hx']; push=['eta']; calm=['x1','x2','x3']; bar=['z1','z2','z3']
off={P:0,E:sp.Symbol('E',positive=True),F:0}
def n(fields,rep): 
    d=deg(fields,rep); return sp.Rational(d.degree(),2), min(m[0] for m in d.monoms())
nopush={P:0,F:0,Kr:0,Kt:0}
def M_nopush(): pass
cases=[
 ('push off, c_a=0, no matter',grav,{**geom,P:0,F:0,Kr:0,ca:0}),
 ('push off, c_a>0, no matter',grav,{**geom,P:0,F:0,Kr:0}),
 ('push off, c_a=0, two dusts',grav+calm+bar,{**geom,P:0,F:0,Kr:0,ca:0,sw:0,yb:0}),
 ('push off, c_a>0, two dusts',grav+calm+bar,{**geom,P:0,F:0,Kr:0,sw:0,yb:0}),
 ('push on , c_a=0, no charge ',grav+push,{**geom,ca:0,rc:0,rb:0,sw:0,yb:0}),
 ('push on , c_a>0, no charge ',grav+push,{**geom,rc:0,rb:0,sw:0,yb:0}),
 ('push on , c_a=0, calm+dust ',allf,{**geom,ca:0,sw:0}),
 ('push on , c_a>0, calm+dust ',allf,{**geom,sw:0}),
 ('push on , c_a=0, 90 degrees, calm+dust',allf,{s_:1,c_:0,ca:0,sw:0}),
 ('push on , c_a>0, 90 degrees, calm+dust',allf,{s_:1,c_:0,sw:0}),
 ('push on , c_a=0, lam=0, calm+dust',allf,{**geom,ca:0,lam:0,sw:0}),
 ('push on , c_a>0, lam=0, calm+dust',allf,{**geom,lam:0,sw:0}),
]
for t,fl,rep in cases:
    a,z=n(fl,rep); print(f"  {t:44s} {str(a):>4s}   (of these at zero frequency: {sp.Rational(z,2)})")
print("\nKNOWN ANSWER push off, no matter:")
d=sub(['al','b3','ze'],{P:0,F:0,Kr:0,rc:0,rb:0,sw:0,yb:0}).det(); print("  w^2 =",sp.factor(sp.solve(sp.factor(d),w**2 if False else w)[-1]**2))
print("\nPUSH ON, no matter, leading order (terms F, P E dropped against k^2: they are 1e-12 of it):")
m=sub(['al','b3','ze','eta'],{rc:0,rb:0,sw:0,yb:0,F:0})
Kk=sp.Symbol('K_k',positive=True)   # Kr c^2 + (P/E) s^2
m2=m.copy()
# drop zeta-eta and zeta-zeta push terms and shift push term
iz,ie,ib,ia=2,3,1,0
m2[iz,ie]=m2[ie,iz]=0; m2[iz,iz]=m2[iz,iz].subs({P:0,Kr:0}); m2[ib,ib]=m2[ib,ib].subs({P:0}); m2[ia,iz]=m2[ia,iz].subs({P:0}); m2[iz,ia]=m2[iz,ia].subs({P:0})
sol=sp.solve(sp.together(m2.det()),w); w2=sp.simplify(sol[-1]**2)
cp=sp.Symbol('c_p'); 
Kk_expr=Kr*c_**2+P/E*s_**2
pred=k**2*lam*(2-(ca-cp))/((ca-cp)*(2+3*lam)); pred=pred.subs(cp,G8*P**2*c_**2/(2*k**2*Kk_expr))
print("  w^2 equals k^2 lam (2-c)/(c (2+3 lam)) with c = c_a - c_p, c_p = 8 pi G P^2 cos^2/(k^2 [Kr cos^2 + (P/E) sin^2]):",sp.simplify((w2-pred).subs(s_,sp.sqrt(1-c_**2)))==0)
print("  in halo units c_p = 2 (a0/(k c^2))^2 D^2 cos^2/[ D' cos^2 + (D/E) sin^2 ]")
import pickle; pickle.dump((sp.srepr(M),names),open('p1_matrix.pkl','wb'))
