# EGR1 post hoc check by the lead (written AFTER the numbers; not gated; changes no word).
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Purpose: a second, independent route to the flag in NUM_RESULT.md. The numbers agent linearised the full
# Euler-Lagrange system with every background derivative its own symbol. This script instead takes the second
# variation of the Lagrangian with the cold density eliminated by the lock (rho = -(m/K) S), freezes the
# coefficients and reads the symbol: variables (theta, P, Phi), plane waves exp(sigma t + i k x).
# Run: python3 egr1_posthoc_flagcheck.py > egr1_posthoc_flagcheck.out
import sympy as sp
K,sig,k,om=sp.symbols('K sigma k omega')
tht,thx,thxx,thxxx,thtx,P,Phi,Phix=sp.symbols('tht thx thxx thxxx thtx P Phi Phix')
m=sp.Function('m'); W=sp.Function('W'); c=sp.Function('c')
S=tht+thx**2/2+Phi
L=m(thxx)*S**2/(2*K)+P*(thtx+thx*thxx+Phix)-W(P)-Phix**2/(2*K)-c(P)*thxxx**2/2
jets=[tht,thx,thxx,thxxx,thtx,P,Phi,Phix]
field=[0,0,0,0,0,1,2,2]
I=sp.I
fac=lambda s,q:[s,I*q,-q**2,-I*q**3,I*s*q,1,1,I*q]
H=sp.hessian(L,jets)
fp=fac(sig,k); fm=fac(-sig,-k)
M=sp.zeros(3,3)
for a in range(8):
    for b in range(8):
        M[field[a],field[b]]+=H[a,b]*fm[a]*fp[b]
det=sp.expand(M.det())
# name the background values
m0,m1,m2,W2,c0,c1,c2,Sb=sp.symbols('m0 m1 m2 W2 c0 c1 c2 Sb')
rep={sp.Derivative(m(thxx),(thxx,2)):m2,sp.Derivative(m(thxx),thxx):m1,m(thxx):m0,
     sp.Derivative(W(P),(P,2)):W2,sp.Derivative(W(P),P):sp.Symbol('W1'),
     sp.Derivative(c(P),(P,2)):c2,sp.Derivative(c(P),P):c1,c(P):c0}
det=sp.expand(det.subs(rep))
d=sp.expand(det.subs(sig,om*k**2)); p=sp.Poly(d,k)
lead=sp.factor(p.LC()); print('degree',p.degree()); print('leading coeff:',lead)
sol=sp.solve(sp.Eq(p.LC(),0),om**2)
print('omega^2 =',[sp.simplify(s) for s in sol])
claim=-(W2-K)*c0+(c1**2-c0*c2/2)*thxxx**2
print('difference from the flag formula:',[sp.simplify(s-claim) for s in sol])
# law-keyed c = lam*(W''-K) with the law's W: threshold near the edge
lam,a0,u=sp.symbols('lam a0 u',positive=True)
D=K*u*(2-u)/(1-u)**2   # u = K|P|/a0
dP=a0/K
c_=lam*D; c1_=sp.diff(c_,u)/dP; c2_=sp.diff(c_,u,2)/dP**2
thr2=sp.simplify(D*c_/(c1_**2-c_*c2_/2))
print('threshold^2 (theta_xxx^2 above which omega^2 > 0):',sp.factor(thr2))
print('series at u->0:',sp.series(thr2,u,0,3))
# mean / law off, constant c, sigma = s k leading behaviour
d2=sp.expand(det.subs({c1:0,c2:0,W2:K,thx:0}).subs(sig,sp.Symbol('s')*k)); p2=sp.Poly(d2,k)
print('law off constant c: degree',p2.degree(),'leading',sp.factor(p2.LC()))
