"""Question 1 in numbers: all roots of the full 14 x 14 patch determinant at places of the halo, 160 digits, against the formula."""
import pickle, sympy as sp, mpmath as mp, numpy as np
from scipy.integrate import quad
from halo import *
mp.mp.dps=160
src,names=pickle.load(open('p1_matrix.pkl','rb')); M=sp.sympify(src)
syms=[sp.Symbol(x,positive=True) for x in 'k w lam c_a G8 rho_c rho_b P E K_r K_t F s c sw yb'.split()]
fM=sp.lambdify(syms,M,'mpmath')
def roots(par):
    """w^2 roots of det; polynomial in w^2 by exact interpolation at 160 digits, variables scaled"""
    k=par['k']; n=11
    def det(x):
        w=mp.sqrt(x)
        m=fM(*[mp.mpf(1) if q=='G8' else (w if q=='w' else par[q]) for q in 'k w lam c_a G8 rho_c rho_b P E K_r K_t F s c sw yb'.split()])
        drop=[]
        if par['rho_c']==0: drop+=['x1','x2','x3']
        if par['rho_b']==0: drop+=['z1','z2','z3']
        keep=[i for i,nm in enumerate(names) if nm not in drop]
        m=mp.matrix([[m[i,j] for j in keep] for i in keep])
        return mp.det(m)
    return det
def coef(det,scale,n):
    xs=[scale*mp.mpf(j-n//2) + scale/mp.mpf(3) for j in range(n+1)]
    A=mp.matrix(n+1,n+1); bb=mp.matrix(n+1,1)
    for i,x in enumerate(xs):
        bb[i]=det(x)
        for j in range(n+1): A[i,j]=(x/scale)**j
    return mp.lu_solve(A,bb)
def allroots(par,scale,n=10):
    co=coef(roots(par),scale,n); m=max(abs(z) for z in co)
    cs=[co[i] for i in range(n+1)]
    # strip vanishing leading / trailing
    while abs(cs[-1])<m*mp.mpf(10)**-120: cs.pop()
    z=0
    while abs(cs[0])<m*mp.mpf(10)**-120: cs.pop(0); z+=1
    r=mp.polyroots(cs[::-1],maxsteps=500,extraprec=400) if len(cs)>1 else []
    return z,[complex(x*scale) for x in r]
def patch(h,r,kk,ang,lam,ca,sw,rb=True):
    E=float(h.E(r));D=float(h.D(r));a=h.acc
    y=a*quad(lambda s:float(h.E(s)),r,h.r0,limit=400,points=[h.re,h.r1] if r<h.re else None)[0]
    Fi=quad(lambda e:float(Dof(e)),0,E,points=[min(0.08,E/2)])[0]
    v=dict(k=kk,lam=lam,c_a=ca,P=4*a*D,E=a*E,K_r=4*float(h.Dp(r)),K_t=4*D/E,F=4*a*a*Fi,rho_c=4*a*float(h.rho_c(r))/r**2,
           rho_b=4*a*float(h.rho_b(r))/r**2 if rb else 0.0,s=np.sin(ang),c=(0.0 if abs(ang-np.pi/2)<1e-12 else np.cos(ang)),sw=sw,yb=y)
    return {q:mp.mpf(float(x)) for q,x in v.items()},E,D
def cpush(h,r,kk,ang):
    E=float(h.E(r));D=float(h.D(r)); return 2*(h.acc/kk)**2*D*D*np.cos(ang)**2/(float(h.Dp(r))*np.cos(ang)**2+D/E*np.sin(ang)**2)
def rate(w2): 
    """1/yr from c^2/kpc^2"""
    return np.sqrt(abs(w2))*c/KPC*YR
for foot,a0 in FOOT.items():
    h=Halo(a0)
    print(f"\n=== {foot} ===   k r = 10 unless said; lam = 1e-3.  w^2 of the fastest root in units k^2 c^2; 'years' = 1/|w|")
    print("   'charge alone' = ordinary matter held (its own random motion holds it; as cold dust it would clump at about -4 pi G rho_b, push or no push)")
    print("   r/kpc  angle      c_p         c_a      w^2/k^2 (14x14, sw=0)  formula      14x14, sw=1    years    slow roots /(4 pi G rho_c): charge alone, all    growing: charge alone | with cold ordinary dust")
    for r,kr in ((1,10),(10,10),(50,10),(50,100),(72,10),(90,10),((h.r1+h.r0)/2,3000)):
        for deg in (0,45,80,90):
            ang=np.radians(deg); kk=kr/r; cp=cpush(h,r,kk,ang) if deg<90 else 0.0
            for ca in (0.0,cp/3 if cp>0 else 1e-13,1e-9):
                if deg in(45,80) and ca not in (0.0,1e-9): continue
                out=[]
                for sw in (0,1):
                    p,E,D=patch(h,r,kk,ang,1e-3,ca,sw)
                    ce=ca-cp if deg<90 else ca
                    sc=mp.mpf(4*h.acc/r**2)
                    z,rt=allroots(p,sc); rt=sorted(rt,key=lambda x:-abs(x)); out.append((z,rt))
                form=1e-3*(2-ce)/(ce*(2+3e-3)) if ce!=0 else float('inf')
                z,rt=out[0]; big=rt[0]; r2=out[1][1][0]
                rhoc=h.acc*float(h.rho_c(r))/r**2
                p2,_,_=patch(h,r,kk,ang,1e-3,ca,0,rb=False); z3,rt3=allroots(p2,sc)
                slow=[x.real for x in rt if abs(x)<0.2*kk**2]; slow3=[x.real for x in rt3 if abs(x)<0.2*kk**2]
                bigs = f"{big.real/kk**2:13.5e}" if abs(big)>1.5*kk**2 else "   none (inf) "
                if rhoc>0:
                    txt=f"{[f'{x/rhoc:.3g}' for x in slow3]}  {[f'{x/rhoc:.3g}' for x in slow]}"
                    g=f"{sum(x<-1e-9*rhoc for x in slow3)} | {sum(x<-1e-9*rhoc for x in slow)}"
                else: txt='no charge here'; g=f"0 | {sum(x<0 for x in slow)}"
                print(f"  {r:7.2f} {deg:4d}  {cp:10.3e}  {ca:10.3e}  {bigs}    {form:12.5e}   {r2.real/kk**2:12.5e}  {1/rate(big.real):9.3e}  {txt}   {g}")

    print("  tiny lam at r = 10 kpc, k r = 10, 45 degrees, c_a = 1e-9: extra root w^2/k^2 with the matter truly at rest (sw=0) and held by hand (sw=1)")
    for lam in (1e-3,1e-5,1e-6,1e-7,1e-9,1e-11,1e-13,1e-15):
        out=[]
        for sw in (0,1):
            p,_,_=patch(h,10.,1.,np.pi/4,lam,1e-9,sw,rb=True); z,rt=allroots(p,mp.mpf(4*h.acc/100))
            rt=[x for x in rt if abs(x-1)>1e-3]; big=max(rt,key=abs); out.append(big)
        print(f"     lam={lam:7.0e}   sw=0: {out[0].real:12.4e}   sw=1: {out[1].real:12.4e}   formula {lam*2/(1e-9*2):12.4e}")
