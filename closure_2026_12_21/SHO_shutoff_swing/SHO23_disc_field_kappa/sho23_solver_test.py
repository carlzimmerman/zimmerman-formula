"""SHO23 solver controls: point mass, Plummer, thin Kuzmin disc (closed form), residuals; table of idealised exponential discs. MUTATE: mu = x/(1+x) replaced by x/(1+x^2)^0.5 in the solver."""
import sys, numpy as np, sho23_solver as S
MUT="MUTATE" in sys.argv[1:2]; bad=0
if MUT: S.LAW["simple"]=(lambda x:x/np.sqrt(1+x*x),S.nu_s)
def chk(n,ok):
    global bad; bad+=not ok; print(f"  {'PASS' if ok else 'FAIL'}  {n}")
print("1. KNOWN SOLUTIONS (largest relative error of g)"); a0=1e-10/S.ACC
for nr,nt in ((160,48),(320,96)):
    g=S.Grid(0.02,3000,nr,nt); r=np.geomspace(1,30,12)
    M=np.zeros((nr,nt)); M[0]=0.5e9*g.dc; e=[]
    for nm,P in (("nonlinear",g.aqual(M,a0)),("quasi-linear",(g.qumond(M,a0),0,0))):
        gN=S.G*1e9/r**2; x=abs(g.gplane(P[0],r)/(S.nu_s(gN/a0)*gN)-1).max(); e.append(x); chk(f"{nr}x{nt} point mass, {nm}: {x:.1e} (limit 2e-3), residual {P[1]:.1e}",x<2e-3)
    M=g.mass(lambda R,z:3e9/(4*np.pi)*(1+R*R+z*z)**-2.5)
    for nm,P in (("nonlinear",g.aqual(M,a0)),("quasi-linear",(g.qumond(M,a0),0,0))):
        gN=S.G*1e9*r/(r*r+1)**1.5; x=abs(g.gplane(P[0],r)/(S.nu_s(gN/a0)*gN)-1).max(); chk(f"{nr}x{nt} Plummer sphere, {nm}: {x:.1e} (limit 2e-3)",x<2e-3)
    for y in (3.0,0.03):                                             # Kuzmin, a = 2 kpc, zero thickness: mass put in the plane cells
        a=2.0; m=y*a0*a*a/S.G; F=lambda q:m*(1-a/np.sqrt(q*q+a*a)); M=np.zeros((nr,nt)); M[:,-1]=np.diff(F(g.rf))/2; r2=a*np.geomspace(.5,8,12)
        gR=S.G*m*r2/(r2**2+a*a)**1.5; ex=S.nu_s(S.G*m/(r2**2+a*a)/a0)*gR; rd=S.nu_s(gR/a0)*gR
        for nm,P in (("nonlinear",g.aqual(M,a0)),("quasi-linear",(g.qumond(M,a0),0,0))):
            x=abs(g.gplane(P[0],r2)/ex-1).max(); chk(f"{nr}x{nt} Kuzmin disc G M/(a^2 a0) = {y}, {nm}: {x:.1e} (limit 1e-2; round relation is off by {abs(rd/ex-1).max():.2f})",x<1e-2)
if not MUT:
    print("\n2. EXPONENTIAL DISCS: circular speed with the true field over the round relation, per cent (nonlinear | quasi-linear)")
    q=np.array([.5,1,1.5,2,3,4,6]); print("  2 pi G S0/a0  h_z/R_d   R/R_d = "+"".join(f"{x:>13g}" for x in q))
    for y in (30,3,0.3,0.03):
        for h in (.05,.1,.2):
            g=S.Grid(.01,1000); s0=y*a0/(2*np.pi*S.G); M=g.mass(lambda R,z:s0*np.exp(-R-z/h)/(2*h)); PN=g.gplane(g.newton(M),q); al=S.nu_s(PN/a0)*PN
            A,res,it=g.aqual(M,a0); Q=g.qumond(M,a0); f=lambda P:100*(np.sqrt(np.maximum(g.gplane(P,q),0)/al)-1)
            print(f"  {y:10g}  {h:7g}               "+"".join(f"{u:+6.1f}|{v:+6.1f}" for u,v in zip(f(A),f(Q))))
print(f"  {bad} fail"); sys.exit(1 if bad else 0)
