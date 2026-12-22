"""E7: spheres. The pressure law a medium at rest needs around a point mass, whether one law serves all masses, its radial stability, its mass. Rerun: python3 e7_law.py > e7_law.out
Units x = r/r_M, r_M = sqrt(GM/a0). f = medium mass/M: f(f+1) = x^2 (this is g_x^2 + g_x g_N = a0 g_N)."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, scipy.linalg as sl
G=4.30091e-6; ACC=1e6/3.0856775814913673e19
f=lambda x:-.5+np.sqrt(.25+x*x); fp=lambda x:x/np.sqrt(.25+x*x)
rho=lambda x:fp(x)/x**2                  # unit a0/(4 pi G r_M)
dp=lambda x:-rho(x)*(1+f(x))/x**2        # unit a0^2/(4 pi G r_M) per r_M
def cs2(x,h=1e-4): return dp(x)/((rho(x*(1+h))-rho(x*(1-h)))/(2*h*x))     # unit a0 r_M = sqrt(G M a0)
if __name__=="__main__":
    print("1. sound speed squared of the needed medium, units sqrt(G M a0), against x:"); X=np.array([.03,.1,.3,1,3,10,30,100]); print("   x   ",X); print("   cs2 ",np.round(cs2(X),4)); print("   rho ",["%.3g"%q for q in rho(X)])
    print("2. same density, different baryon mass (canonical a0): sound speed in km/s the law asks for")
    a0=9.3603e-11/ACC; xs=np.geomspace(1e-3,1e4,20001)
    for r0 in (1e4,1e5,1e6,1e7):
        o=[]
        for M in (1e7,1e8,1e9,1e10,1e11): rM=np.sqrt(G*M/a0); d=a0/(4*np.pi*G*rM)*rho(xs); x=np.exp(np.interp(-np.log(r0),-np.log(d),np.log(xs))); o.append((np.sqrt(cs2(x)*a0*rM),x*rM))
        print(f"   density {r0:.0e} Msun/kpc3:"," ".join(f"{c:7.1f} (r {r:6.1f} kpc)" for c,r in o),"  for M = 1e7 ... 1e11")
    print("3. radial stability with a rigid outer wall and the baryons held fixed (both help): least eigenvalue of  int cs2/(4 pi r^2 rho) m'^2 - G m^2/r^2,  m = 0 at both ends; negative = collapses")
    def lam(xe,n=1500,xi=1e-3):
        t=np.linspace(np.log(xi),np.log(xe),n+1); h=t[1]-t[0]; tm=(t[1:]+t[:-1])/2; r=np.exp(tm); K=cs2(r)/(r*r*rho(r))/r/h; d=K[:-1]+K[1:]; W=np.exp(-t[1:-1])*h   # m'^2 dr = (dm/dt)^2/r dt ; m^2/r^2 dr = m^2/r dt ; G = 4 pi G = consistent below
        return sl.eigh_tridiagonal(d/W,-K[1:-1]/np.sqrt(W[1:]*W[:-1]),select="i",select_range=(0,0))[0][0]-1
    for xe in (1,3,5.9,8,10,15,20,30,82): print(f"   edge at {xe:5.1f} r_M: {lam(xe):+.3f}")
    lo,hi=1.,1000.
    for _ in range(50): m=np.sqrt(lo*hi); lo,hi=(m,hi) if lam(m)>0 else (lo,m)
    print(f"   critical edge {lo:.2f} r_M; grid check {[round(lam(lo,n,xi),4) for n,xi in ((750,1e-3),(3000,1e-3),(1500,1e-4))]}")
    print("4. medium mass over baryon mass, and radius where the budget of 5.41 is used up:",f"x = {np.sqrt(5.41*6.41):.2f} r_M")
    for nm,a in (("canonical",9.3603e-11),("alt",1.1312e-10)):
        for M in (1e9,1e10,1e11): rM=np.sqrt(G*M/(a/ACC)); print(f"   {nm:9s} M {M:.0e}: r_M {rM:6.2f} kpc, budget ends {5.889*rM:6.1f} kpc, unstable beyond {lo*rM:6.1f} kpc, needed inside 1 Mpc {f(1000/rM):7.1f} M_b, flat speed {(G*M*a/ACC)**.25:.0f} km/s")
