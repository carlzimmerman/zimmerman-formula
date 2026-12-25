"""Question 2: least c_a and least lam for l = 0..4, both footings, with convergence."""
import sys
from modes import *
from scipy.integrate import cumulative_trapezoid
def yfun(h):
    """y(r)/c^2 from its value far outside"""
    r=np.concatenate([np.geomspace(1e-6,h.re,60001),np.linspace(h.re,h.r1,4001)[1:],np.linspace(h.r1,h.r0,4001)[1:]])
    I=cumulative_trapezoid(h.acc*h.E(r),r,initial=0); return lambda x: np.where(x<h.r0,I[-1]-np.interp(x,r,I),0.0)
def least_lam(h,l,n):
    m=Modes(h,l,n); y=yfun(h)(m.q); LL=l*(l+1); w=m.w
    a=2*h.acc**2*m.D*m.E*m.q**2-2*h.acc*h.rho_c(m.q)*y; b=-2*h.acc*h.rho_c(m.q)*y*LL/m.q**2
    S=m.fr.T@((w*a)[:,None]*m.fr)+m.f.T@((w*b)[:,None]*m.f)
    d=1/np.sqrt(m.M2); ev=np.linalg.eigvalsh(d[:,None]*S*d[None,:]); return ev[::-1]
if __name__=='__main__':
    for foot,a0 in FOOT.items():
        h=Halo(a0); print(f"\n=== {foot} ===  a0 r0/c^2 = {h.acc*h.r0:.4e}; y at the centre {float(yfun(h)(1e-6)):.4e} c^2")
        q=np.geomspace(1e-4,h.r0,200001); y=yfun(h)
        lhs=np.trapz(h.acc*h.D(q)*h.E(q)*q*q,q); rhs=np.trapz(h.rho_c(q)*y(q),q); print(f"   check Int P.E = Int rho y : ratio {lhs/rhs:.5f}")
        for l in range(5):
            t=[]
            for n in (100,200,400,800):
                sv,_=least_ca_nodes(h,l,n); t.append(sv[0])
            print(f"   l={l}  least c_a: "+"  ".join(f"{x:.5e}" for x in t)+f"   next ones (n=800): {sv[1]:.3e} {sv[2]:.3e} {sv[3]:.3e}")
        for l in range(5):
            t=[]
            for n in (100,200,400):
                ev=least_lam(h,l,n); t.append(ev[0])
            print(f"   l={l}  least lam: "+"  ".join(f"{x:.5e}" for x in t)+f"   positive directions of the bad form: {(ev>1e-6*max(ev[0],1e-30)).sum()} of {len(ev)}")
