"""Blind repeat of SYN14: constants, the law, the lone-mass screen. Lengths Mpc, masses Msun, accelerations m/s^2."""
import numpy as np, os
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),*[".."]*4))
DATA=os.path.join(ROOT,"_external_data","syn14_warps")
G=6.6743e-11; MSUN=1.98892e30; MPC=3.0856776e22
GM=G*MSUN/MPC**2                       # Newton pull of 1 Msun at 1 Mpc, m/s^2
A0={"canonical":9.3603e-11,"alt":1.1312e-10}
NREACH=int(os.environ.get("SYN14R_N","8"))        # reach exponent
XI={8:{"canonical":1.29e4,"alt":1.17e4},10:{"canonical":1.05e4,"alt":9.5e3}}[NREACH]
OM,h100,Z=0.315,0.674,0.03             # cosmology of the parent action (NWT26)
def cscreen(foot): return 4.5*XI[foot]*(h100/2997.92458)**2*(OM*(1+Z)**3+1-OM)**(NREACH/2)
def W(y): return np.sqrt(0.25+1/y)-0.5
def lone(M,a0,c):
    """k(r)=g/g_Newton for one mass: q'=-c r^2 E/GM, E'=-W(g/a0) g, g=GM q/r^2, E->0 and q->0 together
    (the solution ends at a finite radius). Shooting on E at the inner edge, bisection."""
    from scipy.integrate import solve_ivp
    m=GM*M; L=((m/a0)**0.5/c)**(1/3); e0=np.sqrt(m*a0)      # E in units e0, u=r/L
    def F(q,u):
        g=m*max(q,0)/(u*L)**2; return 0.0 if g<=0 else W(g/a0)*g
    def rhs(t,y):
        u=np.exp(t); return [-c*L**3*e0/m*u**3*y[1], -F(y[0],u)*u*L/e0]
    e1=lambda t,y:y[0]-1e-9
    e2=lambda t,y:y[1]-1e-9
    e1.terminal=e2.terminal=True
    lo,hi=0.,60.; t0=np.log(1e-3)
    for it in range(60):
        mid=(lo+hi)/2; s=solve_ivp(rhs,[t0,3],[1,mid],events=[e1,e2],rtol=1e-9,atol=1e-12)
        if len(s.t_events[0]): hi=mid
        else: lo=mid
    u=np.exp(s.t); return u*L,np.clip(s.y[0],0,1),L,s.y[1][-1]
if __name__=="__main__":
    for f in A0:
        c=cscreen(f); print(f,"c per Mpc^2 %.4g"%c)
        for M in (1e9,1e10,1e11,1e12,1e13):
            r,k,L,d=lone(M,A0[f],c)
            print("M %.0e L %.3f Mpc E_end %.1e, ends at r/L %.2f; k at r/L=.1,.3,.6,1,1.5,2,2.5,3:"%(M,L,d,r[-1]/L),np.round(np.interp([.1,.3,.6,1,1.5,2,2.5,3],r/L,k,right=0),4))
