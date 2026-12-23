"""SYN23 blind repeat, reading H: each galaxy with its halo is one stiff ball; forces equal and opposite (energy of two overlapping round balls). Path run back exactly from today.
python3 -B rp_H.py <can|alt> [cases...] -> parts/H_<ft>_<case>.json ; python3 -B rp_H.py textbook"""
from rp_S import *
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
def pairforce(mA,mB):
    """pull between two round balls at distance d, from U(d) = Int dM_B(s) <Phi_A over a shell of radius s about B>"""
    ph=pot(mA); u=np.concatenate([[0],np.geomspace(.02,2900,6000)]); f=np.interp(np.log(np.maximum(u,.02)),LR,ph)*u; Q=CubicSpline(u,np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(u))])); k=np.concatenate([[mB[0]],np.diff(mB)]); s=np.concatenate([[R[0]/2],np.sqrt(R[1:]*R[:-1])]); j=k>0; k,s=k[j],s[j]
    d=np.geomspace(3,1400,500); U=np.array([(k*(Q(a+s)-Q(abs(a-s)))/(2*a*s)).sum() for a in d]); return CubicSpline(d,U).derivative()
def path(F,M1,M2,vs,turns=1):
    red=1/M1+1/M2; rhs=lambda t,y:np.r_[y[3:],-red*F(np.linalg.norm(y[:3]))*y[:3]/np.linalg.norm(y[:3])]
    ev=lambda t,y:y[:3]@y[3:]
    s=solve_ivp(rhs,(0,-14000/TU),np.r_[X0,V0*vs],method="DOP853",rtol=1e-10,atol=1e-9,dense_output=True,events=ev); d=[np.linalg.norm(y[:3]) for y in s.y_events[0]]; far=[i for i in range(1,len(d)) if d[i]>d[i-1]]
    return s.sol,(s.t_events[0][far[turns-1]] if len(far)>=turns else None),d
def run(ft,case,o,bodies=None,ns=96000,dt=2.,seed=5,t0=None,turns=1):
    vs=1+o.get("dv",0)/np.hypot(VR0,VT0); D_=400.
    for _ in range(1 if bodies else 12):
        if bodies: mA,mB=bodies; rt=None
        else:
            bM,bC,hM,hC,rt=setup(ft,o,D_)
            if o.get("R3both"): hM=m_halo(ft,o.get("mn","mw"),bM,R3only=True); hC=m_halo(ft,o.get("cn","cl"),bC,R3only=True)
            mA,mB=hM+m_ball(bM,R),hC+m_ball(bC,R)
        F=pairforce(mA,mB); M1,M2=mA[-1],mB[-1]; sol,t,ds=path(F,M1,M2,vs,turns); capped=False
        if t0 is not None: t=t0
        if t is None: t=-10000/TU; capped=True
        Dn=np.linalg.norm(sol(t)[:3]); 
        if abs(Dn-D_)<.05 or bodies: break
        D_=.5*(D_+Dn) if o.get("R3both") is None else Dn
    f=M2/(M1+M2); g=np.random.default_rng(seed); s,v,w=make_stars(pot(mA),ns,g,o.get("beta",0.)); BA,BB=Ball(lambda r:np.interp(r,R,mA)*np.minimum(1,(r/R[0])**3)),Ball(lambda r:np.interp(r,R,mB)*np.minimum(1,(r/R[0])**3))
    n=int(np.ceil(-t*TU/dt)); h=-t/n; y=sol(t); s=np.ascontiguousarray(s-f*y[:3]); v=v-f*y[3:]
    PU=[]
    def acc(t):
        d=sol(t)[:3]; a=np.zeros_like(s); BA.pull(-f*d,s,None,a); BB.pull((1-f)*d,s,None,a)
        if o.get("plus"):   # H+: far stars take the disc's own push = the stiff ball's acceleration minus the Clouds' plain pull at the disc's place
            q=np.linalg.norm(d); g_=np.zeros((1,3)); BB.pull((1-f)*d,np.ascontiguousarray(-f*d[None]),None,g_); push=F(q)/M1*d/q-g_[0]; a+=push; PU.append([t*TU,q,float(np.linalg.norm(push)),float(push@d/q)])
        return a
    a=acc(t)
    for i in range(n): v+=h/2*a; s+=h*v; a=acc(t+(i+1)*h); v+=h/2*a
    z=sol(0); x,u=s+f*z[:3],v+f*z[3:]; bd=-f*(z[3:]-y[3:]); I=dict(ft=ft,case=case,M1=M1,M2=M2,rt=rt,start_D=float(np.linalg.norm(y[:3])),t0=float(t*TU),turning_points=[float(q) for q in ds[:4]],capped=capped,disc_gain=[float(np.linalg.norm(bd))]+lb(bd),start_speed=float(np.linalg.norm(y[3:]))); I.update(table(x,u,w)); hf=[drift(x[k::2],u[k::2],w[k::2]) for k in(0,1)]; I["star_noise"]=float(np.linalg.norm(hf[0]-hf[1])/2); I["vector_40_120"]=drift(x,u,w).tolist()
    I["push_last"]=PU[-1:]; np.savez(f"{SCR}/H_{ft}_{case}.npz",x=x,v=u,w=w); json.dump(I,open(f"{P}/H_{ft}_{case}.json","w")); print(ft,case,{k:I[k] for k in("start_D","t0","capped","rt","M1","M2","disc_gain","3d_40_120","s22_40_120","gc_40_120","sun_40_120","3d_80_120","star_noise")},flush=True); return I
HC=dict(CASE,plus=dict(plus=1),R3both=dict(R3both=1)); del HC["seed2"],HC["far13"]
if __name__=="__main__":
    np.seterr(all="ignore"); a=sys.argv[1:]
    if a[0]=="textbook": run("can","textbook",{},(hern(1e12,35.,300.),hern(1.5e11,17.,100.)),t0=-2000/TU); run("can","textbook_wide",{},(hern(1e12,30.,400.),hern(1.5e11,17.,150.)),t0=None)
    elif a[0]=="plus":
        for ft in a[1:]: run(ft,"plus",HC["plus"]); run(ft,"plus_seed2",HC["plus"],seed=6); [run(ft,"plus_"+c,dict(CASE[c],plus=1)) for c in ("cl_hi","cl_lo","v_hi","v_lo","mw_hi","mw_lo")]
    else:
        for c in (a[1:] or HC): run(a[0],c,HC[c])
        if not a[1:]: run(a[0],"seed2",{},seed=6); run(a[0],"turn2",{},turns=2)
