"""HFL5: the l = 2 part of the law's field around a flattened galaxy (HFL1's solver of the action's field; axis ratio 0.55, outer light factor 0.48 of HFL3's middle column, R_e 4.5 kpc, M_b 10^10.8), for the runs 'flat'.
U: the whole field of the law, no edge. B: the field of the stars and of the law's halo cut off at R_3 (z 0.5), at every time. python3 -B hfl5_flat.py -> cache/flat_<foot>.npz and a print"""
import os,sys,json; import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(HERE,"cache"); Q0=.55; G=4.30091e-6; A0={f:a*3.0856775814913673e13 for f,a in (("canonical",9.3603e-11),("alt",1.1312e-10))}; MB=10**10.8
def build(foot):
    sys.path.insert(0,os.path.join(HERE,"..","HFL1_halo_flattening")); import hfl1_law as H
    rM=np.sqrt(G*MB/A0[foot]); sh=H.Shape(H.Body([(1,4.5/rM,Q0,H.sersic(4))],outer=(3,.48)),laws="A"); g=sh.g; r=g.rc; U=5*(sh.PA*g.dc*sh.P[1]).sum(1)/g.dc.sum(); rho2=sh.eff["A"][1]; R3=json.load(open(os.path.join(HERE,"hfl5_layout.json")))[f"{foot}|main"][1][2]/rM
    # field of a density rho2(r) P2 inside R_3: Phi2 = -(4 pi/5) [ r^-3 Int_0^r rho2 s^4 ds + r^2 Int_r^R3 rho2 s^-1 ds ]   (rho2 carries G)
    def pois(rho): a,b=g.rf[:-1],g.rf[1:]; i4=rho*(b**5-a**5)/5; i1=rho*np.log(b/a); I=np.cumsum(i4)-i4/2; O=(np.cumsum(i1[::-1])[::-1]-i1/2); return -(4*np.pi/5)*(I/r**3+O*r**2)
    full=pois(rho2); cut=pois(np.where(r<R3,rho2,0)); w=(r*rM>20)&(r*rM<400); print(foot,"r_M %.2f R_3 %.1f r_M | the solver's own l = 2 field against the one rebuilt from its density, 20 to 400 kpc: largest difference %.1f per cent"%(rM,R3,100*abs(full/U-1)[w].max()),"residual %.1e"%sh.res)
    k=np.sqrt(G*MB*A0[foot]); s=np.geomspace(.5,4000,400); f=lambda P:np.interp(np.log(s/rM),np.log(r),P)*k
    np.savez(os.path.join(C,f"flat_{foot}.npz"),r=s,U=f(U),B=f(cut)); i=[np.argmin(abs(s-x)) for x in (30,70,150,300)]; print("   l = 2 potential at 30, 70, 150, 300 kpc over V^2 = sqrt(G M a0):  no edge",(f(U)[i]/k).round(4),"  cut at R_3",(f(cut)[i]/k).round(4))
def field(kind,foot):
    import mlx.core as mx
    Z=np.load(os.path.join(C,f"flat_{foot}.npz")); l=np.log(Z["r"]); p=Z[kind]; return dict(l0=float(l[0]),dl=float(l[1]-l[0]),n=len(l),phi=mx.array(p.astype(np.float32)),dphi=mx.array((np.gradient(p,l)/Z["r"]).astype(np.float32)))
def axis_np(seed):
    """short axis of the galaxy: the short axis of halo D at z 0.5 inside half of r_200, turned by 35 degrees in a random direction"""
    D=np.load(os.path.join(C,f"D_{seed}.npz")); x=(D["x"][2]-D["cen"][2]).astype(float); r=np.sqrt((x*x).sum(1)); y=x[r<.5*float(D["r5"])]; r=r[r<.5*float(D["r5"])]; w,v=np.linalg.eigh((y/r[:,None]).T@(y/r[:,None])); n=v[:,0]; t=np.random.default_rng(int(seed)+77).standard_normal(3); t-=n*(t@n); t/=np.sqrt(t@t); a=np.radians(35); return n*np.cos(a)+t*np.sin(a)
def axis(seed):
    import mlx.core as mx
    return mx.array(axis_np(seed).astype(np.float32))
if __name__=="__main__": [build(f) for f in ("canonical","alt")]
