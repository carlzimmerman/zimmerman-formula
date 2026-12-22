"""SHO39: pull of a gas layer, done with a continuous profile and exact ring formulas (replaces the stepped rings of s39_phys.py and s39_ord.py, whose thin reference was wrong).
Sigma(R) is piecewise linear through the data radii; its values are found so that the THIN layer reproduces SPARC's own gas pull; the same Sigma is then given its thickness. s39_gas.py test | make K"""
import os,sys,numpy as np
from scipy.special import ellipk,ellipe,erfinv
from scipy.optimize import nnls
import s39_fit as F, s39_vars as W
H=os.path.dirname(os.path.abspath(__file__)); G=W.G; NQ=8; QZ=np.sqrt(2)*erfinv((np.arange(NQ)+.5)/NQ)
def ring(R,a,z,d):
    """inward pull per unit G m at radius R in the plane of the tracer, ring radius a, height difference z, averaged over the ring's own width d.
    The part that changes sign at a = R, (R-a)/((R-a)^2+z^2)/(pi R), is averaged over the width exactly; the rest is smooth (a logarithm) and taken at the middle"""
    u=R-a; p=(R+a)**2+z*z; zz=np.maximum(z*z,(.18*d)**2); m=np.clip(4*a*R/((R+a)**2+zz),0,1-1e-14)
    s=u/(u*u+z*z+1e-300); av=-.5*(np.log((u-d/2)**2+z*z+1e-300)-np.log((u+d/2)**2+z*z+1e-300))/d
    c=2*R*ellipe(m)/(np.pi*R*np.sqrt(p)); return (ellipk(m)-ellipe(m)*(1+0*u))/(np.pi*R*np.sqrt(p))+(ellipe(m)*(1-(a*a-R*R+z*z)/(u*u+z*z+1e-300))/(np.pi*R*np.sqrt(p))-c*s)*np.where(np.abs(u)+z>1e-9,1,0)+c*av
def grid(R,thin):
    Ro=R[-1]*1.6; n=int(np.clip(Ro/(thin/2.5),400,3000)); e=np.linspace(0,Ro,n+1); return (e[1:]+e[:-1])/2,np.diff(e)
def hats(R,r):
    """columns: hat functions of the nodes R on the fine grid r; flat inside the first node, falling exponentially beyond the last (length R_last / 5)"""
    B=np.array([np.interp(r,R,np.eye(len(R))[i]) for i in range(len(R))]).T; o=r>R[-1]; B[o]=0; B[o,-1]=np.exp(-(r[o]-R[-1])/(R[-1]/5)); return B
def matrix(R,h,c,thin):
    """pull at R of each hat, Msun/pc^2 -> (km/s)^2/kpc; h: layer width at the nodes (0 = thin), averaged over source and tracer with factor c"""
    r,dr=grid(R,thin); w=2*np.pi*r*dr*1e6*G; hz=np.sqrt(thin**2+(c*np.interp(r,R,h))**2) if h is not None else np.full(len(r),thin); g=np.zeros((len(R),len(r)))
    for q in QZ: g+=ring(R[:,None],r[None],hz[None]*q,dr[None])/NQ
    return (g*w)@hats(R,r)
def invert(R,g,thin,lam=.03):
    """Sigma >= 0 at the nodes whose thin layer gives the pull g, lightly smoothed"""
    B=matrix(R,None,1.,thin); n=len(R); y=g*R; A=B*R[:,None]; ref=max(np.sqrt((y**2).mean()),1e-9); s0=max(abs(y).max()/max(np.abs(A).sum(1).max(),1e-9),1e-6)
    if n>=3: D=np.zeros((n-2,n)); i=np.arange(n-2); D[i,i],D[i,i+1],D[i,i+2]=1,-2,1; A=np.vstack([A,lam*ref/s0*D]); y=np.concatenate([y,np.zeros(n-2)])
    cn=np.maximum(np.linalg.norm(A,axis=0),1e-30); return nnls(A/cn,y,maxiter=300*n)[0]/cn,B
thinof=lambda R:max(.02,.003*R[-1])
def make(n):
    f=os.path.join(H,"cache","gas2_"+n+".npz")
    if os.path.exists(f): return
    import s39_ord as O
    x=F.NM[n]; R=x["R"]; t=thinof(R); g=x["g"]/R; s,B=invert(R,g,t); o=dict(sig=s,thin=B@s); y=dict(x,gas=s)
    for v in (8,10,12): h=O.height(y,float(v)); o[f"h{v}"]=h; o[f"d{v}"]=matrix(R,h,np.sqrt(2),t)@s-B@s
    h=o["h10"]; o["dhalf"]=matrix(R,h/2,np.sqrt(2),t)@s-B@s; o["ddouble"]=matrix(R,2*h,np.sqrt(2),t)@s-B@s; np.savez(f,**o)
if __name__=="__main__":
    if sys.argv[1]=="test":
        from scipy.special import i0e,i1e,k0e,k1e
        sys.path.insert(0,os.path.join(H,"..","SHO23_disc_field_kappa")); import sho23_solver as S
        def show(lab,q): print("    "+lab,np.round(q[[0,1,2,len(q)//2,-1]],3))
        Rd,S0,b=3.,50.,4.
        for pro in ("exponential disc (peaked centre)","Kuzmin disc (flat centre)"):
            Sg=(lambda q:S0*np.exp(-q/Rd)) if pro[0]=="e" else (lambda q:S0*(1+(q/b)**2)**-1.5)
            for lab,R in (("40 radii",np.linspace(.5,18,40)),("9 radii",np.linspace(1.,17,9))):
                y=R/2/Rd; ex=np.pi*G*S0*1e6*(R/Rd)*(i0e(y)*k0e(y)-i1e(y)*k1e(y)) if pro[0]=="e" else 2*np.pi*G*S0*1e6*b*b*R/(R*R+b*b)**1.5; t=thinof(R); k=R<12; s,B=invert(R,ex,t); print(pro+", "+lab+": rows at the first three radii, the middle one and the last inside 12 kpc")
                show("thin pull of the true profile over the exact formula",((B@Sg(R))/ex)[k]); show("Sigma recovered over the true one",(s/Sg(R))[k])
                for hh in (.3,.9):
                    g=S.Grid(.02,1200.,260,110); M=g.mass(lambda q,z:1e6*Sg(q)*np.exp(-z*z/2/hh**2)/np.sqrt(2*np.pi)/hh); ref=g.gplane(g.newton(M),R); mine=ex+(matrix(R,np.full(len(R),hh),1.,t)-B)@s; e=abs(mine-ref)[k]/ex[k]; show(f"layer {hh} kpc, change of the pull: SHO23's solver",(ref/ex-1)[k]); show("                                   here         ",(mine/ex-1)[k]); print(f"    largest difference {e.max():.3f} of the pull, beyond the second radius {e[2:].max():.3f}")
    else:
        for n in F.names("ABX")[int(sys.argv[2])::8]: make(n)
