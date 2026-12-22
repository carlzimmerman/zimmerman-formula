"""R7: the disc's drag tips a cold extra component into its plane (mechanism: Tremaine and Ostriker 1998, astro-ph/9812145). Set A only; exploration.
Extra mass: M_c(<r) = [nu(g_s/a0) - 1] M_b(<r), g_s = G M_b(<r)/r^2 (the law on the enclosed baryons), REAL mass, conserved shell by shell. A share w(r) of each shell lies in the disc plane as rings of thickness eta r, the rest stays a round shell.
Pull = Newton of the baryons + Newton of rings and shells. Nothing else. u = settling time / age:
  orb    u = t_orb H0 / x0                      a fixed number of orbits
  stream u = t_orb H0 / (4 f_h f_d x0)          their eq. 14: f_h, f_d shares of extra matter and baryons in the pull at r; x0 = 1 / (4 orbits needed at f_h f_d = 1/4)
  lump   u = (r / r0)^2 (V / 100) / (2 f_d)     their eq. 16: lumps of one mass; r0 at V = 100 km/s and f_d = 1/2
w = 1 - exp(-1/u) (constant rate) or 1/(1+u^2)
Second family, state "act": same u at the data radii, but the settled state is the action's own field, as in the frozen rule."""
import os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[L,os.path.join(L,"E4_cold_dark_energy")]; sys.dont_write_bytecode=True; os.chdir(L)
import s39_try as Y, s39_fit as F, e4_score as E
from scipy.special import ellipk,ellipe
S=E.S; G=S.G; H0=67.4; A0=E.A0; Z4=("clean","clean inside","beyond","all"); QZ=np.array([.0,.253,.524,.842,1.282,1.96])
def ring(R,r,z):
    """in-plane pull (inwards positive) at R of a ring of unit mass, radius r, height z"""
    a=(R+r)**2+z*z; b=(R-r)**2+z*z; m=4*R*r/a; return G/(np.pi*R*np.sqrt(a))*(ellipk(m)+(R*R-r*r-z*z)/b*ellipe(m))
_c={}
def ing(n):
    if n in _c: return _c[n]
    q=np.load(os.path.join(L,"cache","r7_"+n+".npz")); R=q["R"]; e=np.exp(np.linspace(np.log(.05*R[0]),np.log(60*R[-1]),701)); r=np.sqrt(e[1:]*e[:-1]); lf=np.log(q["rf"])
    Mb=np.array([np.exp(np.interp(np.log(e),lf[1:],np.log(np.maximum(M[1:],1e-3)))) for M in q["Mb"]]); gs=G*Mb/e**2; nu=S.nu_s(gs[:,None]/A0[None,:,None]); Mc=(nu-1)*Mb[:,None]; dM=np.maximum(np.diff(Mc,axis=2),0)
    c=lambda a:np.sqrt(a[...,1:]*a[...,:-1]); fd=c(1/nu); V=np.sqrt(c(nu*gs[:,None]*e)); o=dict(R=R,r=r,dM=dM,fd=fd,V=V,torb=2*np.pi*r/V*H0/1e3,M0=Mc[:,:,0])
    sh=np.clip((np.log(R)[:,None]-np.log(e[:-1]))/np.diff(np.log(e)),0,1)*G/R[:,None]**2; o["S"]=sh                       # round shells: only what lies inside R
    _c[n]=o; return o
def D(n,eta):
    o=ing(n); k=("D",eta)
    if k not in o: o[k]=np.mean([ring(o["R"][:,None],o["r"][None],np.maximum(eta*z,.01)*o["r"][None]) for z in QZ],axis=0)
    return o[k]
def uvar(kind,x0,r,V,fd,torb):
    if kind=="orb": return torb/x0
    if kind=="stream": return torb/(4*np.maximum(fd*(1-fd),1e-4)*x0)
    if kind=="lump": return (r/x0)**2*(V/100)/(2*fd)
    if kind.startswith("pow"): return r/(x0*(V/100)**float(kind[3:]))                 # switch radius r0 (V/100)^p
    raise KeyError(kind)
FORM=dict(rate=lambda u:-np.expm1(-1/np.maximum(u,1e-9)),sq=lambda u:1/(1+u*u),one=lambda u:np.ones_like(u),zero=lambda u:np.zeros_like(u))
def drag(kind,x0,form,eta):
    def p(q,R,n):
        o=ing(n); w=FORM[form](uvar(kind,x0,o["r"],o["V"],o["fd"],o["torb"])); return q["gN"]+np.einsum("ijk,nk->ijn",o["dM"]*(1-w),o["S"])+np.einsum("ijk,nk->ijn",o["dM"]*w,D(n,eta))+o["M0"][:,:,None]*G/R**2
    return tab(p)
SG=np.array([.02,.05,.1,.15,.2,.3,.4,.5,.6,.7,.8,.9,1.])                    # opening of the belt: matter at radius r spread evenly in sin(latitude) between -s and s; s = 1 is a round shell
def B(n):
    """(len(SG), radii, shells): in-plane pull of a shell of unit mass whose orbit planes are tipped into a belt of opening s, distance from the centre kept (their drag keeps energy and size of the orbit)"""
    o=ing(n)
    if "B" not in o:
        c=(np.arange(32)+.5)/32; R=o["R"][:,None]; r=o["r"][None]; o["B"]=np.array([np.mean([ring(R,r*np.sqrt(1-(s*b)**2),r*np.sqrt((s*b)**2+.015**2)) for b in c],axis=0) for s in SG])
    return o["B"]
def belt(kind,x0,form):
    """one constant: opening s everywhere (kind 'fixed') or s = 1 - w(u) by the settling time"""
    def p(q,R,n):
        o=ing(n); s=np.full_like(o["dM"],x0) if kind=="fixed" else 1-FORM[form](uvar(kind,x0,o["r"],o["V"],o["fd"],o["torb"]))*np.ones_like(o["dM"]); s=np.clip(s,SG[0],1); k=np.clip(np.searchsorted(SG,s)-1,0,len(SG)-2); t=(s-SG[k])/(SG[k+1]-SG[k]); b=B(n); v=np.zeros(o["dM"].shape[:2]+(len(o["R"]),))
        for m in range(len(SG)-1): u=(k==m)*o["dM"]; v+=np.einsum("ijk,nk->ijn",u*(1-t),b[m])+np.einsum("ijk,nk->ijn",u*t,b[m+1])
        return q["gN"]+v+o["M0"][:,:,None]*G/R**2
    return tab(p)
def act(kind,x0,form):
    def p(q,R,n):
        g=E.rnd(q); V=np.sqrt(R*g); fd=np.minimum(q["gN"]/g,1); w=FORM[form](uvar(kind,x0,R,V,fd,2*np.pi*R/V*H0/1e3)); s=E.sph(q,R); return q["gN"]+w*(q["act"]-q["gN"])+(1-w)*(S.nu_s(s/E.AA)-1)*s
    return tab(p)
def tab(p):
    def f(x):
        q=E.z(x); g=E.rnd(q); v=p(q,q["R"][None,None],x["n"]); ok=(v>0)&(g>0); return np.where(ok,np.log(np.where(ok,v,1)/np.where(ok,g,1)),x["T"])
    return f
if __name__=="__main__":
    # checks: ring formula against a sum over points; w = 0 gives the lead's round cloud; a flat-curve disc (M ~ r) pulls like its sphere
    t=(np.arange(200000)+.5)/200000*2*np.pi
    for R,r,z in ((1.,2.,.1),(3.,2.,.2),(2.,2.,.3)): print("ring",R,r,z,ring(R,r,z)/G,np.mean((R-r*np.cos(t))/(R*R+r*r-2*R*r*np.cos(t)+z*z)**1.5))
    e=np.exp(np.linspace(np.log(1e-3),np.log(1e4),4001)); rr=np.sqrt(e[1:]*e[:-1]); print("flat-curve disc, pull over G M/R^2 (thickness 0, .1, .3):",[round(float((ring(1.,rr,max(h,1e-9)*rr+1e-12)*np.diff(e)).sum()/G),3) for h in (.02,.1,.3)])
    import s39_settle as RS; m=0
    for n in F.names("A")[:12]: x=F.NM[n]; a=drag("orb",.02,"zero",.1)(x); b=RS.tab(lambda x_,q,r:0*r)(x) if hasattr(RS,"tab") else E.tab(lambda q,R:q["gN"]+(S.nu_s(E.sph(q,R)/E.AA)-1)*E.sph(q,R))(x); k=F.C.used(x); m=max(m,np.abs(a-b)[:,:,k].max())
    m2=max(np.abs(belt("fixed",1.,"sq")(F.NM[n])-drag("orb",1,"zero",.1)(F.NM[n]))[:,:,F.C.used(F.NM[n])].max() for n in F.names("A")[:12]); print("largest difference between a belt of opening 1 and round shells:",m2)
    print("largest difference in ln g between w = 0 here and the lead's round cloud, 12 galaxies:",m)
