"""smooth enclosed masses and gas surface density (own inversion), halos (NFW, Burkert, squeezed NFW)"""
from ripfit import *
from scipy.special import ellipk,ellipe
from scipy.optimize import nnls,least_squares
import pickle
Gn=4.30091e-6  # kpc (km/s)^2 / Msun
def ringV2(R,a,eps):
    """V^2 per unit ring mass at R (vector) from rings radius a (vector), softening eps"""
    R=R[:,None];a=a[None,:]; p=(R+a)**2+eps**2; m=4*a*R/p; m=np.minimum(m,1-1e-12); K=ellipk(m);E=ellipe(m); q=(R-a)**2+eps**2
    # Phi=-(2G/pi) K/sqrt(p); analytic radial derivative
    dKdm=(E-(1-m)*K)/(2*m*(1-m)); dm=4*a/p-4*a*R*2*(R+a)/p**2
    dPhi=-(2*Gn/np.pi)*(dKdm*dm/np.sqrt(p)-K*(R+a)/p**1.5)
    return R*dPhi
def fullfile(name): return np.atleast_2d(np.loadtxt(os.path.join(GIV,"sparc_data",name+"_rotmod.dat")))
def tents(nodes,a):
    T=np.zeros((len(a),len(nodes)))
    for j in range(len(nodes)):
        e=np.zeros(len(nodes)); e[j]=1; T[:,j]=np.interp(a,nodes,e,right=0)
    return T
def invert(r,v2,Rd,wt=None,lam=0.03,rext=1.3):
    """non-negative surface density (Msun/kpc^2) at nodes that gives v2(r)"""
    nodes=np.r_[0,r,r[-1]*rext]; amax=nodes[-1]; a=np.linspace(0,amax,1201); a=0.5*(a[1:]+a[:-1]); da=a[1]-a[0]
    eps=max(0.1*Rd,1.5*da); K=ringV2(r,a,eps); T=tents(nodes,a); M=2*np.pi*a[:,None]*da*T      # mass per ring per node height
    Aq=K@M; sc=np.max(np.abs(v2))+1e-9; s0=sc/np.max(Aq.sum(1))
    Am=Aq*s0/sc; y=v2/sc; n=len(nodes); D=np.diff(np.eye(n),2,axis=0)*lam*0.3
    x,_=nnls(np.vstack([Am,D]),np.r_[y,np.zeros(len(D))],maxiter=2000)
    return nodes,x*s0,Aq@(x*s0)
def cum(nodes,sig,r):
    a=np.linspace(0,max(nodes[-1],r.max()),4001); s=np.interp(a,nodes,sig,right=0); f=2*np.pi*a*s; c=np.r_[0,np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(a))]
    return np.interp(r,a,c)
def build(g):
    d=fullfile(g["name"]); d=d[d[:,0]>0]; r=d[:,0]; vg2=d[:,3]*abs(d[:,3])
    if np.all(vg2==0): nodes,sig,fitv=np.r_[0,r],np.zeros(len(r)+1),vg2
    else: nodes,sig,fitv=invert(r,vg2,g["Rd"])
    # stars from the listed light (L/pc^2 -> 1e6 per kpc^2)
    sb=d[:,6]*1e6; no=np.r_[0,r]; ss=np.r_[sb[0]*min(np.exp(r[0]/g["Rd"]),3),sb]
    return dict(rf=r,gn=nodes,gs=sig,gfit=fitv,gv2=vg2,sn=no,ss=ss,vb2=d[:,5]*abs(d[:,5]),vd2=d[:,4]*abs(d[:,4]))
def Mb(g,m,r,ms=1.,mg=1.):
    return ms*0.5*cum(m["sn"],m["ss"],r)+mg*cum(m["gn"],m["gs"],r)+ms*0.7*np.interp(r,m["rf"],m["vb2"]*m["rf"]/Gn,left=0)
H0=0.0732
def mnfw(x): return np.log1p(x)-x/(1+x)
def r200(V200): return V200/(10*H0)   # kpc, H0 in km/s/kpc
def MNFW(r,V200,c):
    R=r200(V200); return V200**2*R/Gn*mnfw(c*r/R)/mnfw(c)
_MB={}
def mbgrid(g,m,ms,mg):
    k=(g["name"],round(ms,6),round(mg,6))
    if k not in _MB:
        q=np.geomspace(1e-5*g["r"][0],30*g["r"][-1],3000); v=np.maximum(Mb(g,m,q,ms,mg),1.); _MB[k]=(np.log(q),v)
    return _MB[k]
def MACh(r,V200,c,g,m,nu=1.0,ms=1.,mg=1.):
    """squeezed halo mass inside r: r_i M_i(r_i) = r_f [M_b(r_f)+M_h(r_i)], partial squeeze nu"""
    M200=V200**2*r200(V200)/Gn; ri=np.geomspace(1e-3*r[0],20*r[-1],600); lg,vg_=mbgrid(g,m,ms,mg); mb=lambda q:np.interp(np.log(q),lg,vg_)
    fb=min(0.16,mb(np.array([1e3*r[-1]]))[0]/M200) if M200>0 else .16
    Mt=MNFW(ri,V200,c); Mh=(1-fb)*Mt; rf=ri.copy()
    for _ in range(40):
        q=Mt/(mb(rf)+Mh); rn=ri*(1+nu*(q-1)); rn=np.maximum(rn,1e-3*ri); rf=0.5*rf+0.5*rn
    rf=np.maximum.accumulate(rf)+1e-12*np.arange(len(rf))
    return np.exp(np.interp(np.log(r),np.log(rf),np.log(Mh)))
def Mburk(r,V0,rc):
    x=r/rc; f=lambda x:0.5*np.log1p(x*x)+np.log1p(x)-np.arctan(x); return V0**2*rc/Gn*f(x)/f(1.0)
def fit_halo(g,m,kind,ms=1.,mg=1.):
    b=np.maximum(bary(g,ms,mg),1e-3); r=g["r"]; e=np.hypot(g["e"],0.04*g["V"])
    def vh2(p):
        if kind=="nfw": M=MNFW(r,np.exp(p[0]),np.exp(p[1]))
        elif kind.startswith("ac"): M=MACh(r,np.exp(p[0]),np.exp(p[1]),g,m,float(kind[2:]),ms,mg)
        else: M=Mburk(r,np.exp(p[0]),np.exp(p[1]))
        return Gn*M/r
    def res(p):
        v=np.sqrt(b+vh2(p)); q=(v-g["V"])/e
        if kind=="burk": pr=[(p[1]-np.log(4*g["Rd"]))/1.0]
        else:
            h=.732; M200=np.exp(p[0])**2*r200(np.exp(p[0]))/Gn; c0=10**(0.905-0.101*np.log10(M200*h/1e12)); pr=[(p[1]-np.log(c0))/(0.11*np.log(10)),(p[0]-np.log(100))/3]
        return np.r_[q,pr]
    p0=[np.log(g["V"].max()*0.9),np.log(8.) if kind!="burk" else np.log(4*g["Rd"])]
    s=least_squares(res,p0,diff_step=1e-3,max_nfev=40)
    if kind.startswith("ac"):
        for f in (0.5,0.25):
            s2=least_squares(res,[p0[0]+np.log(f),np.log(5.)],diff_step=1e-3,max_nfev=40)
            if s2.cost<s.cost: s=s2
    return s.x,vh2(s.x),2*s.cost
if __name__=="__main__":
    import time
    G=load(); MM=pickle.load(open("mass.pkl","rb")); H=pickle.load(open("halos.pkl","rb")); t0=time.time()
    for kind in ("ac1.0","ac0.6"):
        H[kind]={g["name"]:fit_halo(g,MM[g["name"]],kind) for g in G}
        ch=np.array([H[kind][g["name"]][2] for g in G]); cn=np.array([H["nfw"][g["name"]][2] for g in G])
        print(kind,"chi2 sum %.0f, nfw %.0f; without the 10 worst: %.0f, %.0f"%(ch.sum(),cn.sum(),np.sort(ch)[:-10].sum(),np.sort(cn)[:-10].sum()),[G[i]["name"] for i in np.argsort(cn-ch)[:6]],"V200",np.round(np.quantile([np.exp(H[kind][g["name"]][0][0]) for g in G],[.1,.5,.9])),"%.0fs"%(time.time()-t0),flush=True)
    pickle.dump(H,open("halos.pkl","wb"))
