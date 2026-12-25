"""HBM4 second program: line templates, widths, and the line likelihood of one spectrum on a (u, sig, rt) table."""
import load as ld, numpy as np, pandas as pd, os
from scipy.special import ndtr
import ctypes, warnings
warnings.filterwarnings('ignore',message='.*encountered in matmul')  # false alarms of this numpy build on this chip; results are checked finite
KERN=ctypes.CDLL(os.path.join(ld.WORK,'kern.so')); PHI=ndtr((np.arange(1002)+.5)/200).astype('f4')
from scipy.interpolate import CubicSpline
SP=11/np.sqrt(8*np.log(2)); P=pd.read_csv(os.path.join(ld.PK,'gas_profile.csv')); PX,PW=P.x.values,P.w.values; KP=(P.w*P.X).sum()
RHO=np.array([1.,0.659,0.165])
SPEC={'std':dict(du=2.,ns=11,nr=12,dlnV=0.06,nI=30,sub=(4,3,4)),'fine':dict(du=1.5,ns=17,nr=18,dlnV=0.04,nI=45,sub=(4,3,4))}
def nodes(sp):
    c=SPEC[sp]; return np.arange(0,300+1e-9,c['du']),np.linspace(4,12,c['ns']),np.linspace(0.02,1.46,c['nr'])

def ring_bins(u,rt,edges):
    """share of the light, and of light x cos(phi), in the bins, for a disc of rings (exact in phi)"""
    A=np.maximum(u*(1-np.exp(-PX/rt)),1e-9)[:,None]; z=np.clip(edges[None]/A,-1,1)
    F=PW@(0.5+np.arcsin(z)/np.pi); H=PW@(-np.sqrt(1-z*z)/np.pi); return np.diff(F),np.diff(H)

def templates(sp,cache=True):
    fn=os.path.join(ld.WORK,f'templates_{sp}.npz')
    if cache and os.path.exists(fn): z=np.load(fn); return {k:z[k] for k in z.files}
    U,S,R=nodes(sp); vb=np.arange(-400,401.); ed=np.arange(-400.5,401.); vf=np.arange(-300,301.)
    B0=np.zeros((len(U),len(R),801)); B1=B0.copy()
    for i,u in enumerate(U):
        for k,r in enumerate(R): B0[i,k],B1[i,k]=ring_bins(u,r,ed)
    T0=np.zeros((len(U),len(S),len(R),601),'f4'); T1=T0.copy(); WA=np.zeros(T0.shape[:3]); WC=WA.copy()
    def gk(s2): s2=s2-1/12; return np.exp(-0.5*(vf[:,None]-vb[None])**2/s2)/np.sqrt(2*np.pi*s2)
    vh=np.arange(0,341.)
    def gh(s2): s2=s2-1/12; return np.exp(-0.5*(vh[:,None]-vb[None])**2/s2)/np.sqrt(2*np.pi*s2)
    def width(X):
        pk=X.max(-1); ab=X>=0.5*pk[...,None]; n=X.shape[-1]-1-ab[...,::-1].argmax(-1); n=np.minimum(n,X.shape[-1]-2)
        y0=np.take_along_axis(X,n[...,None],-1)[...,0]; y1=np.take_along_axis(X,n[...,None]+1,-1)[...,0]
        return 2*(vh[n]+(y0-0.5*pk)/(y0-y1))
    for j,s in enumerate(S):
        g=gk(s*s+SP*SP).T; T0[:,j]=B0@g; T1[:,j]=B1@g
        WA[:,j]=width(B0@gh(s*s+SP*SP).T); WC[:,j]=width(B0@gh(s*s).T)
    t=dict(T0=T0,T1=T1,WA=WA,WC=WC); 
    if cache: np.savez(fn,**t)
    return t

def interp_matrix(x):
    """4-point Lagrange weights from the 1 km/s grid (-300..300) to x"""
    n=np.clip(np.floor(x).astype(int)+300,1,598); t=x-(n-300); M=np.zeros((len(x),601)); r=np.arange(len(x))
    M[r,n-1]+=-t*(t-1)*(t-2)/6; M[r,n]+=(t+1)*(t-1)*(t-2)/2; M[r,n+1]+=-(t+1)*t*(t-2)/2; M[r,n+2]+=(t+1)*t*(t-1)/6
    return M

def window(v,f,cz): return (np.abs(v-cz)<=250)&np.isfinite(f)
def cov(ix):
    l=np.abs(ix[:,None]-ix[None]); return np.where(l<3,RHO[np.minimum(l,2)],0.)

AG,AW=np.polynomial.legendre.leggauss(3)
def lnlike(v,f,cz,sig_tot,tm,detail=False):
    """ln of the line likelihood on the table, integrated over flux (>0), baseline, centre, lopsidedness"""
    T0,T1=tm['T0'],tm['T1']; shp=T0.shape[:3]; T0=T0.reshape(-1,601); T1=T1.reshape(-1,601); nt=len(T0)
    m=window(v,f,cz); x=v[m]-cz; y=f[m]; ix=ld.chan_index(v)[m]
    Ci=np.linalg.inv(cov(ix)*sig_tot**2); B=np.stack([np.ones_like(x),x/250.],1); CB=Ci@B; Pm=Ci-CB@np.linalg.solve(B.T@CB,CB.T)
    g=Pm@y; scale=1/sig_tot; Pf=Pm.astype('f4')
    nw=shp[1]*shp[2]; split=int(np.searchsorted(np.arange(shp[0])*(300/(shp[0]-1)),190))*nw   # wider lines touch the window's edge: finer steps
    def quad(cs,s0,s1):
        q=[]
        for c in cs:
            S=interp_matrix(x-c).T.astype('f4'); X0=T0[s0:s1]@S; X1=T1[s0:s1]@S; Y0=X0@Pf
            q.append((np.einsum('ij,ij->i',Y0,X0),np.einsum('ij,ij->i',Y0,X1),np.einsum('ij,ij->i',X1@Pf,X1)))
        return np.array(q,dtype='f8')
    cn,cwi=np.linspace(-40,40,5),np.linspace(-40,40,17); qn,qw=quad(cn,0,split),quad(cwi,split,nt); In,Iw=CubicSpline(cn,np.eye(5)),CubicSpline(cwi,np.eye(17))
    q0=np.concatenate([qn[2],qw[8]],1)
    def tt(c,sel):
        lo=sel<split; o=np.zeros((3,len(sel),len(c)))
        o[:,lo]=np.einsum('cl,lqt->qtc',In(c),qn[:,:,sel[lo]]); o[:,~lo]=np.einsum('cl,lqt->qtc',Iw(c),qw[:,:,sel[~lo]-split]); return o
    def ty(c,sel):
        A=np.stack([g@interp_matrix(x-ci) for ci in c],1).astype('f4'); return (T0[sel]@A).astype('f8'),(T1[sel]@A).astype('f8')
    # coarse pass, a in 5 values
    cc=np.arange(-40,41,2.); allt=np.arange(nt); y0,y1=ty(cc,allt); t00,t01,t11=tt(cc,allt); best=np.full((nt,),-np.inf); cb=np.zeros(nt); z1=np.zeros(nt)
    def val(y0,y1,t00,t01,t11,a):
        n=t00+2*a*t01+a*a*t11; z=(y0+a*y1)/np.sqrt(n); return z,n
    for a in (-.4,-.2,0,.2,.4):
        z,n=val(y0,y1,t00,t01,t11,a); L=np.where(z>0,0.5*z*z,0); k=L.argmax(1); b=L[allt,k]; u=b>best; best[u]=b[u]; cb[u]=cc[k[u]]
    top=best.max(); keep=np.where(best>top-45)[0]; near=np.where(best>top-12)[0]
    out=np.full(nt,-60.)
    # peak widths: centre from the template's own slope, a from t11
    dT=np.gradient(T0[near],axis=1); S=interp_matrix(x).T.astype('f4'); XD=dT@S; tdd=np.einsum('ij,ij->i',XD@Pf,XD)
    Z=np.sqrt(2*top); sc=np.sqrt(q0[0,near]/tdd)/Z; sa=np.sqrt(q0[0,near]/np.maximum(q0[2,near],1e-6*q0[0,near]))/Z
    hc=min(2.,0.6*sc.min()); ha=min(.125,0.6*sa.min())
    # the centre trades against a, so the range is that of all good templates plus a generous margin
    lo=max(-40,cb[near].min()-12*sc.max()-4); hi=min(40,cb[near].max()+12*sc.max()+4)
    nc=int(np.ceil((hi-lo)/hc))+1; cf=np.linspace(lo,hi,nc); wc=np.full(nc,(hi-lo)/(nc-1)); wc[[0,-1]]/=2
    na=int(np.ceil(1/ha))+1; af=np.linspace(-.5,.5,na); wa=np.exp(-.5*(af/.25)**2); wa[[0,-1]]/=2; wa/=wa.sum()
    f=lambda z:np.ascontiguousarray(z,dtype='f4'); p=lambda z:z.ctypes.data_as(ctypes.c_void_p)
    fa,fw,fc=f(af),f(wa),f(wc)
    for s in range(0,len(keep),4000):
        sel=keep[s:s+4000]; arr=[f(z) for z in (*ty(cf,sel),*(tt(cf,sel)*scale**-2))]; arr[0]*=1/scale; arr[1]*=1/scale; o=np.zeros(len(sel))
        KERN.marg(*[p(z) for z in arr],len(sel),nc,p(fa),p(fw),na,p(fc),ctypes.c_float(top),p(PHI),p(o)); out[sel]=np.log(np.maximum(o,1e-300))
    out=out.reshape(shp).astype('f4')
    if detail: return out,dict(z=Z,nc=nc,na=na,keep=len(keep),top=top)
    return out
