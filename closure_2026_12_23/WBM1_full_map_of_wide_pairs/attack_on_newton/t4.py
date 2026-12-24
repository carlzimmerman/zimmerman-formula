from lib import *
from scipy.optimize import minimize
import warnings; warnings.simplefilter("ignore")
def Md(D): return D["gN"]*(np.asarray(D["sk"],float)*H.KAU)**2/H.G/H.MSUN
edges=np.array([.46,.9,1.1,1.3,1.5,1.7,2.0,2.4,4.4]); VB=X.VB
def slope(s,strong):
    D=draws(s); R=real(s); Mm,Mr=Md(D),Md(R); cut=9.36e-11*10**.5; sd=D["gN"]>cut if strong else np.ones(len(Mm),bool); sr=R["gN"]>cut if strong else np.ones(len(Mr),bool)
    q=(1+X.ALPH)[:,None]/2*np.maximum(D["e"],.02)[None]**(X.ALPH[:,None]-1); v0=np.hypot(*(D["orb"]+D["rest"]).T); v1=np.hypot(*(D["orb"]+D["rest"]+D["kick"]).T); ii=np.digitize(Mm,edges)-1; ir=np.digitize(Mr,edges)-1; C=np.zeros((8,6,2,nb+1)); n=np.zeros((8,len(VB)-1)); lm=np.zeros(8)
    for b in range(8):
        for j,v in enumerate((v0,v1)):
            ok=(ii==b)&(v<D["lim"])&(v>.01)&(v<6)&sd; t=np.clip(((np.log(v[ok])-LFl[0])/(LFl[1]-LFl[0])).astype(int),0,nb-1)
            for m in range(6): C[b,m,j,1:]=np.bincount(t,q[m][ok],nb).cumsum()
        k=(ir==b)&sr; n[b]=np.histogram(R["vt"][k&(R["vt"]<6)],VB)[0]; lm[b]=np.log(Mr[k]/1.4).mean()
    C/=C[...,-1:]
    def P(b,al,sc,f):
        e=np.clip((np.log(np.maximum(VB,1e-9)/sc)-LFl[0])/(LFl[1]-LFl[0]),0,nb); j=int(min(al/.5,4)); a=al/.5-j; c=(1-a)*C[b,j]+a*C[b,j+1]; c=(1-f)*c[0]+f*c[1]; p=np.maximum(np.diff(np.interp(e,np.arange(nb+1),c)),1e-9); return p/p.sum()
    def L(p,pf=None,fs=True):
        pw=p[4]*.1 if pf is None else pf
        return -sum((n[b]*np.log(P(b,np.clip(p[0],0,2.49),np.clip(p[1]*.05*np.exp(pw*lm[b]),.5,1.6),np.clip(p[2]*.1+(p[3]*.1*lm[b] if fs else 0),0,.95)))).sum() for b in range(8))
    out={}
    for fs in(False,True):
        r=min((minimize(lambda p:L(p,None,fs),[1.5,20.4,f,0,-.3],method="Nelder-Mead",options=dict(maxiter=4000,maxfev=4000,xatol=1e-3,fatol=1e-3)) for f in(2,5)),key=lambda r:r.fun); pb=r.x[4]*.1
        r0=[minimize(lambda p:L(p,pb+d,fs),r.x[:4],method="Nelder-Mead",options=dict(maxiter=3000,xatol=1e-3,fatol=1e-3)).fun-r.fun for d in(-.05,.05)]; z=minimize(lambda p:L(p,0.0,fs),r.x[:4],method="Nelder-Mead",options=dict(maxiter=3000,xatol=1e-3,fatol=1e-3)).fun-r.fun
        out[fs]=pb; print(s,"strong" if strong else "close","hidden share free in mass" if fs else "one hidden share","p %.3f +- %.3f  dlnL(p=0) %.1f  al %.2f s %.3f f %.2f slope %.2f"%(pb,.05/np.sqrt(max(sum(r0),1e-3)),z,r.x[0],r.x[1]*.05,r.x[2]*.1,r.x[3]*.1),flush=True)
slope(sys.argv[1],sys.argv[1][0]!="c")
