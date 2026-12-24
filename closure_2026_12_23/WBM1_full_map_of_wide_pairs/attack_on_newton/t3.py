from lib import *
def Md(D): return D["gN"]*(np.asarray(D["sk"],float)*H.KAU)**2/H.G/H.MSUN
for s in("U","R"):
    D=real(s); M=Md(D); z=np.digitize(D["gN"],X.ZG)-1
    print(s,"median Mtot, sep, dist, by gN bin:",[(b,round(np.median(M[z==b]),2),round(float(np.median(D["sk"][z==b])),1),int(np.median(D["d"][z==b]))) for b in range(2,8)])
edges=np.array([.46,.9,1.1,1.3,1.5,1.7,2.0,2.4,4.4])
from scipy.optimize import minimize
# histogram fit of scale in each mass bin with common al,f ; close pairs, whole sample as one zone
VB=X.VB
def hist(v,w): return np.histogram(v,np.concatenate([[0],np.exp(LFl)]) ,weights=w)[0]
def run(s,sel_r,sel_d,lab):
    D=draws(s); R=real(s); Mm,Mr=Md(D),Md(R); res=[]
    q=(1+X.ALPH)[:,None]/2*np.maximum(D["e"],.02)[None]**(X.ALPH[:,None]-1)
    v0=np.hypot(*(D["orb"]+D["rest"]).T); v1=np.hypot(*(D["orb"]+D["rest"]+D["kick"]).T); ii=np.digitize(Mm,edges)-1; ir=np.digitize(Mr,edges)-1; C=np.zeros((8,6,2,nb+1)); n=np.zeros((8,len(VB)-1))
    for b in range(8):
        for j,v in enumerate((v0,v1)):
            ok=(ii==b)&(v<D["lim"])&(v>.01)&(v<6)&sel_d; t=np.clip(((np.log(v[ok])-LFl[0])/(LFl[1]-LFl[0])).astype(int),0,nb-1)
            for m in range(6): C[b,m,j,1:]=np.bincount(t,q[m][ok],nb).cumsum()
        n[b]=np.histogram(R["vt"][(ir==b)&sel_r&(R["vt"]<6)],VB)[0]
    C/=C[...,-1:]
    def P(b,al,sc,f):
        e=np.clip((np.log(np.maximum(VB,1e-9)/sc)-LFl[0])/(LFl[1]-LFl[0]),0,nb); j=int(min(al/.5,4)); a=al/.5-j; c=(1-a)*C[b,j]+a*C[b,j+1]; c=(1-f)*c[0]+f*c[1]; p=np.diff(np.interp(e,np.arange(nb+1),c)); p=np.maximum(p,1e-9); return p/p.sum()
    def ll(b,p,fb=None): return -(n[b]*np.log(P(b,np.clip(p[0],0,2.49),p[2],np.clip(p[1],0,.9)))).sum()
    out=[]; 
    # common al, per-mass f and scale
    def tot(al,ret=False):
        L=0; o=[]
        for b in range(8):
            if n[b].sum()<80: o.append(None); continue
            r=minimize(lambda p:ll(b,[al,p[0]*.1,p[1]*.05]),[3,20.4],method="Nelder-Mead",options=dict(xatol=1e-2,fatol=1e-2)); sc=r.x[1]*.05
            pr=[minimize(lambda p:ll(b,[al,p[0],sc+d]),[r.x[0]*.1],method="Nelder-Mead",options=dict(xatol=1e-3,fatol=1e-2)).fun-r.fun for d in(-.03,.03)]
            L+=r.fun; o.append((int(n[b].sum()),round(edges[b],2),round(sc,3),round(.03/np.sqrt(max(sum(pr),1e-3)),3),round(np.clip(r.x[0]*.1,0,.9),2)))
        return (L,o)
    best=min((tot(al)+(al,) for al in(1.0,1.5,2.0)),key=lambda t:t[0]); print(s,lab,"al",best[2]); [print("    N,Mlow,scale,err,f",x) for x in best[1] if x]
import warnings; warnings.simplefilter("ignore")
for s in sys.argv[1:]:
    D=draws(s); R=real(s)
    if s[0]=="c": run(s,R["sk"]>0,D["sk"]>0,"close pairs")
    else: run(s,R["gN"]>9.36e-11*10**.5,D["gN"]>9.36e-11*10**.5,"wide, g>3a0")
