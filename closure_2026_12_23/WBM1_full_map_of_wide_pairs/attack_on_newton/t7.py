from lib import *
from scipy.optimize import minimize
s,foot,kk=sys.argv[1:4]; D=draws(s); c=cat(s); K=int(D["n_draws"]); NA=6; VB=X.VB; nv=len(VB)-1
kick=D["kick"] if kk=="pub" else np.load(f"slow_{s}.npy")
z=np.digitize(D["gN"],X.ZG)-1; nz=len(X.ZG)-1; good=(z>=0)&(z<nz); pa=np.radians(np.tile(c["pa_deg"],K)); q=(1+X.ALPH)[:,None]/2*np.maximum(D["e"],.02)[None]**(X.ALPH[:,None]-1); sh=shape(D,foot); grid=np.arange(-.6,1.61,.2); C=np.zeros((len(grid),6,2,nz,NA,nb+1))
def ang(vE,vN,pa): return np.arccos(np.clip(abs(vE*np.sin(pa)+vN*np.cos(pa))/np.maximum(np.hypot(vE,vN),1e-12),0,1))
for i,x in enumerate(grid):
    co=D["orb"]*(1+x*sh)[:,None]+D["rest"]
    for j in(0,1):
        w=co if j==0 else co+kick; v=np.hypot(*w.T); ok=good&(v<D["lim"])&(v<6)&(v>.01); a=np.minimum((ang(w[ok,0],w[ok,1],pa[ok])/(np.pi/2)*NA).astype(int),NA-1); t=(z[ok]*NA+a)*nb+np.clip(((np.log(v[ok])-LFl[0])/(LFl[1]-LFl[0])).astype(int),0,nb-1)
        for m in range(6):
            h=np.bincount(t,q[m][ok],nz*NA*nb).reshape(nz,NA,nb); C[i,m,j,:,:,1:]=h.cumsum(2)/np.maximum(h.sum((1,2))[:,None,None],1e-9)
# real
S=np.load("WORK/wbaudit/blind/stars_%s.npz"%("near" if s=="U" else "far")); R=real(s)
if not np.all(S["source_id1"]==c["source_id1"]):
    o=np.argsort(S["source_id1"]); ix=o[np.searchsorted(S["source_id1"][o],c["source_id1"])]
else: ix=np.arange(len(R["vt"]))
assert np.all(S["source_id1"][ix]==c["source_id1"])&np.all(S["source_id2"][ix]==c["source_id2"])
g=lambda k:S[k][ix]
dE,dN=g("pmra2")-g("pmra1"),g("pmdec2")-g("pmdec1"); de=np.radians((g("dec1")+g("dec2"))/2); x,y=(g("ra2")-g("ra1"))*np.cos(de),g("dec2")-g("dec1"); pr=np.arctan2(x,y); 
print("pa check, max |sin diff|",np.max(abs(np.sin(pr-np.radians(c["pa_deg"])))))
a=np.minimum((ang(dE,dN,pr)/(np.pi/2)*NA).astype(int),NA-1); zr=np.digitize(R["gN"],X.ZG)-1; ok=(zr>=2)&(zr<8)&(R["vt"]<6); n=np.histogramdd(np.stack([zr[ok],a[ok],R["vt"][ok]],1),[np.arange(nz+1)-.5,np.arange(NA+1)-.5,VB])[0]
def at(i,j,m,al,lohi,sc):
    pass
def prob(A,al,sc,f):
    """al length nz"""
    i=int(np.clip(np.searchsorted(grid,A)-1,0,len(grid)-2)); u=(A-grid[i])/(grid[i+1]-grid[i]); e=np.clip((np.log(np.maximum(VB,1e-9)/sc)-LFl[0])/(LFl[1]-LFl[0]),0,nb); k=np.minimum(e.astype(int),nb-1); t=e-k; G=lambda B:B[...,k]*(1-t)+B[...,k+1]*t; P=np.zeros((nz,NA,nv))
    for b in range(2,8):
        j=int(min(al[b]/.5,4)); w=al[b]/.5-j; h=(1-u)*((1-w)*C[i,j,:,b]+w*C[i,j+1,:,b])+u*((1-w)*C[i+1,j,:,b]+w*C[i+1,j+1,:,b]); h=(1-f)*h[0]+f*h[1]; p=np.maximum(np.diff(G(h),axis=1),1e-9); P[b]=p/p.sum()
    return P
def like(P,mode):
    L=0
    if mode!="speed+angle":
        P=P.sum(1 if mode=="speed" else 2); m=n.sum(1 if mode=="speed" else 2)
    else: m=n
    return -(m[2:8]*np.log(np.maximum(P[2:8]/P[2:8].reshape(6,-1).sum(1).reshape((6,)+(1,)*(P.ndim-1)),1e-12))).sum()
def fit(mode,split,A=None):
    def un(p):
        al=np.full(nz,np.clip(p[0],0,2.49)); 
        if split: al[:6]=np.clip(p[4],0,2.49)
        return (np.clip(p[3],-.6,1.6) if A is None else A),al,p[1]*.05,np.clip(p[2]*.1,0,.9)
    return min((minimize(lambda p:like(prob(*un(p)),mode),[1.4,20.2,f0,a0,1.4],method="Nelder-Mead",options=dict(maxiter=3000,maxfev=3000,xatol=2e-3,fatol=2e-3,initial_simplex=None)) for f0,a0 in((2.5,.1),(4,.7))),key=lambda r:r.fun),un
for mode in("speed","speed+angle"):
    for sp in(False,True):
        r,un=fit(mode,sp); A,al,sc,f=un(r.x); r0=fit(mode,sp,0.0)[0].fun-r.fun; r1=fit(mode,sp,1.0)[0].fun-r.fun; hs=[fit(mode,sp,np.clip(A+d,-.6,1.6))[0].fun-r.fun for d in(-.3,.3)]
        P=prob(A,al,sc,f); pa_=P.sum(2); na=n.sum(2)
        print(s,foot,kk,mode,"al split" if sp else "one al","A %+.2f +- %.2f  al strong %.2f weak %.2f  s %.3f f %.2f  dlnL Newton %.1f boost %.1f"%(A,.3/np.sqrt(max(sum(hs),1e-3)),al[7],al[2],sc,f,r0,r1),flush=True)
print("angle counts weak real/model",np.round(na[2:6].sum(0)/ (pa_[2:6]*na[2:6].sum(1,keepdims=True)).sum(0),3)," strong",np.round(na[6:8].sum(0)/(pa_[6:8]*na[6:8].sum(1,keepdims=True)).sum(0),3))
