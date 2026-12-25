"""Second program: tools. Own finder. Paths with 5, 7, 9 numbers are nested, so one Cholesky factor gives all three chi squares."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k,"1")
import sys; sys.dont_write_bytecode=True
import numpy as np; np.seterr(all="ignore")   # the Mac matrix library raises false alarms
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,"../../..")); OUT=os.path.join(ROOT,"_external_data/wbm15_second")
LINE,FIRM=13.8,9.2; MED=2*np.log(2)

def build():
    """padded arrays (star, visit), visits in order of time; pairs with both stars; saved once"""
    P=[dict(np.load(os.path.join(OUT,"visits_%d.npz"%i))) for i in range(3)]; V={k:np.concatenate([p[k] for p in P]) for k in P[0]}
    o=np.lexsort((V["t"],V["sid"])); V={k:(v[o] if len(v)==len(o) else v) for k,v in V.items()}
    z=dict(np.load(os.path.join(ROOT,"_external_data/wbm_shared/pairs.npz"))); a,b=z["U_main|source_id1"],z["U_main|source_id2"]; have=np.unique(V["sid"]); q=np.isin(a,have)&np.isin(b,have); keep=np.isin(V["sid"],np.r_[a[q],b[q]]); dup=np.r_[False,(np.diff(V["sid"])==0)&(np.diff(V["t"])==0)]; print("visits",len(keep),"of stars whose partner is missing",(~keep).sum(),"doubled rows",dup.sum()); keep&=~dup; V={k:(v[keep] if len(v)==len(keep) else v) for k,v in V.items()}
    ids,st,cnt=np.unique(V["sid"],return_index=True,return_counts=True); m=cnt.max(); N=len(ids); row=np.repeat(np.arange(N),cnt); col=np.arange(len(row))-st[row]
    A=dict(ids=ids,cnt=cnt); A["ok"]=np.zeros((N,m),bool); A["ok"][row,col]=True
    for k in ("t","s","c","f","w","e","n","ss","multi","blend"):
        A[k]=np.zeros((N,m),V[k].dtype if V[k].dtype==bool else float); A[k][row,col]=V[k]
    A["e"][~A["ok"]]=1.
    g=np.diff(A["t"],axis=1,prepend=-99)*365.25>10; A["blk"]=np.cumsum(g&A["ok"],1)-1; A["blk"][~A["ok"]]=0
    i,j=(np.minimum(np.searchsorted(ids,x),N-1) for x in (a,b)); ok=(ids[i]==a)&(ids[j]==b)
    S=dict(np.load(os.path.join(ROOT,"_external_data/wbm11/stars.npz"))); p=np.flatnonzero(ok); A["pair"]=p; A["i"],A["j"]=i[p],j[p]
    for k in ("phot_g_mean_mag","pmra","pmdec","pmra_error","pmdec_error","parallax","ruwe","ra","dec"):
        x=np.full(N,np.nan); x[i[ok]]=S["U|%s1"%k][ok]; x[j[ok]]=S["U|%s2"%k][ok]; A["S_"+k]=x
    np.savez(os.path.join(OUT,"visits_padded.npz"),**A); return A

def load(real=False):
    """without real=True the positions stay out"""
    z=np.load(os.path.join(OUT,"visits_padded.npz")); A={k:z[k] for k in z.files if real or k!="w"}
    d=(np.diff(A["t"],axis=1)*365.25*1440<1)&A["ok"][:,1:]&A["ok"][:,:-1]; two=np.zeros_like(A["ok"]); two[:,1:]|=d; two[:,:-1]|=d; A["ok"]&=~two; A["e"][two]=1.; A["cnt"]=A["ok"].sum(1)      # two rows for one crossing: neither is used (choice)
    o=np.argsort(A["cnt"],kind="stable"); N=len(o); inv=np.empty(N,int); inv[o]=np.arange(N); A={k:(v if k in ("pair","i","j") else v[o]) for k,v in A.items()}; A["i"],A["j"]=inv[A["i"]],inv[A["j"]]      # stars in order of visits, saves time
    if real: A["w"]=np.where(A["ok"],A["w"],0.)
    return A

def design(A):
    t,s,c=A["t"],A["s"],A["c"]; return np.stack([s,c,t*s,t*c,A["f"],t*t/2*s,t*t/2*c,t**3/6*s,t**3/6*c],-1)

def chain(X,w,iv):
    """factor and reduced data: chi squares for 5, 7, 9 numbers"""
    Y=X*iv[...,None]; M=np.matmul(np.swapaxes(Y,1,2),X); b=np.einsum("nvi,nv->ni",Y,w); d=np.sqrt(np.einsum("nii->ni",M)); M=M/d[:,:,None]/d[:,None]+1e-11*np.eye(9); L=np.linalg.cholesky(M); z=np.linalg.solve(L,(b/d)[...,None])[...,0]; y=(iv*w*w).sum(1); q=np.cumsum(z*z,1); return L,z,d,y,y-q[:,4],y-q[:,6],y-q[:,8]

def solve(L,z,d,k):
    return np.linalg.solve(np.swapaxes(L[:,:k,:k],1,2),z[:,:k,None])[...,0]/d[:,:k]

def D_of(c5,c7,c9,nu):
    """fall from 5 to 7 numbers, F ratio with 2 and nu freedoms, as a chi square of 2 freedoms (exact)"""
    return nu*np.log1p(np.maximum(c5-c7,0)/np.maximum(c9,1e-12))

def finder(X,w,e,ok,rounds=3,full=False):
    """extra error s per visit from the scatter around the 9-number path; visits more than 5 widths off are dropped (at most a tenth). Choice: not in the rules."""
    n=len(w); use=ok.copy(); e2=e*e; s2=np.zeros(n)
    for r in range(rounds):
        iv=use/(e2+s2[:,None]); L,z,d,*_=chain(X,w,iv); p=solve(L,z,d,9); res=w-np.einsum("nvi,ni->nv",X,p); a=np.where(use,np.abs(res),np.nan); wd=1.4826*np.nanmedian(a,1); s2=np.maximum(wd**2-np.nanmedian(np.where(use,e2,np.nan),1),0)
        q=np.where(ok,np.abs(res)/np.sqrt(e2+s2[:,None]),0); lim=np.maximum(5,np.sort(q,1)[:,::-1][np.arange(n),(ok.sum(1)//10)]); use=ok&(q<=lim[:,None])
    nu=use.sum(1)-9
    # exact: chi square of the 9-number path = its freedoms; fixed point on log
    for r in range(5):
        iv=use/(e2+s2[:,None]); L,z,d,y,c5,c7,c9=chain(X,w,iv); mean=nu/np.maximum((iv).sum(1),1e-12)*use.sum(1)/np.maximum(nu,1)   # typical variance now
        s2=np.maximum(s2+(c9/nu-1)*mean,0)
    iv=use/(e2+s2[:,None]); L,z,d,y,c5,c7,c9=chain(X,w,iv); p7=solve(L,z,d,7); o=dict(D=D_of(c5,c7,c9,nu),Dc=D_of(c5,c7,c9,nu)+D_of(c7,c9,c9,nu),nu=nu,s=np.sqrt(s2),use=use,p7=p7,p5=solve(L,z,d,5),chi=c9/nu)
    Li=np.linalg.inv(L[:,:7,:7]); C=np.einsum("nki,nkj->nij",Li,Li)/d[:,:7,None]/d[:,None,:7]; o["cb"]=C[:,5:7,5:7]
    if full: p9=solve(L,z,d,9); o["r9"]=np.where(ok,w-np.einsum("nvi,ni->nv",X,p9),0); Lj=np.linalg.inv(L); T=np.einsum("nij,nvj->nvi",Lj,X/d[:,None]); o["lev"]=(T**2).sum(-1)*iv; o["r5"]=np.where(ok,w-np.einsum("nvi,ni->nv",X[...,:5],o["p5"]),0)
    return o

def firm(X,w,e,o,blk,idx,k):
    """D with every block of visits left out in turn, smallest; k = noise factor of the star"""
    m=np.full(len(w),np.nan)
    for a in idx:
        iv=o["use"][a]/(e[a]**2+o["s"][a]**2); nb=blk[a].max()+1; q=np.unique(blk[a][o["use"][a]]); IV=np.stack([np.where(blk[a]==b,0,iv) for b in q]); _,_,_,_,c5,c7,c9=chain(np.broadcast_to(X[a],(len(q),)+X[a].shape),np.broadcast_to(w[a],(len(q),len(iv))),IV); m[a]=(D_of(c5,c7,c9,(IV>0).sum(1)-9)/k[a]).min()
    return m

def bins(G): return np.searchsorted(np.quantile(G,np.arange(.1,.95,.1)),G)
def middle(D,b): return np.array([np.median(D[b==i])/MED for i in range(10)])
def go(A,X,w,full=False,n=1200):
    """the finder for all stars, piece by piece, each piece cut to its longest row of visits"""
    r=[]; m=A["ok"].shape[1]
    for i in range(0,len(w),n):
        q=slice(i,i+n); v=int(np.flatnonzero(A["ok"][q].any(0)).max())+1; o=finder(X[q,:v],w[q,:v],A["e"][q,:v],A["ok"][q,:v],full=full); r.append({k:(np.pad(x,((0,0),(0,m-v))) if x.ndim==2 and x.shape[1]==v and k in ("use","r9","lev","r5") else x) for k,x in o.items()})
    return {k:np.concatenate([x[k] for x in r]) for k in r[0]}
