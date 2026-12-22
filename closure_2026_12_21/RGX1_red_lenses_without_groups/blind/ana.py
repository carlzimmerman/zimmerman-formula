from lib import *; from model import LM
l=dict(np.load(D+'lens.npz')); red=l['red']; F=np.load(D+'flags.npz'); nb=np.load(D+'counts.npz')['nb']; rd_=np.load(D+'rand.npz'); parent=rd_['parent']
S0=np.load(D+'sums.npz'); mo=np.load(D+'model.npz'); RING={'9.3603e-11':mo['r0'],'1.1312e-10':mo['r1']}
NP=40; rm=F['a']|F['b']|F['c']; NG=np.arange(-1.2,1.601,.005)   # log10 N grid
HF=(NP-3-2)/(NP-1)
def match(sR,sB,lm=l['lm'],extra=None):
    """weights to the smaller of the two counts per 0.05 dex cell"""
    c=np.floor((lm-10.9)/.05+1e-9).astype(int)
    if extra is not None: c=c*1000+extra
    _,c=np.unique(c,return_inverse=True); nR=np.bincount(c[sR],minlength=c.max()+1); nB=np.bincount(c[sB],minlength=c.max()+1); mn=np.minimum(nR,nB); w=np.zeros(len(lm))
    w[sR]=(mn/np.maximum(nR,1))[c[sR]]; w[sB]=(mn/np.maximum(nB,1))[c[sB]]; return w
class St:
    """one stack: sample mask s, weight w"""
    def __init__(o,s,w,sums=S0,boost=True,rsub=True,dlm=0.,lm=l['lm'],cross=False):
        SL,SR,pl,pr=sums['SL'],sums['SR'],S0['pl'],S0['pr']; col=2 if cross else 1; i=np.where(s&(w>0))[0]; W=w[i]
        j=np.where((s&(w>0))[parent])[0]; Wr=w[parent[j]]
        agg=lambda p,q: np.array([np.bincount(p,q[:,k],minlength=NP) for k in range(q.shape[1])]).T
        a=agg(pl[i],np.c_[W,W[:,None]*SL[i][:,:,0],W[:,None]*SL[i][:,:,col],W[:,None]*SL[i][:,:,5]]); b=agg(pr[j],np.c_[Wr,Wr[:,None]*SR[j][:,:,0],Wr[:,None]*SR[j][:,:,col]])
        o.shape=np.sqrt((W[:,None]**2*SL[i][:,:,4]).sum(0))/(W[:,None]*SL[i][:,:,0]).sum(0)
        o.Rm=a[:,7:10].sum(0)/a[:,1:4].sum(0); o.n=len(i); o.neff=W.sum()
        # model per patch
        mm={}
        for k,T in RING.items():
            g=np.empty((NP,len(NG),3)); wl=W[:,None]*SL[i][:,:,0]; x=lm[i]+dlm
            h=[np.histogram2d(pl[i],x,bins=[np.arange(NP+1)-.5,np.arange(10.5,11.8,.005)],weights=wl[:,q])[0] for q in range(3)]; xc=np.arange(10.5,11.8,.005)[:-1]+.0025
            for q in range(3):
                t=np.array([np.interp(xc+n,LM,T[:,q]) for n in NG]); g[:,:,q]=h[q]@t.T
            mm[k]=g
        def ev(keep):
            A=a[keep].sum(0); B=b[keep].sum(0); bf=(A[1:4]/A[0])/(B[1:4]/B[0]); d=A[4:7]/A[1:4]*(bf if boost else 1); r=B[4:7]/B[1:4]
            return d-(r if rsub else 0),bf,r,{k:mm[k][keep].sum(0)/A[1:4] for k in mm}
        al=np.ones(NP,bool); o.d,o.b,o.r,o.m=ev(al); J=[ev(al&(np.arange(NP)!=k)) for k in range(NP)]; o.J=np.array([x[0] for x in J]); o.Jm=[x[3] for x in J]; o.bJ=np.array([x[1] for x in J])
        q=o.J-o.J.mean(0); o.C=q.T@q*(NP-1)/NP; o.e=np.sqrt(np.diag(o.C)); o.be=np.sqrt(((o.bJ-o.bJ.mean(0))**2).sum(0)*(NP-1)/NP)
    def A(o,k):
        Ci=np.linalg.inv(o.C); f=lambda d,m: m@Ci@d/(m@Ci@m); z=np.argmin(abs(NG)); a=f(o.d,o.m[k][z]); aj=np.array([f(o.J[i],o.Jm[i][k][z]) for i in range(NP)])
        return a,np.sqrt(((aj-aj.mean())**2).sum()*(NP-1)/NP),aj,1/np.sqrt(o.m[k][z]@Ci@o.m[k][z]*HF)
    def N(o,k):
        Ci=np.linalg.inv(o.C)*HF; r=o.d-o.m[k]; c=np.einsum('ij,jk,ik->i',r,Ci,r); j=c.argmin(); x=np.linspace(NG[0],NG[-1],56001); cc=np.interp(x,NG,c); 
        if 0<j<len(NG)-1: p=np.polyfit(NG[j-1:j+2],c[j-1:j+2],2); b=-p[1]/2/p[0]; cm=np.polyval(p,b)
        else: b=NG[j]; cm=c[j]
        w=x[cc<=cm+4]; f=lambda v: 'none' if v<=NG[0]+1e-6 or v>=NG[-1]-1e-6 else '%.2f'%10**v
        return 10**b,f(w.min()),f(w.max()),cm
jk=lambda x: np.sqrt(((x-x.mean())**2).sum()*(NP-1)/NP)
def pair(sR,sB,nm,show=True,ks=('9.3603e-11','1.1312e-10'),w=None,**kw):
    if w is None: w=match(sR,sB)
    o=(St(sR,w,**kw),St(sB,w,**kw)); res={}
    for q,s in zip(('red','blue'),o):
        for k in ks:
            A=s.A(k); res[q,k]=A
            if show: n=s.N(k); print(f'{nm:26s} {q:4s} a0={k} n={s.n:6d} neff={s.neff:8.1f}  A={A[0]:.3f} +- {A[1]:.3f} (formal {A[3]:.3f})  N={n[0]:.2f} [{n[1]}, {n[2]}] chi2min={n[3]:.2f}')
        if show: print(' '*27,q,'DS',s.d.round(3),'+-',s.e.round(3),'shape',s.shape.round(3),'boost',s.b.round(4),'rand',s.r.round(3),'model',s.m[ks[0]][np.argmin(abs(NG))].round(3),'<R>',s.Rm.round(1))
    for k in ks:
        dA=res['red',k][0]-res['blue',k][0]; j=res['red',k][2]-res['blue',k][2]; res['d',k]=(dA,jk(j),j)
        if show: print(f'{nm:26s} A(red)-A(blue) a0={k}: {dA:.3f} +- {jk(j):.3f}')
    return o,res
