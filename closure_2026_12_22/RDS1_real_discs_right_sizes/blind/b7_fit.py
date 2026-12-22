import sys,time; from b3_bend import *
from scipy.optimize import minimize
d=data(); B=np.load(X+'bends.npz'); w,e=d['w'],d['e']; rng=np.random.default_rng(11)
def keepmask(c,keep=None): return np.median(abs(d['dA'][:,:,c]),1)<=(B['keep'] if keep is None else keep)
def strength(f,s=None):
    l=np.log(np.hypot(f,0 if s is None else s)+1e-12); l=np.clip(l,np.median(l)-8,None); return (l-l.mean())/l.std()
SC=1e-3
def nll(p,w,e,f,s2,u,full=None):
    A,b=p[:2]; ls,sl,lo,lw=full if full is not None else p[2:]
    fo=.3/(1+np.exp(-lo)); vc=np.exp(2*(ls+sl*u))+e*e+A*A*s2; vo=np.exp(2*lw)+e*e
    r=w-A*f-b*1 ; q=w-b
    L=(1-fo)*np.exp(-.5*r*r/vc)/np.sqrt(vc)+fo*np.exp(-.5*q*q/vo)/np.sqrt(vo)
    return -np.log(L+1e-300).sum()+(.5*((lw-1.4)/.7)**2+.5*((lo+1.5)/1.5)**2)
def fit(w,e,f,s2,u,h=True,p0=(0.,0.,.2,0.,-1.5,1.4)):
    a=(w/SC,e/SC,f/SC,s2/SC**2,u); r=minimize(nll,p0,args=a,method='L-BFGS-B',bounds=[(-60,60),(-1,1),(-3,2),(-1,1),(-5,3),(.7,3)])
    if not h: return r.x,np.nan
    k=min(.02+.02*abs(r.x[0]),.1); H=np.zeros((6,6)); F=lambda x:nll(x,*a); st=np.array([max(k,.05),.02,.02,.02,.1,.05])
    for i in range(6):
        for j in range(i,6):
            ei,ej=np.eye(6)[i]*st[i],np.eye(6)[j]*st[j]; H[i,j]=H[j,i]=(F(r.x+ei+ej)-F(r.x+ei-ej)-F(r.x-ei+ej)+F(r.x-ei-ej))/(4*st[i]*st[j])
    return r.x,np.sqrt(np.linalg.inv(H)[0,0])
def flips(p,w,e,f,s2,u,n=1000):
    a=[w/SC,e/SC,None,s2/SC**2,u]; o=[]; k=1/np.sqrt((f**2/(e*e+np.exp(2*(p[2]+p[3]*u))*SC**2)).sum())
    for _ in range(n):
        a[2]=f/SC*rng.choice([-1,1],len(f)); o.append(minimize(lambda q:nll((q[0]*k,q[1]),*a,full=p[2:]),(0,0),method='BFGS',options=dict(gtol=1e-3)).x[0]*k)
    return np.std(o),np.mean(o)
def case(c,name,halo):
    D=d['dA'][:,:,c]*(B[name+'_'+halo]*d['ob'])[:,None]; return D.mean(1),D.var(1),D
if __name__=='__main__':
    t=time.time(); mode=sys.argv[1]
    for c,name in enumerate(A0):
        k=keepmask(c)
        for halo in('rigid','live'):
            f,s2,D=(x[k] for x in case(c,name,halo)); u=strength(f); W,E=w[k],e[k]
            if mode=='mock':
                n=60
                for A in(0,1):
                    R=[]
                    for _ in range(n):
                        tr=D[np.arange(len(f)),rng.integers(24,size=len(f))]; p,s=fit(W*rng.choice([-1,1],len(W))+A*tr,E,f,s2,u); R.append((p[0],s))
                    R=np.array(R); print(name,halo,'put in',A,'found %.3f +- %.3f, scatter %.3f, mean stated error %.3f'%(R[:,0].mean(),R[:,0].std()/n**.5,R[:,0].std(),R[:,1].mean()),'%.0fs'%(time.time()-t),flush=True)
            else:
                p,s=fit(W,E,f,s2,u); fl,fm=flips(p,W,E,f,s2,u); err=max(s,fl)
                q=1/(E**2+np.exp(2*(p[2]+p[3]*u))*SC**2); q*=abs(W)<4.5e-3
                print(name,halo,'kept',k.sum(),'A = %.3f +- %.3f (likelihood %.3f, flips %.3f mean %.3f)'%(p[0],err,s,fl,fm),'A/err %.2f (1-A)/err %.2f'%(p[0]/err,(1-p[0])/err),'b %.4f core %.3f slope %.3f outl %.3f wid %.2f'%(p[1],np.exp(p[2]),p[3],.3/(1+np.exp(-p[4])),np.exp(p[5])),'plain weighted slope %.3f'%((q*W*f).sum()/(q*f*f).sum()),'%.0fs'%(time.time()-t),flush=True)
                if halo=='live': print('   rms forecast',np.sqrt((f**2).mean()),'median |f|',np.median(abs(f)))
