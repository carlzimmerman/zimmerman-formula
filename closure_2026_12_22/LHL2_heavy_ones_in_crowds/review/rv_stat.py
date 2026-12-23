"""LHL2 review: own statistic. ln of a spread in each ring and class; one free factor per class; t by least squares. Two spreads: s68 = the |dv| that holds 68.3 per cent of those below 1,500 km/s; rms below 1,000 km/s. Errors: 40 patches of sky (own cut) and 27 rooms, left out in turn, full t refits."""
import os,sys,numpy as np
R=os.path.abspath(__file__).split('/closure_')[0]; O=R+'/_external_data/lhl2_review/'; TT=np.array([0,.5,1,1.5,2]); M=np.arange(10,2000,20.)
def s68(H):
    h=H[...,:75]; c=np.concatenate([np.zeros(h.shape[:-1]+(1,)),np.cumsum(h,-1)],-1); c=c/c[...,-1:]; o=np.empty(c.shape[:-1])
    for i in np.ndindex(o.shape): o[i]=np.interp(.683,c[i],np.arange(76)*20.)
    return np.log(o)
def rms(H): h=H[...,:50]; return .5*np.log((h*M[:50]**2).sum(-1)/h.sum(-1))
def dh(T,p=None,k=None):
    k=np.ones(len(T['r']),bool) if k is None else k; b=np.minimum(np.abs(T['dv'])//20,99).astype(int); H=np.zeros((40,4,4,100)); np.add.at(H,(p[k],T['ring'][k],T['cl'][k],b[k]),1); return H
def patch(u): ra=np.arctan2(u[:,1],u[:,0])%(2*np.pi); ra=(ra-5.2)%(2*np.pi); o=np.argsort(np.argsort(ra)); a=o*8//len(o); l=np.zeros(len(u),int)
def patch(u):
    ra=(np.arctan2(u[:,1],u[:,0])-5.2)%(2*np.pi); a=np.argsort(np.argsort(ra))*8//len(ra); l=np.zeros(len(u),int)
    for i in range(8): k=np.flatnonzero(a==i); l[k]=5*i+np.argsort(np.argsort(u[k,2]))*5//len(k)
    return l
jv=lambda x:np.sqrt((len(x)-1)/len(x)*((np.array(x)-np.mean(x,0))**2).sum(0))
TF=np.linspace(-1,3,401)
def curves(B,W): # B t x ring x class x v -> polynomial in t of ln width (3 classes)
    y=W(B)[:,:,:3]; return np.polyfit(TT,y.reshape(len(TT),-1),2)
def fit(d,P,w,rings=(0,1,2,3)):
    m=np.array([np.polyval(P[:,i],TF) for i in range(12)]).T.reshape(-1,4,3); x=(d-m); ww=w*np.isin(np.arange(4),rings)[:,None]; f=(x*ww).sum(1,keepdims=True)/ww.sum(0); c=(ww*(x-f)**2).sum((1,2)); return TF[c.argmin()],c
def read(HD,BX,W,rings=(0,1,2,3),ncl=3,out=False):
    d=W(HD.sum(0))[:,:3]; J=np.array([W(HD.sum(0)-HD[p])[:,:3] for p in range(40)]); n=HD.sum(0)[:,:3].sum(-1); s=np.sqrt((n*jv(J)**2).sum()/n.size/n); w=1/s**2   # smoothed errors, by number
    b=BX.sum(1); P=curves(b,W); t,c=fit(d,P,w,rings); eD=jv([fit(j,P,w,rings)[0] for j in J]); eB=jv([fit(d,curves(b-BX[:,r],W),w,rings)[0] for r in range(27)]); g=lambda q:c[np.argmin(abs(TF-q))]-c.min()
    return t,eD,eB,g(0.),g(1.),g(1.56),d,P,c.min()
if __name__=='__main__':
    BX={n:np.load(O+f'box_{n}.npy') for n in ('main','half','fib') if os.path.exists(O+f'box_{n}.npy')}
    for nm in ('old','new','own'):
        T=dict(np.load(O+f'desi_{nm}.npz')); p=patch(T['u'])
        for bn in (BX if nm!='own' else ['main']):
            for zn,k in (('all',None),('z<.12',T['z']<.12),('z>.12',T['z']>=.12)):
                if zn!='all' and bn not in('main','fib'): continue
                s=''
                for W in (s68,rms): t,eD,eB,a,b,c,d,P,_=read(dh(T,p,k),BX[bn],W); s+=f' {W.__name__} t {t:5.2f} +- {np.hypot(eD,eB):.2f} (sky {eD:.2f} box {eB:.2f}) dchi2 0/1/1.56 {a:4.1f} {b:4.1f} {c:4.1f} |'
                print(f'{nm:4s} box {bn:5s} {zn:6s}'+s,flush=True)
    T=dict(np.load(O+'desi_old.npz')); print('widths rms<1000 DESI ring x class\n',np.exp(rms(dh(T,patch(T['u'])).sum(0))).round()[:,:3]); b=BX['main'].sum(1)
    for i,t in ((0,0),(2,1)): print('box t',t,'\n',np.exp(rms(b[i])).round()[:,:3])
    nr=lambda N:(N[:3,:3].sum(1)/N[3,:3].sum()).round(3); print('companions over outer ring: DESI',nr(dh(T,patch(T['u'])).sum((0,-1))),{n:nr(x.sum(1)[0].sum(-1)) for n,x in BX.items()})
