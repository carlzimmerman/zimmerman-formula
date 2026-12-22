import numpy as np
edges=np.geomspace(60,630,12);mid=np.sqrt(edges[1:]*edges[:-1])
p=dict(np.load('pairs.npz'));n=len(p['z']);S=np.load('s_pairs.npy');S3=np.load('s_pairs3.npy');RR=np.load('s_rand.npy');own=np.load('rand.npz')['own'];patch=np.load('patch.npy')[:n]
def fold(s): return s[:,:n]+s[:,n:]            # per pair
P=fold(S);P3=fold(S3);t=np.stack([np.stack([np.bincount(own,RR[q,:,b],2*n) for b in range(11)],1) for q in range(6)]);Q=fold(t)
nr=np.where(p['z']<.13,20,10)[:,None];Q=Q/nr    # random sums, normalised to one random per member
Q[3]/=nr
G=np.digitize(p['z'],[.13,.2]);lt=np.log10(10**p['lA']+10**p['lB'])
FAC=[np.interp(np.median(p['z'][G==g]),[.05,.1,.15,.2,.25,.3],[1.015,1.033,1.047,1.056,1.071,1.086]) for g in range(3)]
E=dict(np.load('esd.npz'));sm=np.load('sim.npz');O=sm['O'];sR=O[:,3];ia,ib=O[:,1].astype(int),O[:,2].astype(int);slt=np.log10(10**sm['lms'][ia]+10**sm['lms'][ib])
def cell(R,l): return np.clip(np.digitize(R,[100,200,350]),0,3)*100+np.clip(np.floor((l-10.9)/.2+1e-9),0,5).astype(int)
cd,cs=cell(p['R'],lt),cell(sR,slt)
def simw(k):
    m=np.bincount(cd[k],minlength=400);s=np.bincount(cs,minlength=400)
    w=np.where(s[cs]>0,m[cs]/np.maximum(s[cs],1),0);return w/w.sum()
def T(k,mode='main'):
    w=simw(k);e=E[mode];e=(e[0::2]+e[1::2])/2;return (w[:,None]*e).sum(0)
def prof(g,k,P=P,c=0,Q=Q,boost=True):
    """k index array (may repeat); returns y, err, boost"""
    f=FAC[g];A=P[c][k].sum(0);W=P[2][k].sum(0);Wr=Q[2][k].sum(0);d=Wr if boost else W
    y=f*(A/d-Q[c][k].sum(0)/Wr);v=f*f*(P[3][k].sum(0)/d**2+Q[3][k].sum(0)/Wr**2);return y,np.sqrt(v),W/Wr
def alpha(sel,groups=(0,1,2),rings=range(11),mode='main',c=0,P=P,Q=Q,idx=None,weights=None,boost=True,retw=False):
    """sel: bool on pairs; idx resample"""
    rings=list(rings);num=den=v=0;W=[]
    for g in groups:
        k0=np.where(sel&(G==g))[0]
        k=k0 if idx is None else idx[(sel&(G==g))[idx]]
        if len(k0)<5 or len(k)<2: W.append(None);continue
        t=T(k0,mode)
        y,e,_=prof(g,k,P,c,Q,boost);w=(t/prof(g,k0,P,c,Q)[1]**2) if weights is None else weights[len(W)]
        W.append(w);num+=(w*y)[rings].sum();den+=(w*t)[rings].sum();v+=(w*w*e*e)[rings].sum()
    r=num/den,np.sqrt(v)/den
    return (r+(W,)) if retw else r
def errs(sel,**kw):
    a,e,W=alpha(sel,retw=True,**kw);rng=np.random.default_rng(5)
    b=np.array([alpha(sel,idx=rng.integers(0,n,n),weights=W,**kw)[0] for _ in range(400)])
    j=np.array([alpha(sel,idx=np.where(patch!=i)[0],weights=W,**kw)[0] for i in range(20)])
    return a,e,b.std(),np.sqrt(19/20*((j-j.mean())**2).sum())
ALL=np.ones(n,bool)
if __name__=='__main__':
    from scipy.stats import chi2
    print('counts',np.bincount(G),'median z',[round(float(np.median(p['z'][G==g])),3) for g in range(3)],'factors',np.round(FAC,3))
    print('DESI pairs in cells w/o sim pair:',(~np.isin(cd,cs)).sum(),' sim effective number per group',[round(1/(simw(G==g)**2).sum()) for g in range(3)])
    tot=[]
    for g in range(3):
        x,e,b=prof(g,np.where(G==g)[0],c=1);tot.append((x*x/e/e).sum())
        print('group',g,'boost',b.round(3),'\n  cross',x.round(1),'\n  err',e.round(1),' chi2 p',round(chi2.sf(tot[-1],11),3));print('  model',T(G==g).round(1))
        print('  alpha_x: value, shape err, boot, jack',np.round(errs(ALL,c=1,groups=(g,)),3))
    print('alpha_x all: value, shape err, bootstrap, jackknife',np.round(errs(ALL,c=1),3))
    print('cross chi2 33:',sum(tot).round(1),chi2.sf(sum(tot),33).round(3))
    M=np.load('s_MUTATE.npy').reshape(6,5,2*n,11)
    r=[alpha(ALL,P=fold(M[:,s]))[0] for s in range(5)]
    print('MUTATE alpha, 5 sets',np.round(r,3),'mean',np.mean(r).round(3),'+-',(np.std(r,ddof=1)/5**.5).round(3))
