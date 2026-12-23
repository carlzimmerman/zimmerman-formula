"""Part 3. python3 rev3.py predict  -> rev3_expected.json (no sky statistic is computed or printed)
          python3 rev3.py sky      -> compares."""
import sys,json,os; from multiprocessing import Pool; from lik import *
S=[s for s in sparc() if s['Rd']>0]; U=.5
lMb=np.array([LGA(1e9*(U*(s['L']-s['Lb'])+1.4*U*s['Lb']+1.33*s['MHI'])) for s in S]); lR=np.array([LGA(s['Rd']) for s in S])
xm=lMb-9.8; p=np.polyfit(xm,lR,1); xs=lR-np.polyval(p,xm)         # size at fixed ordinary mass
Bp=[np.maximum(s['vg2']+U*s['vd2']+1.4*U*s['vb2'],1e-3)/s['r']*ACC for s in S]; bb=np.concatenate(Bp); W=np.concatenate([np.ones(len(b))/len(b) for b in Bp])
half=[s['r']>=np.median(s['r']) for s in S]; AG=np.linspace(-10.6,-9.5,111)
FT=np.array([LGA(formB(bb,10**a)) for a in AG]); idx=np.cumsum([0]+[len(b) for b in Bp])
names=['log a0','size slope, outer half','mass slope, outer half','inner minus outer, mean','inner minus outer, size slope','inner minus outer, mass slope','slope of residual with pull','rms','size slope, light half','size slope, heavy half']
def stat(V,w=None):
    lg=LGA(np.concatenate([v**2/s['r'] for v,s in zip(V,S)])*ACC); c=((FT-lg)**2*W).sum(1); j=int(np.clip(np.argmin(c),1,109)); q=np.polyfit(AG[j-1:j+2],c[j-1:j+2],2); a=-q[1]/2/q[0]
    d=lg-LGA(formB(bb,10**a)); D=[d[idx[k]:idx[k+1]] for k in range(len(S))]
    o=np.array([x[k].mean() for x,k in zip(D,half)]); i=np.array([x[~k].mean() for x,k in zip(D,half)]); w=np.ones(len(S)) if w is None else w
    A=np.c_[np.ones(len(S)),xs,xm]; f=lambda y,m=None:np.linalg.lstsq((A*np.sqrt(w)[:,None])[m if m is not None else slice(None)],(y*np.sqrt(w))[m if m is not None else slice(None)],rcond=None)[0]
    c1=f(o); c2=f(i-o); lb=LGA(bb); WW=W*np.repeat(w,np.diff(idx)); mb=(WW*lb).sum()/WW.sum(); lt=xm<np.median(xm)
    return np.array([a,c1[1],c1[2],np.average(i-o,weights=w),c2[1],c2[2],(WW*d*(lb-mb)).sum()/(WW*(lb-mb)**2).sum(),np.sqrt((WW*d*d).sum()/WW.sum()),f(o,lt)[1],f(o,~lt)[1]])
fits=json.load(open('rev2b_all.json'))['fit']
WORLD=['law free','law free+spread']+[k for k in fits if not k.startswith('law') and 'shift' not in k]+[k for k in fits if k.endswith('shift') and k.startswith(('moster','behroozi19_sf'))]
R0=[np.maximum(s['r'],1e-3) for s in S]
def mock(a):
    k,n=a; o=fits[k]; m=o['m']; f=o['x'][0]; rg=np.random.default_rng(abs(hash(k))%2**31 if False else sum(map(ord,k))); out=[]; fc=abs(m.get('fc',0)); CH=[np.linalg.cholesky(np.diag(s['e']**2+(f*s['V'])**2+1)+fc**2*np.outer(s['V'],s['V'])*np.exp(-abs(s['r'][:,None]-s['r'][None])/(2*max(s['Rd'],.2)))) for s in S]
    for _ in range(n):
        V=[]
        for s,c_ in zip(S,CH):
            z=np.clip(rg.standard_normal(npar(m)),-3,3); v=model(z,s,m,U); v=v+c_@rg.standard_normal(len(v)); V.append(np.maximum(v,2.))
        out.append(stat(V))
    return k,np.array(out)
if __name__=='__main__':
    if sys.argv[1]=='predict':
        E={}
        with Pool(8) as P:
            for k,o in P.imap_unordered(mock,[(k,200) for k in WORLD]): E[k]=dict(mean=o.mean(0).tolist(),sd=o.std(0).tolist(),cov=np.cov(o.T).tolist())
        json.dump(dict(names=names,world=E),open('rev3_expected.json','w'))
        for k in WORLD: print('%-34s'%k,' '.join('%+.3f(%.3f)'%(a,b) for a,b in zip(E[k]['mean'],E[k]['sd'])))
        print(names)
    else:
        E=json.load(open('rev3_expected.json'))['world']; V=[s['V'] for s in S]
        if os.environ.get('MUTATE'): V=[model(np.zeros(6),s,dict(k='halo',rel='moster13'),U) for s in S]
        t=stat(V); rg=np.random.default_rng(3); bs=np.array([stat(V,rg.multinomial(len(S),np.ones(len(S))/len(S)).astype(float)) for _ in range(400)]); se=bs.std(0); Cb=np.cov(bs.T)
        for n,a,b in zip(names,t,se): print('SKY %-32s %+.3f +- %.3f'%(n,a,b))
        use=[1,2,4,5]
        for k in E:
            m=np.array(E[k]['mean']); sd=np.array(E[k]['sd']); er=np.sqrt(np.maximum(sd,se)**2); C=np.maximum(1,1)*np.array(E[k]['cov']); 
            C=np.array(E[k]['cov'])[np.ix_(use,use)]; Cs=Cb[np.ix_(use,use)]; d=(t-m)[use]
            print('%-34s'%k,'errors off:',' '.join('%+.1f'%q for q in (t-m)/er),'| chi2 size+mass (4) mock cov %.1f, sky cov %.1f'%(d@np.linalg.solve(C,d),d@np.linalg.solve(Cs,d)))
        if os.environ.get('MUTATE'): sys.exit(1 if abs(t[1]-E['law free']['mean'][1])>2*E['law free']['sd'][1] or abs(t[2]-E['law free']['mean'][2])>2*E['law free']['sd'][2] else 0)
