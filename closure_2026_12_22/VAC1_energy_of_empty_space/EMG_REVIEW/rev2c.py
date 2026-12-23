"""How fragile is the likelihood lead? Galaxies drawn again; best galaxies removed; made-up skies of both sides."""
import json; from multiprocessing import Pool; from lik import *
rg=np.random.default_rng(5)
def table(cut):
    F=json.load(open('rev2b_%s.json'%cut))['fit']; L=np.array(F['law free']['each']); print('\n==',cut,len(L),'galaxies; -2 ln L of the law (one number a0) minus halos: above 0 = halos ahead')
    for k in F:
        if k=='law free': continue
        d=2*(np.array(F[k]['each'])-L); bs=[d[rg.integers(0,len(d),len(d))].sum() for _ in range(2000)]; o=np.sort(d)
        print('  %-30s %+7.1f +- %5.1f | halos better in %3d of %d | without 5 best %+7.1f, without 5 worst %+7.1f'%(k,d.sum(),np.std(bs),(d>0).sum(),len(d),o[:-5].sum(),o[5:].sum()))
    return F
def sky(a):
    F,true,k2,seed=a; S=sparc(); rg=np.random.default_rng(seed); m=F[true]['m']; f=F[true]['x'][0]; fc=abs(m.get('fc',0)); T={k:0. for k in k2}
    for s in S:
        C=np.diag(s['e']**2+(f*s['V'])**2+1)+fc**2*np.outer(s['V'],s['V'])*np.exp(-abs(s['r'][:,None]-s['r'][None])/(2*max(s['Rd'],.2)))
        V=model(np.clip(rg.standard_normal(npar(m)),-3,3),s,m)+np.linalg.cholesky(C)@rg.standard_normal(len(s['r'])); q=dict(s,V=np.maximum(V,2.))
        for k in k2: T[k]+=lnZ(q,F[k]['m'],F[k]['x'][0])
    return true,T
if __name__=='__main__':
    for c in('all','outer','q1','nobulge'): F_=table(c); F=F_ if c=='all' else F
    H_=['moster13 none','behroozi13 none','behroozi19_sf none','moster13 DC14']; ks=['law free']+H_
    with Pool(12) as p: R_=p.map(sky,[(F,t,ks,s) for t in ks for s in range(8)])
    print('\nMade-up skies, same number (law minus halos), 8 each, model numbers held')
    for t in ks:
        for k in H_: d=[2*(q[k]-q['law free']) for tt,q in R_ if tt==t]; print('  truth %-20s scored %-20s %+7.1f +- %.1f'%(t,k,np.mean(d),np.std(d)))
