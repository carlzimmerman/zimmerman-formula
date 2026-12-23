"""LHL2 review: SDSS redshifts are the galaxies DESI's fibres missed. If the still unmeasured ones are like them, SDSS pairs should count more. Crude reweighting by ring; own statistic. Unmeasured shares by ring from rv_miss.out, near and far apart."""
import numpy as np, rv_stat as S
B=np.load(S.O+'box_main.npy')
def H(T,p,w): b=np.minimum(np.abs(T['dv'])//20,99).astype(int); h=np.zeros((40,4,4,100)); np.add.at(h,(p,T['ring'],T['cl'],b),w); return h
for nm in ('old','new'):
    T=dict(np.load(S.O+f'desi_{nm}.npz')); p=S.patch(T['u']); sd=(T['fh']!=0)|(T['fj']!=0); v=T['cl']<3; n=T['z']<.12
    print(nm,'50 to 100 kpc, rms below 1,000: DESI pairs',np.exp(S.rms(S.dh(T,p,~sd).sum(0)))[0,:3].round(),'SDSS pairs',np.exp(S.rms(S.dh(T,p,sd).sum(0)))[0,:3].round())
    r0=(T['ring']==0)&(np.abs(T['dv'])<1000)&v; x=np.log
    for lab,q in (('all',v),('near',v&n),('far',v&~n)):
        a=np.array([[np.sqrt((T['dv'][r0&q&(T['cl']==c)&(p!=k)&g]**2).mean()) for c in range(2)] for k in range(-1,40) for g in (sd,~sd)]).reshape(41,2,2); d=np.log(a[:,0]/a[:,1]).mean(1); print('   ',lab,f'SDSS over DESI pairs, nearest ring, N 2 to 4: ln ratio {d[0]:.2f} +- {S.jv(d[1:]):.2f}')
    un=np.where(n[:,None],[.219,.158,.146,.136],[.346,.30,.247,.213])[np.arange(len(n)),T['ring']]; w=np.ones(len(n))
    for q in (n,~n):
        for r in range(4): k=q&(T['ring']==r)&v; s=sd[k].mean(); u=un[k][0]; w[k&sd]=1+u/(1-u)/s
    for W in (S.rms,S.s68):
        for lab,ww in (('as measured',np.ones(len(n))),('unmeasured like SDSS pairs',w)): t,eD,eB,a,b,c,*_=S.read(H(T,p,ww),B,W); print(f'   {W.__name__} {lab:28s} t {t:.2f} +- {np.hypot(eD,eB):.2f}')
