import sys,warnings; warnings.filterwarnings('ignore'); from lib import *
smp,f=sys.argv[1:3]; a0=A0[f]; z=np.load(B+f'stars_{smp}.npz'); p=prep(z); p=cut(p,p['ok'])
r=default_rng(21); mod=model(p,a0,r); n=len(p['s'])
for F in (.18,.30):
  for sc in (True,False):
    I,R,W=mock(p,r,ncopy=40,a0=a0,gammas=(1.,),f3=F,speedcut=sc); b=binof(p,a0)
    m=np.array([wmed(R[0][b[I]==i],W[0][b[I]==i]) if (b==i).any() else np.nan for i in range(8)])
    _,S,_=boot(p,a0,r,100); g,k,c,_=fit(m,np.nanstd(S,0),mod)
    gs=[fit(boot(p,a0,r,2,R[0][t*n:(t+1)*n],(W[0][t*n:(t+1)*n]>0)*1.)[0],np.nanstd(S,0),mod)[0] for t in range(40)]
    print(f'{smp} {f} Newton sky, hidden {F}, speedcut {sc}: reads gamma {g:.3f} (single-sky scatter {np.std(gs):.3f}) k {k:.3f} chi2 {c:.1f}; ratio by bin',np.round(m/mod[3],3),flush=True)
  m3=model(p,a0,r,f3=F); show(f'{smp} {f} REAL fitted, hidden {F} in mocks',measure(p,a0,m3,r))
