# what the shared errors absorb, best pulls, a0 free, halo masses free, single bins
from model import *
r=Run('logmean'); r.go(mocks=False)
r2=Run('meanlog'); r2.go(mocks=False)
names=['star','star drift','gas','distance','halo mass','conc','p0','p1']
def fit(r,k,extra=None,use=None,noprior=False,verbose=True):
    S=r.S[k]; m=S['m'].copy(); s2=S['se']**2+S['fl']**2; D=np.vstack([S['D'],S['W']]); n=len(S['D']); P=np.zeros((n+2,n+2)); P[:n,:n]=np.diag(r.prior(k)); P[n:,n:]=r.wcov
    nm=[names[i] for i in range(n)]+['p0','p1']
    if extra is not None:
        for v,sd,lab in extra: D=np.vstack([D,v]); P=np.block([[P,np.zeros((len(P),1))],[np.zeros((1,len(P))),np.array([[sd**2]])]]); nm.append(lab)
    if use is not None: m=m[use]; s2=s2[use]; D=D[:,use]
    if noprior: P=P*1e-12
    C=np.diag(s2)+D.T@P@D; a=-P@D@np.linalg.solve(C,m)   # sign: y = -a.D? y = obs - F, truth shift adds a.D to y
    a=-a; chi=m@np.linalg.solve(C,m); res=m-a@D
    sd=np.sqrt(np.diag(P)); return chi,dict(zip(nm,np.round(a,4))),dict(zip(nm,np.round(a/np.where(sd>0,sd,1),2))),res
for rd,rr in (('logmean',r),('meanlog',r2)):
    print('==',rd)
    for k in rr.models:
        chi,a,p,res=fit(rr,k); c0=fit(rr,k,noprior=True)[0]
        print(k[0],k[1] or '',f"chi2 {chi:.1f} with shared errors, {c0:.0f} without | pulls",p); print('    left over (dex):',np.round(res,3))
print('a0 free')
for ft in FOOT:
    e=0.02; r.o['fa0']=10**e; up=r.f(('law',ft)); r.o['fa0']=10**-e; dn=r.f(('law',ft)); r.o['fa0']=1.0
    v=r.med((up-dn)/(2*e)); chi,a,p,res=fit(r,('law',ft),extra=[(v,3.0,'log a0')]); print(ft,f'chi2 {chi:.1f}',a, 'a0 best',FOOT[ft]*10**a['log a0'])
print('a0 as only freedom, no shared errors:')
for f0 in np.arange(-0.6,0.21,0.1):
    r.o['fa0']=10**f0; y=r.med(r.lv-r.f(('law','canonical'))); print(f"  {9.36e-11*10**f0:.2e} chi2 {np.sum(y**2/(r.S[('law','canonical')]['se']**2+0.008**2)):.0f}")
r.o['fa0']=1.0
print('halo mass free, and mass + slope free')
for rd,rr in (('logmean',r),('meanlog',r2)):
    for h in HAL:
        k=(h,None); v=rr.S[k]['D'][4]; sl=rr.med(rr.D[k][4]*(rr.lmb-10.3)); c1,a1,_,_=fit(rr,k,extra=[(v,3,'dM')]); c2,a2,_,res=fit(rr,k,extra=[(v,3,'dM'),(sl,3,'dM slope')]); print(f"  {rd} {h:9s} mass free {c1:.1f} (dM {a1['dM']+a1['halo mass']:+.2f})   mass+slope free {c2:.1f} ({a2['dM']+a2['halo mass']:+.2f}, {a2['dM slope']:+.2f} per dex)")
print('leave one bin out: G per model')
nb=len(r.bins)
for ft in FOOT:
    for q in range(nb):
        u=[i for i in range(nb) if i!=q]; l=fit(r,('law',ft),use=u)[0]; print(ft,f"{EDG[r.bins[q]]:.2f}",f"law {l:.1f}",' '.join(f"{h} {fit(r,(h,None),use=u)[0]-l:+.1f}" for h in HAL))
