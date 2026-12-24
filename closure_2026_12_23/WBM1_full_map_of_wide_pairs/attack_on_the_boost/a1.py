from mock import *
# orbit shape from DIRECTIONS only: A = <cos 2psi>, psi = angle(motion, separation); independent of speed scale and mass
BI=[2,3,4.5,7,11,30]
def cos2(z,dm): 
    c=(dm[:,0]*np.sin(z.pa)+dm[:,1]*np.cos(z.pa))/np.hypot(*dm.T); return 2*c*c-1
def job(a):
    s,seed,al=a; z=ZZ[s]; kw={} if al is None else dict(elaw=lin(al,al)); sep,v,M,dE=z.obs(seed,full=True,**kw); q=cos2(z,dE); return [q[(z.D['sep']>=x)&(z.D['sep']<y)].mean() for x,y in zip(BI[:-1],BI[1:])]
if __name__=="__main__":
    init(); P=mp.get_context("fork").Pool(4)
    for s in("near","far"):
        z=ZZ[s]; dm=z.D['dm']; q=cos2(z,dm); als=[0.,.5,1.,1.5,2.,3.]
        T_=np.array([np.mean(P.map(job,[(s,3000+k,a) for k in range(16)]),0) for a in als])
        print(s)
        for j,(x,y) in enumerate(zip(BI[:-1],BI[1:])):
            m=(z.D['sep']>=x)&(z.D['sep']<y); A=q[m].mean(); e=q[m].std()/m.sum()**.5; f=lambda t: np.interp(t,T_[:,j],als); print("  s %g-%g n=%d A %.3f+-%.3f  alpha %.2f [%.2f,%.2f]  template"%(x,y,m.sum(),A,e,f(A),f(A-e),f(A+e)),T_[:,j].round(3))
