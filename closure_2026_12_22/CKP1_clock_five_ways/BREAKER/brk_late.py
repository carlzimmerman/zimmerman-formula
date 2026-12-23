"""BREAKER on LATE: own shells. An ordinary cold halo at rest (NFW mass, isotropic speeds from Jeans) round an exponential-like galaxy; then form B's push E = D/(1 - D/a0), D = pull of the charge, is switched on: at once, or slowly over t_r (rescue not named), or never (check). Last run: the law's own halo set up cold, push on (it must stay).
Pull over the law's at 5 radii. Units kpc, km/s, Msun. Stiffness 0. python3 -B brk_late.py"""
import numpy as np
G=4.30091e-6; GY=1.02271; A0=dict(canonical=9.3603e-11,alt=1.1312e-10); CV=1e6/3.0856776e19
def go(foot,Mb,ah,Mh,c,tr,T=4.,N=6000,dt=.0005,law=False,seed=1):
    a0=A0[foot]/CV; g=np.random.default_rng(seed); Rv=206*(Mh/1e12)**(1/3)/.674**(2/3)*1.2; rs=Rv/c; m=lambda x:np.log1p(x)-x/(1+x); R=np.geomspace(.3,2*Rv,4000); gb=lambda r:G*Mb/(r+ah)**2; L=lambda r:(gb(r)+np.sqrt(gb(r)**2+4*a0*gb(r)))/2
    M=(L(R)-gb(R))*R**2/G if law else Mh*m(R/rs)/m(c)
    M=M-0*M[0]; u=(np.arange(N)+.5)/N*M[-1]; r=np.interp(u,M,R); mu=M[-1]/N
    if law: v=np.zeros(N); j=np.zeros(N)
    else:
        rho=np.gradient(M,R)/R**2; gt=gb(R)+G*M/R**2; f=rho*gt; s2=np.r_[np.cumsum(((f[1:]+f[:-1])/2*np.diff(R))[::-1])[::-1],0]/rho; s=np.sqrt(np.interp(r,R,s2)); v=s*g.normal(size=N); j=r*s*np.sqrt(-2*np.log(g.uniform(size=N)))
    P=np.array([5.,10.,20.,50.,100.]); out=[]; n=int(T/dt); h=dt*GY
    def D(r): k=np.argsort(r); q=np.empty(N); q[k]=(np.arange(N)+.5)*mu; return G*q/(r*r+.25)
    def acc(r,t):
        d=D(r); p=0. if tr is None else min(1.,(t+1e-9)/tr) if tr else 1.; x=np.minimum(p*d/a0,.98); return -gb(r)-d+p*d/(1-x)+j*j/r**3
    a=acc(r,0.)
    for i in range(n+1):
        if i%int(.5/dt)==0 or i==int(.25/dt): d=G*np.searchsorted(np.sort(r),P)*mu/P**2; out.append((i*dt,np.round((gb(P)+d)/L(P),2)))
        v=v+.5*h*a; r=r+h*v; b=r<.05; r=np.where(b,.1-r,r); v=np.where(b,-v,v); a=acc(r,(i+1)*dt); v=v+.5*h*a
    return out
for foot in A0:
    for nm,k in (("no push (check)",dict(tr=None)),("push at once",dict(tr=0.)),("push grows over 2 Gyr",dict(tr=2.)),("push grows over 8 Gyr",dict(tr=8.,T=10.)),("the law's own halo, cold, push at once (check)",dict(tr=0.,law=True,T=2.))):
        o=go(foot,2e10,2.5,5e11,8.,**k); print(foot,nm,"| pull over the law's at 5 10 20 50 100 kpc:",flush=True)
        for t,x in o:
            if t in (0.,.25,.5,1.,2.,4.,6.,8.,10.): print(f"    {t:5.2f} Gyr",x.tolist())
