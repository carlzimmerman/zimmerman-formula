"""known answers: even sphere follows the background; settled round halo stays settled (each mode)"""
from meas import *; import time
def eddington(mode,a0,z,N,seed=0,Mt=1.7e12,rs=80.):
    rng=np.random.default_rng(seed); r=np.geomspace(.02,3000,6000); L=np.log(r); M=Mt*(r/(r+rs))**2*np.exp(-0*r); rho=Mt*rs/(2*np.pi*r*(r+rs)**3); mb=Mb(z)
    if mode=="D": g=G*M/r**2
    if mode=="N": g=G*M/r**2+gN(r,mb)
    if mode=="U": g=G*M/r**2+gU(r,mb,a0)
    if mode=="B": R=R3(z); m3=M3(R,mb,a0); g=np.where(r<R,gU(r,mb,a0),G*(m3+tt(z)*(M-np.interp(R,r,M)))/r**2)
    dp=.5*(g[1:]*r[1:]+g[:-1]*r[:-1])*np.diff(L); Psi=np.concatenate([np.cumsum(dp[::-1])[::-1],[0]])+g[-1]*r[-1]
    P=Psi[::-1]; R_=rho[::-1]; Pg=np.linspace(P[0],P[-1],3000); lr=np.interp(Pg,P,np.log(R_)); rr=np.exp(lr); d1=np.gradient(rr,Pg); 
    from scipy.ndimage import gaussian_filter1d
    E=Pg[1:]; f=np.zeros(len(E))
    for i,e in enumerate(E):     # f ~ d/dE Int drho/dPsi / sqrt(E-Psi)
        s=np.linspace(0,1,400)*np.sqrt(e-Pg[0]); f[i]=np.trapz(np.interp(e-s*s,Pg,d1)*2,s)
    f=np.gradient(f,E); neg=(f<0).mean(); f=np.clip(gaussian_filter1d(f,2),0,None)
    u=np.sort(rng.random(N))*.97; x=np.interp(u*Mt,M,r); ps=np.interp(np.log(x),L,Psi); v=np.empty(N)
    for i in range(N):
        vv=np.linspace(0,np.sqrt(2*ps[i]),200); p=np.interp(ps[i]-vv**2/2,E,f)*vv**2; c=np.cumsum(p); v[i]=np.interp(rng.random()*c[-1],c,vv)
    n=rng.normal(size=(2,N,3)); n/=np.linalg.norm(n,axis=2)[...,None]; return x[:,None]*n[0],v[:,None]*n[1],Mt*.97/N,neg
if __name__=="__main__":
    q=np.arange(-25,26)*.15625; Q=np.stack(np.meshgrid(q,q,q,indexing="ij"),-1).reshape(-1,3); Q=Q[(Q**2).sum(1)<3.9**2]*1e3; a=.02; m=RHOM0*156.25**3
    R=np.linalg.norm(Q,axis=1); o=run(Q*a,H(a)*Q*a,m,49.,[4.,1.,.3]); fac=(len(Q)*m/(4*np.pi/3*RHOM0*3.9e6**3*1e-9))
    for z,s in o.items(): r=np.linalg.norm(s[0],axis=1)*(1+z); print("even sphere z",z,"mass/ideal",round(len(Q)*m/(4*np.pi/3*RHOM0*3900.**3),4),[(int(b),round(float((r/R)[(R>b-300)&(R<b)].mean()),4)) for b in (1000,2000,3000,3900)],"scatter",(r/R)[(R>300)&(R<2500)].std().round(5),flush=True)
    for mode,A in (("D","can"),("N","can"),("U","can"),("B","can"),("U","alt"),("B","alt")):
        t=time.time(); x,v,m,neg=eddington(mode,A0[A],.5,16000); o=run(x,v,m,0,None,mode,A0[A],3.2,static_z=.5,tstat=[1.,2500.,5000.]); half=np.arange(len(x))%2==0
        for s,(X,V,g,vg) in o.items():
            c=g if mode!="D" else shrink(X,np.zeros(3),200.); r=np.linalg.norm(X-c,axis=1); f=measure(X,c,m,.5,half,rm=B_shells(.5,A0[A])[0] if mode=="B" else None,mm=B_shells(.5,A0[A])[1] if mode=="B" else None,outcut=R3(.5) if mode=="B" else None)
            print(mode,A,"t",s,"neg f %.3f"%neg,"mass inside 20,40,80,160,320 (1e10):",[round((r<q).sum()*m/1e10,1) for q in (20,40,80,160,320)],"strength^2",(f[0]*f[1].conj()).real.mean(1).round(4),"gal off",np.linalg.norm(g-shrink(X,g,200.)).round(1),"|gal|",np.linalg.norm(g).round(1),flush=True)
        print("  s",round(time.time()-t))
