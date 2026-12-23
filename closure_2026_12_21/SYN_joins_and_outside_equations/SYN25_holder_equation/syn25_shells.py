"""SYN25 part 2: does equation 4 bring a halo to the law? Rules ../FROZEN_CRITERIA_SYN25.md.
python3 -B syn25_shells.py known | cell <footing> <alpha> [kind] | table        kind: all (default), radial, push90
Footings never pooled; kappa = 1/2 FITTED; shells follow a field component, never a particle."""
import os,sys,json,ctypes as ct,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); G=4.30091727e-6; A0={f:a*3.0856776e19/1e6 for f,a in (("canonical",9.3603e-11),("alt",1.1312e-10))}; TU=.9777922
lib=ct.CDLL(os.environ["SYN25_SCRATCH"]+"/shells.dylib"); P=np.ctypeslib.ndpointer(float,flags="C"); D=ct.c_double; I=ct.c_int; lib.run.argtypes=[I,P,P,P,P,D,D,D,D,I,D,D,D,D,I,P,P,ct.POINTER(ct.c_long),D]
GAL={1e9:(2.,20.),2e10:(4.,12.),1e11:(8.,9.)}; ALPHAS=(0,.1,.3,1,3,10)
def matter(M,rh): a=rh/(1+np.sqrt(2)); return a,(lambda r:M*r*r/(r+a)**2)
def law(y,a0): return (y+np.sqrt(y*y+4*y*a0))/2
def rest(M,rh,Qtot,a0,N):
    """resting radii of N equal shells, and the edge"""
    a,Mb=matter(M,rh); r=np.geomspace(1e-3,3e4,60000); y=G*Mb(r)/r**2; Q=(law(y,a0)-y)*r*r/G; q=(np.arange(N)+.5)/N*Qtot; return np.interp(q,Q,r),float(np.interp(Qtot,Q,r))
def go(r,u,J,m,M,rh,a0,alpha,kind="all",tend=8.,out=.05,cap=.97,R=None,eta=.03):
    a,_=matter(M,rh); R=np.ascontiguousarray(R,float); O=np.zeros((int(tend/out)+3,len(R)+3)); c=ct.c_long(0); k=lib.run(len(r),*[np.ascontiguousarray(z,float).copy() for z in (r,u,J,m)],M,a,a0,alpha,2 if kind=="radial" else 1,float(kind[4:])/100 if kind[:4]=="push" else 1.,tend,out,cap,len(R),R,O,ct.byref(c),eta); return O[:k],c.value
def start(k,M,ft,N,seed=1):
    a0=A0[ft]; rh,X=GAL[M]; X*=2 if k=="D" else 1; r,re=rest(M,rh,X*M,a0,N); r=r*{"B":.5,"C":1.5}.get(k,1.); a,Mb=matter(M,rh); m=np.full(N,X*M/N); Q=(np.arange(N)+.5)/N*X*M; g=G*(Mb(r)+Q)/r**2; s=np.sqrt(g*r/2); w=np.random.default_rng(seed).normal(size=(N,3))*s[:,None]; return r,w[:,0],r*np.hypot(w[:,1],w[:,2]),m,re
def grade(O,M,ft,R,re):
    a0=A0[ft]; a,Mb=matter(M,GAL[M][0]); y=G*Mb(R)/R**2; k=O[:,0]>7.-1e-6; d=np.log10((G*(Mb(R)+O[k,1:1+len(R)])/R**2)/law(y,a0)); mean=np.log10((10**d).mean(0)); return mean,np.ptp(d,axis=0)/2
def cell(ft,alpha,kind="all",N=1500,cap=.97,eta=.03,seed=1,tag=""):
    res=[]
    for M in GAL:
        for k in "ABCD":
            r,u,J,m,re=start(k,M,ft,N,seed); R=np.geomspace(2.,.8*re,8); O,c=go(r,u,J,m,M,GAL[M][0],A0[ft],alpha,kind,R=R,cap=cap,eta=eta); d,w=grade(O,M,ft,R,re); e=O[:,-2]+O[:,-1]; lost=O[-1,-1]/(.5*(m*(u*u+(J/r)**2)).sum()); ok=bool(abs(d).max()<=.10 and w.max()<=.10)
            y=G*matter(M,GAL[M][0])[1](R)/R**2; D=np.log10(G*(matter(M,GAL[M][0])[1](R)+O[:,1:9])/R**2/law(y,A0[ft])); good=(abs(D)<=.10).all(1); i=np.flatnonzero(~good); ts=float(O[i[-1]+1,0]) if len(i) and i[-1]+1<len(O) else (0. if not len(i) else None)
            res.append(dict(M=M,start=k,edge=re,ok=ok,d=d.round(3).tolist(),swing=w.round(3).tolist(),energy_miss=float(abs(e-e[0]).max()/(.5*(m*(u*u+(J/r)**2)).sum())),lost_over_start_heat=float(lost),cap_uses=c,settled_from_Gyr=ts)); print(ft,alpha,kind,tag,f"{M:.0e}",k,"SETTLES" if ok else "no","D",d.round(2),"swing",w.max().round(2),"energy",f"{res[-1]['energy_miss']:.1e}","lost/heat",round(lost,2),"cap",c,"from",ts,flush=True)
    json.dump(res,open(f"{HERE}/parts/cell_{ft}_{alpha}_{kind}{tag}.json","w"))
def known():
    for ft in A0:
        for al in (0,1.):
            for M in GAL: r,re=rest(M,GAL[M][0],GAL[M][1]*M,A0[ft],1500); R=np.geomspace(2.,.8*re,8); O,c=go(r,0*r,0*r,np.full(1500,GAL[M][1]*M/1500),M,GAL[M][0],A0[ft],al,R=R); y=G*matter(M,GAL[M][0])[1](R)/R**2; d=np.log10(G*(matter(M,GAL[M][0])[1](R)+O[:,1:9])/R**2/law(y,A0[ft])); print("REST",ft,al,f"{M:.0e}","largest change of the pull, dex",abs(d-d[0]).max().round(4),"off the law",abs(d).max().round(4),"PASS" if abs(d).max()<.01 else "FAIL",flush=True)
        for X in (1.,3.,9.):                                      # one light shell round a point mass with charge X inside it at rest; nudged by 1 per cent
            M=2e10; a0=A0[ft]; rM=np.sqrt(G*M/a0); re=rM*np.sqrt(X*(1+X)); q=X*M; core=np.array([re*.5]); 
            # inner charge as one heavy shell held at half the radius would move; instead integrate the light shell alone with E-form force
            f=lambda r:-G*M/r**2+a0*(G*q/r**2/a0)**2/(1-G*q/r**2/a0); x=re*1.01;v=0.;t=0.;h=1e-4*re/np.sqrt(G*M*(1+X)/re);z=[]
            while len(z)<3:
                v+=h/2*f(x); x1=x+h*v; v+=h/2*f(x1); t+=h
                if (x-re)*(x1-re)<0: z.append(t-h*(x1-re)/(x1-x))
                x=x1
            tc=2*np.pi*np.sqrt(re**3/(G*M*(1+X))); print("NUDGE",ft,"X",X,"swing over orbit",round((z[2]-z[0])/tc,4),"P5",round(np.sqrt(X/2),4),"PASS" if abs((z[2]-z[0])/tc/np.sqrt(X/2)-1)<.03 else "FAIL",flush=True)
def after(ft,alpha,N=1500):
    """added after the cells were seen, no vote: N = the same charge in the shape of an ordinary halo (rho ~ 1/(r (r+c)^2), half of it inside half the resting edge), hot; Q = squeezed only until the push still has a solution (largest D/a0 = 0.95); T = as A but cold and turning (every shell on a round orbit)"""
    res=[]
    for M in GAL:
        for k in "NQT":
            r,u,J,m,re=start("A",M,ft,N); a,Mb=matter(M,GAL[M][0]); q=(np.arange(N)+.5)/N; X=GAL[M][1]
            if k=="N":
                c=re/8; x=np.geomspace(1e-4,re/c,20000); F=np.log1p(x)-x/(1+x); r=c*np.interp(q*F[-1],F,x)
            if k=="Q": Q=q*X*M; f=min(1.,np.sqrt((G*Q/r**2/A0[ft]).max()/.95)); r=r*f
            g=G*(Mb(r)+q*X*M)/r**2; w=np.random.default_rng(1).normal(size=(N,3))*np.sqrt(g*r/2)[:,None]; u,J=w[:,0],r*np.hypot(w[:,1],w[:,2])
            if k=="T": u,J=0*r,r*np.sqrt(g*r)
            R=np.geomspace(2.,.8*re,8); O,c_=go(r,u,J,m,M,GAL[M][0],A0[ft],alpha,R=R); d,w_=grade(O,M,ft,R,re); ok=bool(abs(d).max()<=.1 and w_.max()<=.1); s0=float((G*q*X*M/r**2/A0[ft]).max()); res.append(dict(M=M,start=k,ok=ok,d=d.round(3).tolist(),swing=w_.round(3).tolist(),largest_D_over_a0_at_start=s0)); print("AFTER",ft,alpha,f"{M:.0e}",k,"SETTLES" if ok else "no","D",d.round(2),"swing",w_.max().round(2),"largest D/a0 at the start",round(s0,2),flush=True)
    json.dump(res,open(f"{HERE}/parts/after_{ft}_{alpha}.json","w"))
if __name__=="__main__":
    a=sys.argv[1:]
    if a[0]=="known": known()
    if a[0]=="after": after(a[1],float(a[2]))
    if a[0]=="cell": cell(a[1],float(a[2]),*(a[3:4]))
    if a[0]=="extra": cell(a[1],float(a[2]),a[3],**eval("dict("+a[4]+")"))
