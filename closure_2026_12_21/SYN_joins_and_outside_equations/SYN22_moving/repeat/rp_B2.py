"""Test B2, blind repeat. python3 -B rp_B2.py <live|twin> N Myr dt [tag]. Canonical. Snapshots go to $SCR; numbers to rp_B2_<tag>.jsonl"""
from rp_Blib import *
import json,time
from scipy.ndimage import gaussian_filter
RD,Z0,MT=1.5,.3,1.; VF=(GN*MT*A0C)**.25; BL.setlf.argtypes=[d_]*3; LFS=(2.,4.,6.)
QMIN=float(os.environ.get('QMIN',1.5))  # side runs only change this
NEWT='NEWT' in os.environ                 # side run: ordinary gravity alone, a control that the program can show a bar
def grid(eps=.02,dl=.25): BL.setlf(*LFS); return Grid(n=(141,141,41),h=.15,dl=dl,eps=eps)
RB=np.arange(.3,9.01,.3)
def ring(g,w,R=RB,z=0.,nt=48):
    """round-about average of inward pull at height z, and of the pull toward the plane"""
    t=2*np.pi*np.arange(nt)/nt; c,s=np.cos(t),np.sin(t); x=np.stack([R[:,None]*c,R[:,None]*s,np.full((len(R),nt),float(z))],-1).reshape(-1,3).copy(); a,_=g.at(x,w)
    a=a.reshape(len(R),nt,3); return -(a[...,0]*c+a[...,1]*s).mean(1),-a[...,2].mean(1)
def smooth(R,v,deg=6): 
    p=np.polyfit(R,(v/1.)**2,deg,w=np.sqrt(np.exp(-R/4))); return lambda r:np.sqrt(np.maximum(np.polyval(p,r),1e-3)),p
def make(N,seed,g):
    rng=np.random.default_rng(seed); r=np.linspace(0,9,20001); c=1-(1+r/RD)*np.exp(-r/RD); R=np.interp(rng.random(N)*c[-1],c,r); t=rng.uniform(0,2*np.pi,N); z=Z0*np.arctanh(rng.uniform(-.9999,.9999,N))
    x=np.c_[R*np.cos(t),R*np.sin(t),z]; x-=x.mean(0); m=np.full(N,MT/N); R=np.hypot(x[:,0],x[:,1]); g.field(x,m,not NEWT)
    gr=ring(g,1)[0]+ring(g,2)[0]; r=np.r_[.15,RB]; k=np.linspace(.05,9,600); f=np.interp(k,np.r_[0,RB],np.r_[0,RB*gr]); f=np.convolve(np.pad(f,12,mode="edge"),np.ones(25)/25,"valid"); vc=np.sqrt(np.maximum(f,1e-3))
    Om=vc/k; kap=np.sqrt(np.maximum(4*Om**2+k*np.gradient(Om**2,k),.5*Om**2)); kap=np.convolve(np.pad(kap,20,mode="edge"),np.ones(41)/41,"valid"); Sig=MT/(2*np.pi*RD**2)*np.exp(-k/RD)
    q=np.exp(-k/2/RD)*kap/(3.36*GN*Sig); in_=(k>.5*RD)&(k<4*RD); s0=QMIN/q[in_].min(); Q=s0*q; sR=s0*np.exp(-k/2/RD); gam=np.clip(kap/2/Om,.5,1.); vp=np.sqrt(np.maximum(vc**2+sR**2*(1-gam**2-2*k/RD),0))
    zz=np.linspace(0,2.4,25); gz=np.array([ring(g,1,RB,q)[1]+ring(g,2,RB,q)[1] for q in zz]); gz[0]=0; rho=1/np.cosh(zz/Z0)**2; I=rho[:,None]*np.maximum(gz,0); cum=np.cumsum((I[1:]+I[:-1])[::-1]*.05,0)[::-1]; cum=np.r_[cum,np.zeros((1,len(RB)))]; sz=np.sqrt(cum/rho[:,None]); sz[-3:]=sz[-4]
    from scipy.interpolate import RegularGridInterpolator as RG
    SZ=RG((zz,RB),sz,bounds_error=False,fill_value=None)(np.c_[np.minimum(abs(x[:,2]),2.4),np.clip(R,.3,9)]); vR=np.interp(R,k,sR)*rng.normal(size=N); vt=np.interp(R,k,vp)+np.interp(R,k,sR*gam)*rng.normal(size=N); t=np.arctan2(x[:,1],x[:,0])
    v=np.c_[vR*np.cos(t)-vt*np.sin(t),vR*np.sin(t)+vt*np.cos(t),SZ*rng.normal(size=N)]; v-=v.mean(0)
    return x,v,m,dict(Q={str(a):round(float(np.interp(a*RD,k,Q)),2) for a in (.5,1,2,3,4,5)},vc={str(a):round(float(np.interp(a*RD,k,vc)),1) for a in (.5,1,2,3,4,5)},sR={str(a):round(float(np.interp(a*RD,k,sR)),1) for a in (0,1,2,3)})
def lumps(x,m,rmin,sig=2,h=.15):
    n=141; e=(np.arange(n+1)-n/2)*h; H=np.histogram2d(x[:,0],x[:,1],bins=[e,e],weights=m)[0]; S=gaussian_filter(H,sig); c=(e[1:]+e[:-1])/2; r=np.hypot(*np.meshgrid(c,c,indexing="ij")); b=(r/(2*h)).astype(int); mean=np.bincount(b.ravel(),S.ravel())/np.bincount(b.ravel()); L=(S>3*mean[b])&(r>rmin)&(r<6*RD)
    return float(H[L].sum()/m.sum()),float((S/np.maximum(mean[b],1e-30))[(r>rmin)&(r<4*RD)].max())
def centre(x):
    c=np.median(x,axis=0)
    for q in (3,1.5,.8,.8,.8,.8): c=x[np.linalg.norm(x-c,axis=1)<q].mean(0)
    return c
def look(x,v,m):
    c=centre(x); y=x-c; R=np.hypot(y[:,0],y[:,1]); ph=np.arctan2(y[:,1],y[:,0]); A={}
    for M in (1,2,3,4): A[M]=[round(float(abs(np.exp(1j*M*ph[(R>a*RD)&(R<b*RD)]).mean())),3) for a,b in ((0,.5),(.5,1),(1,2),(2,3),(3,5))]
    z2=lambda a,b:(lambda q:[float(q.std()),float(np.median(abs(q-np.median(q))))])(y[(R>a*RD)&(R<b*RD),2]); L=lumps(y,m,RD); L2=lumps(y,m,.5*RD); s=np.sort(R)
    vR=((v[:,0]-v[:,0].mean())*y[:,0]+(v[:,1]-v[:,1].mean())*y[:,1])/R; k=(R>1.7*RD)&(R<2.3*RD)
    return dict(com=x.mean(0).tolist(),vcom=v.mean(0).tolist(),centre=c.tolist(),A=A,bar_angle=float(np.angle(np.exp(2j*ph[R<RD]).mean())/2),thick2=z2(1.7,2.3),thick1=z2(.7,1.3),lump=L[0],lump_max=L[1],lump_in=L2[0],r_half=float(np.median(R)),r10=float(s[len(s)//10]),r90=float(s[9*len(s)//10]),sR2=float(vR[k].std()),Lz=float((x[:,0]*v[:,1]-x[:,1]*v[:,0]).mean()))
if __name__=="__main__":
    mode,N,T,dt=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); tag=sys.argv[5] if len(sys.argv)>5 else f"{mode}_{N//1000}k"; SC=os.environ["SCR"]; eps=float(os.environ.get("EPS",.02)); dl=float(os.environ.get("DLS",.25))
    g=grid(eps,dl); x,v,m,info=make(N,11,g); O=open(f"{HERE}/rp_B2_{tag}.jsonl","w"); O.write(json.dumps(dict(start=info,mode=mode,N=N,dt=dt,eps=eps,dl=dl,vflat=VF))+"\n"); fix=g.arr(2).copy(); ck=SC+f"/B_{tag}.npz"; np.savez(SC+f"/B_{tag}_0.npz",x=x,v=v)
    h=dt/TU; ns=int(round(T/dt)); live=mode=="live" and not NEWT; ev=max(1,int(round(50/dt)))
    def acc():
        g.field(x,m,live); a,p=g.at(x,1); b,q=g.at(x,2 if live else fix); a+=b; U=g.UN+(g.UE if live else float((m*q).sum()))
        o=p==0
        if o.any(): c=x[~o].mean(0); y=x[o]-c; r=np.linalg.norm(y,axis=1); a[o]=-(A0C*law(GN*MT/r**2/A0C)/r)[:,None]*y
        return a,U,int(o.sum())
    a,U,no=acc(); t0=time.process_time()
    for i in range(ns+1):
        if i%ev==0:
            K=.5*float((m[:,None]*v*v).sum()); j=dict(t=i*dt,K=K,U=U,E=K+U,out=no,peaks=int(g.counts().sum()),cpu=time.process_time()-t0,**look(x,v,m)); O.write(json.dumps(j)+"\n"); O.flush()
            if i%(4*ev)==0: np.savez(ck,x=x,v=v,t=i*dt)
        if i==ns: break
        v+=.5*h*a; x+=h*v; a,U,no=acc(); v+=.5*h*a
    np.savez(ck,x=x,v=v,t=ns*dt)
