"""CXC3B library: halo at rest (clock + hot gas + galaxy point), particle set-ups, run wrapper."""

import numpy as np, subprocess, os
import warnings; warnings.filterwarnings("ignore",category=RuntimeWarning,message=".*matmul")  # empty warnings of the vendor matrix library
G=43009.17; ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'))
BIG=os.path.join(ROOT,'_external_data','cxc3b'); EXE=os.path.join(BIG,'sph')
ENV=dict(os.environ,OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
EPS=20.
def cum(y,x): return np.concatenate([[0],np.cumsum(.5*(y[1:]+y[:-1])*np.diff(x))])
def halo(R,M300,rc,n=1.,gasf=.17,mgal=300.,Rg=1000.,eps=EPS):
    """total mass inside a 300 kpc cylinder = M300 (1e10 Msun): clock + gas + galaxy. Self-consistent field iteration."""
    r=np.concatenate([[0],np.geomspace(.05,max(R,Rg),6000)]); r=np.unique(np.concatenate([r,[R]]))
    Mc=M300; ins=r<=R; rho=np.where(ins,np.clip(1-r/R,0,None),0.)
    g0=np.where(r<=Rg,1/(1+(r/rc)**2),0); g0/=cum(4*np.pi*r**2*g0,r)[-1]
    for it in range(400):
        rho=rho*Mc/cum(4*np.pi*r**2*rho,r)[-1]; rg=gasf*Mc*g0
        M=cum(4*np.pi*r**2*(rho+rg),r); g=np.zeros_like(r); g[1:]=G*M[1:]/r[1:]**2
        g+=G*mgal*r*(r*r+2.5*eps**2)/(r*r+eps**2)**2.5
        I=cum(g,r); h=np.where(ins,np.interp(R,r,I)-I,0)
        new=np.clip(h,0,None)**n; new*=Mc/cum(4*np.pi*r**2*new,r)[-1]
        d=np.abs(new-rho).max()/rho.max(); rho=.5*rho+.5*new
        # mass inside the cylinder
        s=np.where(r>300,1-np.sqrt(np.clip(1-(300/np.maximum(r,1e-9))**2,0,1)),1.)
        Mcyl=cum(4*np.pi*r**2*(rho+rg)*s,r)[-1]+mgal; Mc*=1+.7*((M300-mgal)/(Mcyl-mgal)-1)
        if d<1e-7 and abs(Mcyl/M300-1)<1e-6: break
    C=(rho[1]/h[1]**n); K=1/((n+1)*C**(1/n))
    # gas pressure: hydrostatic, zero at its edge
    J=cum(rg*g,r); Pg=J[-1]-J
    return dict(r=r,rc=rho,rg=rg,h=h,K=K,C=C,n=n,Pg=Pg,Mc=Mc,Mg=gasf*Mc,mgal=mgal,R=R,Rg=Rg,it=it)
def glass(w,seed):
    """even but unordered points: random points in a periodic box pushed apart by the program's own pressure"""
    f=f'{BIG}/glass{w}_{seed}'
    if os.path.exists(f+'.npy'): return np.load(f+'.npy')
    X=np.random.default_rng(seed).uniform(0,w,(w**3,3)); e=np.zeros((0,9)); V=0*X
    for k in range(12):  # velocities set to zero after each stretch
        write(f+'.ic',[(np.column_stack([X,V,np.ones(len(X)),np.full(len(X),5000.),np.full(len(X),2.3)]),e)],np.zeros((2,7)))
        run(f+'.ic',f+'.txt',tend=.05 if k<8 else .15,noself=1,hmin=.01,boxx=w,boxy=w,boxz=w,dump=f+'.bin'); X=np.fromfile(f+'.bin').reshape(-1,10)[:,2:5]
    np.save(f+'.npy',X); return X
def ball(N,rng):
    """glass tiles cut to a unit ball with exactly N points, turned at random"""
    g=glass(16,1); L=2*(N*3/4/np.pi)**(1/3)*1.08; k=int(np.ceil(L/16)); q=np.arange(k)*16.
    X=(g[None]+np.stack(np.meshgrid(q,q,q,indexing='ij'),-1).reshape(-1,1,3)).reshape(-1,3); X=X-k*8-rng.uniform(-.5,.5,3)
    X=X[np.argsort((X**2).sum(1))[:N]]; X/=np.sqrt((X**2).sum(1).max()); Q,_=np.linalg.qr(rng.normal(size=(3,3))); return X@Q.T
def place(N,r,rho,rng):
    X=ball(N,rng); s=np.sqrt((X**2).sum(1)); o=np.argsort(s); u=(X[o]/np.maximum(s[o],1e-9)[:,None])
    # smooth radius of a shell from the lattice radius, normalised to the ball's volume
    M=cum(4*np.pi*r**2*rho,r); M/=M[-1]; f=np.clip((s[o]/s.max())**3*(1-.5/N),0,1); k=np.concatenate([[True],np.diff(M)>0])
    return u*np.interp(f,M[k],r[k])[:,None]
def pts(H,Nc,Ng,rng,bodies=False):
    out=[]
    for sp,N in((0,Nc),(1,Ng)):
        rho=H['rc'] if sp==0 else H['rg']; m=(H['Mc'] if sp==0 else H['Mg'])/N
        if sp==0 and bodies:
            u=rng.normal(size=(N,3)); u/=np.linalg.norm(u,axis=1)[:,None]; M=cum(4*np.pi*H['r']**2*rho,H['r']); M/=M[-1]; k=np.concatenate([[True],np.diff(M)>0])
            # pairs of opposite points with opposite velocities: no net drift
            f=np.repeat((np.arange(N//2)+rng.uniform(size=N//2))/(N//2),2); u[1::2]=-u[::2]; X=u*np.interp(f,M[k],H['r'][k])[:,None]
        else: X=place(N,H['r'],rho,rng)
        rr=np.linalg.norm(X,axis=1); d=np.maximum(np.interp(rr,H['r'],rho),1e-3*rho.max()*(1 if sp==0 else .1))
        V=np.zeros((N,3))
        if sp==0:
            A=np.full(N,H['K'])
            if bodies:
                hh=np.interp(rr,H['r'],H['h']); assert abs(H['n']-1)<1e-9
                x=np.linspace(0,np.pi/2,4001); F=x/2-np.sin(2*x)/4; F/=F[-1]
                sp_=np.sqrt(2*hh)*np.sin(np.interp(rng.uniform(size=N),F,x)); w=rng.normal(size=(N,3)); w/=np.linalg.norm(w,axis=1)[:,None]; V=w*sp_[:,None]; V[1::2]=-V[::2]
        else: A=np.maximum(np.interp(rr,H['r'],H['Pg']),1e-4*H['Pg'][0])/np.interp(rr,H['r'],rho)**(5/3)
        hs=(50*m/d*3/4/np.pi)**(1/3); out.append(np.column_stack([X,V,np.full(N,m),A,hs]))
    return out
def write(fn,sets,gal):
    a=np.concatenate([s[0] for s in sets]) if sets else np.zeros((0,9)); b=np.concatenate([s[1] for s in sets]) if sets else np.zeros((0,9))
    with open(fn,'wb') as f: np.array([len(a),len(b),0,0],float).tofile(f); a.tofile(f); b.tofile(f); np.array(gal,float).tofile(f)
def scene(fn,R,off,fv,M1,M2,Nc=60000,Ng=30000,n=1.,gasf=.17,mgal=300.,bodies=False,seed=1):
    """two halos 2 Mpc apart along x, 'off' sideways, relative speed fv x free fall at 2 Mpc"""
    rng=np.random.default_rng(seed); Hs=[halo(R,M1,150.,n,gasf,mgal),halo(R,M2,100.,n,gasf,mgal)]
    mt=np.array([h['Mc']+h['Mg']+h['mgal'] for h in Hs]); w=np.sqrt(mt)/np.sqrt(mt).sum(); D0=2000.
    v=fv*np.sqrt(2*G*mt.sum()/D0); f=mt[::-1]/mt.sum(); sets=[];gal=[]
    for k,sg in((0,-1),(1,1)):
        nc=int(round(Nc*w[k]/2))*2; ng=int(round(Ng*w[k])); P=pts(Hs[k],nc,ng,rng,bodies); x0=np.array([sg*D0*f[k],sg*off*f[k],0]); v0=np.array([-sg*v*f[k],0,0])
        for q in P: q[:,:3]+=x0; q[:,3:6]+=v0
        sets.append(P); gal.append([*x0,*v0,mgal])
    write(fn,sets,gal); return dict(v0=v,Mtot=mt.sum(),Mc=[h['Mc'] for h in Hs])
def run(ic,out,**kw):
    subprocess.run(['nice','-n','5',EXE,ic,out]+[f'{k}={v}' for k,v in kw.items()],env=ENV,check=True,stderr=open(out+'.log','w'))
