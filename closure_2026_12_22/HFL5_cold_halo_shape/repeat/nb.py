"""HFL5 blind repeat: gravity code, cosmology, start fields, halo finder, measurement."""
import numpy as np, sys, os, warnings; warnings.filterwarnings('ignore',message='.*matmul.*')
from scipy.interpolate import interp1d
from scipy.integrate import quad
from scipy.spatial import cKDTree
G=4.30091e-6; h=.674; Om=.315; OL=1-Om; H0=.0674 # km/s/kpc
TU=977.792 # Myr per kpc/(km/s)
CONV=3.0856776e19/1e6  # m/s^2 -> (km/s)^2/kpc
A0=dict(can=9.3603e-11*CONV,alt=1.1312e-10*CONV)
MB0=10**10.8; RST=2.48; REXT=500.
def H(a): return H0*np.sqrt(Om/a**3+OL)
def t_of_a(a): return 2/(3*H0*np.sqrt(OL))*np.arcsinh(np.sqrt(OL/Om)*a**1.5)
def a_of_t(t): return (np.sqrt(Om/OL)*np.sinh(1.5*H0*np.sqrt(OL)*t))**(2/3)
def _D(a): return H(a)/H0*quad(lambda x:(x*H(x)/H0)**-3,1e-8,a)[0]
_aa=np.geomspace(.015,1,400); _dd=np.array([_D(x) for x in _aa]); _dd/=_dd[-1]
_lD=interp1d(np.log(_aa),np.log(_dd),kind="cubic"); D=lambda a:float(np.exp(_lD(np.log(a))))
def fgr(a): e=1e-3; return float((_lD(np.log(a))-_lD(np.log(a)-e))/e)
RHOM0=3*H0**2/(8*np.pi*G)*Om   # Msun/kpc^3
rhoc=lambda z:3*H(1/(1+z))**2/(8*np.pi*G)
Mb=lambda z:MB0*min(1,np.exp(-.9*(z-.5)))
_tz=[.3,.5,.7,1,1.5,2,2.5,3,3.5,4]; _tR=[79.2,69.6,58.1,44.8,29.8,20,13.3,8.9,6,3.8]; _tt=[1.06,1.06,1.06,1.056,1.048,1.038,1.03,1.02,1.013,1.007]
R3=lambda z:float(np.exp(np.interp(z,_tz,np.log(_tR)))); tt=lambda z:float(np.interp(z,_tz,_tt))
def gN(r,mb): return G*mb/(r+RST)**2
def gU(r,mb,a0,ext=True):
    q=np.minimum(r,REXT) if ext else r; n=gN(q,mb); g=(n+np.sqrt(n*n+4*n*a0))/2
    return gN(r,mb)+(g-n)*(q/r)**2 if ext else g
def M3(r,mb,a0): return gU(r,mb,a0)*r*r/G
# ---------- GPU
import mlx.core as mx
_src="""
uint i=thread_position_in_grid.x; float3 p=float3(X[3*i],X[3*i+1],X[3*i+2]); float3 s=float3(0); float e2=E[0]; const device float4* Q=(const device float4*)P;
for(uint j=0;j<N;j++){ float4 q=Q[j]; float3 d=q.xyz-p; float r=rsqrt(dot(d,d)+e2); s+=d*(q.w*r*r*r);} 
A[3*i]=s.x; A[3*i+1]=s.y; A[3*i+2]=s.z;"""
_k=mx.fast.metal_kernel(name="nbsum",input_names=["X","P","E"],output_names=["A"],source=_src)
def grav(xt,xs,ms,eps):
    """pull at xt (n,3) from sources xs with G*mass ms, Plummer eps"""
    P=mx.concatenate([xs,ms[:,None]],1)
    return _k(inputs=[xt,P,mx.array([eps*eps],mx.float32)],template=[("N",xs.shape[0])],grid=(xt.shape[0],1,1),threadgroup=(64,1,1),output_shapes=[xt.shape],output_dtypes=[mx.float32])[0]
def accel(x,gm,xg,z,mode,a0,eps,scal,tide,static=False,idx=None):
    """accelerations of cold elements x and of the galaxy xg. scal=Lambda coefficient, tide 3x3"""
    ext=(lambda y:scal*y+y@tide) if not static else (lambda y:0*y)
    xt=x if idx is None else x[idx]; sel=(lambda y:y) if idx is None else (lambda y:y[idx])
    if mode=="D": return grav(xt,x,gm,eps)+ext(xt),0*xg
    mb=Mb(z); d=xg-x; r2=(d*d).sum(1); r=mx.sqrt(r2+1e-4); n=G*mb/(r+RST)**2
    if mode=="N":
        g=n; pull=d*(g/r)[:,None]; ag=-(pull*gm[:,None]).sum(0)/(G*mb); cold=grav(xt,x,gm,eps)
    else:
        q=mx.minimum(r,REXT); nq=G*mb/(q+RST)**2; g=n+((nq+mx.sqrt(nq*nq+4*nq*a0))/2-nq)*(q/r)**2
        if mode=="U": pull=d*(g/r)[:,None]; ag=-(pull*gm[:,None]).sum(0)/(G*mb); cold=grav(xt,x,gm,eps)
        else:
            R=R3(z); m3=G*float(M3(R,mb,a0)); out=r>R; g=mx.where(out,m3/(r*r),g); pull=d*(g/r)[:,None]
            gmo=mx.where(out,gm*tt(z),0.); cold=grav(xt,x,gmo,eps); ag=-(pull*gmo[:,None]).sum(0)/m3
    return cold+sel(pull)+ext(xt),ag+ext(xg[None])[0]
def run(x,v,m,z0,zout,mode="D",a0=0.,eps0=3.2,L=1.,tide=np.zeros((3,3)),xg=None,vg=None,dtmax=2.,static_z=None,tstat=None,say=None,nsub=4,athr=800.,rfast=80.):
    """KDK leapfrog; eps0 and masses already in physical units; returns {z:(x,v,xg,vg)}"""
    X=mx.array(x.astype(np.float32)); V=mx.array(v.astype(np.float32)); gm=mx.array(np.full(len(x),G*m,np.float32)); st=static_z is not None
    XG=mx.array(np.zeros(3,np.float32) if xg is None else xg.astype(np.float32)); VG=mx.array(np.zeros(3,np.float32) if vg is None else vg.astype(np.float32)); T=np.asarray(tide)
    def F(X,XG,t,idx=None):
        if st: return accel(X,gm,XG,static_z,mode,a0,eps0,0,None,static=True,idx=idx)
        a=a_of_t(t); return accel(X,gm,XG,1/a-1,mode,a0,min(eps0,16*L*a),H0**2*OL,mx.array((4*np.pi*G*RHOM0/a**3*D(a)*T).astype(np.float32)),idx=idx)
    if st: t=0.; stops=[(s,s/TU) for s in tstat]
    else: t=t_of_a(1/(1+z0)); stops=[(z,t_of_a(1/(1+z))) for z in zout]
    A,AG=F(X,XG,t); out={}; k=0; nfast=0
    for z,ts in stops:
        while t<ts-1e-9:
            dt=dtmax/TU if st else min(dtmax/TU,.02*t); ns=nsub if (st or .02*t>nsub*dtmax/TU) else 1; nl=np.ceil((ts-t)/(dt*ns)-1e-6)*ns; dt=(ts-t)/nl if nl<3*ns else dt
            if ns==1:
                V=V+A*(dt/2); VG=VG+AG*(dt/2); X=X+V*dt; XG=XG+VG*dt; t+=dt; A,AG=F(X,XG,t); V=V+A*(dt/2); VG=VG+AG*(dt/2); k+=1
                if k%4==0: mx.eval(X,V,XG,VG,A,AG)
                continue
            # two rungs: elements in strong pull or near the galaxy take ns short steps, the rest one long step; all drift at the short step
            mx.eval(X,V,XG,VG,A,AG); fa=(A*A).sum(1)>(athr*L)**2
            if mode!="D": fa=fa|(((X-XG)**2).sum(1)<(rfast*L)**2)
            fa=np.array(fa); ix=np.where(fa)[0]
            if len(ix)<64: ix=np.arange(64); fa[:64]=True
            I=mx.array(ix.astype(np.uint32)); wt=mx.array(np.where(fa,dt/2,ns*dt/2).astype(np.float32))[:,None]; V=V+A*wt; nfast=len(ix)
            for j in range(ns):
                VG=VG+AG*(dt/2); X=X+V*dt; XG=XG+VG*dt; t+=dt; k+=1
                if j<ns-1: Af,AG=F(X,XG,t,I); V=V.at[I].add(Af*dt)
                else: A,AG=F(X,XG,t); V=V+A*wt
                VG=VG+AG*(dt/2)
        mx.eval(X,V,XG,VG,A,AG); out[z]=tuple(np.array(q,dtype=np.float64) for q in (X,V,XG,VG))
        if say: print(say,z,k,'fast',nfast,flush=True)
    return out
# ---------- start field
def start(seed,zi=49.,n=256,Lb=40.,Rs=3.9,Rp=2.13,d0=2.6):
    from colossus.cosmology import cosmology; co=cosmology.setCosmology("bl",dict(flat=True,H0=67.4,Om0=.315,Ob0=.049,sigma8=.811,ns=.965))
    kf=2*np.pi/Lb; kx=np.fft.fftfreq(n,1/n)*kf; kz=np.arange(n//2+1)*kf; dV=(Lb/n)**3
    k2=(kx[:,None,None]**2+kx[None,:,None]**2+kz[None,None,:]**2).astype(np.float32); k=np.sqrt(k2); k[0,0,0]=1
    kk=np.geomspace(1e-3,100,600); lp=np.log(co.matterPowerSpectrum(kk/h)/h**3); P=np.exp(np.interp(np.log(k),np.log(kk),lp)).astype(np.float32); P[0,0,0]=0
    import scipy.fft as sf
    w=np.random.default_rng(seed).standard_normal((n,n,n),np.float32); dk=sf.rfftn(w)*np.sqrt(P/dV); del w   # delta(x)=irfftn(dk)
    y=k*Rp; W=3*(np.sin(y)-y*np.cos(y))/y**3; W[0,0,0]=1
    K=[kx[:,None,None],kx[None,:,None],kz[None,None,:]]; mult=np.full(n//2+1,2.); mult[0]=mult[-1]=1
    ev=lambda q:float((q*mult).real.sum())/n**3        # value at the origin
    sig2=ev(P*W*W/dV)                                       # variance of the ball mean
    c0=ev(dk*W); c=[ev(1j*q*W*dk) for q in K]; s1=[ev(q*q*W*W*P/dV) for q in K]
    dk=dk+P*W/dV*((d0-c0)/sig2)
    for q,ci,si in zip(K,c,s1): dk=dk+(-1j*q*W*P/dV)*(-ci/si)
    chk=(ev(dk*W),ev(1j*K[0]*W*dk),ev(1j*K[2]*W*dk),np.sqrt(sig2))
    k2[0,0,0]=1; ix=np.fft.fftfreq(n,1/n)*Lb/n; q=np.stack(np.meshgrid(ix,ix,ix,indexing="ij"),-1); ins=(q**2).sum(-1)<=Rs**2; Q=q[ins]
    psi=np.stack([sf.irfftn(1j*q_*dk/k2,s=(n,)*3)[ins] for q_ in K],-1)
    d=sf.irfftn(dk,s=(n,)*3); d[ins]=0; dko=sf.rfftn(d); dko[0,0,0]=0; po=np.stack([sf.irfftn(1j*q_*dko/k2,s=(n,)*3)[ins] for q_ in K],-1)
    B=np.c_[np.ones(len(Q)),Q]; C=np.linalg.lstsq(B,po,rcond=None)[0]; T=C[1:]; T=(T+T.T)/2; T-=np.eye(3)*np.trace(T)/3
    res=(po-B@C); inn=(Q**2).sum(1)<2.13**2; info=dict(chk=chk,tide=np.linalg.eigvalsh(T),resid=res[inn].std(),lin=(Q[inn]@T).std())
    psi=psi-psi[inn].mean(0); a=1/(1+zi); x=a*(Q+D(a)*psi)*1e3; v=H(a)*x+a*D(a)*fgr(a)*H(a)*psi*1e3
    return x,v,RHOM0*(Lb/n*1e3)**3,T,info
# ---------- halos
def shrink(x,c,r0,nmin=100):
    c=np.array(c,float); r=r0
    while True:
        s=((x-c)**2).sum(1)<r*r
        if s.sum()<nmin: return c
        c=x[s].mean(0); r*=.93
def m200(x,c,m,z):
    r=np.sort(np.sqrt(((x-c)**2).sum(1))); n=np.arange(1,len(r)+1); den=n*m/(4*np.pi/3*np.maximum(r,1e-3)**3); ok=np.where(den[30:]<200*rhoc(z))[0]
    i=ok[0]+30 if len(ok) else len(r)-1; return i*m,r[i]
def halos(x,m,z,nmax=25,nmin=60):
    t=cKDTree(x); dist=t.query(x,k=33)[0][:,-1]; order=np.argsort(dist); free=np.ones(len(x),bool); L=[]
    lim=(33*m/(4*np.pi/3*1500*rhoc(z)))**(1/3)
    for i in order:
        if dist[i]>lim: break
        if not free[i]: continue
        c=shrink(x,x[i],max(3*dist[i],8.),50); M,r=m200(x,c,m,z); j=t.query_ball_point(c,r); free[j]=False; free[t.query_ball_point(x[i],max(3*dist[i],8.))]=False
        if M>nmin*m and not any(((c-q[0])**2).sum()<(.5*q[2])**2 for q in L): L.append((c,M,r))
        if len(L)>=nmax: break
    return sorted(L,key=lambda q:-q[1])
