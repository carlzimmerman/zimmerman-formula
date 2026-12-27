"""Star-by-star clusters in the Galaxy's tide, on the graphics chip, many at once.
Units: Newton's tidal radius at birth 1, mass at birth 1, 1/time^2 = 4 Omega^2 - kappa^2 = 2 Omega^2 (flat turning curve).
x away from the Galaxy's centre, y the way the disc turns, z up or down. NU2 = squeeze over stretch.
usage: nbg.py test | nbg.py newton first last | nbg.py lawc first last | nbg.py lawa first last   (batches)"""
import numpy as np, os, sys, time
from scipy.linalg import expm
import mlx.core as mx
H=os.path.dirname(os.path.abspath(__file__)); EXT=os.path.abspath(H+'/../../../_external_data/tid2_blind')
W=np.sqrt(.5); G=4.30091e-3
A0={'lawc':2888.,'lawa':3480.}           # km^2/s^2/kpc: 0.936e-10 and 1.128e-10 m/s^2
SRC="""
uint b=thread_position_in_grid.y, i=thread_position_in_grid.x; uint N=x_shape[1]; uint n=cnt[b];
uint o=b*N; float3 a=float3(0); if(i<n){ float3 p=float3(x[3*(o+i)],x[3*(o+i)+1],x[3*(o+i)+2]);
 if(a0[b]<=0.0f){ for(uint j=0;j<n;j++){ float3 d=float3(x[3*(o+j)],x[3*(o+j)+1],x[3*(o+j)+2])-p; float q=rsqrt(dot(d,d)+eps2[0]); a+=m[o+j]*q*q*q*d; } }
 else { float3 c=float3(cen[3*b],cen[3*b+1],cen[3*b+2]); float3 e=p-c; float r2=dot(e,e); float M=0.5f*m[o+i];
  for(uint j=0;j<n;j++){ float3 d=float3(x[3*(o+j)],x[3*(o+j)+1],x[3*(o+j)+2])-c; if(dot(d,d)<r2) M+=m[o+j]; }
  float s2=r2+eps2[0]*9.0f; float gn=M*sqrt(r2)/(s2*sqrt(s2)); float g=0.5f*(gn+sqrt(gn*gn+4.0f*gn*a0[b])); a=-g*e/sqrt(s2); } }
out[3*(o+i)]=a.x; out[3*(o+i)+1]=a.y; out[3*(o+i)+2]=a.z;
"""
ker=mx.fast.metal_kernel(name='pull',input_names=['x','m','cnt','a0','cen','eps2'],output_names=['out'],source=SRC)

def linmat(nu2):
    L=np.zeros((6,6)); L[0,3]=L[1,4]=L[2,5]=1; L[3,0]=1; L[3,4]=2*W; L[4,3]=-2*W; L[5,2]=-nu2; return L

def run(X,M,nu2,a0,times,dt=1/1024,eps=.01):
    """X list of (n,6), M list of masses; returns list over times of padded arrays"""
    B=len(X); cnt=np.array([len(m) for m in M],np.uint32); N=int(cnt.max())
    x=np.zeros((B,N,3),np.float32); v=np.zeros((B,N,3),np.float32); m=np.zeros((B,N),np.float32)
    for b in range(B): x[b,:cnt[b]]=X[b][:,:3]; v[b,:cnt[b]]=X[b][:,3:]; m[b,:cnt[b]]=M[b]
    P=mx.array(np.stack([expm(linmat(k)*dt).T for k in nu2]).astype(np.float32))
    x,v,mm,c_=mx.array(x),mx.array(v),mx.array(m),mx.array(cnt); a_=mx.array(np.array(a0,np.float32)); e2=mx.array(np.array([eps**2],np.float32)); law=max(a0)>0
    cen=mx.zeros((B,3))
    def acc(x,cen):
        # the law's pull is about the fixed middle (0,0,0): a middle worked out from the stars wanders and heats the cluster
        return ker(inputs=[x,mm,c_,a_,cen,e2],grid=(N,B,1),threadgroup=(min(N,64),1,1),output_shapes=[(B,N,3)],output_dtypes=[mx.float32])[0],cen
    a,cen=acc(x,cen); out=[]; s=0
    for t in times:
        while s<round(t/dt):
            v=v+.5*dt*a; y=mx.concatenate([x,v],-1)@P; x,v=y[...,:3],y[...,3:]
            a,cen=acc(x,cen); v=v+.5*dt*a; s+=1
            if s%8==0: mx.eval(x,v,a,cen)
        mx.eval(x,v,a,cen); out.append(np.array(mx.concatenate([x,v],-1)))
    return out

def masses(n,rng):
    g=np.geomspace(.12,3.2,3000); f=np.where(g<.5,g**-1.3,.5*g**-2.3); c=np.cumsum(f*np.gradient(g)); return np.interp(rng.random(n),c/c[-1],g)

def birth(rng,n,rh,q,spin,a0=0.):
    """round Plummer ball cut at 1, speeds round and from its own pull times q; spin 1: not turning seen from far away; 0: turning with the Galaxy"""
    b=rh/1.305; r=np.empty(0)
    while len(r)<n: t=b/np.sqrt(rng.random(4*n)**(-2/3)-1); r=np.r_[r,t[t<1]]
    r=r[:n]; u=rng.normal(size=(n,3)); u/=np.linalg.norm(u,axis=1)[:,None]
    gr=np.geomspace(1e-3,1,800); gn=gr/(gr**2+b*b)**1.5*(1+b*b)**1.5; g=.5*(gn+np.sqrt(gn**2+4*gn*a0)) if a0>0 else gn
    f=(gr**2+b*b)**-2.5; I=np.r_[np.cumsum((.5*(f[1:]*g[1:]+f[:-1]*g[:-1])*np.diff(gr))[::-1])[::-1],0]; s=np.sqrt(I/f)
    v=rng.normal(size=(n,3)); nv=np.linalg.norm(v,axis=1); v*=np.where(nv>2.4,2.4/nv,1)[:,None]; v*=(np.interp(r,gr,s)*q)[:,None]; x=u*r[:,None]
    if spin: v[:,0]+=W*x[:,1]; v[:,1]-=W*x[:,0]
    m=masses(n,rng); Ms=m.sum(); mu=m.copy(); m=m/Ms; x-=(m[:,None]*x).sum(0); v-=(m[:,None]*v).sum(0); return np.c_[x,v],m,Ms

def energy(q,m,nu2,eps):
    d=q[:,None,:3]-q[None,:,:3]; w=m[:,None]*m[None]/np.sqrt((d.astype(float)**2).sum(-1)+eps**2); np.fill_diagonal(w,0)
    return .5*(m*(q[:,3:]**2).sum(1)).sum()-.5*w.sum()+.5*(m*(-q[:,0]**2+nu2*q[:,2]**2)).sum()

TIMES=np.array([3,3.4,4.5,5,6.5,7,9,9.5,12,12.6,16,16.6,21,21.7,27,27.7,34,34.7,41,42.])
def batch(kind,k):
    fn='%s/%s_%03d.npz'%(EXT,kind,k)
    if os.path.exists(fn): return
    rng=np.random.default_rng({'newton':100,'lawc':200000,'lawa':300000}[kind]+k); B=24; t0=time.time(); lu=lambda a,b:np.exp(rng.uniform(np.log(a),np.log(b)))
    wide=k>=24 if kind=='newton' else k%2==1        # wide births, asked for by the spreads of the real lists (no direction used)
    lo=250 if wide else 90; base=np.exp(np.log(lo)+np.log(5200/lo)*((k*.61803)%1)); X=[];M=[];par=[]
    for b in range(B):
        n=int(base*lu(.85,1.0)); rh=lu(.09,.5); q=rng.uniform(.95,1.3); sp=b%2
        if wide: rh=lu(.28,.85); q=rng.uniform(.85,1.1)
        nu=rng.uniform(.5,5.2); a=0.
        if kind!='newton':
            n=int(min(n,1500)); om=229./rng.uniform(5,13); Ms=lu(50,3000); rj=(G*Ms/(2*om**2*1e-6))**(1/3); a=A0[kind]/(rj*1e-3*2*om**2)
        x,m,ms=birth(rng,n,rh,q,sp,a); X.append(x);M.append(m); par.append([n,rh,q,sp,nu,a,ms if kind=='newton' else Ms, ms/n])
    par=np.array(par); o=run(X,M,par[:,4],par[:,5],TIMES,dt=1/1024 if par[:,0].max()<600 else 1/512)
    S=[]
    for t,q in zip(TIMES,o):
        for b in range(B): S.append(q[b,:len(M[b]),:3].astype(np.float32))
    np.savez(fn,par=par,x=np.concatenate(S),m=np.concatenate(M),n=np.array([len(m) for m in M]),times=TIMES)
    print(kind,k,'stars',par[:,0].mean().round(),'%.0f s'%(time.time()-t0),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='test':
        rng=np.random.default_rng(1); X=[];M=[]
        for n,rh in((300,.1),(1200,.1),(1200,.35),(1,.1)):
            x,m,_=birth(rng,n,rh,1.,1); X.append(x);M.append(m)
        X[3][:]=[[.3,.2,.1,.05,-.1,.2]]; M[3][:]=0
        for dt in(1/512,1/1024,1/2048):
            t0=time.time(); o=run(X,M,[3.2]*4,[0]*4,[5,10],dt=dt)
            for b in range(3): e=[energy(q,M[b],3.2,.01) for q in(X[b],o[0][b,:len(M[b])],o[1][b,:len(M[b])])]; print('dt 1/%d n %d energy %.5f %.5f %.5f'%(1/dt,len(M[b]),*e))
            print('lone star against the exact way: ',np.abs(o[1][3,0]-expm(linmat(3.2)*10)@X[3][0]).max(),'%.0f s'%(time.time()-t0),flush=True)
        a=20.; x,m,_=birth(rng,800,.2,1.,1,a); o=run([x],[m],[3.],[a],[2,5,20],dt=1/512); print('law: half-mass radius',[float(np.median(np.linalg.norm(q[:,:3],axis=1)).round(3)) for q in(x,o[0][0],o[1][0],o[2][0])])
    else:
        for k in range(int(sys.argv[2]),int(sys.argv[3])): batch(sys.argv[1],k)
