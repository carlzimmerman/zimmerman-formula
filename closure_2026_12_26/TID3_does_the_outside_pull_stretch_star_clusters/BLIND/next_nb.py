"""Star clusters whose stars pull on each other unevenly: the pull is linearised about the Galaxy's own pull g along x.
One star's potential: -G m/(mu s)/sqrt(x^2/s^2+y^2+z^2), s=sqrt(1+L), mu=g/(a0+g), L=a0/(a0+g).
Units, tide, turning and births as in nbg.py (Newton's tidal radius 1, mass 1, 1/time^2 = 2 Omega^2).
Sets: A a0=9.3603e-11, born in balance; B the same pull, born round; C a0=1.1312e-10, born in balance; N2 plain Newton, new births.
In one batch all four sets start from the same random numbers. usage: next_nb.py test | next_nb.py run first last sets"""
import sys,os,time,numpy as np
from scipy.linalg import expm
import mlx.core as mx
from nbg import birth,linmat,W
H=os.path.dirname(os.path.abspath(__file__)); EXT3=os.path.abspath(H+'/../../../_external_data/tid3_blind')
OM,R0=27.2,8.178; GEXT=OM**2*R0*1e6/3.0856776e19      # m/s^2
A0={'A':9.3603e-11,'B':9.3603e-11,'C':1.1312e-10,'N2':0.,'Q':9.3603e-11}
def pull(a0): return (1.,1.) if a0==0 else (GEXT/(a0+GEXT),np.sqrt(1+a0/(a0+GEXT)))      # mu, s
SRC="""
uint b=thread_position_in_grid.y, i=thread_position_in_grid.x; uint N=x_shape[1]; uint n=cnt[b]; uint o=b*N; float3 a=float3(0); float3 k=float3(1.0f/par[0],1,1);
if(i<n){ float3 p=float3(x[3*(o+i)],x[3*(o+i)+1],x[3*(o+i)+2])*k;
 for(uint j=0;j<n;j++){ float3 d=float3(x[3*(o+j)],x[3*(o+j)+1],x[3*(o+j)+2])*k-p; float q=rsqrt(dot(d,d)+par[2]); a+=m[o+j]*q*q*q*d; } a*=k*par[1]; }
out[3*(o+i)]=a.x; out[3*(o+i)+1]=a.y; out[3*(o+i)+2]=a.z;
"""
ker=mx.fast.metal_kernel(name='uneven',input_names=['x','m','cnt','par'],output_names=['out'],source=SRC)
SRCQ=SRC[:SRC.index("float3 k=")]+"""
if(i<n){ float3 p=float3(x[3*(o+i)],x[3*(o+i)+1],x[3*(o+i)+2]); float k=par[0];
 for(uint j=0;j<n;j++){ float3 d=float3(x[3*(o+j)],x[3*(o+j)+1],x[3*(o+j)+2])-p; float q=rsqrt(dot(d,d)+par[2]); float q2=q*q; float3 e=float3(0,d.y,d.z); a+=m[o+j]*q*q2*(d-2*k*e+3*k*dot(e,e)*q2*d); } a*=par[1]; }
out[3*(o+i)]=a.x; out[3*(o+i)+1]=a.y; out[3*(o+i)+2]=a.z;
"""
kerQ=mx.fast.metal_kernel(name='unevenq',input_names=['x','m','cnt','par'],output_names=['out'],source=SRCQ)
QU=False          # QUMOND: potential -G m nu/r (1 + K/2 (y^2+z^2)/r^2), nu=1/mu, K=1/(1+L)-1; derived from lap(phi) = nu (lap + K d2/dx2) phi_Newton
def force(x,m,c,mu,s,eps=.01):
    if QU: return kerQ(inputs=[x,m,c,mx.array(np.array([(1/s**2-1)/2,1/mu,eps**2],np.float32))],grid=(x.shape[1],x.shape[0],1),threadgroup=(min(x.shape[1],64),1,1),output_shapes=[x.shape],output_dtypes=[mx.float32])[0]
    return ker(inputs=[x,m,c,mx.array(np.array([s,1/(mu*s),eps**2],np.float32))],grid=(x.shape[1],x.shape[0],1),threadgroup=(min(x.shape[1],64),1,1),output_shapes=[x.shape],output_dtypes=[mx.float32])[0]
def run(X,M,nu2,mu,s,times,dt,tide=True):
    B=len(X); cnt=np.array([len(m) for m in M],np.uint32); N=int(cnt.max()); x=np.zeros((B,N,3),np.float32); v=x.copy(); m=np.zeros((B,N),np.float32)
    for b in range(B): x[b,:cnt[b]]=X[b][:,:3]; v[b,:cnt[b]]=X[b][:,3:]; m[b,:cnt[b]]=M[b]
    free=np.zeros((6,6)); free[0,3]=free[1,4]=free[2,5]=1
    P=mx.array(np.stack([expm((linmat(k) if tide else free)*dt).T for k in nu2]).astype(np.float32)); x,v,m,c=mx.array(x),mx.array(v),mx.array(m),mx.array(cnt); a=force(x,m,c,mu,s); out=[]; q=0
    for t in times:
        while q<round(t/dt):
            v=v+.5*dt*a; y=mx.concatenate([x,v],-1)@P; x,v=y[...,:3],y[...,3:]; a=force(x,m,c,mu,s); v=v+.5*dt*a; q+=1
            if q%8==0: mx.eval(x,v,a)
        mx.eval(x,v,a); out.append(np.array(mx.concatenate([x,v],-1)))
    return out
def born(rng,n,rh,q,spin,mu,s,balance):
    """a round ball with the speeds of a round ball under G/(mu s); in balance: x drawn out by s as well"""
    X,m,ms=birth(rng,n,rh,q,0); X[:,3:]/=np.sqrt(mu*s)
    if balance: X[:,0]*=s
    if spin: X[:,3]+=W*X[:,1]; X[:,4]-=W*X[:,0]
    X-=(m[:,None]*X).sum(0); return X,m,ms
TIMES=np.array([3.2,3.8,4.5,5.3,6.3,7.5,9,10.7,12.7,15,18,21.5,26])        # one unit is 25.4 million years: 81 to 661 million years
def batch(kind,k):
    global QU; QU=kind=='Q'
    fn='%s/%s_%03d.npz'%(EXT3,kind,k)
    if os.path.exists(fn): return
    rng=np.random.default_rng(700000+k); lu=lambda a,b:np.exp(rng.uniform(np.log(a),np.log(b))); mu,s=pull(A0[kind]); t0=time.time(); wide=k%2==1; lo=250 if wide else 90; base=np.exp(np.log(lo)+np.log(5200/lo)*((k*.61803+.3)%1)); X=[];M=[];par=[]
    for b in range(24):
        n=int(base*lu(.85,1.)); rh=lu(.28,.85) if wide else lu(.09,.5); q=rng.uniform(.85,1.1) if wide else rng.uniform(.95,1.3); nu=rng.uniform(2.9,3.5)
        x,m,ms=born(np.random.default_rng([k,b,77]),n,rh,q,b%2,mu,s,kind in 'ACQ'); X.append(x); M.append(m); par.append([n,rh,q,b%2,nu,0.,ms,ms/n])
    par=np.array(par); o=run(X,M,par[:,4],mu,s,TIMES,1/1024 if par[:,0].max()<600 else 1/512)
    np.savez(fn,par=par,x=np.concatenate([q[b,:len(M[b]),:3] for q in o for b in range(24)]).astype(np.float32),m=np.concatenate(M),n=np.array([len(m) for m in M]),times=TIMES,mu=mu,s=s); print(kind,k,'stars %d'%par[:,0].mean(),'%.0f s'%(time.time()-t0),flush=True)
def test():
    print('outside pull g %.4e m/s^2'%GEXT)
    for k in 'AC': mu,s=pull(A0[k]); print(k,'g/a0 %.3f mu %.4f L %.4f s %.4f, mean strength %.3f'%(GEXT/A0[k],mu,s*s-1,s,1/(mu*s)))
    mu,s=pull(A0['A']); L=s*s-1; e=.0; ph=lambda p,e2:-1/(mu*s)/np.sqrt(p[0]**2/s**2+p[1]**2+p[2]**2+e2); h=1e-3; I=np.eye(3)
    for p in([.5,.2,.1],[.1,.6,-.3],[.9,.0,.2]):
        p=np.array(p); d2=[(ph(p+h*I[i],0)-2*ph(p,0)+ph(p-h*I[i],0))/h**2 for i in range(3)]; print('  empty space: mu[(1+L)xx+yy+zz] = %.1e of single terms %.1e'%(mu*((1+L)*d2[0]+d2[1]+d2[2]),abs(mu*d2[1])))
    # flux through a sphere must be 4 pi G m
    c,wc=np.polynomial.legendre.leggauss(80); f=(np.arange(160)+.5)*2*np.pi/160; C,F=np.meshgrid(c,f,indexing='ij'); S=np.sqrt(1-C**2); u=np.stack([S*np.cos(F),S*np.sin(F),C],-1)*.7; q3=(u[...,0]**2/s**2+u[...,1]**2+u[...,2]**2)**1.5; gr=u*np.array([1/s**2,1,1])/q3[...,None]/(mu*s)
    fl=mu*((1+L)*gr[...,0]*u[...,0]+gr[...,1]*u[...,1]+gr[...,2]*u[...,2])/.7*.49; print('  flux over 4 pi G m: %.6f'%((fl*wc[:,None]).sum()*2*np.pi/160/(4*np.pi)))
    x=np.random.default_rng(1).normal(size=(1,40,3)).astype(np.float32)*.3; m=np.full((1,40),.025,np.float32); a=np.array(force(mx.array(x),mx.array(m),mx.array(np.array([40],np.uint32)),mu,s)); U=lambda p:sum(.025*ph(p-x[0,j].astype(float),1e-4) for j in range(40) if j!=3)
    print('  chip against the slope of the potential:',a[0,3].round(4),np.array([-(U(x[0,3]+1e-4*I[i])-U(x[0,3]-1e-4*I[i]))/2e-4 for i in range(3)]).round(4))
    for name,bal in(('born in balance',True),('born round',False)):
        X=[];M=[]
        for b in range(8): z=born(np.random.default_rng(b),1500,.25,1.,0,mu,s,bal); X.append(z[0]); M.append(z[1])
        o=run(X,M,[0]*8,mu,s,[1,3,6],1/512,tide=False)
        for t,q in zip((0,1,3,6),[np.stack(X)]+o):
            y=q[...,:3]-np.median(q[...,:3],1,keepdims=True); r=np.sqrt((y[...,0]/s)**2+y[...,1]**2+y[...,2]**2); A=np.median(abs(y),1).mean(0); V=q[...,3:].std(1).mean(0); print('  no tide, %s, time %d: half-star radius %.3f, width x/(yz) %.3f (balance %.3f), speed x/(yz) %.3f'%(name,t,np.median(r,1).mean(),A[0]/A[1:].mean(),s,V[0]/V[1:].mean()),flush=True)
def testq():
    global QU; QU=True; mu,s=pull(A0['Q']); K=1/s**2-1; ph=lambda d:-1/mu/np.sqrt((d**2).sum()+1e-4)*(1+K/2*(d[1]**2+d[2]**2)/((d**2).sum()+1e-4)); h=1e-3; I=np.eye(3); print('QUMOND nu %.4f K %.4f'%(1/mu,K))
    lap=lambda f,p:[(f(p+h*I[i])-2*f(p)+f(p-h*I[i]))/h**2 for i in range(3)]; f0=lambda d:-1/mu/np.sqrt((d**2).sum())*(1+K/2*(d[1]**2+d[2]**2)/(d**2).sum()); n0=lambda d:-1/np.sqrt((d**2).sum())
    for p in([.5,.2,.1],[.1,.6,-.3]): p=np.array(p); print('  lap phi %.5f, nu K d2/dx2 of the Newton one %.5f'%(sum(lap(f0,p)),K/mu*lap(n0,p)[0]))
    x=np.random.default_rng(1).normal(size=(1,40,3)).astype(np.float32)*.3; m=np.full((1,40),.025,np.float32); a=np.array(force(mx.array(x),mx.array(m),mx.array(np.array([40],np.uint32)),mu,s)); U=lambda p:sum(.025*ph(p-x[0,j].astype(float)) for j in range(40) if j!=3)
    print('  chip',a[0,3].round(4),'slope',np.array([-(U(x[0,3]+1e-4*I[i])-U(x[0,3]-1e-4*I[i]))/2e-4 for i in range(3)]).round(4))
if __name__=='__main__':
    if sys.argv[1]=='testq': testq(); sys.exit()
    if sys.argv[1]=='test': test()
    else:
        for k in range(int(sys.argv[2]),int(sys.argv[3])):
            for kind in sys.argv[4].split(','): batch(kind,k)
