"""Blind repeat of SYN24, library. Units kpc, km/s, 1e10 Msun, time in kpc/(km/s) = 977.8 Myr. Information only.
Halos: tracers of cold dark energy, field in multipoles about each galaxy's ordinary centre, on the graphics chip (own Metal kernels).
Ordinary balls: round, mass table; they feel the exact opposite of what they do to the tracers."""
import os,sys,math
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
os.environ.setdefault("MLX_MAX_OPS_PER_BUFFER","400"); os.environ.setdefault("MLX_MAX_MB_PER_BUFFER","4000")
sys.dont_write_bytecode=True
import numpy as np, mlx.core as mx
from scipy.optimize import nnls
from scipy.special import erf
HERE=os.path.dirname(os.path.abspath(__file__)); BASE=os.path.abspath(HERE+"/../..")
sys.path.insert(0,BASE+"/SYN22_moving/repeat")
from rp_mass import mw_shell                       # the census of ordinary matter as mass inside spheres (SYN22's repeat)
G=6.674e-11*1.989e30/3.0857e19/1e6*1e10; TU=977.7922
X0=np.array([-1.046,-40.616,-27.537]); V0=np.array([-53.95,-228.51,217.55]); D0=float(np.linalg.norm(X0)); VR0=float(X0@V0/D0); VT0=float(math.sqrt(V0@V0-VR0**2))
MB=(6.6721,.407); SOFT=.3
TR=np.geomspace(.02,5000,1500); LTR=np.log(TR)
T=np.load(BASE+"/SYN23_drift_with_halo/repeat/rp_halo_tables.npz")
def ball(k):
    if k==0:
        r,s,g=mw_shell(); m=(s+g)/1e10; m*=MB[0]/m[-1]; return np.where(TR<r[0],m[0]*(TR/r[0])**2.5,np.interp(TR,r,m))
    gi=lambda x:erf(x)-2/np.sqrt(np.pi)*x*np.exp(-x*x); return MB[1]*(.6*gi(TR/np.sqrt(2))+.4*gi(TR/np.sqrt(18)))
BM=[ball(0),ball(1)]
def halo_table(ft,k,cut):
    r,m=T["r"],T[f"{ft}_{'mw' if k==0 else 'cl'}"]/1e10; c=np.interp(cut,r,m); return np.minimum(np.where(TR<r[0],m[0]*TR/r[0],np.interp(TR,r,m)),c)
def total(ft,k,r,cut=1e9): return np.interp(r,TR,BM[k]+halo_table(ft,k,cut))
def r_tidal(ft,D):
    q=2*total(ft,0,D,400.)/D**3; k=TR>2; f=(BM[1]+halo_table(ft,1,1e9))/TR**3-q; i=np.where(k&(f<0))[0][0]; return float(np.interp(0,[-f[i-1],-f[i]],[TR[i-1],TR[i]]))
def potential(M):
    g=G*M/(TR**2+SOFT**2)**1.5*TR; p=np.r_[0,np.cumsum((g[1:]*TR[1:]+g[:-1]*TR[:-1])/2*np.diff(LTR))]; return p-p[-1]-G*M[-1]/TR[-1]
class Settled:
    """isotropic speeds, a sum of steps in energy with weights >= 0 fitted so that the density comes back"""
    def __init__(s,phi,rho,rmin,rmax,nr=260,ne=190):
        r=np.geomspace(rmin,rmax*.9995,nr); s.phi=phi; p=np.interp(np.log(r),LTR,phi); d=rho(r); e=np.interp(np.log(np.r_[np.geomspace(rmin*1.02,rmax*.8,ne-40),rmax*(1-np.geomspace(.2,1e-4,60)[1:]),rmax]),LTR,phi); s.e=np.r_[e[0]-1e-9,e]; s.e[0]=phi[0]-1
        A=s.cum(p); A=np.diff(A,axis=1)/d[:,None]; sc=A.max(0); f,_=nnls(A/sc,np.ones(nr),maxiter=20000); s.f=f/sc; s.err=A@s.f-1; s.r=r
    def cum(s,p): return np.maximum(s.e[None]-p[:,None],0)**1.5
    def draw(s,r,rng):
        p=np.interp(np.log(r),LTR,s.phi); out=np.empty(len(r))
        for a in range(0,len(r),20000):
            q=s.cum(p[a:a+20000]); w=np.cumsum(np.diff(q,axis=1)*s.f,1); u=rng.random(len(q))*w[:,-1]; j=np.minimum((w<u[:,None]).sum(1),w.shape[1]-1); i=np.arange(len(q)); lo,hi=q[i,j],q[i,j+1]
            out[a:a+20000]=np.sqrt(2*(lo+(hi-lo)*rng.random(len(q)))**(2/3))
        return out
def iso(n,rng): z=rng.uniform(-1,1,n); a=rng.uniform(0,2*np.pi,n); q=np.sqrt(1-z*z); return np.c_[q*np.cos(a),q*np.sin(a),z]
def halo_tracers(ft,k,cut,n,rng):
    """n pairs; more tracers near the middle (tracer mass goes as r+50 or r+15)"""
    H=halo_table(ft,k,cut); i=TR<=cut; r=np.r_[TR[i],cut]; m=np.r_[H[i],H[-1]]; b=50. if k==0 else 15.; dm=np.diff(m); c=np.r_[0,np.cumsum(dm/(np.sqrt(r[1:]*r[:-1])+b))]
    u=(rng.permutation(n)+rng.random(n))/n*c[-1]; x=np.interp(u,c,r); w=x+b; w*=m[-1]/w.sum()/2
    phi=potential(BM[k]+H); g=np.gradient(np.interp(np.log(np.geomspace(.05,cut,600)),LTR,H),np.geomspace(.05,cut,600)); gr=np.geomspace(.05,cut,600)
    S=Settled(phi,lambda q:np.interp(q,gr,g)/q**2,.1,cut); v=S.draw(x,rng)
    w=w*(1+np.interp(np.log(x),np.log(S.r),S.err))      # the density the speeds really give (a sharp edge cannot be held by equal speeds in all directions)
    X=x[:,None]*iso(n,rng); V=v[:,None]*iso(n,rng); return np.r_[X,-X],np.r_[V,-V],np.r_[w,w],S
def round_radius(ft,k,cut,x,v):
    """radius of the round orbit with the same energy in the lone galaxy"""
    M=BM[k]+halo_table(ft,k,cut); phi=potential(M); e=phi+.5*G*M*TR**2/(TR**2+SOFT**2)**1.5; assert (np.diff(e)>0).all()
    return np.interp(np.interp(np.log(np.linalg.norm(x,axis=1)),LTR,phi)+.5*(v*v).sum(1),e,TR)
def star_tracers(ft,n,rng):
    phi=potential(BM[0]+halo_table(ft,0,400.)); S=Settled(phi,lambda q:(q*q+4)**-2.,3.,2500.); u=(rng.permutation(n)+rng.random(n))/n; x=20*(250/20)**u; w=x**3*(x*x+4)**-2; v=S.draw(x,rng); X=x[:,None]*iso(n,rng); V=v[:,None]*iso(n,rng); return np.r_[X,-X],np.r_[V,-V],np.r_[w,w],S
# ---------- field on the graphics chip
NR=200; RN=np.geomspace(.2,4000,NR); L0=math.log(RN[0]); DL=math.log(RN[1]/RN[0]); NCOP=64
HARM="""
 // real harmonics at the unit vector n; value in .x, slope in .yzw
 #define MUL(a,b) float4((a).x*(b).x,(a).x*(b).yzw+(b).x*(a).yzw)
"""
def harm(L,body):
    """unrolled recursion: calls body(index,l,name)"""
    s="float4 X=float4(n.x,1,0,0),Y=float4(n.y,0,1,0),Z=float4(n.z,0,0,1); float4 c0=float4(1,0,0,0),s0=float4(0);\n"; idx=lambda l,m:l*l+l+m
    for m in range(L+1):
        if m: s+=f"float4 c{m}=MUL(X,c{m-1})-MUL(Y,s{m-1}),s{m}=MUL(X,s{m-1})+MUL(Y,c{m-1});\n"
        q=math.sqrt((2*m+1)/(4*math.pi)*math.prod((2*i-1)/(2*i) for i in range(1,m+1)))*(math.sqrt(2) if m else 1)
        for l in range(m,L+1):
            if l==m: s+=f"float4 p{l}_{m}=float4({q:.9e}f,0,0,0);\n"
            else:
                a=math.sqrt((4*l*l-1)/(l*l-m*m)); s+=f"float4 p{l}_{m}={a:.9e}f*MUL(Z,p{l-1}_{m})"
                if l>m+1: b=math.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1)); s+=f"-{a*b:.9e}f*p{l-2}_{m}"
                s+=";\n"
            s+="{float4 y=MUL(p%d_%d,c%d);%s}\n"%(l,m,m,body(idx(l,m)))
            if m: s+="{float4 y=MUL(p%d_%d,s%d);%s}\n"%(l,m,m,body(idx(l,-m)))
    return s
class Field:
    def __init__(s,L=4):
        s.L=L; s.nl=(L+1)**2; lo=np.minimum(RN[:,None],RN[None]); hi=np.maximum(RN[:,None],RN[None]); K=[];Kp=[]; low=np.tril(np.ones((NR,NR)),-1)+.5*np.eye(NR); up=np.triu(np.ones((NR,NR)),1)+.5*np.eye(NR)
        for l in range(L+1):
            k=-G*4*np.pi/(2*l+1)*(lo/hi)**l/hi; kp=k*(low*(-(l+1))+up*l)/RN[:,None]
            for m in range(2*l+1): K.append(k); Kp.append(kp)
        s.K=mx.array(np.array(K,np.float32)); s.Kp=mx.array(np.array(Kp,np.float32)); dens="for(int j=0;j<1;j++){}"
        head=HARM; pre=f"uint i=thread_position_in_grid.x; float3 d=float3(x[3*i],x[3*i+1],x[3*i+2])-float3(c[0],c[1],c[2]); float r=max(length(d),1e-6f); float3 n=d/r; float t=clamp((log(r)-({L0:.9e}f))/{DL:.9e}f,0.0f,{NR-1.001:.6f}f); int k=int(t); t-=k;\n"
        s.dep=mx.fast.metal_kernel(name=f"dep{L}",input_names=["x","m","c"],output_names=["a"],atomic_outputs=True,header=head,source=pre+f"uint o=(i%{NCOP})*{NR*s.nl}+k*{s.nl}; float w0=m[i]*(1-t),w1=m[i]*t;\n"+harm(L,lambda q:f"atomic_fetch_add_explicit(&a[o+{q}],w0*y.x,memory_order_relaxed);atomic_fetch_add_explicit(&a[o+{q+s.nl}],w1*y.x,memory_order_relaxed);"))
        s.ev=mx.fast.metal_kernel(name=f"ev{L}",input_names=["x","c","f","g"],output_names=["a"],header=head,source=pre+f"int o=k*{s.nl},p=o+{s.nl}; float fr=0; float3 ft=float3(0);\n"+harm(L,lambda q:f"fr+=(g[o+{q}]*(1-t)+g[p+{q}]*t)*y.x; ft+=(f[o+{q}]*(1-t)+f[p+{q}]*t)*y.yzw;")+"ft-=n*dot(n,ft); float3 e=-(fr*n+ft/r); a[3*i]=e.x;a[3*i+1]=e.y;a[3*i+2]=e.z;")
    def tables(s,x,m,c):
        n=m.shape[0]; a=s.dep(inputs=[mx.contiguous(x),m,mx.contiguous(c)],grid=(n,1,1),threadgroup=(256,1,1),output_shapes=[(NCOP*NR*s.nl,)],output_dtypes=[mx.float32],init_value=0)[0].reshape(NCOP,NR,s.nl).sum(0); a=a.T[:,:,None]; return (s.K@a)[:,:,0].T,(s.Kp@a)[:,:,0].T
    def acc(s,x,c,tab):
        n=x.shape[0]; return s.ev(inputs=[x,mx.contiguous(c),mx.contiguous(tab[0]),mx.contiguous(tab[1])],grid=(n,1,1),threadgroup=(256,1,1),output_shapes=[(n,3)],output_dtypes=[mx.float32])[0]
BN=2048; BL0=math.log(.02); BDL=(math.log(5000)-BL0)/(BN-1); _r=np.exp(BL0+BDL*np.arange(BN)); BTn=[np.interp(np.log(_r),LTR,b)*G/(_r**2+SOFT**2)**1.5 for b in BM]; BT=[mx.array(b.astype(np.float32)) for b in BTn]
def ball_pull(x,c,k):
    d=x-c; r=mx.sqrt((d*d).sum(1)+1e-8); t=mx.clip((mx.log(r)-BL0)/BDL,0,BN-1.01); j=t.astype(mx.int32); t=t-j; b=BT[k]; return -d*(b[j]*(1-t)+b[j+1]*t)[:,None]
BK=mx.fast.metal_kernel(name="ballk",input_names=["x","c","b"],output_names=["a"],source=f"""uint i=thread_position_in_grid.x; float3 d=float3(x[3*i],x[3*i+1],x[3*i+2])-float3(c[0],c[1],c[2]); float t=clamp((0.5f*log(dot(d,d)+1e-8f)-({BL0:.9e}f))/{BDL:.9e}f,0.0f,{BN-1.01:.6e}f); int j=int(t); t-=j; d*=-(b[j]*(1-t)+b[j+1]*t); a[3*i]=d.x;a[3*i+1]=d.y;a[3*i+2]=d.z;""")
def ball_pull(x,c,k): n=x.shape[0]; return BK(inputs=[x,mx.contiguous(c),BT[k]],grid=(n,1,1),threadgroup=(min(n,256),1,1),output_shapes=[(n,3)],output_dtypes=[mx.float32])[0]
# the way home: pair i and its mirror i+n go together, with the chance pg, both turned by the same random turn
HK=mx.fast.metal_kernel(name="homek",input_names=["x","v","hx","hv","c","u","pg","key"],output_names=["xo","vo"],header="inline uint pcg(thread uint&s){s=s*747796405u+2891336453u; uint w=((s>>((s>>28u)+4u))^s)*277803737u; return (w>>22u)^w;} inline float uni(thread uint&s){return (float(pcg(s)>>8)+0.5f)/16777216.0f;}",
 source="""uint i=thread_position_in_grid.x,n=hx_shape[0]; uint s=i*1664525u+key[0]; pcg(s); s^=key[1]; pcg(s); pcg(s); bool go=uni(s)<pg[i]; float3 a,b,C=float3(c[0],c[1],c[2]),W=float3(u[0],u[1],u[2]);
 if(go){float u1=uni(s),u2=6.283185307f*uni(s),u3=6.283185307f*uni(s); float p=sqrt(1-u1),r=sqrt(u1); float4 q=float4(p*sin(u2),p*cos(u2),r*sin(u3),r*cos(u3)); float3 A=float3(hx[3*i],hx[3*i+1],hx[3*i+2]),B=float3(hv[3*i],hv[3*i+1],hv[3*i+2]);
  a=A+2*cross(q.xyz,cross(q.xyz,A)+q.w*A); b=B+2*cross(q.xyz,cross(q.xyz,B)+q.w*B);}
 for(uint k=0;k<2;k++){uint o=3*(i+k*n); float g=k?-1.0f:1.0f; float3 X=go?C+g*a:float3(x[o],x[o+1],x[o+2]),V=go?W+g*b:float3(v[o],v[o+1],v[o+2]); for(int l=0;l<3;l++){xo[o+l]=X[l];vo[o+l]=V[l];}}""")
_kr=np.random.default_rng(0)
def reseed(n): global _kr; _kr=np.random.default_rng(n)
def go_home(x,v,hx,hv,c,u,pg):
    n=hx.shape[0]; key=mx.array(_kr.integers(0,2**32,2,dtype=np.uint32)); return HK(inputs=[mx.contiguous(x),mx.contiguous(v),hx,hv,mx.contiguous(c),mx.contiguous(u),(pg if isinstance(pg,mx.array) else mx.full((n,),pg,dtype=mx.float32)),key],grid=(n,1,1),threadgroup=(256,1,1),output_shapes=[(2*n,3)]*2,output_dtypes=[mx.float32]*2)
def lb(v): return [float(np.degrees(np.arctan2(v[1],v[0]))),float(np.degrees(np.arcsin(v[2]/np.linalg.norm(v))))]
def fits(X,V,W,lo=40.,hi=120.):
    """X, V of the stars against the disc. main: travel + mean turning about the axis + moving out + over the pole. plain: travel + free solid turning. los: line of sight from the centre. mean: no turning at all."""
    r=np.linalg.norm(X,axis=1); k=(r>lo)&(r<hi); X,V,W,r=X[k],V[k],W[k],r[k]; n=X/r[:,None]; R=np.hypot(n[:,0],n[:,1])+1e-12; ph=np.c_[-n[:,1]/R,n[:,0]/R,0*R]; th=np.cross(ph,n); q=np.sqrt(W); I=np.repeat(np.eye(3)[None],len(r),0)
    ls=lambda A,b:-np.linalg.lstsq((A*q[:,None,None]).reshape(-1,A.shape[2]),(b*q[:,None]).ravel(),rcond=None)[0][:3]
    phs=ph*R[:,None]; ths=np.cross(phs,n)
    o={"main":ls(np.concatenate([I,phs[:,:,None],n[:,:,None],ths[:,:,None]],2),V),"plain":ls(np.concatenate([I,np.stack([np.cross(e,X/80.) for e in np.eye(3)],2)],2),V),"mean":-(W[:,None]*V).sum(0)/W.sum()}
    o["los"]=-np.linalg.lstsq(np.c_[n,np.ones(len(r))]*q[:,None],(V*n).sum(1)*q,rcond=None)[0][:3]; return o
