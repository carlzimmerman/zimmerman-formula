"""SYN23: the live run of syn23_drift.py on the graphics chip (Metal through MLX, single precision for tracers, double for the two galaxies). Same equations, same step, same start.
Lengths in units of 50 kpc inside the kernels, and nothing nearer than the first node (0.25 kpc) in the outer moments, so that r^-(2l+1) stays in range. python3 -B syn23_gpu.py test -> compares with the C program."""
import math,sys,os,time
import numpy as np, mlx.core as mx
import syn23_drift as S, hub
G=S.G; UL=50.; NR=130; S0=math.log(.25); DS=math.log(3000/.25)/(NR-1)
HEAD='''
#define ID(l,m) ((l)*((l)+1)/2+(m))
template<int L> inline void solid(float x,float y,float z,thread float*re,thread float*im){
  float r2=x*x+y*y+z*z; re[0]=1;im[0]=0;
  for(int m=0;m<=L;m++){
    if(m>0){float a=re[ID(m-1,m-1)],b=im[ID(m-1,m-1)],k=2*m-1; re[ID(m,m)]=k*(x*a-y*b); im[ID(m,m)]=k*(x*b+y*a);}
    if(m<L){float k=2*m+1; re[ID(m+1,m)]=k*z*re[ID(m,m)]; im[ID(m+1,m)]=k*z*im[ID(m,m)];}
    for(int l=m+1;l<L;l++){float q=1.0f/(l-m+1),a=(2*l+1)*z*q,b=(l+m)*r2*q; re[ID(l+1,m)]=a*re[ID(l,m)]-b*re[ID(l-1,m)]; im[ID(l+1,m)]=a*im[ID(l,m)]-b*im[ID(l-1,m)];}
  }
}
'''
MOM='''
  uint i=thread_position_in_grid.x; const int NLM=ID(L+1,0); float re[NLM],im[NLM];
  float x=(X[3*i]-c[0])*IU,y=(X[3*i+1]-c[1])*IU,z=(X[3*i+2]-c[2])*IU,r2=x*x+y*y+z*z+1e-12f,s=(0.5f*log(r2)-Sz)/Ds; if(s>NR-1.001f) return; if(s<0) s=0; int j=int(s); float w=s-j,m=mass[i]; solid<L>(x,y,z,re,im); float p=1/max(sqrt(r2),exp(Sz)),q=p*p;
  for(int l=0;l<=L;l++){ for(int k=0;k<=l;k++){ int d=ID(l,k); float u=m*re[d],v=m*im[d]; int a=4*(j*NLM+d),b=a+4*NLM;
      atomic_fetch_add_explicit(&W[a],(1-w)*u,memory_order_relaxed); atomic_fetch_add_explicit(&W[b],w*u,memory_order_relaxed); atomic_fetch_add_explicit(&W[a+2],(1-w)*u*p,memory_order_relaxed); atomic_fetch_add_explicit(&W[b+2],w*u*p,memory_order_relaxed);
      if(k>0){ atomic_fetch_add_explicit(&W[a+1],(1-w)*v,memory_order_relaxed); atomic_fetch_add_explicit(&W[b+1],w*v,memory_order_relaxed); atomic_fetch_add_explicit(&W[a+3],(1-w)*v*p,memory_order_relaxed); atomic_fetch_add_explicit(&W[b+3],w*v*p,memory_order_relaxed);} }
    p*=q; }
'''
PUL='''
  uint i=thread_position_in_grid.x; const int NLM=ID(L+1,0); float re[NLM],im[NLM]; float3 T=0;
  for(int g=0;g<2;g++){
    float x=(X[3*i]-c[3*g])*IU,y=(X[3*i+1]-c[3*g+1])*IU,z=(X[3*i+2]-c[3*g+2])*IU,r2=x*x+y*y+z*z+1e-12f,r=sqrt(r2);
    if(live[g]>0){ float s=(log(r)-Sz)/Ds,low=1; if(s<0){low=r/exp(Sz);s=0;} bool in=low<1; if(s>NR-1.001f)s=NR-1.001f; int j=int(s); float w=s-j; solid<L>(x,y,z,re,im);
      float ax=0,ay=0,az=0,ar=0,p=in?exp(-Sz):1/r,q=p*p,f=in?low*low:1.0f; const device float*I=In+(g*NR+j)*2*NLM; const device float*O=Out+(g*NR+j)*2*NLM;
      for(int l=0;l<=L;l++){ for(int k=0;k<=l;k++){ int d=ID(l,k); float ir=((1-w)*I[2*d]+w*I[2*d+2*NLM])*f,ii=((1-w)*I[2*d+1]+w*I[2*d+1+2*NLM])*f,Fr=(1-w)*O[2*d]+w*O[2*d+2*NLM]+p*ir,Fi=(1-w)*O[2*d+1]+w*O[2*d+1+2*NLM]+p*ii,n=NN[d];
          ar-=n*(2*l+1)*p*(ir*re[d]+ii*im[d]);
          if(l>0){ float pr=0,pi=0,mr,mi; if(k+1<=l-1){pr=-re[ID(l-1,k+1)];pi=-im[ID(l-1,k+1)];} if(k>0){float h=float(l+k)*(l+k-1); mr=h*re[ID(l-1,k-1)];mi=h*im[ID(l-1,k-1)];} else {mr=pr;mi=-pi;}
            float xr=.5f*(pr+mr),xi=.5f*(pi+mi),yr=.5f*(pi-mi),yi=-.5f*(pr-mr); ax+=n*(xr*Fr+xi*Fi); ay+=n*(yr*Fr+yi*Fi); if(k<=l-1){float h=l+k; az+=n*h*(re[ID(l-1,k)]*Fr+im[ID(l-1,k)]*Fi);} } }
        p*=q; }
      ar/=r2; T+=float3(ax+ar*x,ay+ar*y,az+ar*z); }
    float m; int n=NT; float rn=exp(Bz); if(r<rn) m=B[g*n]*r2*r/(rn*rn*rn); else { float s=(log(r)-Bz)/Bd; if(s>=n-1) m=B[g*n+n-1]; else { int j=min(int(s),n-2); m=B[g*n+j]+(s-j)*(B[g*n+j+1]-B[g*n+j]); } }
    float3 a=-m/(r2*r)*float3(x,y,z); T+=a; for(int k=0;k<3;k++) R[6*i+3*g+k]=a[k]*mass[i];
  }
  A[3*i]=T.x*GU;A[3*i+1]=T.y*GU;A[3*i+2]=T.z*GU;
'''
MU=1e6                                                        # mass unit in the kernels, Msun
def norm(L):
    N=np.zeros((L+1)*(L+2)//2)
    for l in range(L+1):
        for k in range(l+1): N[l*(l+1)//2+k]=(2 if k else 1)*math.factorial(l-k)/math.factorial(l+k)
    return N
class Live(S.Live):
    """as S.Live; tracers and stars live on the chip as one row of bodies: Milky Way halo, Clouds' halo, stars (massless)"""
    def __init__(s,*a,**k):
        s.ready=False; super().__init__(*a,**k); s.k=[0,s.n[0],s.n[0]+s.n[1],s.n[0]+s.n[1]+len(s.S)]; s.home=[(x-c,v-u) for x,v,c,u in zip(s.X,s.V,s.c,s.u)]
        s.Y=mx.array(np.concatenate(s.X+[s.S]).astype(np.float32)); s.U=mx.array(np.concatenate(s.V+[s.T]).astype(np.float32)); s.M=mx.array((np.concatenate(s.m+[s.W*0])/MU).astype(np.float32)); s.Bt=mx.array((np.stack(s.b)/MU).astype(np.float32).ravel()); s.NN=mx.array(norm(s.L).astype(np.float32)); s.live=mx.array(np.array([float(q>0) for q in s.n[:2]],np.float32)); s.hd=f"#define IU {1/UL:.9e}f\n#define NR {NR}\n#define Sz {S0-math.log(UL):.9e}f\n#define Ds {DS:.9e}f\n#define NT {len(S.RQ)}\n#define Bz {S.LQ[0]-math.log(UL):.9e}f\n#define Bd {S.DL:.9e}f\n#define GU {G*MU/UL**2:.9e}f\n"
        s.km=mx.fast.metal_kernel(name=f"syn23_mom{s.L}",input_names=["X","mass","c"],output_names=["W"],source=MOM,header=s.hd+HEAD,atomic_outputs=True); s.kp=mx.fast.metal_kernel(name=f"syn23_pul{s.L}",input_names=["X","mass","c","In","Out","NN","live","B"],output_names=["A","R"],source=PUL,header=s.hd+HEAD); s.ready=True; s.acc()
    def acc(s):
        if not s.ready: return
        nl=(s.L+1)*(s.L+2)//2; C=mx.array(s.c.astype(np.float32)); I=[];O=[]
        for j in (0,1):
            if not s.n[j]: I.append(mx.zeros((NR,nl,2)));O.append(mx.zeros((NR,nl,2)));continue
            W=s.km(inputs=[s.Y[s.k[j]:s.k[j+1]],s.M[s.k[j]:s.k[j+1]],C[j]],template=[("L",s.L)],grid=(s.n[j],1,1),threadgroup=(256,1,1),output_shapes=[(NR,nl,4)],output_dtypes=[mx.float32],init_value=0)[0]
            a,b=W[:,:,:2],W[:,:,2:]; I.append(mx.cumsum(a,axis=0)-.5*a); O.append(mx.cumsum(b,axis=0,reverse=True)-.5*b)
        s.A_,R=s.kp(inputs=[s.Y,s.M,C.reshape(-1),mx.stack(I),mx.stack(O),s.NN,s.live,s.Bt],template=[("L",s.L)],grid=(s.k[3],1,1),threadgroup=(256,1,1),output_shapes=[(s.k[3],3),(s.k[3],2,3)],output_dtypes=[mx.float32,mx.float32])
        f=-mx.sum(R,axis=0); hub.wait(s.A_,f,s.Y,s.U); f=np.array(f,float)*G*MU*MU/UL**2
        e=s.c[1]-s.c[0]; d=np.sqrt(e@e); q=G*np.interp(math.log(d),S.LQ,s.b[0])*s.mb[1]/d**3*e; f[0]+=q; f[1]-=q; s.a=f/s.mb[:,None]
    def step(s):
        h=s.dt; s.u=s.u+h/2*s.a; s.c=s.c+h*s.u; s.U=s.U+h/2*s.A_; s.Y=s.Y+h*s.U; s.extra(); s.acc(); s.u=s.u+h/2*s.a; s.U=s.U+h/2*s.A_; s.t+=h*S.TU
    def extra(s): pass
    def P(s): s.back(); return super().P()
    def back(s):
        """bring the bodies back to ordinary memory"""
        hub.wait(s.Y,s.U); y=np.array(s.Y,float); u=np.array(s.U,float); s.X=[y[s.k[j]:s.k[j+1]] for j in (0,1)]; s.V=[u[s.k[j]:s.k[j+1]] for j in (0,1)]; s.S=y[s.k[2]:]; s.T=u[s.k[2]:]
if __name__=="__main__" and sys.argv[1]=="test":
    a,b,*_=S.galaxies("canonical","main",243.); K=dict(N=60000,nstar=8000,nt=1); x,v=np.array([60.,20,10]),np.array([-50.,250,30.])
    for L in (4,6):
        p=S.Live(a,b,x,v,L=L,**K); q=Live(a,b,x,v,L=L,**K); A=np.concatenate(p.A+[p.B]); B=np.array(q.A_,float); r=np.sqrt((A*A).sum(1)); d=np.sqrt(((A-B)**2).sum(1))/r; print(f"order {L}: relative difference of the pulls, median {np.median(d):.1e}, 99.9 per cent below {np.quantile(d,.999):.1e}, largest {d.max():.1e}; pull on the two discs {abs(p.a-q.a).max()/abs(p.a).max():.1e}")
        for z in (p,q): t=time.time(); [z.step() for _ in range(100)]; z.sec=time.time()-t
        q.back(); print(f"   after 100 steps: discs apart by {abs(p.c-q.c).max():.4f} kpc, {abs(p.u-q.u).max():.4f} km/s; stars by {np.median(abs(p.S-q.S)):.1e} kpc in the median; seconds {p.sec:.1f} on the processor, {q.sec:.1f} on the chip")
