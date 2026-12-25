/* HBM4 second program: inner loops. */
#include <math.h>
#include <string.h>
#include <stdint.h>
/* K[M][N=ns*nr][I]: line likelihood averaged over hat cells in ln V, sig, rt and box cells in tilt.
   L[nsf][nrf][nu] likelihood on fine sig, rt and u=iu*du. */
void kgrid(const float*L,int nsf,int nrf,int nu,double du,const double*sigf,const double*rtf,
  const int*s0,const double*sw,const int*r0,const double*rw,int ns,int nr,
  const double*Vf,const int*m0,const double*mw,int nVf,int M,
  const double*sini,const double*iw,const int*icell,int nif,int I,double xR,double k,float*K){
  int N=ns*nr; float tmp[256];
  for(int a=0;a<nsf;a++)for(int b=0;b<nrf;b++){
    const float*T=L+((size_t)a*nrf+b)*nu; double fac=1/(1-exp(-xR/rtf[b]));
    for(int v=0;v<nVf;v++){
      double vf=Vf[v]*fac,vr=vf*vf-k*sigf[a]*sigf[a]; vr=vr>1?sqrt(vr):1;
      for(int i=0;i<I;i++)tmp[i]=0; float any=0;
      for(int i=0;i<nif;i++){double x=vr*sini[i]/du;int n=(int)x;if(n>=nu-1)continue;float fr=x-n;float l=T[n]+fr*(T[n+1]-T[n]);l*=iw[i];tmp[icell[i]]+=l;any+=l;}
      if(any<=1e-30f)continue;
      for(int p=0;p<2;p++)for(int q=0;q<2;q++)for(int r=0;r<2;r++){
        double w=sw[2*a+p]*rw[2*b+q]*mw[2*v+r]; if(w==0)continue;
        float*o=K+(((size_t)(m0[v]+r))*N+(s0[a]+p)*nr+(r0[b]+q))*I; float fw=w;
        for(int i=0;i<I;i++)o[i]+=fw*tmp[i];}
    }}
}
void contract(const float*K,const float*w,int JM,int N,int I,float*out){
  int act[4096],n=0; for(int i=0;i<N;i++)if(w[i]>1e-5f)act[n++]=i;
  memset(out,0,sizeof(float)*(size_t)JM*I);
  for(int g=0;g<JM;g++){const float*Kg=K+(size_t)g*N*I;float*o=out+(size_t)g*I;
    for(int a=0;a<n;a++){const float*x=Kg+(size_t)act[a]*I;float f=w[act[a]];for(int i=0;i<I;i++)o[i]+=f*x[i];}}
}
void selcontract(const uint8_t*X,const float*w,const float*tab,int J,int M,int N,int I,float*out){
  int act[4096],n=0; for(int i=0;i<N;i++)if(w[i]>3e-5f)act[n++]=i;
  memset(out,0,sizeof(float)*(size_t)J*M*I);
  for(int j=0;j<J;j++){const float*t=tab+(size_t)j*256;
   for(int m=0;m<M;m++){const uint8_t*Xg=X+((size_t)j*M+m)*N*I;float*o=out+((size_t)j*M+m)*I;
    for(int a=0;a<n;a++){const uint8_t*x=Xg+(size_t)act[a]*I;float f=w[act[a]];for(int i=0;i<I;i++)o[i]+=f*t[x[i]];}}}
}
static inline float fexp(float x){ /* relative error about 1e-6, x in -87..0 or so */
  x=x<-86.f?-86.f:x; float t=x*1.44269504f; float n=floorf(t+0.5f); float r=(x-n*0.693359375f)+n*2.12194440e-4f;
  float p=1.f+r*(1.f+r*(0.5f+r*(0.16666667f+r*(0.041666668f+r*(0.0083333333f+r*0.0013888889f)))));
  union{int32_t i;float f;}u; u.i=((int32_t)n+127)<<23; return p*u.f;}
/* sum over centre (nc) and lopsidedness (na): out = sum wc wa exp(z^2/2 - top) Phi(z) / sqrt(n) for each template */
void marg(const float*y0,const float*y1,const float*t00,const float*t01,const float*t11,int nt,int nc,
  const float*a,const float*wa,int na,const float*wc,float top,const float*phi,double*out){
  for(int t=0;t<nt;t++){double acc=0;const float*p0=y0+(size_t)t*nc,*p1=y1+(size_t)t*nc,*q0=t00+(size_t)t*nc,*q1=t01+(size_t)t*nc,*q2=t11+(size_t)t*nc;
    for(int k=0;k<na;k++){float A=a[k],s=0;
      for(int c=0;c<nc;c++){float n=q0[c]+2*A*q1[c]+A*A*q2[c],in=1.f/sqrtf(n),z=(p0[c]+A*p1[c])*in; z=z>0?z:0;
        float zz=z<5.f?z:5.f; int i=(int)(zz*200.f); s+=wc[c]*in*phi[i]*fexp(0.5f*z*z-top);}
      acc+=wa[k]*s;}
    out[t]=acc;}
}
