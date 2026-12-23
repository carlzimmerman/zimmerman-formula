/* SYN23: pull of a cloud of tracers in multipoles about a moving centre, and of a stiff round ball. Speeds km/s, lengths kpc, masses Msun.
   clang -O3 -ffast-math -mcpu=native -shared -fPIC syn23_field.c -o $SYN23_SCRATCH/field4.dylib
   R_lm = r^l P_l^m(cos) e^{im phi} (no sign factor), 1/|x-y| = sum_lm N_lm Re[R_lm(x) conj R_lm(y)] / r_>^{2l+1}, N = (2-d_m0)(l-m)!/(l+m)! */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <dispatch/dispatch.h>
/* one thread: run it here; more: let the system share them out */
#define SHARE(nt,B) do{ void (^b_)(size_t)=B; if((nt)==1)b_(0); else dispatch_apply(nt,dispatch_get_global_queue(QOS_CLASS_USER_INITIATED,0),b_);}while(0)
#define G 4.30091727e-6
#define LM 8
#define ID(l,m) ((l)*((l)+1)/2+(m))
#define NL ID(LM+1,0)
static inline __attribute__((always_inline)) void solid(const int L,double x,double y,double z,double*re,double*im){
  double r2=x*x+y*y+z*z; re[0]=1;im[0]=0;
  for(int m=0;m<=L;m++){
    if(m>0){double a=re[ID(m-1,m-1)],b=im[ID(m-1,m-1)],k=2*m-1; re[ID(m,m)]=k*(x*a-y*b); im[ID(m,m)]=k*(x*b+y*a);}
    if(m<L){double k=2*m+1; re[ID(m+1,m)]=k*z*re[ID(m,m)]; im[ID(m+1,m)]=k*z*im[ID(m,m)];}
    for(int l=m+1;l<L;l++){double q=1./(l-m+1),a=(2*l+1)*z*q,b=(l+m)*r2*q; re[ID(l+1,m)]=a*re[ID(l,m)]-b*re[ID(l-1,m)]; im[ID(l+1,m)]=a*im[ID(l,m)]-b*im[ID(l-1,m)];}
  }
}
/* moments: In[j][lm][2] = sum of m R inside node j, Out = sum of m R / r^(2l+1) outside; nodes at exp(s0+j ds) */
static inline __attribute__((always_inline)) void moments_(int n,const double*X,const double*mass,const double*c,const int L,int nr,double s0,double ds,double*In,double*Out,int nt){
  int nl=ID(L+1,0); size_t sz=(size_t)nr*nl*2; double*W=calloc((size_t)nt*sz*2,8);
  SHARE(nt,(^(size_t t){
    double*I=W+t*sz*2,*O=I+sz; double re[NL],im[NL]; int a=(long)n*t/nt,b=(long)n*(t+1)/nt;
    for(int i=a;i<b;i++){ double x=X[3*i]-c[0],y=X[3*i+1]-c[1],z=X[3*i+2]-c[2],r2=x*x+y*y+z*z+1e-12,s=(.5*log(r2)-s0)/ds; if(s>nr-1.001)continue; if(s<0)s=0; int j=(int)s; double w=s-j,m=mass[i]; solid(L,x,y,z,re,im); double p=1/fmax(sqrt(r2),exp(s0)),q=p*p;
      for(int l=0;l<=L;l++){ for(int k=0;k<=l;k++){int d=ID(l,k); double u=m*re[d],v=m*im[d]; double*A=I+2*((size_t)j*nl+d),*B=O+2*((size_t)j*nl+d); A[0]+=(1-w)*u;A[1]+=(1-w)*v;A[2*nl]+=w*u;A[2*nl+1]+=w*v; u*=p;v*=p; B[0]+=(1-w)*u;B[1]+=(1-w)*v;B[2*nl]+=w*u;B[2*nl+1]+=w*v;} p*=q; }
    }}));
  double*I=W,*O=W+sz; for(int t=1;t<nt;t++)for(size_t k=0;k<sz;k++){I[k]+=W[t*sz*2+k];O[k]+=W[t*sz*2+sz+k];}
  for(int k=0;k<2*nl;k++){ double q=0; for(int j=0;j<nr;j++){double v=I[(size_t)j*2*nl+k]; In[(size_t)j*2*nl+k]=q+.5*v; q+=v;} q=0; for(int j=nr-1;j>=0;j--){double v=O[(size_t)j*2*nl+k]; Out[(size_t)j*2*nl+k]=q+.5*v; q+=v;} }
  free(W);
}
/* add the pull at X */
static inline __attribute__((always_inline)) void pull_(int n,const double*X,const double*c,const int L,int nr,double s0,double ds,const double*In,const double*Out,double*A,int nt){
  int nl=ID(L+1,0); double N[NL]; for(int l=0;l<=L;l++)for(int k=0;k<=l;k++){double f=1;for(int q=l-k+1;q<=l+k;q++)f/=q; N[ID(l,k)]=(k?2:1)*f*G;} const double*NN=N; double rn=exp(s0);
  SHARE(nt,(^(size_t t){ double re[NL],im[NL]; int a=(long)n*t/nt,b=(long)n*(t+1)/nt;
    for(int i=a;i<b;i++){ double x=X[3*i]-c[0],y=X[3*i+1]-c[1],z=X[3*i+2]-c[2],r2=x*x+y*y+z*z+1e-12,r=sqrt(r2),s=(log(r)-s0)/ds; double low=1; if(s<0){low=r/rn;s=0;} if(s>nr-1.001)s=nr-1.001; int j=(int)s; double w=s-j; solid(L,x,y,z,re,im);
      double ax=0,ay=0,az=0,ar=0,p=1/r,q=p*p,f=low*low*low; const double*I=In+(size_t)j*2*nl,*O=Out+(size_t)j*2*nl;
      for(int l=0;l<=L;l++){ for(int k=0;k<=l;k++){ int d=ID(l,k); double ir=((1-w)*I[2*d]+w*I[2*d+2*nl])*f,ii=((1-w)*I[2*d+1]+w*I[2*d+1+2*nl])*f,Fr=(1-w)*O[2*d]+w*O[2*d+2*nl]+p*ir,Fi=(1-w)*O[2*d+1]+w*O[2*d+1+2*nl]+p*ii,g=NN[d];
          ar-=g*(2*l+1)*p*(ir*re[d]+ii*im[d]);
          if(l>0){ double pr=0,pi=0,mr,mi; if(k+1<=l-1){pr=-re[ID(l-1,k+1)];pi=-im[ID(l-1,k+1)];} if(k>0){double h=(double)(l+k)*(l+k-1); mr=h*re[ID(l-1,k-1)];mi=h*im[ID(l-1,k-1)];} else {mr=pr;mi=-pi;}
            double xr=.5*(pr+mr),xi=.5*(pi+mi),yr=.5*(pi-mi),yi=-.5*(pr-mr); ax+=g*(xr*Fr+xi*Fi); ay+=g*(yr*Fr+yi*Fi); if(k<=l-1){double h=l+k; az+=g*h*(re[ID(l-1,k)]*Fr+im[ID(l-1,k)]*Fi);} } }
        p*=q; f*=low*low; }
      ar/=r2; A[3*i]+=ax+ar*x;A[3*i+1]+=ay+ar*y;A[3*i+2]+=az+ar*z; }}));
}
/* stiff ball: M inside nodes exp(s0+j ds), power 3 below; adds the pull, returns the sum of it times each tracer's mass */
void ball(int n,const double*X,const double*c,int nr,double s0,double ds,const double*M,double*A,const double*mass,double*sum,int nt){
  double*S=calloc(3*nt,8); double rn=exp(s0),re=exp(s0+(nr-1)*ds);
  SHARE(nt,(^(size_t t){ int a=(long)n*t/nt,b=(long)n*(t+1)/nt; double u=0,v=0,w_=0;
    for(int i=a;i<b;i++){ double x=X[3*i]-c[0],y=X[3*i+1]-c[1],z=X[3*i+2]-c[2],r2=x*x+y*y+z*z+1e-12,r=sqrt(r2),m; if(r<rn)m=M[0]*r2*r/(rn*rn*rn); else if(r>=re)m=M[nr-1]; else {double s=(log(r)-s0)/ds; int j=(int)s; if(j>nr-2)j=nr-2; m=M[j]+(s-j)*(M[j+1]-M[j]);} m*=-G/(r2*r); A[3*i]+=m*x;A[3*i+1]+=m*y;A[3*i+2]+=m*z; m*=mass[i]; u+=m*x;v+=m*y;w_+=m*z; } S[3*t]=u;S[3*t+1]=v;S[3*t+2]=w_;}));
  sum[0]=sum[1]=sum[2]=0; for(int t=0;t<nt;t++)for(int k=0;k<3;k++)sum[k]+=S[3*t+k]; free(S);
}
/* the same loops, built apart for each order so that the compiler can unroll them */
void moments(int n,const double*X,const double*m,const double*c,int L,int nr,double s0,double ds,double*In,double*Out,int nt){
  switch(L){case 4:moments_(n,X,m,c,4,nr,s0,ds,In,Out,nt);break;case 6:moments_(n,X,m,c,6,nr,s0,ds,In,Out,nt);break;default:moments_(n,X,m,c,L,nr,s0,ds,In,Out,nt);}}
void pull(int n,const double*X,const double*c,int L,int nr,double s0,double ds,const double*In,const double*Out,double*A,int nt){
  switch(L){case 4:pull_(n,X,c,4,nr,s0,ds,In,Out,A,nt);break;case 6:pull_(n,X,c,6,nr,s0,ds,In,Out,A,nt);break;default:pull_(n,X,c,L,nr,s0,ds,In,Out,A,nt);}}
