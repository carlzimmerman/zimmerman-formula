/* HOD1B: fds1b.c with one rule added to the meetings: two calm bits that touch slower than a floor
   w_c = C y / w_b pass without loss; y = depth of the push alone at the place (mean of the two bits),
   counted from the push's outer edge, zero outside. Everything else is as in fds1b.c, whose own head follows.
   FDS1B: blind second program. Axisymmetric, mirror-symmetric calm charge round a fixed flat galaxy.
   Own method: potentials at cell centres of a mapped (R,z) grid; the push is the minimum of a convex
   discrete energy (each box between four cell centres holds four quadrants), found by Newton steps whose
   linear systems are solved by conjugate gradients with a kept band Cholesky factor in front.
   Bits are laid on the grid with quadratic weights in the grid's own index; the force on a bit is minus the
   slope of the potential with the same weights, so that the books of energy close as the step goes to zero.
   Units kpc, Gyr, Msun.  Build: clang -O3 -o fds1b fds1b.c -framework Accelerate */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
extern void dpbtrf_(const char*,const int*,const int*,double*,const int*,int*);
extern void dpbtrs_(const char*,const int*,const int*,const int*,const double*,const int*,double*,const int*,int*);
#define PI 3.14159265358979323846
static const double G=4.49852e-6, KMS=1.022712;
/* ---------- options ---------- */
static double A0=9.3603e-11*3.15576e16*3.15576e16/3.08568e19, dt=0.0005,t0=3.0,tend=13.79,Kcs=500,qq=0.15,wbreak=900*1.022712;
static double tolN=1e-6, hR0=0.3,hz0=0.2,Rlin=12,zlin=3,alR=0.05,alz=0.06,Rout=300,eps=0.003,D00=0.08/1.08,del=0.0015,supply=20,anneal=0;
static double Cfl=0,wfl=-1; static int edgeopt=0,ownr=0; /* floor: C; floor by hand (kpc/Gyr) if >=0; where the edge is; own random stream for meetings */
static int Nwant=60000,mode=0,pushon=1,statict=0; static long seed=1;
static char shells[512],matter[512],outp[512]="out";
/* ---------- random ---------- */
static uint64_t sr[2];
static uint64_t splitmix(uint64_t*x){uint64_t z=(*x+=0x9E3779B97F4A7C15ull);z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;return z^(z>>31);}
static uint64_t sm[2];
static double rnd(void){uint64_t a=sr[0],b=sr[1],r=a+b;b^=a;sr[0]=((a<<24)|(a>>40))^b^(b<<16);sr[1]=(b<<37)|(b>>27);return ((r>>11)+0.5)*(1.0/9007199254740992.0);}
/* ---------- cosmology ---------- */
static double H0,OM,OL,fc,fb; 
static double aof(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}
static double wof(double t){double x=(t-3)/1.5+0.5;if(x<0)x=0;if(x>1)x=1;return x*x*(3-2*x);}
/* ---------- grid ---------- */
static int NR,NZ,MR,MZ,nu,kd,ldab; /* nodes; unknowns i<MR=NR-1, j<MZ=NZ-1 */
static double *Rc,*Zc,*Rf,*Zf,*hR,*hZ,*vol,*volW; /* Rf[i]=face between i-1 and i, hR[i]=Rc[i]-Rc[i-1] */
#define ID(i,j) ((i)*NZ+(j))
#define UK(i,j) ((i)*MZ+(j))
static double mapf(double x,double h,double L,double al){double x1=L/h;return x<=x1?h*x:L+h*(exp(al*(x-x1))-1)/al;}
static inline double invm(double r,double h,double L,double al,double*dx){ if(r<=L){*dx=1/h;return r/h;} double u=1+al*(r-L)/h; *dx=1/(h*u); return L/h+log(u)/al;}
static void grid(void){
  double d; NR=(int)ceil(invm(Rout,hR0,Rlin,alR,&d))+2; NZ=(int)ceil(invm(Rout,hz0,zlin,alz,&d))+2;
  MR=NR-1;MZ=NZ-1;nu=MR*MZ;kd=MZ+1;ldab=kd+1;
  Rc=calloc(NR+1,8);Zc=calloc(NZ+1,8);Rf=calloc(NR+1,8);Zf=calloc(NZ+1,8);hR=calloc(NR+1,8);hZ=calloc(NZ+1,8);vol=calloc(NR*NZ,8);volW=calloc(NR*NZ,8);
  for(int i=0;i<=NR;i++)Rc[i]=mapf(i+.5,hR0,Rlin,alR); for(int j=0;j<=NZ;j++)Zc[j]=mapf(j+.5,hz0,zlin,alz);
  for(int i=1;i<=NR;i++){Rf[i]=.5*(Rc[i]+Rc[i-1]);hR[i]=Rc[i]-Rc[i-1];} for(int j=1;j<=NZ;j++){Zf[j]=.5*(Zc[j]+Zc[j-1]);hZ[j]=Zc[j]-Zc[j-1];}
  Rf[0]=0;hR[0]=2*Rc[0];Zf[0]=0;hZ[0]=2*Zc[0];
  for(int i=0;i<NR;i++)for(int j=0;j<NZ;j++)vol[ID(i,j)]=2*PI*(Rf[i+1]*Rf[i+1]-Rf[i]*Rf[i])*(Zf[j+1]-Zf[j]); /* both sides of the plane */
  /* volume seen by the quadratic weights */
  double *wr=calloc(NR+3,8),*wz=calloc(NZ+3,8);int ns=40;
  for(int i=0;i<=NR;i++)for(int s=0;s<ns;s++){double xi=i+(s+.5)/ns,r=mapf(xi,hR0,Rlin,alR),dx;invm(r,hR0,Rlin,alR,&dx);double m=2*PI*r/dx/ns,d1=xi-i-.5;
     double w0=.5*(.5-d1)*(.5-d1),w1=.75-d1*d1,w2=.5*(.5+d1)*(.5+d1);wr[i?i-1:0]+=m*w0;wr[i]+=m*w1;wr[i+1]+=m*w2;}
  for(int j=0;j<=NZ;j++)for(int s=0;s<ns;s++){double xi=j+(s+.5)/ns,z=mapf(xi,hz0,zlin,alz),dx;invm(z,hz0,zlin,alz,&dx);double m=2/dx/ns,d1=xi-j-.5;
     double w0=.5*(.5-d1)*(.5-d1),w1=.75-d1*d1,w2=.5*(.5+d1)*(.5+d1);wz[j?j-1:0]+=m*w0;wz[j]+=m*w1;wz[j+1]+=m*w2;}
  for(int i=0;i<NR;i++)for(int j=0;j<NZ;j++)volW[ID(i,j)]=wr[i]*wz[j]; free(wr);free(wz);
}
/* quadratic weights */
typedef struct{int i[3];double w[3],d[3];}St;
static inline int stencil(double x,double dx,int nmax,St*s){int c=(int)x;double e=x-c-.5; if(c+1>nmax)return 0;
  s->i[0]=c?c-1:0;s->i[1]=c;s->i[2]=c+1; s->w[0]=.5*(.5-e)*(.5-e);s->w[1]=.75-e*e;s->w[2]=.5*(.5+e)*(.5+e);
  s->d[0]=-(.5-e)*dx;s->d[1]=-2*e*dx;s->d[2]=(.5+e)*dx;return 1;}
static inline int place(double R,double z,St*a,St*b){double d,x=invm(R,hR0,Rlin,alR,&d);if(x+1>=MR)return 0;if(!stencil(x,d,MR-1,a))return 0;x=invm(z,hz0,zlin,alz,&d);if(x+1>=MZ)return 0;return stencil(x,d,MZ-1,b);}
static void slope(const double*Y,const St*a,const St*b,double*gR,double*gz){double r=0,z=0;for(int p=0;p<3;p++){const double*y=Y+a->i[p]*NZ;double s=0,e=0;for(int q=0;q<3;q++){double v=y[b->i[q]];s+=v*b->w[q];e+=v*b->d[q];}r+=a->d[p]*s;z+=a->w[p]*e;}*gR=-r;*gz=-z;}
/* ---------- laws: returns D/E, dD/dE, and the energy density ---------- */
static double cD0,cE0; static int law=0; /* 0 push, 1 mu law, 2 linear */
static inline void Dlaw(double E2,double*c,double*dp){
  if(law==0){double E=sqrt(E2),q=E2+del*del,s=1/sqrt(q); if(E<cE0){*c=cD0*s+eps;*dp=cD0*del*del*s/q+eps;}
     else{double f=1/(1+E);*c=E*f*s+eps;*dp=f*f*E*s+E*f*del*del*s/q+eps;}}
  else if(law==1){double E=sqrt(E2),f=1/(1+E); if(E<0.08){double k=eps/0.0064;*c=E*f-k*E2+1e-9;*dp=E*f*(1+f)-3*k*E2+1e-9;}else{*c=E*f-eps;*dp=E*f*(1+f)-eps;}}
  else{*c=1;*dp=1;}
}
static double Phi(double E){ /* integral of D from 0 */
  int n=1; (void)n; 
  if(law==2)return .5*E*E;
  if(law==0){double a=sqrt(E*E+del*del)-del; if(E<cE0)return cD0*a+.5*eps*E*E;
     double a0=sqrt(cE0*cE0+del*del)-del,b=cD0*a0; /* above: E^2/((1+E)sqrt(E^2+del^2)) ~ integrate numerically with small correction */
     double s=0;int m=16;double lo=log(cE0),hi=log(E),h=(hi-lo)/m;for(int k=0;k<=m;k++){double e=exp(lo+k*h),f=e*e/((1+e)*sqrt(e*e+del*del))*e;s+=f*(k==0||k==m?1:(k&1?4:2));}
     return b+s*h/3+.5*eps*E*E;}
  return 0;}
/* ---------- discrete operator ---------- */
/* box (i,j): between centres i-1,i and j-1,j, i=1..NR-1, j=0..NZ-1 (j=0 is the half box above the plane) ; volumes for both sides of plane */
static double *Hd,*Hr,*Hz,*Hp,*Hm; /* symmetric 9-point: diag, (i+1,j), (i,j+1), (i+1,j+1), (i+1,j-1) stored at lower node */
static void gradJ(const double*Y,const double*src,double*g,int hess){
  int n=NR*NZ; for(int k=0;k<n;k++)g[k]=-src[k];
  if(hess){memset(Hd,0,n*8);memset(Hr,0,n*8);memset(Hz,0,n*8);memset(Hp,0,n*8);memset(Hm,0,n*8);}
  for(int i=0;i<=MR;i++){ /* i=0: strip on the axis has no volume */ if(i==0)continue;
    double hr=hR[i],ir=1/hr;
    for(int j=0;j<=MZ;j++){
      double hz=hZ[j],iz=1/hz,V=4*PI*Rf[i]*hr*hz/4; /* 2 (two sides) * 2 pi R * hr hz /4 */
      int a=ID(i-1,j),b=ID(i,j); double ERt=(Y[a]-Y[b])*ir;
      if(j==0){ double E2=ERt*ERt,c,dp;Dlaw(E2,&c,&dp); double f=2*V*c*ERt*ir; g[a]+=f;g[b]-=f; if(hess){double h=2*V*dp*ir*ir;Hd[a]+=h;Hd[b]+=h;Hr[a]-=h;} continue;}
      int al=a-1,bl=b-1; double ERb=(Y[al]-Y[bl])*ir, EL=(Y[al]-Y[a])*iz, EQ=(Y[bl]-Y[b])*iz;
      double er[2]={ERb,ERt},ez[2]={EL,EQ}; double Vr=V*ir,Vz=V*iz;
      for(int p=0;p<2;p++)for(int q=0;q<2;q++){ /* p: lower/upper edge ; q: left/right edge */
        double x=er[p],z=ez[q],E2=x*x+z*z,c,dp; Dlaw(E2,&c,&dp);
        int l=p?a:al,r=p?b:bl, d=q?bl:al,u=q?b:a;
        double fx=Vr*c*x,fz=Vz*c*z; g[l]+=fx;g[r]-=fx;g[d]+=fz;g[u]-=fz;
        if(hess){ double k=E2>0?(dp-c)/E2:0, hxx=(c+k*x*x)*Vr*ir,hzz=(c+k*z*z)*Vz*iz,hxz=k*x*z*Vr*iz;
          Hd[l]+=hxx;Hd[r]+=hxx;Hr[l]-=hxx; Hd[d]+=hzz;Hd[u]+=hzz;Hz[d]-=hzz;
          /* cross: (Yl-Yr)(Yd-Yu) hxz -> entries l,d + ; l,u - ; r,d - ; r,u + */
          int L[2]={l,r},U[2]={d,u}; for(int m=0;m<2;m++)for(int o=0;o<2;o++){double v=(m==o)?hxz:-hxz;int A=L[m],B=U[o];
            if(A==B){Hd[A]+=2*v;} else {int lo=A<B?A:B,hi=A<B?B:A,df=hi-lo; if(df==1)Hz[lo]+=v; else if(df==NZ)Hr[lo]+=v; else if(df==NZ+1)Hp[lo]+=v; else Hm[lo]+=v;}}
        }
      }
    }
  }
}
static double energyJ(const double*Y){double J=0;for(int i=1;i<=MR;i++)for(int j=0;j<=MZ;j++){double hr=hR[i],hz=hZ[j],V=PI*Rf[i]*hr*hz;int a=ID(i-1,j),b=ID(i,j);double t=(Y[a]-Y[b])/hr;
   if(j==0){J+=2*V*Phi(fabs(t));continue;} double u=(Y[a-1]-Y[b-1])/hr,l=(Y[a-1]-Y[a])/hz,r=(Y[b-1]-Y[b])/hz; J+=V*(Phi(hypot(t,l))+Phi(hypot(t,r))+Phi(hypot(u,l))+Phi(hypot(u,r)));}return J;}
static void tounk(const double*f,double*u){for(int i=0;i<MR;i++)memcpy(u+i*MZ,f+i*NZ,MZ*8);}
static void toband(double*AB){memset(AB,0,(size_t)ldab*nu*8);for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++){int k=UK(i,j),n=ID(i,j);double*c=AB+(size_t)k*ldab;c[0]=Hd[n];if(j+1<MZ)c[1]=Hz[n];
   if(i+1<MR){c[MZ]=Hr[n];if(j>0)c[MZ-1]=Hm[n];if(j+1<MZ)c[MZ+1]=Hp[n];}}}
static void matvec(const double*x,double*y){ /* unknown vectors */
  for(int k=0;k<nu;k++)y[k]=0;
  for(int i=0;i<MR;i++){const double*X=x+i*MZ;double*Y=y+i*MZ;const double*d=Hd+i*NZ,*z=Hz+i*NZ; for(int j=0;j<MZ;j++)Y[j]+=d[j]*X[j]; for(int j=0;j+1<MZ;j++){Y[j]+=z[j]*X[j+1];Y[j+1]+=z[j]*X[j];}
    if(i+1<MR){const double*XX=X+MZ;double*YY=Y+MZ;const double*r=Hr+i*NZ,*p=Hp+i*NZ,*m=Hm+i*NZ; for(int j=0;j<MZ;j++){Y[j]+=r[j]*XX[j];YY[j]+=r[j]*X[j];}
      for(int j=0;j+1<MZ;j++){Y[j]+=p[j]*XX[j+1];YY[j+1]+=p[j]*X[j];} for(int j=1;j<MZ;j++){Y[j]+=m[j]*XX[j-1];YY[j-1]+=m[j]*X[j];}}}
}
static double *ABg,*ABp; static int haveP=0,Lok=0; static long nfac=0,ncg=0,nnew=0,nsolve=0; static double worst=0;
static double *wg,*wr1,*wz1,*wp1,*wq1,*wx1,*wY,*wg2;
static void alloc(void){int n=NR*NZ;Hd=calloc(n,8);Hr=calloc(n,8);Hz=calloc(n,8);Hp=calloc(n,8);Hm=calloc(n,8);ABg=malloc((size_t)ldab*nu*8);ABp=malloc((size_t)ldab*nu*8);
  wg=calloc(n,8);wg2=calloc(n,8);wY=calloc(n,8);wr1=calloc(nu,8);wz1=calloc(nu,8);wp1=calloc(nu,8);wq1=calloc(nu,8);wx1=calloc(nu,8);}
static void fac(double*AB){int info;toband(AB);dpbtrf_("L",&nu,&kd,AB,&ldab,&info);if(info){fprintf(stderr,"factor failed %d\n",info);exit(3);}nfac++;}
static void bsol(const double*AB,double*x){int one=1,info;dpbtrs_("L",&nu,&kd,&one,AB,&ldab,x,&nu,&info);}
static double dot(const double*a,const double*b){double s=0;for(int k=0;k<nu;k++)s+=a[k]*b[k];return s;}
static double l1(const double*g){double s=0;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)s+=fabs(g[ID(i,j)]);return s;}
/* Newton: minimise J with the outer nodes held */
static int newton(double*Y,const double*src,double tol){
  double ss=0;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)ss+=fabs(src[ID(i,j)]); if(ss<=0)ss=1e-300;
  int it; double rn=0; nsolve++;
  for(it=0;it<60;it++){
    gradJ(Y,src,wg,1); rn=l1(wg)/ss; if(rn<tol)break;
    nnew++; if(!haveP){fac(ABp);haveP=1;}
    /* CG on H d = -g */
    double rtol=rn>1e-2?0.05:(0.02); if(rtol*rn<0.2*tol)rtol=0.2*tol/rn;
    tounk(wg,wr1);for(int k=0;k<nu;k++){wr1[k]=-wr1[k];wx1[k]=0;}
    int tries=0;
   again:;
    memcpy(wz1,wr1,nu*8);bsol(ABp,wz1);memcpy(wp1,wz1,nu*8);double rz=dot(wr1,wz1),rn0=0;for(int k=0;k<nu;k++)rn0+=fabs(wr1[k]);double r0=rn0;int c;
    for(c=0;c<200;c++){ matvec(wp1,wq1);double al=rz/dot(wp1,wq1);double s=0;for(int k=0;k<nu;k++){wx1[k]+=al*wp1[k];wr1[k]-=al*wq1[k];s+=fabs(wr1[k]);}ncg++; if(s<rtol*r0)break;
      if(c==11&&tries==0){fac(ABp);tries=1; rtol=rtol*r0/s; goto again;}
      memcpy(wz1,wr1,nu*8);bsol(ABp,wz1);double r2=dot(wr1,wz1),be=r2/rz;rz=r2;for(int k=0;k<nu;k++)wp1[k]=wz1[k]+be*wp1[k];}
    /* line search on the slope */
    double g0=0;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)g0+=wg[ID(i,j)]*wx1[UK(i,j)];
    double al=1,lo=0,hi=-1;for(int s=0;s<30;s++){memcpy(wY,Y,NR*NZ*8);for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)wY[ID(i,j)]+=al*wx1[UK(i,j)];
      gradJ(wY,src,wg2,0);double g1=0;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)g1+=wg2[ID(i,j)]*wx1[UK(i,j)];
      if(g1<=0.5*fabs(g0))break; hi=al; al=lo+(hi-lo)*0.5; if(al<1e-6)break;}
    memcpy(Y,wY,NR*NZ*8);
  }
  if(rn>worst)worst=rn; return it;
}
/* ---------- bits ---------- */
static int N; static double mb; static double *pR,*pz,*vR,*vp,*vz,*aR,*az; static unsigned char *calm,*turn; static int *cell;
static void allocp(int n){pR=malloc(n*8);pz=malloc(n*8);vR=malloc(n*8);vp=malloc(n*8);vz=malloc(n*8);aR=calloc(n,8);az=calloc(n,8);calm=malloc(n);turn=malloc(n);cell=malloc(n*4);}
/* spherical table */
#define NB 2400
static double lr0,dlr,Mr[NB+1],Mrc[NB+1],Er[NB+1],Yr[NB+1],Fr[NB+1],re[NB+1];
static inline double tab(const double*T,double r){double x=(log(r)-lr0)/dlr;if(x<=0)return T[0];if(x>=NB)return T[NB];int k=(int)x;x-=k;return T[k]+x*(T[k+1]-T[k]);}
static double invD(double d){ /* E with D(E)=d>=0 */ double lo=0,hi=1;double c,dp;int sl=law;law=0;for(;;){Dlaw(hi*hi,&c,&dp);if(c*hi>=d||hi>1e6)break;hi*=4;}double E=.5*hi;
  for(int k=0;k<100;k++){Dlaw(E*E,&c,&dp);double f=c*E-d;if(f>0)hi=E;else lo=E;double En=E-f/dp;if(!(En>lo&&En<hi))En=.5*(lo+hi);if(fabs(En-E)<1e-12+1e-10*E){E=En;break;}E=En;}law=sl;return E;}
/* ---------- fields ---------- */
static double *mO,*pO,*mC,*mA,*pC,*Ycur,*Yold,*src; static double MOtot; static double *ORr,*ORm;static int nOR;
static double MO(double r){ /* ordinary mass within r */ if(r<=ORr[0])return 0;if(r>=ORr[nOR-1])return ORm[nOR-1];int a=0,b=nOR-1;while(b-a>1){int c=(a+b)/2;if(ORr[c]<=r)a=c;else b=c;}return ORm[a];}
static double redge=0,Yedge=0; static double fcold,fw,lam,frho; static int ihave=0;
static void lin(double*p,const double*m,double sgn){ /* div grad p = 4 pi G m, outer nodes given in p */
  static double*g=NULL,*x=NULL;if(!g){g=calloc(NR*NZ,8);x=calloc(nu,8);} 
  int sl=law;law=2;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)p[ID(i,j)]=0;static double*s=NULL;if(!s)s=calloc(NR*NZ,8);for(int k=0;k<NR*NZ;k++)s[k]=-sgn*4*PI*G*m[k];
  gradJ(p,s,g,0);tounk(g,x);for(int k=0;k<nu;k++)x[k]=-x[k];bsol(ABg,x);for(int i=0;i<MR;i++)memcpy(p+i*NZ,x+i*MZ,MZ*8);law=sl;}
static void setcosmo(double t){ if(statict){fcold=1;fw=1;lam=0;frho=0;cD0=D00;cE0=cD0/(1-cD0);return;}
  double a=aof(t),w=wof(t),a3=a*a*a;fw=w;fcold=1+(1-w)/5.41;lam=OL*H0*H0-w*fb*OM*.5*H0*H0/a3;frho=.5*H0*H0*OM*fc/a3;cD0=D00*sqrt(OM/a3+OL);cE0=cD0/(1-cD0);}
static double Mtotin(double r,double t){double M=tab(Mr,r)*fcold+fw*MO(r);if(!statict){double a=aof(t);M+=fw*fb*OM*.5*H0*H0/(a*a*a)*r*r*r/G;}return M;}
/* outer edge of the push: the outermost radius where the round field of the calm charge still reaches the threshold.
   edgeopt=1 (a check only): the far end of the table instead */
static void findedge(void){ int k=NB; redge=0;Yedge=0; if(edgeopt==1){redge=re[NB];Yedge=Yr[NB];return;}
  for(;k>0;k--){double r=re[k],d=(G*Mrc[k]-frho*r*r*r)/(A0*r*r);if(d>=cD0)break;} if(k<=0)return; redge=re[k];
  if(redge>200){Yedge=Yr[k];return;} double s=0;int m=32;for(int q=0;q<m;q++){double c=(q+.5)/m;St a,b;place(redge*sqrt(1-c*c),redge*c,&a,&b);for(int u=0;u<3;u++)for(int v=0;v<3;v++)s+=a.w[u]*b.w[v]*Ycur[ID(a.i[u],b.i[v])]/m;} Yedge=s;}
/* depth of the push at a place, (kpc/Gyr)^2 */
static double depth(double R,double z){ double r=hypot(R,z),y; if(!pushon||r>=redge)return 0; St a,b;
  if(place(R,z,&a,&b)){y=0;for(int u=0;u<3;u++)for(int v=0;v<3;v++)y+=a.w[u]*b.w[v]*Ycur[ID(a.i[u],b.i[v])];}else y=tab(Yr,r);
  y=A0*(y-Yedge); return y>0?y:0;}
static inline int passes(int a,int b,double w2){ double w; if(wfl>=0)w=wfl; else if(Cfl>0)w=Cfl*.5*(depth(pR[a],pz[a])+depth(pR[b],pz[b]))/wbreak; else return 0; return w2<w*w; }
static void fields(double t){
  setcosmo(t); int n=NR*NZ; memset(mA,0,n*8);memset(mC,0,n*8); static double hA[NB+2],hC[NB+2];memset(hA,0,sizeof hA);memset(hC,0,sizeof hC);
  for(int p=0;p<N;p++){ double r2=pR[p]*pR[p]+pz[p]*pz[p];double x=(.5*log(r2+1e-12)-lr0)/dlr;int k=x<0?0:(x>=NB?NB:(int)x+1); hA[k]+=mb;if(calm[p])hC[k]+=mb;
    St a,b;if(!place(pR[p],pz[p],&a,&b)){cell[p]=-1;continue;} cell[p]=UK(a.i[1],b.i[1]); double*T=calm[p]?mC:mA; for(int u=0;u<3;u++)for(int v=0;v<3;v++)T[ID(a.i[u],b.i[v])]+=mb*a.w[u]*b.w[v];}
  for(int k=0;k<n;k++)mA[k]+=mC[k];
  double s=0,c=0;for(int k=0;k<=NB;k++){s+=hA[k];c+=hC[k];Mr[k]=s;Mrc[k]=c;}
  int k0=(int)((log(200.)-lr0)/dlr); Yr[k0]=0;Fr[k0]=0;for(int k=0;k<k0;k++)Yr[k]=Fr[k]=Er[k]=0;
  for(int k=k0;k<=NB;k++){double r=re[k],d=(G*Mrc[k]-frho*r*r*r)/(A0*r*r);Er[k]=pushon?(d>=0?invD(d):-invD(-d)):0;if(k>k0){double h=re[k]-re[k-1];Yr[k]=Yr[k-1]-.5*h*(Er[k]+Er[k-1]);Fr[k]=Fr[k-1]+.5*h*G*(Mr[k]/(r*r)+Mr[k-1]/(re[k-1]*re[k-1]));}}
  for(int i=0;i<NR;i++){int j=NZ-1;double r=hypot(Rc[i],Zc[j]);pC[ID(i,j)]=tab(Fr,r);} for(int j=0;j<NZ;j++){int i=NR-1;double r=hypot(Rc[i],Zc[j]);pC[ID(i,j)]=tab(Fr,r);}
  lin(pC,mA,1.0);
  if(pushon){ double f=4*PI*G/A0, rm=frho*3/A0; for(int k=0;k<n;k++)src[k]=f*mC[k]-rm*volW[k];
    if(ihave){for(int k=0;k<n;k++){double y=Ycur[k];if(ihave>1)Ycur[k]=2*y-Yold[k];Yold[k]=y;}}
    for(int i=0;i<NR;i++){int j=NZ-1;Ycur[ID(i,j)]=tab(Yr,hypot(Rc[i],Zc[j]));} for(int j=0;j<NZ;j++){int i=NR-1;Ycur[ID(i,j)]=tab(Yr,hypot(Rc[i],Zc[j]));}
    law=0; newton(Ycur,src,tolN); ihave++; findedge(); }
  for(int p=0;p<N;p++){ double R=pR[p],z=pz[p],gR,gz; 
    if(cell[p]>=0){St a,b;place(R,z,&a,&b);slope(pC,&a,&b,&gR,&gz);gR*=fcold;gz*=fcold;double x,y;slope(pO,&a,&b,&x,&y);gR+=fw*x;gz+=fw*y;if(pushon&&calm[p]){slope(Ycur,&a,&b,&x,&y);gR+=A0*x;gz+=A0*y;}}
    else{double r=hypot(R,z),g=-(tab(Mr,r)*fcold+fw*MOtot)*G/(r*r);if(pushon&&calm[p])g+=A0*tab(Er,r);gR=g*R/r;gz=g*z/r;}
    aR[p]=gR+lam*R;az[p]=gz+lam*z; }
}
/* ---------- meetings ---------- */
static long npass=0,nmeet=0,nbreak=0,ncap=0; static double dEmeet=0;
static void swapr(void){for(int k=0;k<2;k++){uint64_t x=sr[k];sr[k]=sm[k];sm[k]=x;}}
static void meetings0(double h){ if(Kcs<=0)return; double KR=Kcs*2.0891e-10*200*KMS; static int*cnt=NULL,*ord=NULL;int nsh=120,nc=nu+nsh;if(!cnt){cnt=malloc((nc+1)*4);ord=malloc(N*4);} static int*cc=NULL;if(!cc)cc=malloc(N*4);
  memset(cnt,0,(nc+1)*4);double ls0=log(150.),dls=0.05;
  for(int p=0;p<N;p++){int c=-1;if(calm[p]&&turn[p]){c=cell[p];if(c<0){int k=(int)((.5*log(pR[p]*pR[p]+pz[p]*pz[p])-ls0)/dls);if(k>=0&&k<nsh)c=nu+k;}}cc[p]=c;if(c>=0)cnt[c+1]++;}
  for(int c=0;c<nc;c++)cnt[c+1]+=cnt[c]; static int*pos=NULL;if(!pos)pos=malloc((nc+1)*4);memcpy(pos,cnt,(nc+1)*4);for(int p=0;p<N;p++)if(cc[p]>=0)ord[pos[cc[p]]++]=p;
  for(int c=0;c<nc;c++){int n=cnt[c+1]-cnt[c];if(n<2)continue;int*o=ord+cnt[c];double V;int sph=c>=nu; if(sph){int k=c-nu;V=4*PI/3*(exp(3*(ls0+(k+1)*dls))-exp(3*(ls0+k*dls)));}else{int i=c/MZ,j=c%MZ;double ra=mapf(i,hR0,Rlin,alR),rb=mapf(i+1,hR0,Rlin,alR),za=mapf(j,hz0,zlin,alz),zb=mapf(j+1,hz0,zlin,alz);V=2*PI*(rb*rb-ra*ra)*(zb-za);}
    double x=.5*n*(n-1.)*KR*mb*h/V;long m=(long)x;if(rnd()<x-m)m++; if(x>5.*n)ncap++;
    for(long e=0;e<m;e++){int i=(int)(rnd()*n),j=(int)(rnd()*(n-1));if(j>=i)j++;int a=o[i],b=o[j];if(!calm[a]||!calm[b])continue;
      double d0,d1,d2; if(!sph){d0=vR[a]-vR[b];d1=vp[a]-vp[b];d2=vz[a]-vz[b];double w2=d0*d0+d1*d1+d2*d2;if(passes(a,b,w2)){npass++;continue;} nmeet++; if(w2>wbreak*wbreak){calm[a]=calm[b]=0;nbreak++;continue;}
        double f=.5*qq;vR[a]-=f*d0;vp[a]-=f*d1;vz[a]-=f*d2;vR[b]+=f*d0;vp[b]+=f*d1;vz[b]+=f*d2;}
      else{double ra=hypot(pR[a],pz[a]),sa=pR[a]/ra,ca=pz[a]/ra,rb=hypot(pR[b],pz[b]),sb=pR[b]/rb,cb=pz[b]/rb;
        double ua=vR[a]*sa+vz[a]*ca,ta=vR[a]*ca-vz[a]*sa,ub=vR[b]*sb+vz[b]*cb,tb=vR[b]*cb-vz[b]*sb;d0=ua-ub;d1=vp[a]-vp[b];d2=ta-tb;double w2=d0*d0+d1*d1+d2*d2;if(passes(a,b,w2)){npass++;continue;} nmeet++; if(w2>wbreak*wbreak){calm[a]=calm[b]=0;nbreak++;continue;}
        double f=.5*qq;ua-=f*d0;ub+=f*d0;ta-=f*d2;tb+=f*d2;vp[a]-=f*d1;vp[b]+=f*d1;vR[a]=ua*sa+ta*ca;vz[a]=ua*ca-ta*sa;vR[b]=ub*sb+tb*cb;vz[b]=ub*cb-tb*sb;}
    }}}
static void meetings(double h){if(ownr)swapr();meetings0(h);if(ownr)swapr();}
/* ---------- set up ---------- */
static void readmatter(void){FILE*f=fopen(matter,"r");if(!f){perror(matter);exit(2);}double R,z,m;int cap=200000;double*rr=malloc(cap*8),*mm=malloc(cap*8);int n=0;MOtot=0;
  while(fscanf(f,"%lf %lf %lf",&R,&z,&m)==3){z=fabs(z);MOtot+=m;rr[n]=hypot(R,z);mm[n++]=m;int i=0,j=0;while(i<NR-1&&Rf[i+1]<R)i++;while(j<NZ-1&&Zf[j+1]<z)j++;if(i<MR&&j<MZ)mO[ID(i,j)]+=m;}fclose(f);
  nOR=6000;ORr=calloc(nOR,8);ORm=calloc(nOR,8);for(int k=0;k<nOR;k++)ORr[k]=0.01*pow(4e5,k/(nOR-1.));
  for(int k=0;k<n;k++){int a=0,b=nOR-1;if(rr[k]<=ORr[0]){ORm[0]+=mm[k];continue;}while(b-a>1){int c=(a+b)/2;if(ORr[c]<rr[k])a=c;else b=c;}ORm[b]+=mm[k];}for(int k=1;k<nOR;k++)ORm[k]+=ORm[k-1];free(rr);free(mm);}
static void sortr(double*S,int n){(void)S;(void)n;}
static const double MP[14][2]={{4.4,1.1},{4.9,1.1},{5.4,1.1},{5.9,1.1},{6.4,1.1},{6.9,1.1},{7.4,1.1},{7.9,1.1},{8.4,1.1},{8.9,1.1},{9.4,1.1},{8.122,0},{20,0},{50,0}};
static void pulls(const double*P,double f,double*o){for(int k=0;k<14;k++){St a,b;double x,y;place(MP[k][0],MP[k][1],&a,&b);slope(P,&a,&b,&x,&y);o[k]=-f*(k<11?y:x);}}
static double muinv(double y){double lo=1e-8,hi=1e5;for(int k=0;k<200;k++){double x=sqrt(lo*hi),m=x/(1+x)-eps*(x<.08?x*x/.0064:1);if(m*x>y)hi=x;else lo=x;}return sqrt(lo*hi);}
static double *pF;
static void reference(void){ /* flat and round fields of the ordinary matter alone */
  int n=NR*NZ;pF=calloc(n,8);double*s=calloc(n,8);double r0=hypot(Rc[NR-1],0),*tr=malloc(4001*8),*tp=malloc(4001*8);tp[0]=0;for(int k=0;k<=4000;k++)tr[k]=r0*(.9+.0002*k);
  for(int k=1;k<=4000;k++){double a=tr[k-1],b=tr[k];tp[k]=tp[k-1]+.5*(b-a)*(muinv(G*MO(a)/a/a/A0)+muinv(G*MO(b)/b/b/A0));}
  #define PB(r) ({double x_=((r)/r0-.9)/.0002;int k_=(int)x_;x_-=k_;tp[k_]+x_*(tp[k_+1]-tp[k_]);})
  for(int k=0;k<n;k++){pF[k]=pO[k]/A0;s[k]=-4*PI*G*mO[k]/A0;} for(int i=0;i<NR;i++)pF[ID(i,NZ-1)]=PB(hypot(Rc[i],Zc[NZ-1]));for(int j=0;j<NZ;j++)pF[ID(NR-1,j)]=PB(hypot(Rc[NR-1],Zc[j]));
  law=1;haveP=0;int it=newton(pF,s,1e-9);haveP=0;law=0;fprintf(stderr,"flat reference: %d Newton steps, last residual %.2e\n",it,worst);worst=0;for(int k=0;k<n;k++)pF[k]*=A0;
  char fn[600];snprintf(fn,600,"%s.ref",outp);FILE*f=fopen(fn,"w");double o[14],q[14];pulls(pO,1,o);pulls(pF,1,q);
  for(int k=0;k<14;k++){double R=MP[k][0],z=MP[k][1],r=hypot(R,z),y=G*MO(r)/(r*r),g=muinv(y/A0)*A0-y;double c=k<11?z/r:R/r;fprintf(f,"%g %g %.8g %.8g %.8g\n",R,z,o[k],q[k]-o[k],g*c);}fclose(f);
  printf("flat reference speeds km/s:");for(int k=11;k<14;k++)printf(" %.2f",sqrt(MP[k][0]*q[k])/KMS);printf("\nround law speeds km/s:");for(int k=11;k<14;k++){double r=MP[k][0];printf(" %.2f",sqrt(r*A0*muinv(G*MO(r)/(r*r)/A0))/KMS);}printf("\nNewton speeds km/s:");for(int k=11;k<14;k++)printf(" %.2f",sqrt(MP[k][0]*o[k])/KMS);printf("\n");
}
static void addbit(int p,double r,double vr,double L,int st,int cm){double c=2*rnd()-1,s=sqrt(1-c*c),psi=2*PI*rnd();pR[p]=r*s;pz[p]=r*c;double vt=st?L/r:0,vth=vt*sin(psi);vp[p]=vt*cos(psi);
  vR[p]=vr*s+vth*c;vz[p]=vr*c-vth*s;if(pz[p]<0){pz[p]=-pz[p];vz[p]=-vz[p];}calm[p]=cm;turn[p]=st>0;}
static void readshells(void){FILE*f=fopen(shells,"r");if(!f){perror(shells);exit(2);}double (*S)[7]=malloc(10000*56);int n=0;while(fscanf(f,"%lf %lf %lf %lf %lf %lf %lf",&S[n][0],&S[n][1],&S[n][2],&S[n][3],&S[n][4],&S[n][5],&S[n][6])==7)n++;fclose(f);
  double lim=1.15*supply*MOtot,M=0;int u=0;while(u<n&&M+S[u][3]<=lim)M+=S[u++][3];N=Nwant;mb=M/N;allocp(N);double c=0;int k=0;for(int p=0;p<N;p++){double x=(p+.5)*mb;while(k<u-1&&c+S[k][3]<x)c+=S[k++][3];addbit(p,S[k][0],S[k][1],S[k][2],(int)S[k][6],S[k][4]>.5);}
  printf("shells used %d of %d, cold mass %.5g, bits %d of %.4g, outermost %.1f kpc\n",u,n,M,N,mb,S[u-1][0]);free(S);}
static void layflat(double bit){ /* the law's own cold matter at rest, out to where the push would fall under its threshold */
  int n=NR*NZ;double*m=calloc(n,8),*g=calloc(n,8),*z0=calloc(n,8);law=2;gradJ(pF,z0,g,0);law=0;double M=0,neg=0;
  for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++){int k=ID(i,j);double x=-g[k]/(4*PI*G)-mO[k];double r=hypot(Rc[i],Zc[j]);double e=muinv(G*MO(r)/(r*r)/A0);if(e<D00/(1-D00)||r>Rout*.9)continue;if(x<0){neg+=x;continue;}m[k]=x;M+=x;}
  if(bit>0)N=(int)(M/bit);else N=Nwant;mb=M/N;allocp(N);printf("flat cold matter laid down: %.5g (left out below zero %.3g), bits %d of %.4g\n",M,neg,N,mb);
  double c=0;int k=0;double*cu=calloc(n+1,8);for(k=0;k<n;k++)cu[k+1]=cu[k]+m[k];for(int p=0;p<N;p++){double x=(p+rnd())*mb;int a=0,b=n;while(b-a>1){int q=(a+b)/2;if(cu[q]<=x)a=q;else b=q;}int i=a/NZ,j=a%NZ;double u=rnd();pR[p]=sqrt(Rf[i]*Rf[i]+u*(Rf[i+1]*Rf[i+1]-Rf[i]*Rf[i]));pz[p]=Zf[j]+rnd()*(Zf[j+1]-Zf[j]);vR[p]=vp[p]=vz[p]=0;calm[p]=turn[p]=1;}(void)c;}
static double books(void){double K=0;for(int p=0;p<N;p++)K+=.5*mb*(vR[p]*vR[p]+vp[p]*vp[p]+vz[p]*vz[p]);
  double U=0;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)U+=mA[ID(i,j)]*(pC[ID(i,j)]+pO[ID(i,j)]);law=2;U+=energyJ(pC)/(4*PI*G);law=0;
  if(pushon){double S=0;for(int i=0;i<MR;i++)for(int j=0;j<MZ;j++)S+=mC[ID(i,j)]*Ycur[ID(i,j)]*A0;U+=S-energyJ(Ycur)*A0*A0/(4*PI*G);} return K+U;}
static double kin(void){double K=0;for(int p=0;p<N;p++)K+=.5*mb*(vR[p]*vR[p]+vp[p]*vp[p]+vz[p]*vz[p]);return K;}
static double gauss(void){return sqrt(-2*log(rnd()))*cos(2*PI*rnd());}
/* known answer 2: a uniform gas in one cell of the grid, then in one round shell outside it */
static void gastest(void){ N=20000;mb=1e6;allocp(N);double s=100*KMS; double fl[7]={0,.5,1,1.5,2,3,4};
  for(int w=0;w<2;w++)for(int f=0;f<7;f++){ int i=20,j=5,k=20;double V,ls0=log(150.),dls=.05,r0=exp(ls0+k*dls),r1=exp(ls0+(k+1)*dls);
    double ra=mapf(i,hR0,Rlin,alR),rb=mapf(i+1,hR0,Rlin,alR),za=mapf(j,hz0,zlin,alz),zb=mapf(j+1,hz0,zlin,alz); V=w?4*PI/3*(r1*r1*r1-r0*r0*r0):2*PI*(rb*rb-ra*ra)*(zb-za);
    double KR=Kcs*2.0891e-10*200*KMS,rho=N*mb/V,h=.1/(KR*rho);wfl=fl[f]*s;double L=0,x=fl[f]*fl[f]/2,q=sqrt(x/2);int rep=1500;nmeet=npass=nbreak=0;
    for(int e=0;e<rep;e++){for(int p=0;p<N;p++){if(w){double r=cbrt(r0*r0*r0+rnd()*(r1*r1*r1-r0*r0*r0)),c=rnd();pR[p]=r*sqrt(1-c*c);pz[p]=r*c;cell[p]=-1;}
        else{pR[p]=sqrt(ra*ra+rnd()*(rb*rb-ra*ra));pz[p]=za+rnd()*(zb-za);cell[p]=UK(i,j);} vR[p]=s*gauss();vp[p]=s*gauss();vz[p]=s*gauss();calm[p]=turn[p]=1;}
      double K0=0,K1=0;for(int p=0;p<N;p++)K0+=vR[p]*vR[p]+vp[p]*vp[p]+vz[p]*vz[p];meetings(h);for(int p=0;p<N;p++)K1+=vR[p]*vR[p]+vp[p]*vp[p]+vz[p]*vz[p];L+=.5*mb*(K0-K1);}
    double full=.5*N*rho*KR*h*.25*mb*(1-(1-qq)*(1-qq))*6*s*s*rep, th=erfc(q)+sqrt(2*x/PI)*exp(-x/2)*(1+x/3);
    printf("%s floor/s %.1f  touches %ld costing %ld  loss/full textbook loss %.5f  share asked %.5f  ratio %.4f broken %ld\n",w?"round shell":"grid cell  ",fl[f],nmeet+npass,nmeet,L/full,th,L/full/th,nbreak);fflush(stdout);}
}
/* depth against the sum of the push along a way out, and the floor at some places */
static void showfloor(double t){ static const double P[7][2]={{4,0},{8.122,0},{8.4,1.1},{20,0},{50,0},{100,0},{200,0}};
  printf("  floor at t %.2f: edge %.1f kpc;",t,redge);for(int k=0;k<7;k++){double R=P[k][0],z=P[k][1],y=depth(R,z),s=0;int m=4000;double f=log(redge/hypot(R,z)); if(f>0)for(int e=0;e<m;e++){double l=exp((e+.5)/m*f),x=R*l,zz=z*l,r=hypot(x,zz),g;St a,b;if(place(x,zz,&a,&b)){double gR,gz;slope(Ycur,&a,&b,&gR,&gz);g=(gR*x+gz*zz)/r;}else g=tab(Er,r);s+=A0*g*r*f/m;}
    printf(" (%g,%g) depth %.0f [sum %.0f] floor %.1f;",R,z,y/KMS/KMS,s/KMS/KMS,(wfl>=0?wfl:Cfl*y/wbreak)/KMS);}printf("  passed %ld\n",npass);}
static int cmpd(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return (x>y)-(x<y);}
static void thick(double R0,double*o){double*q=malloc(N*8);int n=0;double s[6]={0},c=0,c1=0;for(int p=0;p<N;p++){if(!turn[p]||fabs(pR[p]-R0)>=1)continue;if(pz[p]<8){q[n++]=pz[p];}if(pz[p]<3){c1++;if(calm[p]){c++;s[0]+=vz[p]*vz[p];s[1]+=vR[p];s[2]+=vR[p]*vR[p];s[3]+=vp[p];s[4]+=vp[p]*vp[p];}}}
  qsort(q,n,8,cmpd);o[0]=n?.5*(q[n/2]+q[(n-1)/2]):0;o[1]=n;if(c<1)c=1;o[2]=sqrt(s[0]/c)/KMS;o[3]=sqrt(s[2]/c)/KMS;o[4]=s[1]/c/KMS;o[5]=sqrt(s[4]/c)/KMS;o[6]=s[3]/c/KMS;o[7]=c1>0?c/c1:0;free(q);}
static void snap(const char*fn){FILE*f=fopen(fn,"wb");float x[8];for(int p=0;p<N;p++){x[0]=pR[p];x[1]=pz[p];x[2]=vR[p];x[3]=vp[p];x[4]=vz[p];x[5]=calm[p];x[6]=turn[p];x[7]=mb;fwrite(x,4,8,f);}fclose(f);}
int main(int ac,char**av){
  double sbit=0;
  for(int i=1;i<ac;i++){char*e=strchr(av[i],'=');if(!e)continue;*e=0;char*k=av[i],*v=e+1;double x=atof(v);
    #define O(n,var) if(!strcmp(k,n))var=x;
    O("a0",A0) if(!strcmp(k,"a0"))A0=x*3.15576e16*3.15576e16/3.08568e19; O("dt",dt) O("tend",tend) O("K",Kcs) O("tol",tolN) O("hR",hR0) O("hz",hz0) O("alR",alR) O("alz",alz) O("Rlin",Rlin) O("zlin",zlin) O("N",Nwant) O("seed",seed) O("push",pushon) O("static",statict) O("bit",sbit) O("mode",mode) O("supply",supply) O("q",qq) O("C",Cfl) O("edge",edgeopt) O("own",ownr) if(!strcmp(k,"floor"))wfl=x*KMS;
    if(!strcmp(k,"shells"))strcpy(shells,v); if(!strcmp(k,"matter"))strcpy(matter,v); if(!strcmp(k,"out"))strcpy(outp,v); }
  H0=.0674*KMS;OM=.0224*6.41/(.674*.674);OL=1-OM;fc=5.41/6.41;fb=1/6.41;uint64_t s=seed*7919+13;sr[0]=splitmix(&s);sr[1]=splitmix(&s);sm[0]=splitmix(&s);sm[1]=splitmix(&s);
  grid();alloc();int n=NR*NZ;mO=calloc(n,8);pO=calloc(n,8);mC=calloc(n,8);mA=calloc(n,8);pC=calloc(n,8);Ycur=calloc(n,8);Yold=calloc(n,8);src=calloc(n,8);
  lr0=log(.05);dlr=(log(6000.)-lr0)/NB;for(int k=0;k<=NB;k++)re[k]=exp(lr0+k*dlr);
  printf("grid %d x %d, band %d, a0 %.5g kpc/Gyr2, dt %g, K %g, a(13.79)=%.5f\n",NR,NZ,kd,A0,dt,Kcs,aof(13.79));
  if(mode==2){gastest();return 0;}
  readmatter(); law=2;static double*zz;zz=calloc(n,8);gradJ(pO,zz,wg,1);fac(ABg);nfac=0;
  for(int i=0;i<NR;i++)pO[ID(i,NZ-1)]=-G*MOtot/hypot(Rc[i],Zc[NZ-1]);for(int j=0;j<NZ;j++)pO[ID(NR-1,j)]=-G*MOtot/hypot(Rc[NR-1],Zc[j]);lin(pO,mO,1.0);law=0;
  printf("ordinary matter %.6g\n",MOtot);reference();if(mode==1)return 0;
  double t=t0; if(statict){layflat(sbit);t=0;t0=0;}else readshells();
  char fn[600];snprintf(fn,600,"%s.log",outp);FILE*lg=fopen(fn,"w");
  int ns=(int)llround((tend-t0)/dt);dt=(tend-t0)/ns; double acc[14]={0},pp[14];int na=0;double binw=statict?0.02:0.05,tb=t0+binw;int nextG=(int)floor(t0)+1; struct timespec T0,T1;clock_gettime(CLOCK_MONOTONIC,&T0);
  fields(t);double E0=statict?books():0,Km=0;
  printf("first field done; residual %.2e\n",worst);fflush(stdout);
  for(int st=1;st<=ns;st++){
    double h=.5*dt;for(int p=0;p<N;p++){vR[p]+=h*aR[p];vz[p]+=h*az[p];double x=pR[p]+vR[p]*dt,y=vp[p]*dt,R=sqrt(x*x+y*y)+1e-12;double a=(vR[p]*x+vp[p]*y)/R,b=(vp[p]*x-vR[p]*y)/R;vR[p]=a;vp[p]=b;pR[p]=R;pz[p]+=vz[p]*dt;if(pz[p]<0){pz[p]=-pz[p];vz[p]=-vz[p];}}
    t=t0+st*dt;fields(t);
    for(int p=0;p<N;p++){vR[p]+=h*aR[p];vz[p]+=h*az[p];if(!turn[p]&&vR[p]*pR[p]+vz[p]*pz[p]<0){turn[p]=1;double r=hypot(pR[p],pz[p]),v=.35*sqrt(G*Mtotin(r,t)/r),psi=2*PI*rnd();vp[p]+=v*cos(psi);vR[p]+=v*sin(psi)*pz[p]/r;vz[p]-=v*sin(psi)*pR[p]/r;}}
    double k0=statict?kin():0;meetings(dt);if(statict)Km+=kin()-k0;
    pulls(pC,1,pp);for(int k=0;k<14;k++)acc[k]+=pp[k];na++;
    if(t>=tb-1e-9||st==ns){ double o8[8],o20[8];thick(8,o8);thick(20,o20);fprintf(lg,"%.5f",t);for(int k=0;k<14;k++)fprintf(lg," %.7g",acc[k]/na);for(int k=0;k<8;k++)fprintf(lg," %.5g",o8[k]);for(int k=0;k<8;k++)fprintf(lg," %.5g",o20[k]);
      int nc=0,nt=0;for(int p=0;p<N;p++){nc+=calm[p];nt+=turn[p];}fprintf(lg," %.6g %.6g %d %ld %ld",(double)nc/N,(double)nt/N,na,nmeet,nbreak);
      if(statict){double E=books();fprintf(lg," %.8g %.8g %.8g %.8g",E,E0,Km,kin());} fprintf(lg," %ld",npass);fprintf(lg,"\n");fflush(lg);memset(acc,0,sizeof acc);na=0;tb+=binw;}
    if(!statict&&(t>=nextG-1e-9||st==ns)){clock_gettime(CLOCK_MONOTONIC,&T1);snprintf(fn,600,"%s.snap%02d",outp,st==ns?14:nextG);snap(fn);printf("t %.3f  wall %.0f s  steps %d  newton/step %.2f cg/step %.2f factors %ld worst residual %.1e  meetings %ld broken %ld crowded %ld\n",t,(T1.tv_sec-T0.tv_sec)+1e-9*(T1.tv_nsec-T0.tv_nsec),st,(double)nnew/nsolve,(double)ncg/nsolve,nfac,worst,nmeet,nbreak,ncap);if(Cfl>0||wfl>=0)showfloor(t);fflush(stdout);nextG++;}
    if(st%400==0||st==20){clock_gettime(CLOCK_MONOTONIC,&T1);fprintf(stderr,"step %d t %.4f wall %.1f newton %.2f cg %.2f fac %ld worst %.1e\n",st,t,(T1.tv_sec-T0.tv_sec)+1e-9*(T1.tv_nsec-T0.tv_nsec),(double)nnew/nsolve,(double)ncg/nsolve,nfac,worst);}
  }
  snprintf(fn,600,"%s.end",outp);snap(fn);
  printf("done; worst residual %.2e\n",worst);if(statict)printf("books: start %.6g end %.6g lost in meetings %.6g kinetic %.6g\n",E0,books(),Km,kin());
  return 0;}
