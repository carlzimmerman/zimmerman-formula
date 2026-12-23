/* GDP: dipoles of gravity at random places, free to turn. Units G = n = d = 1, so a0 = 4 pi. Field on piece i: h = g + s * sum T_ij d_j,
   T = field tensor of an electric dipole (3 rr - 1)/r^3, Ewald sums, conducting boundary (the mean total pull g is given), s = -1 gravity, +1 electric.
   usage: gdp test | gdp run N seed sweeps sign histories y1 y2 ... (one box for all pulls)    history: 0 settled, 1 dropped, 2 ready */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef double D; static unsigned long long S; static D U(void){S^=S<<13;S^=S>>7;S^=S<<17;return ((S*2685821657736338717ULL)>>11)*(1.0/9007199254740992.0);}
static D L, al, *T; static int N;
static void pair(D x,D y,D z,D *t){ /* 6 numbers xx yy zz xy xz yz, all images */
  D r0[3]={x,y,z}; for(int k=0;k<3;k++) r0[k]-=L*rint(r0[k]/L); memset(t,0,48); D sp=2*al/sqrt(M_PI); int self=(x==0&&y==0&&z==0);
  for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){ D r[3]={r0[0]+a*L,r0[1]+b*L,r0[2]+c*L},q=r[0]*r[0]+r[1]*r[1]+r[2]*r[2]; if((self&&!a&&!b&&!c)||q>1.1*L*L) continue;
    D R=sqrt(q),e=erfc(al*R),x2=exp(-al*al*q),B=(e/R+sp*x2)/q,C=(3*e/(R*q)+sp*(2*al*al+3/q)*x2)/q; 
    t[0]+=C*r[0]*r[0]-B;t[1]+=C*r[1]*r[1]-B;t[2]+=C*r[2]*r[2]-B;t[3]+=C*r[0]*r[1];t[4]+=C*r[0]*r[2];t[5]+=C*r[1]*r[2]; }
  if(self) for(int k=0;k<3;k++) t[k]+=4*al*al*al/(3*sqrt(M_PI)); }
static int nk; static D *K; /* kx ky kz weight, half space */
static void kset(int m){ K=malloc(sizeof(D)*4*(2*m+1)*(2*m+1)*(2*m+1)); nk=0; D V=L*L*L; for(int a=0;a<=m;a++)for(int b=-m;b<=m;b++)for(int c=-m;c<=m;c++){ int q=a*a+b*b+c*c; if(!q||q>m*m) continue; if(a==0&&(b<0||(b==0&&c<0))) continue;
  D f=2*M_PI/L,k2=f*f*q; K[4*nk]=f*a;K[4*nk+1]=f*b;K[4*nk+2]=f*c;K[4*nk+3]=-2*4*M_PI/V*exp(-k2/(4*al*al))/k2; nk++; } }
static void rec(D x,D y,D z,D *t){ for(int i=0;i<nk;i++){ D *k=K+4*i,w=k[3]*cos(k[0]*x+k[1]*y+k[2]*z); t[0]+=w*k[0]*k[0];t[1]+=w*k[1]*k[1];t[2]+=w*k[2]*k[2];t[3]+=w*k[0]*k[1];t[4]+=w*k[0]*k[2];t[5]+=w*k[1]*k[2]; } }
static void full(D x,D y,D z,D *t){ pair(x,y,z,t); rec(x,y,z,t); }
int main(int ac,char **av){
  if(ac>1&&!strcmp(av[1],"test")){ int bad=0; L=1; D t[6],u[6]; al=5.6; kset(9); full(.31,-.22,.13,t); al=7; free(K); kset(12); full(.31,-.22,.13,u); D e=0; for(int i=0;i<6;i++) e=fmax(e,fabs(t[i]-u[i])); printf("%s two splittings of the Ewald sum agree: %.1e\n",e<1e-4?"PASS":"FAIL",e); bad+=e>=1e-4;
    /* direct sum over cubes centred on the origin, plus 4 pi/3 of the conducting boundary */ D w[6]={0}; int M=60; for(int a=-M;a<=M;a++)for(int b=-M;b<=M;b++)for(int c=-M;c<=M;c++){ if(a*a+b*b+c*c>M*M) continue; D r[3]={.31+a,-.22+b,.13+c},q=r[0]*r[0]+r[1]*r[1]+r[2]*r[2],R=sqrt(q),c5=3/(q*q*R),b3=1/(q*R); w[0]+=c5*r[0]*r[0]-b3;w[1]+=c5*r[1]*r[1]-b3;w[2]+=c5*r[2]*r[2]-b3;w[3]+=c5*r[0]*r[1];w[4]+=c5*r[0]*r[2];w[5]+=c5*r[1]*r[2]; }
    for(int i=0;i<3;i++) w[i]+=4*M_PI/3; e=0; for(int i=0;i<6;i++) e=fmax(e,fabs(u[i]-w[i])); printf("%s Ewald against a direct sum over a ball of 60 boxes: %.1e\n",e<3e-2?"PASS":"FAIL",e); bad+=e>=3e-2;
    full(0,0,0,t); printf("%s own images on a cubic lattice give 4 pi/3: %.6f\n",fabs(t[2]-4*M_PI/3)<1e-4?"PASS":"FAIL",t[2]); bad+=fabs(t[2]-4*M_PI/3)>=1e-4; return bad; }
  N=atoi(av[2]); long seed=atol(av[3]); int sw=atoi(av[4]); D s=atof(av[5]); char *hs=av[6];
  L=cbrt((D)N); al=5.6/L; kset(9); S=88172645463325252ULL^(seed*0x9E3779B97F4A7C15ULL); for(int i=0;i<50;i++)U();
  D *x=malloc(24*N),*d=malloc(24*N),*h=malloc(24*N); D phi=getenv("FILL")?atof(getenv("FILL")):0,rc2=pow(6*phi/M_PI,2./3); /* smallest distance: balls of filling phi, n = 1 */
  for(int i=0;i<N;i++){ long tries=0; again: if(++tries>20000000L){ fprintf(stderr,"too full\n"); return 2; } for(int k=0;k<3;k++)x[3*i+k]=L*U(); if(phi>0) for(int j=0;j<i;j++){ D q=0; for(int k=0;k<3;k++){ D r=x[3*i+k]-x[3*j+k]; r-=L*rint(r/L); q+=r*r; } if(q<rc2) goto again; } }
  T=malloc(sizeof(D)*9*(size_t)N*N); 
  for(int i=0;i<N;i++)for(int j=i;j<N;j++){ D t[6]={0}; if(i!=j) full(x[3*i]-x[3*j],x[3*i+1]-x[3*j+1],x[3*i+2]-x[3*j+2],t); int m[3][3]={{0,3,4},{3,1,5},{4,5,2}}; for(int a=0;a<3;a++)for(int b=0;b<3;b++){ T[(3*(size_t)i+a)*3*N+3*j+b]=s*t[m[a][b]]; T[(3*(size_t)j+a)*3*N+3*i+b]=s*t[m[a][b]]; } }
  for(;*hs;hs++)for(int iy=7;iy<ac;iy++){ int hist=*hs-'0'; D yy=atof(av[iy]); S=(0xABCDEF1234567ULL*(seed+17))^((unsigned long long)(iy*131+hist*7+1)*0x9E3779B97F4A7C15ULL); for(int i=0;i<50;i++)U();
  for(int i=0;i<N;i++){ D c=2*U()-1,p=2*M_PI*U(),q=sqrt(1-c*c); d[3*i]=q*cos(p);d[3*i+1]=q*sin(p);d[3*i+2]=c; }
  D g=(hist==2?0:yy)*4*M_PI; int rises=0;
  for(int phase=0;phase<(hist==2?2:1);phase++){ if(phase) g=yy*4*M_PI;
    for(int i=0;i<3*N;i++){ h[i]=(i%3==2)?g:0; for(int j=0;j<3*N;j++) h[i]+=T[(size_t)i*3*N+j]*d[j]; }
    int nt=hist==0?40:0; D E0=1e300;
    for(int k=0;k<nt+1;k++){ int stop=k==nt; D Tm=stop?0:12.6*pow(0.03/12.6,k/39.0); int max=stop?6000:sw;
      for(int it=0;it<max;it++){ D mx=0; for(int i=0;i<N;i++){ D *hi=h+3*i,H=sqrt(hi[0]*hi[0]+hi[1]*hi[1]+hi[2]*hi[2]),e[3]={hi[0]/H,hi[1]/H,hi[2]/H},n[3];
          if(stop){ for(int a=0;a<3;a++)n[a]=e[a]; } else { D bh=H/Tm,u=U(),c=1+log(u+(1-u)*exp(-2*bh))/bh; if(c<-1)c=-1; if(c>1)c=1; D q=sqrt(1-c*c),p=2*M_PI*U(),v[3]={fabs(e[0])<.6,fabs(e[0])>=.6,0},w[3],z[3]; D ve=v[0]*e[0]+v[1]*e[1]; for(int a=0;a<3;a++)v[a]-=ve*e[a]; D vn=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); for(int a=0;a<3;a++)v[a]/=vn; w[0]=e[1]*v[2]-e[2]*v[1];w[1]=e[2]*v[0]-e[0]*v[2];w[2]=e[0]*v[1]-e[1]*v[0]; for(int a=0;a<3;a++)z[a]=c*e[a]+q*(cos(p)*v[a]+sin(p)*w[a]); for(int a=0;a<3;a++)n[a]=z[a]; }
          D dd[3]={n[0]-d[3*i],n[1]-d[3*i+1],n[2]-d[3*i+2]},m2=dd[0]*dd[0]+dd[1]*dd[1]+dd[2]*dd[2]; if(m2>mx)mx=m2; if(m2<1e-26) continue; D *t0=T+(size_t)3*i*3*N,*t1=t0+3*N,*t2=t1+3*N; for(int j=0;j<3*N;j++) h[j]+=t0[j]*dd[0]+t1[j]*dd[1]+t2[j]*dd[2]; for(int a=0;a<3;a++)d[3*i+a]=n[a]; }
        if(stop){ D E=0; for(int i=0;i<N;i++) E-=.5*(d[3*i]*h[3*i]+d[3*i+1]*h[3*i+1]+d[3*i+2]*(h[3*i+2]+g)); if(E>E0+1e-7*fabs(E0)) rises++; E0=E; if(mx<1e-12) break; } } } 
    if(phase==(hist==2)){ D P[3]={0,0,0},ih=0,lo=0; for(int i=0;i<N;i++){ for(int a=0;a<3;a++)P[a]+=d[3*i+a]/N; D H=sqrt(h[3*i]*h[3*i]+h[3*i+1]*h[3*i+1]+h[3*i+2]*h[3*i+2])/(4*M_PI); ih+=1/H/N; lo+=(H<.1)/(D)N; }
      printf("%d %ld %g %d %d %g %.5f %.5f %.5f %.4f %.4f %d\n",N,seed,yy,hist,sw,s,P[2],hypot(P[0],P[1]),E0/N/(4*M_PI),ih,lo,rises); fflush(stdout); } } }
  return 0; }
