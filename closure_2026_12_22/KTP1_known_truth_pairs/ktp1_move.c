/* KTP1 (FROZEN_CRITERIA.md, ed2a8e2656) section 3: every simulated galaxy moves in the pull of all others within reach, with or without the slow fall of a held clock.
   cc -O3 -march=native -ffast-math -o ktp1_move ktp1_move.c -lm
   ktp1_move in.bin out.bin key=value ...   in/out: int64 n, then n rows of 12 doubles: x y z (comoving kpc), vx vy vz (peculiar km/s), M, Rv (kpc), b, m6, alive, spare
   keys: a0 (1/(km/s)^2 kpc) mu (per Mpc; <0 = no slow fall) held (<0 = rule 6) T (Gyr) dt back(0/1) lag (Gyr) grow(0/1) merge(0/1) reach (comoving kpc) sign astart iso(0/1)
   iso=1: no expansion, no box, MGP1's Lambda term, for the two-body check. kappa = 1/2, 5.41 and L* FITTED. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define G 4.30091727e-6
#define GYR (3.15576e16/3.0856775814913673e16)
static double a0=0,mu=-1,held=-1,T=3.8,dt=.01,lag=0,reach=5000,sgn=1,astart=.842842; static int back=0,grow=0,merge=0,iso=0;
static const double h_=.678,OM=.307; static double L,H0;
typedef struct{double x[3],v[3],M,R,b,m6,alive,id;} P;
static P *p,*q; static double (*acc)[3]; static long n; static int *head,*cnt; static int nc;
static double mm(double x){return log1p(x)-x/(1+x);} static double nf9;
/* two tables, linear between points, in place of log and exp: halo mass share against d/R (0 to 6), and the clock's h against mu d (0 to 40) */
#define NT 60000
static double TM[NT+2],TH[NT+2]; static void tables(void){for(int i=0;i<=NT+1;i++){double x=6.*i/NT,y=40.*i/NT;TM[i]=mm(9*x)/nf9;TH[i]=(1+y)*exp(-y);}}
static inline double tm(double x){if(x>=6)return TM[NT];x*=NT/6.;int i=(int)x;return TM[i]+(x-i)*(TM[i+1]-TM[i]);}
static inline double th(double y){if(y>=40)return 0;y*=NT/40.;int i=(int)y;return TH[i]+(y-i)*(TH[i+1]-TH[i]);}
static inline double menc(const P*o,double d,double g){double m=o->M*g*tm(d/o->R); return m>o->b?m:o->b;}
static double *sx,*sy,*sz;
static double tofa(double a){return asinh(sqrt((1-OM)/OM)*pow(a,1.5))*2/(3*sqrt(1-OM)*H0);} static double aoft(double t){return pow(OM/(1-OM),1./3)*pow(sinh(1.5*sqrt(1-OM)*H0*t),2./3);}
static int cell(const double*x){int c[3];for(int k=0;k<3;k++){c[k]=(int)(x[k]/L*nc);if(c[k]>=nc)c[k]=nc-1;if(c[k]<0)c[k]=0;}return (c[0]*nc+c[1])*nc+c[2];}
static void sortp(void){ memset(cnt,0,sizeof(int)*(nc*nc*nc+1)); int*ci=malloc(sizeof(int)*n); for(long i=0;i<n;i++){for(int k=0;k<3;k++){p[i].x[k]=fmod(p[i].x[k],L);if(p[i].x[k]<0)p[i].x[k]+=L;}ci[i]=cell(p[i].x);cnt[ci[i]+1]++;} for(int c=0;c<nc*nc*nc;c++)cnt[c+1]+=cnt[c]; memcpy(head,cnt,sizeof(int)*(nc*nc*nc+1)); for(long i=0;i<n;i++)q[head[ci[i]]++]=p[i]; P*t=p;p=q;q=t; free(ci);}
static void force(double a,int on){ double g=1; if(grow){double z=1/a-1;g=exp(-.8*(z-(1/.842842-1)));} if(!iso)sortp(); for(long i=0;i<n;i++){sx[i]=p[i].x[0];sy[i]=p[i].x[1];sz[i]=p[i].x[2];} double r2max=iso?1e30:reach*reach; double *B=malloc(sizeof(double)*n);
 for(long i=0;i<n;i++){ double SM[3]={0},SQ[3]={0},SH[3]={0}; acc[i][0]=acc[i][1]=acc[i][2]=0; if(p[i].alive<.5)continue;
  int c[3]; if(!iso)for(int k=0;k<3;k++){c[k]=(int)(p[i].x[k]/L*nc);if(c[k]>=nc)c[k]=nc-1;}
  for(int w=0;w<(iso?1:27);w++){ long s=0,e=n; if(!iso){int u[3]={(c[0]+w/9-1+nc)%nc,(c[1]+(w/3)%3-1+nc)%nc,(c[2]+w%3-1+nc)%nc};int o=(u[0]*nc+u[1])*nc+u[2];s=cnt[o];e=cnt[o+1];}
   double xi=sx[i],yi=sy[i],zi=sz[i],l=iso?1e30:L; for(long j=s;j<e;j++){double u=fabs(sx[j]-xi),v=fabs(sy[j]-yi),w_=fabs(sz[j]-zi);u=fmin(u,l-u);v=fmin(v,l-v);w_=fmin(w_,l-w_);B[j-s]=u*u+v*v+w_*w_;}
   for(long j=s;j<e;j++){ if(B[j-s]>r2max||j==i||p[j].alive<.5)continue; double r[3],r2=0; for(int k=0;k<3;k++){r[k]=p[j].x[k]-p[i].x[k];if(!iso){if(r[k]>L/2)r[k]-=L;else if(r[k]<-L/2)r[k]+=L;}r2+=r[k]*r[k];}
    double d=sqrt(r2)*a; if(d<1e-6)continue; double Mj=menc(p+j,d,g),f=G/((d*d+25.)*d)*a; for(int k=0;k<3;k++)SM[k]+=f*Mj*r[k];
    if(on){double Q=Mj-p[j].b,hh=th(mu/1e3*d),u=G*Q/(d*d*d)*a;for(int k=0;k<3;k++){SQ[k]+=u*r[k];SH[k]+=f*Q*hh*r[k];}} /* SQ sets the limit on the held halo: not softened, as in MGP1 */ } }
  double qq=0; if(on){double m=held; if(held<0){double gg=sqrt(SQ[0]*SQ[0]+SQ[1]*SQ[1]+SQ[2]*SQ[2]);m=p[i].m6;if(gg>0){double lim=sqrt(a0/gg);if(lim<m)m=lim;}}qq=m/(1+m);}
  for(int k=0;k<3;k++)acc[i][k]=SM[k]-sgn*qq*SH[k]; } free(B); }
static long mergers(double a){ long c=0; for(long i=0;i<n;i++){ if(p[i].alive<.5)continue; int u0[3];for(int k=0;k<3;k++){u0[k]=(int)(p[i].x[k]/L*nc);if(u0[k]>=nc)u0[k]=nc-1;}
  for(int w=0;w<27&&p[i].alive>.5;w++){int u[3]={(u0[0]+w/9-1+nc)%nc,(u0[1]+(w/3)%3-1+nc)%nc,(u0[2]+w%3-1+nc)%nc};int o=(u[0]*nc+u[1])*nc+u[2]; for(long j=cnt[o];j<cnt[o+1];j++){ if(j==i||p[j].alive<.5||p[j].M<=p[i].M)continue; double d2=0,v2=0;for(int k=0;k<3;k++){double r=p[j].x[k]-p[i].x[k];if(r>L/2)r-=L;else if(r<-L/2)r+=L;d2+=r*r;double v=p[j].v[k]-p[i].v[k];v2+=v*v;} double d=sqrt(d2)*a; if(d<.1*p[j].R&&v2<2*G*menc(p+j,d,1)/(d+5)){p[i].alive=0;c++;break;} } } } return c; }
int main(int c,char**v){ H0=100*h_/1e3; nf9=mm(9); tables(); L=250000/h_; for(int i=3;i<c;i++){char*e=strchr(v[i],'=');*e=0;double x=atof(e+1);
#define K(s,t) if(!strcmp(v[i],#s))t=x;
 K(a0,a0)K(mu,mu)K(held,held)K(T,T)K(dt,dt)K(back,back)K(lag,lag)K(grow,grow)K(merge,merge)K(reach,reach)K(sign,sgn)K(astart,astart)K(iso,iso)}
 FILE*f=fopen(v[1],"rb"); if(fread(&n,8,1,f)!=1)return 1; p=malloc(n*sizeof(P));q=malloc(n*sizeof(P));acc=malloc(n*24);sx=malloc(n*8);sy=malloc(n*8);sz=malloc(n*8); if((long)fread(p,sizeof(P),n,f)!=n)return 1; fclose(f);
 nc=(int)(L/reach); cnt=malloc(sizeof(int)*(nc*nc*nc+1));head=malloc(sizeof(int)*(nc*nc*nc+1));
 long ns=lround(T/dt); double hh=T/ns*GYR*(back?-1:1),t=iso?0:tofa(astart),a=iso?1:astart; int push=mu>=0; long gone=0; double lam=iso?.7*.07*.07:0;
 #define ON(i) (push&&(i)*T/ns>=lag-1e-9)
 if(!iso)for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]*=a;            /* p = a v = a^2 dx/dt */
 force(a,ON(0));
 for(long s=0;s<ns;s++){ for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]+=.5*hh*(a*acc[i][k]+lam*p[i].x[k]);
  double am=iso?1:aoft(t+.5*hh); for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].x[k]+=hh*p[i].v[k]/(am*am); t+=hh; a=iso?1:aoft(t); force(a,ON(s+1));
  for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]+=.5*hh*(a*acc[i][k]+lam*p[i].x[k]);
  if(merge){for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]/=a; gone+=mergers(a); for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]*=a;} }
 if(!iso)for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]/=a;
 f=fopen(v[2],"wb");fwrite(&n,8,1,f);fwrite(p,sizeof(P),n,f);fclose(f); printf("a %.17g steps %ld gone %ld\n",a,ns,gone); return 0; }
