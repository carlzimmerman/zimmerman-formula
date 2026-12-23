/* KTP1 amendment A3: ktp1_move.c with short steps for close pairs. The pull of a pair is split by its comoving distance: near (weight 1 below D1, 0 above D2, smooth between) is taken every dt/nsub, far every dt.
   KTP1 (FROZEN_CRITERIA.md, ed2a8e2656) section 3: every simulated galaxy moves in the pull of all others within reach, with or without the slow fall of a held clock.
   cc -O3 -march=native -ffast-math -o ktp1_move2 ktp1_move2.c -lm
   ktp1_move in.bin out.bin key=value ...   in/out: int64 n, then n rows of 12 doubles: x y z (comoving kpc), vx vy vz (peculiar km/s), M, Rv (kpc), b, m6, alive, spare
   keys: a0 (1/(km/s)^2 kpc) mu (per Mpc; <0 = no slow fall) held (<0 = rule 6) T (Gyr) dt back(0/1) lag (Gyr) grow(0/1) merge(0/1) reach (comoving kpc) sign astart iso(0/1) nsub D1 D2
   iso=1: no expansion, no box, MGP1's Lambda term, for the two-body check. kappa = 1/2, 5.41 and L* FITTED. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define G 4.30091727e-6
#define GYR (3.15576e16/3.0856775814913673e16)
static double a0=0,mu=-1,held=-1,T=3.8,dt=.01,lag=0,reach=5000,sgn=1,astart=.842842,nsub=40,D1=600,D2=1000; static int back=0,grow=0,merge=0,iso=0;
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

typedef struct{int i,j;}NP; static NP*np_; static long nn,cap; static double (*FM)[3],(*FQ)[3],(*FH)[3],(*NM)[3],(*NQ)[3],(*NH)[3];
static inline double sw(double d){if(d<=D1)return 1;if(d>=D2)return 0;double u=(D2-d)/(D2-D1);return u*u*u*(10+u*(-15+6*u));}
static double grw(double a){if(!grow)return 1;double z=1/a-1;return exp(-.8*(z-(1/.842842-1)));}
/* far part of every pair, and the list of pairs that can come nearer than D2 within one long step (H in Gyr*GYR) */
static void farf(double a,int on,double H){ double g=grw(a); if(!iso)sortp(); for(long i=0;i<n;i++){sx[i]=p[i].x[0];sy[i]=p[i].x[1];sz[i]=p[i].x[2];} double r2max=iso?1e30:reach*reach,D12=D1*D1,cut=(D2+400)*(D2+400); double *B=malloc(sizeof(double)*n); nn=0;
 for(long i=0;i<n;i++){ double SM[3]={0},SQ[3]={0},SH[3]={0}; if(p[i].alive>.5){
  int c[3]; if(!iso)for(int k=0;k<3;k++){c[k]=(int)(p[i].x[k]/L*nc);if(c[k]>=nc)c[k]=nc-1;}
  for(int w=0;w<(iso?1:27);w++){ long s=0,e=n; if(!iso){int u[3]={(c[0]+w/9-1+nc)%nc,(c[1]+(w/3)%3-1+nc)%nc,(c[2]+w%3-1+nc)%nc};int o=(u[0]*nc+u[1])*nc+u[2];s=cnt[o];e=cnt[o+1];}
   double xi=sx[i],yi=sy[i],zi=sz[i],l=iso?1e30:L; for(long j=s;j<e;j++){double u=fabs(sx[j]-xi),v=fabs(sy[j]-yi),w_=fabs(sz[j]-zi);u=fmin(u,l-u);v=fmin(v,l-v);w_=fmin(w_,l-w_);B[j-s]=u*u+v*v+w_*w_;}
   for(long j=s;j<e;j++){ if(B[j-s]>r2max||j==i||p[j].alive<.5)continue;
    if(j>i&&B[j-s]<cut){double v2=0;for(int k=0;k<3;k++){double v=(p[j].v[k]-p[i].v[k])/(a*a);v2+=v*v;} if(iso||sqrt(B[j-s])-1.1*sqrt(v2)*fabs(H)-30<D2){if(nn==cap){cap=cap?2*cap:1<<20;np_=realloc(np_,cap*sizeof(NP));}np_[nn++]=(NP){(int)i,(int)j};}}
    if(B[j-s]<=D12)continue; double r[3]; for(int k=0;k<3;k++){r[k]=p[j].x[k]-p[i].x[k];if(!iso){if(r[k]>L/2)r[k]-=L;else if(r[k]<-L/2)r[k]+=L;}}
    double dc=sqrt(B[j-s]),W=1-sw(dc),d=dc*a,Mj=menc(p+j,d,g),f=W*G/((d*d+25.)*d)*a; for(int k=0;k<3;k++)SM[k]+=f*Mj*r[k];
    if(on){double Q=Mj-p[j].b,hh=th(mu/1e3*d),u=W*G*Q/(d*d*d)*a;for(int k=0;k<3;k++){SQ[k]+=u*r[k];SH[k]+=f*Q*hh*r[k];}} } } }
  for(int k=0;k<3;k++){FM[i][k]=SM[k];FQ[i][k]=SQ[k];FH[i][k]=SH[k];} } free(B); }
static void nearf(double a,int on){ double g=grw(a),D22=D2*D2; memset(NM,0,n*24);if(on){memset(NQ,0,n*24);memset(NH,0,n*24);}
 for(long q_=0;q_<nn;q_++){ long i=np_[q_].i,j=np_[q_].j; if(p[i].alive<.5||p[j].alive<.5)continue; double r[3],r2=0; for(int k=0;k<3;k++){r[k]=p[j].x[k]-p[i].x[k];if(!iso){if(r[k]>L/2)r[k]-=L;else if(r[k]<-L/2)r[k]+=L;}r2+=r[k]*r[k];} if(r2>=D22)continue;
  double dc=sqrt(r2),d=dc*a; if(d<1e-6)continue; double W=sw(dc),Mj=menc(p+j,d,g),Mi=menc(p+i,d,g),f=W*G/((d*d+25.)*d)*a; for(int k=0;k<3;k++){NM[i][k]+=f*Mj*r[k];NM[j][k]-=f*Mi*r[k];}
  if(on){double Qj=Mj-p[j].b,Qi=Mi-p[i].b,hh=th(mu/1e3*d),u=W*G/(d*d*d)*a;for(int k=0;k<3;k++){NQ[i][k]+=u*Qj*r[k];NQ[j][k]-=u*Qi*r[k];NH[i][k]+=f*Qj*hh*r[k];NH[j][k]-=f*Qi*hh*r[k];}} } }
/* how much of the others' halos i does not feel; limit read from the summed pull, far part as of the last long step */
static inline double qof(long i,int on){ if(!on)return 0; double m=held; if(held<0){double g2=0;for(int k=0;k<3;k++){double v=FQ[i][k]+NQ[i][k];g2+=v*v;}double gg=sqrt(g2);m=p[i].m6;if(gg>0){double lim=sqrt(a0/gg);if(lim<m)m=lim;}} return m/(1+m); }
static void kickf(double w,int on){ for(long i=0;i<n;i++){double qq=sgn*qof(i,on);for(int k=0;k<3;k++)p[i].v[k]+=w*(FM[i][k]-(on?qq*FH[i][k]:0));} }
static void kickn(double w,double lh,int on){ for(long i=0;i<n;i++){double qq=sgn*qof(i,on);for(int k=0;k<3;k++)p[i].v[k]+=w*(NM[i][k]-(on?qq*NH[i][k]:0))+lh*p[i].x[k];} }
/* amendment A4: escape speed squared at d from the halo's own mass, NFW with concentration 9 out to 6 radii, nothing beyond */
static inline double vesc2(const P*o,double d){double x=(d+1e-6)/o->R,in=x<6?log1p(9*x)/x-log(55.)/6:0;return 2*G*o->M/o->R*(in+mm(54)/(x<6?6:x))/nf9;}
/* R4: read at every short step, from the list of near pairs */
static long merge_near(double a){ long c=0; for(long q_=0;q_<nn;q_++){ long i=np_[q_].i,j=np_[q_].j; if(p[i].alive<.5||p[j].alive<.5||p[i].M==p[j].M)continue; if(p[j].M<p[i].M){long t=i;i=j;j=t;} double d2=0,v2=0;for(int k=0;k<3;k++){double r=p[j].x[k]-p[i].x[k];if(r>L/2)r-=L;else if(r<-L/2)r+=L;d2+=r*r;} double d=sqrt(d2)*a; if(d>=.1*p[j].R)continue; for(int k=0;k<3;k++){double v=(p[j].v[k]-p[i].v[k])/a;v2+=v*v;} if(v2<vesc2(p+j,d)){p[i].alive=0;c++;} } return c; }
int main(int c,char**v){ H0=100*h_/1e3; nf9=mm(9); tables(); L=250000/h_; for(int i=3;i<c;i++){char*e=strchr(v[i],'=');*e=0;double x=atof(e+1);
#define K(s,t) if(!strcmp(v[i],#s))t=x;
 K(a0,a0)K(mu,mu)K(held,held)K(T,T)K(dt,dt)K(back,back)K(lag,lag)K(grow,grow)K(merge,merge)K(reach,reach)K(sign,sgn)K(astart,astart)K(iso,iso)K(nsub,nsub)K(D1,D1)K(D2,D2)}
 FILE*f=fopen(v[1],"rb"); if(fread(&n,8,1,f)!=1)return 1; p=malloc(n*sizeof(P));q=malloc(n*sizeof(P));acc=malloc(n*24);sx=malloc(n*8);sy=malloc(n*8);sz=malloc(n*8);FM=malloc(n*24);FQ=malloc(n*24);FH=malloc(n*24);NM=malloc(n*24);NQ=calloc(n,24);NH=calloc(n,24); if((long)fread(p,sizeof(P),n,f)!=n)return 1; fclose(f);
 nc=(int)(L/reach); cnt=malloc(sizeof(int)*(nc*nc*nc+1));head=malloc(sizeof(int)*(nc*nc*nc+1));
 long ns=lround(T/dt); double hh=T/ns*GYR*(back?-1:1),t=iso?0:tofa(astart),a=iso?1:astart; int push=mu>=0; long gone=0; double lam=iso?.7*.07*.07:0;
 #define ON(i) (push&&(i)*T/ns>=lag-1e-9)
 if(!iso)for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]*=a;            /* p = a v = a^2 dx/dt */
 int N=lround(nsub); double h=hh/N; farf(a,ON(0),hh); nearf(a,ON(0));
 for(long s=0;s<ns;s++){ int on=ON(s); if(s){nearf(a,on);} kickf(.5*hh*a,on);
  for(int u=0;u<N;u++){ kickn(.5*h*a,.5*h*lam,on); double tm_=t+(u+.5)*h,am=iso?1:aoft(tm_); for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].x[k]+=h*p[i].v[k]/(am*am); a=iso?1:aoft(t+(u+1)*h); nearf(a,on); kickn(.5*h*a,.5*h*lam,on); if(merge){long g_=merge_near(a);if(g_){gone+=g_;nearf(a,on);}} }
  t+=hh; a=iso?1:aoft(t); farf(a,ON(s+1),hh); nearf(a,on); kickf(.5*hh*a,on); }
 if(!iso)for(long i=0;i<n;i++)for(int k=0;k<3;k++)p[i].v[k]/=a;
 f=fopen(v[2],"wb");fwrite(&n,8,1,f);fwrite(p,sizeof(P),n,f);fclose(f); printf("a %.17g steps %ld gone %ld\n",a,ns,gone); return 0; }
