/* BLQ1 check of blind system B1-2: spherical shells of h in the pull of all matter, exchanging random energy with a medium so that the measured support S obeys S^2/(a+S)=g_b.
   Own program, written from the blind answer's text. Units M=a=1 (4 pi G -> K, field of mass M is M/r^2). args: start(0 medium,1 wide,2 compact) gamma loan(1 free,0 medium starts empty) tend N seed law(1 on,0 target Newton-only control)
   Information only. Adopts nothing; no gate word moves. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NB 48
static double U(void){return (rand()+.5)/(RAND_MAX+1.);} static double Ga(void){return sqrt(-2*log(U()))*cos(6.283185307*U());}
typedef struct{double r,vr,vt[2];}P; static int cmp(const void*a,const void*b){double x=((P*)a)->r,y=((P*)b)->r;return (x>y)-(x<y);}
static const double rb=.3; static double Mb(double r){double x=r/rb;return x*x*x/pow(1+x*x,1.5);}
int main(int c,char**v){int st=atoi(v[1]),loan=atoi(v[3]),N=atoi(v[5]),law=atoi(v[7]);double g=atof(v[2]),te=atof(v[4]);srand(atoi(v[6]));double m=5.4/N,R=st==0?6:st==1?15:2,vir=st==1?.3:.7;P*p=malloc(N*sizeof(P));
 for(int i=0;i<N;i++)p[i].r=R*pow(U(),1/2.)+.02; qsort(p,N,sizeof(P),cmp);
 double W=0;for(int i=0;i<N;i++)W+=(Mb(p[i].r)+(i+.5)*m)/p[i].r/N; double s=sqrt(vir*W/3); for(int i=0;i<N;i++){p[i].vr=s*Ga();p[i].vt[0]=s*Ga();p[i].vt[1]=s*Ga();}
 double e[NB],ed[NB+1],E0=0,lent=0,low=0;memset(e,0,sizeof e);for(int k=0;k<=NB;k++)ed[k]=.05*pow(60/.05,(double)k/NB);ed[0]=0;double dt=.01;int ns=te/dt;double av[6]={0},rr[6]={.5,1,2,3,4,5};int na=0;static double Pr[NB],Pt[NB],h[NB],vm[NB],lam[NB];
 for(int n=0;n<ns;n++){
  for(int i=0;i<N;i++){double M=Mb(p[i].r)+(i+.5)*m,r=p[i].r,rs=sqrt(r*r+.0025);double a=-M*r/(rs*rs*rs);p[i].vr+=a*dt;}
  /* moments in log bins */
  memset(Pr,0,sizeof Pr);memset(Pt,0,sizeof Pt);memset(h,0,sizeof h);memset(vm,0,sizeof vm);static int*b=0;if(!b)b=malloc(N*sizeof(int));
  for(int i=0;i<N;i++){double r=p[i].r;int k=r<ed[1]?0:(int)(NB*log(r/.05)/log(60/.05));if(k>=NB)k=NB-1;if(k<0)k=0;b[i]=k;h[k]+=1;vm[k]+=p[i].vr;}
  for(int k=0;k<NB;k++)if(h[k])vm[k]/=h[k];
  for(int i=0;i<N;i++){int k=b[i];Pr[k]+=pow(p[i].vr-vm[k],2);Pt[k]+=.5*(p[i].vt[0]*p[i].vt[0]+p[i].vt[1]*p[i].vt[1]);}
  double rc[NB],vol[NB],d[NB],pr[NB],pt[NB];for(int k=0;k<NB;k++){vol[k]=4.18879*(pow(ed[k+1],3)-pow(ed[k],3));rc[k]=k?sqrt(ed[k]*ed[k+1]):.6*ed[1];d[k]=h[k]*m/vol[k];pr[k]=Pr[k]*m/vol[k];pt[k]=Pt[k]*m/vol[k];}
  for(int k=0;k<NB;k++){lam[k]=0;if(h[k]<8)continue;int l=k,u=k;while(l>0&&h[l-1]>=8&&k-l<2)l--;while(u<NB-1&&h[u+1]>=8&&u-k<2)u++;if(u==l)continue;
   double dp=(pr[u]-pr[l])/(rc[u]-rc[l])+2*(pr[k]-pt[k])/rc[k];double S=dp<0?-dp/d[k]:0,gb=Mb(rc[k])/(rc[k]*rc[k]),Ss=law?S*S/(1+S):S;double psi=(gb-Ss)/(gb+Ss+1e-12);lam[k]=g*sqrt(12.566*d[k])*psi;
   double tr=(Pr[k]+2*Pt[k])*m;if(!loan&&lam[k]<0)lam[k]*=e[k]/(e[k]+tr+1e-12);double de=.5*tr*(1-exp(-lam[k]*dt));e[k]+=de;lent+=de;if(lent<low)low=lent;if(!loan&&e[k]<0)e[k]=0;}
  for(int i=0;i<N;i++){double f=exp(-.5*lam[b[i]]*dt);int k=b[i];p[i].vr=vm[k]+(p[i].vr-vm[k])*f;p[i].vt[0]*=f;p[i].vt[1]*=f;
   /* drift along a straight line, exact */
   double x=p[i].r+p[i].vr*dt,y=p[i].vt[0]*dt,z=p[i].vt[1]*dt,r2=sqrt(x*x+y*y+z*z),vt2=p[i].vt[0]*p[i].vt[0]+p[i].vt[1]*p[i].vt[1];double L=p[i].r*sqrt(vt2),v2=p[i].vr*p[i].vr+vt2,vr=(x*p[i].vr+y*p[i].vt[0]+z*p[i].vt[1])/r2,t=L/r2,a=6.2831853*U();(void)v2;p[i].r=r2;p[i].vr=vr;p[i].vt[0]=t*cos(a);p[i].vt[1]=t*sin(a);}
  qsort(p,N,sizeof(P),cmp);
  if(n>ns*4/5&&n%50==0){na++;for(int q=0;q<6;q++){int k=0;while(k<N&&p[k].r<rr[q])k++;av[q]+=k*m;}}}
 printf("start %s gamma %.2f loan %s law %d: h inside .5 1 2 3 4 5:",st==0?"medium ":st==1?"wide   ":"compact",g,loan?"free ":"empty",law);for(int q=0;q<6;q++)printf(" %.2f",av[q]/na);printf("  | most energy lent %.2f\n",-low);return 0;}
