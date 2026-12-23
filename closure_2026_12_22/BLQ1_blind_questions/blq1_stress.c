/* BLQ1 check of blind system B4: shells of h in the pull of all matter; random speeds are drawn towards the target spread T=P/h with
   p_r=(h/h*)^2 W/K, p_t=p_r+(h/h*)^2 a b r/2, W=ag-a^2 ln(1+g/a), K h*=(aKb-Dg')/g, D=ag/(a+g). The pair process is replaced by its simplest stand-in with the same rest state
   (friction and noise about the local mean speed, rate c1 sqrt(K h)); energy taken or given is booked. Units M=a=1, b a Plummer lump of size rb.
   args: start(0 medium,1 wide,2 compact,3 cold uniform ball of radius 10) c1 loan(1 free,0 empty store) tend N seed rb control(0 as written,1 target without the law: W=g^2/2 at every g,2 B4's repair after the objection: tr T <= |f| and no lift past escape speed)
   Information only. Adopts nothing; no gate word moves. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NB 36
static double U(void){return (rand()+.5)/(RAND_MAX+1.);} static double Ga(void){return sqrt(-2*log(U()))*cos(6.283185307*U());}
typedef struct{double r,vr,a,b;}P; static int cmp(const void*x,const void*y){double q=((P*)x)->r,w=((P*)y)->r;return (q>w)-(q<w);}
static double rb=1; static double Mb(double r){double x=r/rb;return x*x*x/pow(1+x*x,1.5);} static double rho(double r){return 3/(12.566*rb*rb*rb)*pow(1+r*r/rb/rb,-2.5);}
int main(int c,char**v){int st=atoi(v[1]),loan=atoi(v[3]),N=atoi(v[5]),ctl=atoi(v[8]);double c1=atof(v[2]),te=atof(v[4]);srand(atoi(v[6]));rb=atof(v[7]);double m=5.4/N,R=st==0?6:st==1?15:st==2?2:10,vir=st==3?.02:st==1?.3:.7;P*p=malloc(N*sizeof(P));int*bi=malloc(N*sizeof(int));
 for(int i=0;i<N;i++)p[i].r=R*pow(U(),st==3?1/3.:.5)+.02;qsort(p,N,sizeof(P),cmp);double W0=0;for(int i=0;i<N;i++)W0+=(Mb(p[i].r)+(i+.5)*m)/p[i].r/N;double s=sqrt(vir*W0/3);for(int i=0;i<N;i++){p[i].vr=s*Ga();p[i].a=s*Ga();p[i].b=s*Ga();}
 double ed[NB+1],e=0,low=0;for(int k=0;k<=NB;k++)ed[k]=.12*pow(80/.12,(double)k/NB);ed[0]=0;double dt=.01,K=12.566371;int ns=te/dt,na=0;double av[6]={0},rr[6]={.5,1,2,3,4,5};
 for(int n=0;n<ns;n++){for(int i=0;i<N;i++){double r=p[i].r,q=sqrt(r*r+.0025);p[i].vr-=(Mb(r)+(i+.5)*m)*r/(q*q*q)*dt;}
  double h[NB]={0},vm[NB]={0},M[NB+1];for(int i=0;i<N;i++){double r=p[i].r;int k=r<ed[1]?0:(int)(NB*log(r/.12)/log(80/.12));k=k<0?0:k>=NB?NB-1:k;bi[i]=k;h[k]++;vm[k]+=p[i].vr;}
  M[0]=0;for(int k=0;k<NB;k++){M[k+1]=M[k]+h[k]*m;if(h[k])vm[k]/=h[k];}
  double Tr[NB],Tt[NB],nu[NB];double ge[NB+1];ge[0]=0;for(int k=1;k<=NB;k++)ge[k]=(M[k]+Mb(ed[k]))/(ed[k]*ed[k]);
  double ph[NB+1];ph[NB]=(M[NB]+1)/ed[NB];for(int k=NB-1;k>=0;k--){double lo=k?ed[k]:.03;ph[k]=ph[k+1]+.5*((k?ge[k]:ge[1]*.3)+ge[k+1])*(ed[k+1]-lo);}
  for(int k=0;k<NB;k++){nu[k]=0;if(h[k]<6)continue;double rc=k?sqrt(ed[k]*ed[k+1]):.6*ed[1],d=h[k]*m/(4.18879*(pow(ed[k+1],3)-pow(ed[k],3)));int l=k>1?k-1:k,u=k<NB-1?k+2:k+1;if(k==0)l=0;double g=k?sqrt(ge[k]*ge[k+1]):.6*ge[1],gp=(ge[u]-ge[l])/(ed[u]-ed[l]),D=g/(1+g),bb=rho(rc),Kh=(K*bb-D*gp)/g,W=ctl==1?g*g/2:g-log(1+g);
   double f=Kh>0?pow(K*d/Kh,2):1e9;double pr=f*W/K,pt=pr+f*.5*bb*rc;double cap=3*(1+5.4)/(rc+1);if(ctl==2){double t=(pr+2*pt)/d,F=.5*(ph[k]+ph[k+1]),q=t>F?F/t:1;Tr[k]=pr/d*q;Tt[k]=pt/d*q;}else{Tr[k]=fmin(pr/d,cap);Tt[k]=fmin(pt/d,cap);}nu[k]=c1*sqrt(K*d);}
  for(int i=0;i<N;i++){int k=bi[i];double k0=.5*(p[i].vr*p[i].vr+p[i].a*p[i].a+p[i].b*p[i].b),w=p[i].vr-vm[k];if(nu[k]>0){double q=exp(-nu[k]*dt),x=sqrt(1-q*q);double nr=vm[k]+w*q+sqrt(Tr[k])*x*Ga(),na_=p[i].a*q+sqrt(Tt[k])*x*Ga(),nb=p[i].b*q+sqrt(Tt[k])*x*Ga(),de=m*(k0-.5*(nr*nr+na_*na_+nb*nb));int esc=ctl==2&&de<0&&nr*nr+na_*na_+nb*nb>=(ph[k]+ph[k+1]);if(!esc&&(loan||de>0||e+de>0)){p[i].vr=nr;p[i].a=na_;p[i].b=nb;e+=de;if(e<low)low=e;}}
   double x=p[i].r+p[i].vr*dt,y=p[i].a*dt,z=p[i].b*dt,r2=sqrt(x*x+y*y+z*z),t=p[i].r*sqrt(p[i].a*p[i].a+p[i].b*p[i].b)/r2,vr=(x*p[i].vr+y*p[i].a+z*p[i].b)/r2,a=6.2831853*U();p[i].r=r2;p[i].vr=vr;p[i].a=t*cos(a);p[i].b=t*sin(a);}
  qsort(p,N,sizeof(P),cmp);if(n>ns*4/5&&n%50==0){na++;for(int q=0;q<6;q++){int k=0;while(k<N&&p[k].r<rr[q])k++;av[q]+=k*m;}}}
 printf("B4 %s c1 %.1f store %s rb %.1f %s N %d: pull over the law's at 1 2 3 4 5:",st==0?"medium ":st==1?"wide   ":st==2?"compact":"cold   ",c1,loan?"free ":"empty",rb,ctl==2?"REPAIR":ctl?"CONTROL":"as told",N);for(int q=1;q<6;q++){double r=rr[q],gb=Mb(r)/r/r,g=(av[q]/na+Mb(r))/r/r,gl=.5*(gb+sqrt(gb*gb+4*gb));printf(" %.2f",g/gl);}printf(" | most lent %.2f, left in store %.2f\n",-low,e);return 0;}
