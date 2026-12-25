/* HOD1: a copy with one law added: two calm parts that meet slower than a floor pass without loss (FL: 0 off). Floor^2 = V^2 + lam y + (C y / wb)^2, y the push's depth, mean of the two. BN 1: below the floor they bounce, no loss, direction at random. YC: a depth given by hand, tests only. */
/* GWP14B galaxies: growing halo of crossing shells round a galaxy, everything calm at the start, meetings by meet.h. AD=0 gives GWP13B's fixed step. From GWP9B's gal.c (switch, loss, throws, pools taken out).
   test=6: lone ball. test=7: gas at rest. Units kpc, Gyr, Msun. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "meet.h"
#include "hod1_meet.h"
static double SHARE=0,TM=7,KICK=0,PART=.29;static int merged=0;
static double REST=1./6;
#define NM 60001
#define NR 11
static const double G=4.49852e-6, FC=5.41, HUB=0.674, OB=0.0224, CM=2.0891e-10, KMS=1.022712;
static double H0,OM,OL,A0,Y0=0.08,SL=0.003,EPS=0.1,MB=1e10,AH,RAT=20,AA=.5,TG=1.5,TAU=.3,J=.35,GR=1,FI=.85,RH=0;
static double TF=1e-3;static int N=4000,TR=0,BAL=0;static XC X={.g=88172645463325252ULL,.wid=.05,.r0=.3,.wb=1e30,.law=2,.q=.15};
typedef struct{double r,v,m,L,a,f,k,u;int id;char st,got;}S; static S s[NM]; /* st 0: spreading, 1: turned, 2: passed the centre or changed by a meeting */
static double Mc[NM],pl[NM],ee[NM],yy[NM],yo[NM];static int wi[NM];static BR wB[NM];static int FREE=0;static double LOOSE=.5,BP=1.2;static HP HX={.purse=3,.strict=1};static double ak[NM],au[NM],aw[NM];
static double sc(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}
static double tofa(double a){return asinh(sqrt(OL/OM)*pow(a,1.5))/(1.5*sqrt(OL)*H0);}
static double Hof(double a){return H0*sqrt(OM/(a*a*a)+OL);}
static double lim(double a){double D=Y0/(1+Y0);return BAL?D:D*Hof(a)/H0;}
static double w(double t){double x=(t-TG)/TAU+.5; if(x<=0)return 0; if(x>=1)return 1; return x*x*(3-2*x);}
static double hern(double x){double u=x/(x+AH);return MB*u*u;}
static double ordm(double R,double M,double wt,double mean){return wt*(G*hern(R)+OM/(1+FC)*mean)+(1-wt)*G*M/FC;}
static double tturn(double d,double ti,double ai,double tmax){
  double k=.5*H0*H0*OM*(1+d)/(ai*ai*ai),x=1,u=Hof(ai),t=ti,L=OL*H0*H0;
#define F(x) (-k/((x)*(x))+L*(x))
  while(t<tmax){double h=.002*t; if(u/x*h>.02)h=.02*x/u; double a1=F(x),x2=x+.5*h*u,u2=u+.5*h*a1,a2=F(x2),x3=x+.5*h*u2,u3=u+.5*h*a2,a3=F(x3),x4=x+h*u3,u4=u+h*a3,a4=F(x4);
    double un=u+h*(a1+2*a2+2*a3+a4)/6; if(un<0) return t+h*u/(u-un); x+=h*(u+2*u2+2*u3+u4)/6;u=un;t+=h;} return tmax;}
static double dfor(double tt,double ti,double ai){double lo=1e-3,hi=30;for(int k=0;k<45;k++){double c=sqrt(lo*hi);if(tturn(c,ti,ai,60)>tt)lo=c;else hi=c;}return sqrt(lo*hi);}
static double lawy(double y){return .5*(y+sqrt(y*y+4*y));}
static double itp(double x){int lo=0,hi=N-1;if(x<=s[0].r)return Mc[0];if(x>=s[N-1].r)return Mc[N-1];while(hi-lo>1){int c=(lo+hi)/2;if(s[c].r<=x)lo=c;else hi=c;}
  return Mc[lo]+(x-s[lo].r)/(s[hi].r-s[lo].r+1e-30)*(Mc[hi]-Mc[lo]);}
static void sortit(void){for(int i=1;i<N;i++){if(s[i-1].r<=s[i].r)continue;S x=s[i];int j=i-1;while(j>=0&&s[j].r>x.r){s[j+1]=s[j];j--;}s[j+1]=x;}}
static double ar[NM],av_[NM],aL[NM],am[NM],af[NM],aC[NM];static char as[NM];
static void setx(double an,double Dn){X.G=G;X.a0=A0;X.e2=EPS*EPS;X.bg=BAL?0:OM*FC/(1+FC)*.5*H0*H0/(an*an*an);X.D0=Dn;X.sl=SL;}
static void accel(double an,double wn){double z=0,zk[NK]={0},L=BAL?0:OL*H0*H0;for(int i=0;i<N;i++){S*q=s+i;Mc[i]=z+.5*q->m;z+=q->m;double r2=q->r*q->r+EPS*EPS,mean=BAL?0:.5*H0*H0/(an*an*an)*q->r*q->r*q->r;
    pl[i]=(G*Mc[i]+(BAL?0:ordm(q->r,Mc[i],wn,mean)))/r2;int kq=q->k;double fk=q->f*(kq>0),e=A0*xEr(&X,zk[kq]+.5*q->m*fk,q->r);zk[kq]+=q->m*fk;ee[i]=e*fk;q->a=-pl[i]+ee[i]+L*q->r+q->L*q->L*q->r/(r2*r2);}}
static void xout(void){for(int i=0;i<N;i++){S*q=s+i;ar[i]=q->r;av_[i]=q->v;aL[i]=q->L;am[i]=q->m;af[i]=q->f;as[i]=q->st;ak[i]=q->k;au[i]=q->u;aw[i]=q->f*(q->k==1);}}
static long meetall(double dt){if(X.k<=0)return 0;xout();long c=X.law==2?xmeetH(&X,&HX,N,ar,av_,aL,am,af,ak,au,aw,as,dt,wi,aC,yy,yo):X.law?xmeet13(&X,N,ar,av_,aL,am,af,as,dt,wB,aC,yy,yo):xmeet(&X,N,ar,av_,aL,am,af,as,dt,wi,wB,aC,yy,yo);
  if(c)for(int i=0;i<N;i++){S*q=s+i;q->v=av_[i];q->L=aL[i];q->f=af[i];q->st=as[i];q->k=ak[i];q->u=au[i];}return c;}
static void energy(double*o){xout();xdepth(&X,N,ar,am,aw,aC,yy);double k=0,g=0,z=0,U2=0;if(NM_>1){static double y2[NM],C2[NM],w2[NM];for(int i=0;i<N;i++)w2[i]=af[i]*(ak[i]==2);xdepth(&X,N,ar,am,w2,C2,y2);U2=xfield(&X,N,ar,C2);}for(int i=0;i<N;i++){double r=ar[i];k+=.5*am[i]*(av_[i]*av_[i]+aL[i]*aL[i]/(r*r+EPS*EPS));g-=G*am[i]*(z+.5*am[i])*(M_PI/2-atan(r/EPS))/EPS;z+=am[i];}o[0]=k;o[1]=g;o[2]=xfield(&X,N,ar,aC)+U2;o[3]=X.warm+X.heat;}
static double AD=.05; /* step no longer than AD x the shortest time in which a shell crosses its own radius (softened) or turns */
static double stepof(double dt){if(AD<=0)return dt;double q=0;for(int i=0;i<N;i++){S*p=s+i;double r2=p->r*p->r+EPS*EPS,u=(p->v*p->v+p->L*p->L/r2)/r2,w=fabs(p->a)/sqrt(r2);if(u>q)q=u;if(w>q)q=w;}q=AD/sqrt(q+1e-30);return q<dt?q:dt;}
static double gau(void){return sqrt(-2*log(1-xrnd(&X)))*cos(2*M_PI*xrnd(&X));}
int main(int c,char**av){double seed=1,RB=200,cm=0,kcg=0,wbk=1e27,cap=4e-4,tend=0,sg=100;int test=0,trial=200;char*prof=0;A0=9.3603e-11;
  for(int i=1;i<c;i++){char*k=av[i],*e=strchr(k,'=');double z=e?atof(e+1):0;int hit=!strncmp(k,"prof=",5);
#define P(n,var) if(!strncmp(k,n "=",sizeof(n))){var=z;hit=1;}
   P("n",N)P("mb",MB)P("rat",RAT)P("aa",AA)P("tg",TG)P("tau",TAU)P("a0",A0)P("y0",Y0)P("sl",SL)P("eps",EPS)P("j",J)P("cap",cap)P("test",test)P("tend",tend)P("gr",GR)P("fi",FI)P("tr",TR)P("rh",RH)
   P("seed",seed)P("rb",RB)P("cm",cm)P("k",kcg)P("wb",wbk)P("wid",X.wid)P("r0",X.r0)P("nohand",X.nohand)P("law",X.law)P("q",X.q)P("ad",AD)P("cancel",X.cancel)P("rdir",X.rdir)P("both0",X.both0)P("free",FREE)P("tf",TF)P("loose",LOOSE)P("rest",REST)P("share",SHARE)P("tm",TM)P("help",HELP)P("kick",KICK)P("part",PART)P("own",OWN)P("nojoin",NOJOIN)P("bp",BP)P("purse",HX.purse)P("nopay",HX.nopay)P("strict",HX.strict)P("s",sg)P("trials",trial)P("fv",FLV)P("fy",FLY)P("fs",FLS)P("bn",BN)P("yc",YC)
   if(!hit){printf("unknown %s\n",k);return 3;} if(!strncmp(k,"prof=",5))prof=e+1;}
  A0*=3.15576e16*3.15576e16/3.08568e19;X.k=kcg*CM*(X.law?200*KMS:1);X.wb=wbk*KMS;FLV*=KMS;if(YC>0)YC*=KMS*KMS;FL=FLV>0||FLY>0||FLS>0;REST2=REST*REST*sqrt(G*MB*A0);H0=100*HUB*3.15576e16/3.08568e19;OM=OB*(1+FC)/HUB/HUB;OL=1-OM;
  X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int k=0;k<20;k++)xrnd(&X);for(int i=0;i<NM;i++){s[i].f=!FREE;s[i].k=xrnd(&X)>=LOOSE;s[i].u=0;}
  if(test==9){ /* HOD1: gas with one spread of speeds between 300 and 330.75 kpc, one short step at a time: warmth against the textbook */
    double S_=sg*KMS,B3=pow(330.75,3),V=4*M_PI/3*(B3-27e6),h=1e-3,cs;X.D0=2;X.a0=A0;X.G=G;X.sl=SL;X.r0=300;X.k=kcg*CM*200*KMS;OWN=2;static double kk[NM],uu[NM],ww[NM];
    for(int t=0;t<trial;t++){for(int i=0;i<N;i++){double u=(i+xrnd(&X))/N;ar[i]=cbrt(27e6+u*(B3-27e6));am[i]=cm/N;af[i]=1;kk[i]=1;uu[i]=0;as[i]=2;av_[i]=S_*gau();aL[i]=S_*sqrt(-2*log(1-xrnd(&X)))*ar[i];}xmeetH(&X,&HX,N,ar,av_,aL,am,af,kk,uu,ww,as,h,wi,aC,yy,yo);}
    cs=YC>0?FLS*YC/X.wb:0;double c2=FLV*FLV+(YC>0?FLY*YC:0)+cs*cs,x=c2/(2*S_*S_),q=sqrt(x/2),P5=erfc(q)+sqrt(2*x/M_PI)*exp(-x/2)*(1+x/3),all=.5*N*(N-1.)*X.k*cm/N*h/V*trial*.25*X.q*(2-X.q)*cm/N*6*S_*S_;
    printf("GAS9 floor %.1f km/s warmth %.6e textbook %.6e ratio %.4f touches %ld passed %ld\n",sqrt(c2)/KMS,X.warm,all*P5,X.warm/(all*P5),X.soft,nfl);return 0;}
  if(test==7){ /* gas at rest between 300 and 330.75 kpc, no forces: every trial a fresh gas and one short step. cm: its mass; half free with fi=.5 */
    double S_=sg*KMS,B3=pow(330.75,3),V=4*M_PI/3*(B3-27e6),h=1e-3,want=0;X.D0=X.law==2?.003:2;X.a0=A0;X.G=G;X.sl=SL;X.r0=300;long alt=0;int bad=0;double dU=0,dH=0,sN=0,fN=0,gN=0,wcc=0,wcf=0;
    for(int t=0;t<trial;t++){for(int i=0;i<N;i++){double u=(i+xrnd(&X))/N;ar[i]=cbrt(27e6+u*(B3-27e6));am[i]=cm/N;af[i]=xrnd(&X)<FI;as[i]=2;av_[i]=S_*gau();aL[i]=S_*sqrt(-2*log(1-xrnd(&X)))*ar[i];}
      double e0=0,e1=0;long a0=0,a1=0;for(int i=0;i<N;i++){e0+=.5*am[i]*(av_[i]*av_[i]+aL[i]*aL[i]/ar[i]/ar[i]);a0+=af[i]>0;}double wa=X.warm-X.freed;long s0=X.soft,b0=X.brk-X.bfree,c0=X.bfree;if(X.law==2){int fl=t<150;double U=0,b0=X.heat;if(fl){xdepth(&X,N,ar,am,af,aC,yy);U=xfield(&X,N,ar,aC);}xmeet14(&X,N,ar,av_,aL,am,af,as,h,wi,aC,yy,yo);if(fl){xdepth(&X,N,ar,am,af,aC,yy);dU+=U-xfield(&X,N,ar,aC);dH+=X.heat-b0;}}else if(X.law)xmeet13(&X,N,ar,av_,aL,am,af,as,h,wB,aC,yy,yo);else xmeet(&X,N,ar,av_,aL,am,af,as,h,wi,wB,aC,yy,yo);sN+=X.soft-s0;fN+=X.brk-X.bfree-b0;gN+=X.bfree-c0;{double u=X.k*cm/N/V*h;wcc+=.5*u*a0*(a0-1.);wcf+=u*a0*(N-a0);}
      for(int i=0;i<N;i++){e1+=.5*am[i]*(av_[i]*av_[i]+aL[i]*aL[i]/ar[i]/ar[i]);a1+=af[i]>0;}if(fabs(e0-e1-(X.warm-X.freed-wa))>1e-9*e0)bad++;want+=X.k*cm*a0/N/V*4*S_/sqrt(M_PI)*h*a0;alt+=a0-a1;}
    if(X.law==2)printf("GAS14 q %.3f field energy lost %.6e warmth of breakings %.6e ratio %.8f\n",X.q,dU,dH,dU?dH/dU:1);if(X.law){double q=X.wb/2/S_,F=erfc(q)+2*q*exp(-q*q)/sqrt(M_PI);printf("GAS13 soft %.0f fast calm-calm %.0f calm-free %.0f rate %.4f warmth %.4f share %.4f textbook %.4f softrate %.4f fastrate %.4f off %d\n",sN,fN,gN,(sN+fN)/wcc,X.soft?X.warm/X.soft/(1.5*S_*S_*cm/N*(X.law==2?X.q*(2-X.q):1)):0,fN/(sN+fN),F,sN/wcc/(1-F),F>0?(fN+gN)/(wcc+wcf)/F:1,bad);return 0;}
    double x=X.wb*X.wb/4/S_/S_;long al=X.soft+X.brk;printf("GAS meetings %ld: charges changed over textbook %.4f; warmth per soft meeting over 2 s^2 m %.4f; share breaking %.4f, textbook %.4f; lost calm %ld for %ld breakings; mean w^2 over 8 s^2 %.4f; steps whose books are off %d\n",al,2*al/want,X.soft?X.warm/X.soft/(2*S_*S_*cm/N):0,X.brk/(double)al,(1+x)*exp(-x),alt,X.brk,(X.wsoft+X.wbrk)/al/(8*S_*S_),bad);return 0;}
  if(test==8){ /* a cold stream through cold charge at rest, no forces: k rho 200 km/s t = 1 with k = q K; the charge is put back to rest every step */
    double B3=pow(330.75,3),V=4*M_PI/3*(B3-27e6),U=100*KMS,h=1/(X.q*X.k*cm/V)/400,a=0;int n=0;X.r0=300;X.D0=2;X.G=G;X.a0=A0;X.sl=SL;for(int i=0;i<N;i++){ar[i]=cbrt(27e6+(i+xrnd(&X))/N*(B3-27e6));am[i]=cm/N;af[i]=1;as[i]=2;av_[i]=i%200?0:U;aL[i]=0;}
    for(int g=0;g<trial;g++){for(int i=0;i<N;i++){av_[i]=i%200?0:U;aL[i]=0;}
    for(int t=0;t<400;t++){xmeet14(&X,N,ar,av_,aL,am,af,as,h,wi,aC,yy,yo);for(int i=0;i<N;i++)if(i%200){av_[i]=0;aL[i]=0;}}
    for(int i=0;i<N;i+=200){a+=av_[i];n++;}}printf("DRAG q %.3f speed kept %.5f over exp(-1/2) %.5f (%d stream shells)\n",X.q,a/n/U,a/n/U*exp(.5),n);return 0;}
  if(test==6){if(SHARE>0){NM_=2;for(int i=0;i<N;i++)if(s[i].k==1&&xrnd(&X)<SHARE)s[i].k=2;} /* lone ball at rest, no expansion */ BAL=1;for(int i=0;i<N;i++){double u0=pow(i/(double)N,GR),u1=pow((i+1.)/N,GR),r=RB*pow(.5*(u0+u1),2./3);s[i].m=cm*(u1-u0);s[i].r=r;s[i].v=0;s[i].st=1;s[i].id=i;s[i].L=J*sqrt(G*cm*.5*(u0+u1)*r);}
    double t=0,o[5],E0=0,wm=0,dr=0;setx(1,lim(1));accel(1,1);energy(o);for(int i=0;i<N;i++)if(s[i].k==0)s[i].u=BP*yy[i];E0=o[0]+o[1]+o[2]+o[3];wm=o[2];double nx=0;
    double cap0=cap;while(t<tend){cap=stepof(cap0);if(t>=nx){energy(o);double d=o[0]+o[1]+o[2]+o[3]-E0,fs=0,ms=0;for(int i=0;i<N;i++){fs+=s[i].m*s[i].f;ms+=s[i].m;}if(o[2]>wm)wm=o[2];if(fabs(d)>dr)dr=fabs(d);if(TR&&fmod(nx+1e-9,.5)<.02)printf("  t %.2f motion %.4e gravity %.4e field %.4e warmth %.4e freed %.4e stray %.4e calm share %.3f\n",t,o[0],o[1],o[2],o[3],X.freed,d,fs/ms);nx+=.02;}
      for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*cap*q->a;q->r+=cap*q->v;if(q->r<0){q->r=-q->r;q->v=-q->v;}}sortit();accel(1,1);for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*cap*q->a;}if(meetall(cap))accel(1,1);t+=cap;}
    energy(o);double fs=0;for(int i=0;i<N;i++)fs+=s[i].f/N;printf("BALL joins %ld paid %.4e least purse over paid %.2e stray %.5f of largest field energy %.4e plus warmth %.4e plus freed %.4e; soft %ld breaking %ld; calm at the end %.3f\n",HX.joins,HX.paid,HX.least*s[0].m/(HX.paid+1e-30),dr/(wm+X.warm+X.freed+(X.nohand?0:X.heat)),wm,X.warm,X.freed+X.heat,X.soft,X.brk,fs);return 0;}
  AH=(RH>0?RH:MB<3e9?2.:MB<3e10?4.:MB<2e11?8.:11.)/(1+sqrt(2.));double yR=Y0*Y0/(1+Y0),RL=1;for(int k=0;k<200;k++)RL=sqrt(G*hern(RL)/(A0*yR));
  double fc=FC/(1+FC),ai=1./41,M0=RAT*MB/fc,ti=tofa(ai),t=ti,rho=.5*H0*H0*OM/(ai*ai*ai)/G;
  int nt=300;static double ld[300];double d0=dfor(.5*tofa(1),ti,ai);for(int k=0;k<nt;k++)ld[k]=log(dfor(.5*tofa(1/(1+10.*k/(nt-1))),ti,ai));
  int Ni=FI*N;for(int i=0;i<N;i++){double f0,f1;if(i<Ni){f0=M0*pow(i/(double)Ni,GR);f1=M0*pow((i+1)/(double)Ni,GR);}else{double g=(i-Ni)/(double)(N-Ni),h=(i+1-Ni)/(double)(N-Ni),q=GR*(N-Ni)/(double)Ni;f0=M0*(1+q*g+(4-q)*g*g);f1=M0*(1+q*h+(4-q)*h*h);}
    double M=.5*(f0+f1),d;if(M>M0)d=d0*pow(M/M0,-.6);else{double z=log(M0/M)/AA;if(z>=10)d=exp(ld[nt-1]);else{double u=z/10*(nt-1);int k=u;d=exp(ld[k]+(u-k)*(ld[k+1]-ld[k]));}}
    s[i].m=GR==1&&i<Ni&&X.k>0?M0/Ni*fc:(f1-f0)*fc;Mc[i]=M*fc;s[i].r=cbrt(M/(rho*(1+d)));s[i].v=Hof(ai)*s[i].r;s[i].id=i;}
  if(tend<=0)tend=tofa(1);
  double rm[NR],sp[NR]={0};for(int k=0;k<NR-1;k++)rm[k]=2*pow(RL/4,k/(double)(NR-2));rm[NR-1]=RL;
  double mnR=0,mnH=0,mnC=0;static char bm[4000];int bk=0;double lsR=0,lsH=0,lsC=0,c_=0,puR=0;int ns=0;double calmR=0,nb=1;static char bs[4000];int bl=0;double next=tend-1;long st=0;
  while(t<tend){double dt=stepof(fmin(TF*t,cap));if(t+dt>tend)dt=tend-t+1e-9;
    for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*dt*q->a;q->r+=dt*q->v;if(q->r<0){q->r=-q->r;q->v=-q->v;}}
    sortit();double an=sc(t+dt),Dn=lim(an),wn=w(t+dt);setx(an,Dn);accel(an,wn);
    for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*dt*q->a;
      if(q->st==0&&q->v<0){q->st=1;q->got=1;double mean=.5*H0*H0/(an*an*an)*q->r*q->r*q->r;q->L=J*sqrt((G*Mc[i]+ordm(q->r,Mc[i],wn,mean))*q->r);}
      else if(q->st==1&&q->v>0)q->st=2;}
    if((SHARE>0||KICK>0)&&!merged&&t+dt>=TM){merged=1;static double K0[NM],K1[NM],K2[NM];double e=0,z=0,M=0,U0=0,U1=0,lost=0,k0=0,k1=0;xout();
      if(KICK>0){for(int i=0;i<N;i++){double r=ar[i],q=am[i];if(r<RL&&af[i]>0){e+=.5*q*(av_[i]*av_[i]+aL[i]*aL[i]/(r*r+EPS*EPS))-G*q*(z+.5*q)*(M_PI/2-atan(r/EPS))/EPS-G*q*MB*wn/(r+AH);M+=q;}z+=q;K0[i]=af[i]*(ak[i]>0);}xdepth(&X,N,ar,am,K0,K1,K2);U0=xfield(&X,N,ar,K1);e+=U0;}
      if(SHARE>0){NM_=2;for(int i=0;i<N;i++)if(s[i].k==1&&xrnd(&X)<SHARE)s[i].k=2;}
      if(KICK>0){for(int g=1;g<=NM_;g++){for(int i=0;i<N;i++)K0[i]=s[i].f*(s[i].k==g);xdepth(&X,N,ar,am,K0,K1,K2);U1+=xfield(&X,N,ar,K1);}lost=U0-U1;double dE=KICK*(lost+PART*fabs(e)),sg=sqrt(2*dE/3/M);
        for(int i=0;i<N;i++){S*q=s+i;if(q->r>=RL||q->f<=0)continue;double R2=sqrt(q->r*q->r+EPS*EPS),u=q->L/R2,a=sg*gau(),b=sg*gau(),c=sg*gau();k0+=.5*q->m*(q->v*q->v+u*u);q->v+=a;u=sqrt((u+b)*(u+b)+c*c);q->L=u*R2;k1+=.5*q->m*(q->v*q->v+u*u);}
        if(TR)printf("KICK binding %.4e field %.4e lost %.4e asked %.4e given %.4e spread %.2f km/s\n",e,U0,lost,dE,k1-k0,sg/KMS);}
      accel(an,wn);}
    meetall(dt);accel(an,wn);t+=dt;st++;
    if(t>=nb&&nb<14){double fs=0,ms=0;for(int i=0;i<N&&s[i].r<RL;i++){fs+=s[i].m*s[i].f;ms+=s[i].m;}bl+=snprintf(bs+bl,sizeof(bs)-bl,"%s%.3f",bl?",":"",ms>0?fs/ms:1);{double a[3]={0,0,0};for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0)a[(int)s[i].k]+=s[i].m;bk+=snprintf(bm+bk,sizeof(bm)-bk,"%s%.3f",bk?",":"",fmin(a[1],a[2])/fmax(a[0]+a[1]+a[2],1e-9));}nb+=1;}
    if(t>=next){next+=.01;ns++;double fs=0,ms=0;for(int i=0;i<N&&s[i].r<RL;i++){fs+=s[i].m*s[i].f;ms+=s[i].m;}calmR+=ms>0?fs/ms:1;{double a=0,b=0,p=0,q_=0;c_=0;for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0){if(s[i].k==0){a+=s[i].m;if(s[i].r<RL/2)b+=s[i].m;if(s[i].r<RL/10)c_+=s[i].m;}else{p+=s[i].m*s[i].u;q_+=s[i].m;}}{double c[3][3]={{0}};for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0&&s[i].k>0){int k=s[i].k;c[0][k]+=s[i].m;if(s[i].r<RL/2)c[1][k]+=s[i].m;if(s[i].r<RL/10)c[2][k]+=s[i].m;}mnR+=fmin(c[0][1],c[0][2])/MB;mnH+=fmin(c[1][1],c[1][2])/MB;mnC+=fmin(c[2][1],c[2][2])/MB;}lsR+=a/MB;lsH+=b/MB;lsC+=c_/MB;puR+=q_>0?p/q_:0;}
      for(int k=0;k<NR;k++){double R=rm[k],R2=R*R+EPS*EPS,mean=.5*H0*H0/(an*an*an)*R*R*R,M=itp(R),y=lawy(G*hern(R)/(A0*R*R))*A0;sp[k]+=(G*M+ordm(R,M,wn,mean))/R2/y;}}
  }
  if(prof){FILE*g=fopen(prof,"w");for(int i=0;i<N;i++)fprintf(g,"%.9g %.9g %.9g %.9g %g %.9g %d\n",s[i].r,s[i].v,s[i].L,s[i].m,s[i].f,s[i].u,s[i].st);fclose(g);}
  double fh=0,mh=0,gt=0;for(int i=0;i<N;i++)if(s[i].st){mh+=s[i].m;gt+=s[i].got*s[i].m;fh+=s[i].m*(1-s[i].f);}
  int ok=1,iw=0;double lm[NR],wr=0;for(int k=0;k<NR;k++){lm[k]=log10(sp[k]/ns);if(!(fabs(lm[k])<=.1))ok=0;if(fabs(lm[k])>fabs(wr)){wr=lm[k];iw=k;}}
  printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f steps=%ld calm=%.4f freehalo=%.4f soft=%ld brk=%ld bfree=%ld half=%.4f edge=%.4f uneq=%.4f got=%.5f warm=%.3e heat=%.3e loose=%.4f looseh=%.4f loosec=%.4f purse=%.4e still=%ld joins=%ld minor=%.4f minorh=%.4f minorc=%.4f mhist=%s lm=",RL,ok,wr,rm[iw],st,calmR/ns,fh/mh,X.soft,X.brk,X.bfree,lm[NR-2],lm[NR-1],X.uneq/fmax(1,X.soft+X.brk),gt/mh,X.warm,X.heat+X.freed,lsR/ns,lsH/ns,lsC/ns,puR/ns/KMS/KMS,nrest,HX.joins,mnR/ns,mnH/ns,mnC/ns,bm);
  for(int k=0;k<NR;k++)printf("%s%.9g",k?",":"",lm[k]);printf(" r=");for(int k=0;k<NR;k++)printf("%s%.1f",k?",":"",rm[k]);printf(" hist=%s\n",bs);
}
