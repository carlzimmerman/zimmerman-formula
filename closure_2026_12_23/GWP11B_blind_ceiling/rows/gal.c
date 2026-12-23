/* GWP11B: push with a ceiling, xsplit in xch.h; yf = ceiling over 1.5 s_c^2; sab = free charge still makes push. GWP9B: each cold shell carries its state f (xch.h); test=6 is a lone ball. From GWP4B: GWP3B's gal.c; if calm=1 the flux counts each cold charge times its F; T3 = instability test M. GWP3B: GWP2B's gal.c, switch speed falling as H0/H(z) if fall=1. GWP2B: GWP1B's gal.c with loss form l2=3 (rate F/tau, same smooth F as the push). GWP1B galaxies: HEQ5B side F with rule B (push times 1/(1+(s/sc)^8)) and loss form L2. HEQ5B side F, blind second program: crossing shells with a slow loss toward the common motion.
   Built on HEQ4B's kind M. Units kpc, Gyr, Msun. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "xch.h"
#define NM 40001
#define NR 11
static const double G=4.49852e-6, FC=5.41, HUB=0.674, OB=0.0224;
static double H0,OM,OL,A0,Y0=0.08,SL=0.003,EPS=0.1,MB=1e10,AH,RAT=20,AA=.5,TG=1.5,TAU=.3,J=.35,TL=1e30,WIN=.01;
static int LIM=2,N=4000,VM=1,LT=1,NMIN=16,L2=3,SMIN=4,SLINE=0;static double SC=250,SWIN=.05,GR=1.5,EX=8,RH=0;static int TR=0,FALL=0,BAL=0;static XC X={.free=1,.wid=1.1,.tx=1,.g=88172645463325252ULL};
typedef struct{double r,v,m,L,a,f;int id;char st,th;}S; static S s[NM]; /* st 0: spreading, 1: turned, 2: passed the centre */
static double Mc[NM],V[NM],pl[NM],P0[NM],P1[NM],P2[NM],Q0[NM],Q1[NM];
static double tt[NM],tar[NM];
static double sc(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}
static double tofa(double a){return asinh(sqrt(OL/OM)*pow(a,1.5))/(1.5*sqrt(OL)*H0);}
static double Hof(double a){return H0*sqrt(OM/(a*a*a)+OL);}
static double scz(double a){return FALL?SC*H0/Hof(a):SC;}
static double lim(double a){double D=Y0/(1+Y0); return LIM==0?D:LIM==1?D*pow(a,-.8):LIM==2?D*Hof(a)/H0:1e30;}
static double Eof(double D,double D0){ if(D<=D0)return 0; double E=(D-D0)/SL;
  if(D0<1&&E>D0/(1-D0)){double b=1+SL-D,q=sqrt(b*b+4*SL*D);E=b>0?2*D/(b+q):(q-b)/(2*SL);} return E;}
static double w(double t){double x=(t-TG)/TAU+.5; if(x<=0)return 0; if(x>=1)return 1; return x*x*(3-2*x);}
static double hern(double x){double u=x/(x+AH);return MB*u*u;}
static double ordm(double R,double M,double wt,double mean){return wt*(G*hern(R)+OM/(1+FC)*mean)+(1-wt)*G*M/FC;}
static void force(double R,double M,double a,double wt,double D0,double*pull,double*push){
  double R2=R*R+EPS*EPS,mean=.5*H0*H0/(a*a*a)*R*R*R,oc=OM*FC/(1+FC);
  *pull=(G*M+ordm(R,M,wt,mean))/R2; *push=A0*Eof((G*M-oc*mean)/(A0*R2),D0);}
static double tturn(double d,double ti,double ai,double tmax){
  double k=.5*H0*H0*OM*(1+d)/(ai*ai*ai),x=1,u=Hof(ai),t=ti,L=OL*H0*H0;
#define F(x) (-k/((x)*(x))+L*(x))
  while(t<tmax){double h=.002*t; if(u/x*h>.02)h=.02*x/u; double a1=F(x),x2=x+.5*h*u,u2=u+.5*h*a1,a2=F(x2),x3=x+.5*h*u2,u3=u+.5*h*a2,a3=F(x3),x4=x+h*u3,u4=u+h*a3,a4=F(x4);
    double un=u+h*(a1+2*a2+2*a3+a4)/6; if(un<0) return t+h*u/(u-un); x+=h*(u+2*u2+2*u3+u4)/6;u=un;t+=h;} return tmax;}
static double dfor(double tt,double ti,double ai){double lo=1e-3,hi=30;for(int k=0;k<45;k++){double c=sqrt(lo*hi);if(tturn(c,ti,ai,60)>tt)lo=c;else hi=c;}return sqrt(lo*hi);}
static double lawy(double y){return .5*(y+sqrt(y*y+4*y));}
static double YF=1,RFS=0;static int SAB=0;static double ss[NM],ee[NM],C0[NM],yy[NM];
/* random speed in one direction at each shell; SLINE 1: radial part about a line fit */
static void rnd(void){double a0=0,a1=0,a2=0,b0=0,b1=0,c0=0;for(int i=0;i<N;i++){double m=s[i].m,r=s[i].r,v=s[i].v,u2=s[i].L*s[i].L/(r*r+EPS*EPS);P0[i]=a0;P1[i]=a1;P2[i]=a2;Q0[i]=b0;Q1[i]=b1;C0[i]=c0;a0+=m;a1+=m*r;a2+=m*r*r;b0+=m*v;b1+=m*v*r;c0+=m*(v*v+u2);}
  P0[N]=a0;P1[N]=a1;P2[N]=a2;Q0[N]=b0;Q1[N]=b1;C0[N]=c0;int lo=0,hi=0;
  for(int i=0;i<N;i++){double r=s[i].r;while(s[lo].r<r*(1-SWIN))lo++;while(hi<N&&s[hi].r<=r*(1+SWIN))hi++;
    int l=lo,h=hi;if(l>i-SMIN)l=i-SMIN;if(h<i+SMIN+1)h=i+SMIN+1;if(l<0)l=0;if(h>N)h=N;
    double M=P0[h]-P0[l],vm=(Q0[h]-Q0[l])/M,y=(C0[h]-C0[l])/M-vm*vm;
    if(SLINE){double x=(P1[h]-P1[l])/M,xx=(P2[h]-P2[l])/M-x*x,xv=(Q1[h]-Q1[l])/M-x*vm;if(xx>1e-9*x*x)y-=xv*xv/xx;}
    ss[i]=y>0?sqrt(y/3):0;}}
static int idx(double x){int lo=0,hi=N-1;while(hi-lo>1){int c=(lo+hi)/2;if(s[c].r<=x)lo=c;else hi=c;}return lo;}
static double itp(double x){int lo=0,hi=N-1;if(x<=s[0].r)return Mc[0];if(x>=s[N-1].r)return Mc[N-1];while(hi-lo>1){int c=(lo+hi)/2;if(s[c].r<=x)lo=c;else hi=c;}
  return Mc[lo]+(x-s[lo].r)/(s[hi].r-s[lo].r+1e-30)*(Mc[hi]-Mc[lo]);}
static void sortit(void){for(int i=1;i<N;i++){if(s[i-1].r<=s[i].r)continue;S x=s[i];int j=i-1;while(j>=0&&s[j].r>x.r){s[j+1]=s[j];j--;}s[j+1]=x;}}
/* common motion at each shell: VM 1 line fit, 0 plain mean; window WIN in radius, at least NMIN each side */
static void common(void){double a0=0,a1=0,a2=0,b0=0,b1=0;for(int i=0;i<N;i++){double m=s[i].m,r=s[i].r,v=s[i].v;P0[i]=a0;P1[i]=a1;P2[i]=a2;Q0[i]=b0;Q1[i]=b1;a0+=m;a1+=m*r;a2+=m*r*r;b0+=m*v;b1+=m*v*r;}
  P0[N]=a0;P1[N]=a1;P2[N]=a2;Q0[N]=b0;Q1[N]=b1;int lo=0,hi=0;
  for(int i=0;i<N;i++){double r=s[i].r;while(s[lo].r<r*(1-WIN))lo++;while(hi<N&&s[hi].r<=r*(1+WIN))hi++;
    int l=lo,h=hi;if(l>i-NMIN)l=i-NMIN;if(h<i+NMIN+1)h=i+NMIN+1;if(l<0)l=0;if(h>N)h=N;
    double M=P0[h]-P0[l],x=(P1[h]-P1[l])/M,vm=(Q0[h]-Q0[l])/M;
    if(VM){double xx=(P2[h]-P2[l])/M-x*x,xv=(Q1[h]-Q1[l])/M-x*vm;if(xx>1e-9*x*x)vm+=xv/xx*(r-x);} V[i]=vm;}}
static double ar[NM],av_[NM],aL[NM],am[NM],af[NM],aC[NM],aw[NM];static int ab[NM];static char as[NM],at[NM];
static void setx(double an,double Dn,double SCT){X.G=G;X.a0=A0;X.e2=EPS*EPS;X.bg=BAL?0:OM*FC/(1+FC)*.5*H0*H0/(an*an*an);X.D0=Dn;X.sl=SL;X.sct=SCT;X.exn=EX;X.tau=TL<1e20?TL:0;X.yc=YF*1.5*SCT*SCT;}
/* forces with the states as they are */
static void accel(double an,double wn,double Dn){double z=0,zf=0,L=BAL?0:OL*H0*H0;for(int i=0;i<N;i++){ar[i]=s[i].r;am[i]=s[i].m;}xsplit(&X,N,ar,am,af,aC);for(int i=0;i<N;i++){S*q=s+i;q->f=af[i];Mc[i]=z+.5*q->m;z+=q->m;double r2=q->r*q->r+EPS*EPS,mean=BAL?0:.5*H0*H0/(an*an*an)*q->r*q->r*q->r;
    pl[i]=(G*Mc[i]+(BAL?0:ordm(q->r,Mc[i],wn,mean)))/r2;ee[i]=A0*(SAB?xEr(&X,z-.5*q->m,q->r)*q->f:xpush(&X,zf,zf+q->m*q->f,q->m,q->r));zf+=q->m*q->f;q->a=-pl[i]+ee[i]+L*q->r+q->L*q->L*q->r/(r2*r2);}}
static void xout(void){for(int i=0;i<N;i++){S*q=s+i;ar[i]=q->r;av_[i]=q->v;aL[i]=q->L;am[i]=q->m;af[i]=q->f;as[i]=q->st;at[i]=q->th;}}
static void common(void);
static void exchange(double dt){xout();common();xdepth(&X,N,ar,am,af,aC,yy);xstep(&X,N,ar,av_,aL,am,af,ss,yy,V,as,at,dt,aw,ab);
  for(int i=0;i<N;i++){S*q=s+i;q->v=av_[i];q->L=aL[i];q->f=af[i];q->st=as[i];q->th=at[i];}}
static void energy(double*o){xout();xdepth(&X,N,ar,am,af,aC,yy);double k=0,g=0,z=0;for(int i=0;i<N;i++){double r=ar[i];k+=.5*am[i]*(av_[i]*av_[i]+aL[i]*aL[i]/(r*r+EPS*EPS));g-=G*am[i]*(z+.5*am[i])*(M_PI/2-atan(r/EPS))/EPS;z+=am[i];}o[0]=k;o[1]=g;o[2]=xfield(&X,N,ar,aC);o[5]=0;for(int i=0;i<N;i++)o[5]+=X.yc*am[i]*(1-af[i]);o[3]=xsum(&X);o[4]=xhand(&X);}
int main(int c,char**av){double seed=1,RB=200,cm=0;double cap=4e-4;int test=0;char*prof=0;A0=9.3603e-11;double tend=0;
  for(int i=1;i<c;i++){char*k=av[i],*e=strchr(k,'=');double z=e?atof(e+1):0;
#define P(n,var) if(!strncmp(k,n "=",sizeof(n)))var=z;
   P("lim",LIM)P("n",N)P("mb",MB)P("rat",RAT)P("aa",AA)P("tg",TG)P("tau",TAU)P("a0",A0)P("y0",Y0)P("sl",SL)P("eps",EPS)P("j",J)P("tl",TL)P("win",WIN)P("vm",VM)P("lt",LT)P("cap",cap)P("test",test)P("nmin",NMIN)P("tend",tend)P("sc",SC)P("l2",L2)P("smin",SMIN)P("sline",SLINE)P("swin",SWIN)P("gr",GR)P("ex",EX)P("tr",TR)P("rh",RH)P("fall",FALL)P("tx",X.tx)P("nopay",X.nopay)P("nothrow",X.nothrow)P("free",X.free)P("seed",seed)P("rb",RB)P("cm",cm)P("yf",YF)P("sab",SAB)P("thr",X.thr_)P("wid",X.wid)
   if(!strncmp(k,"prof=",5))prof=e+1;}
  A0*=3.15576e16*3.15576e16/3.08568e19;SC*=1.022712;H0=100*HUB*3.15576e16/3.08568e19;OM=OB*(1+FC)/HUB/HUB;OL=1-OM;
  X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int k=0;k<20;k++)xrnd(&X);for(int i=0;i<NM;i++)s[i].f=1;
  if(test==6){ /* lone ball at rest, no expansion */ BAL=1;LIM=0;FALL=0;LT=1;double rl=0;for(int i=0;i<N;i++){double u0=pow(i/(double)N,GR),u1=pow((i+1.)/N,GR),r=RB*pow(.5*(u0+u1),2./3);s[i].m=cm*(u1-u0);s[i].r=r;s[i].v=0;s[i].st=1;s[i].id=i;s[i].L=J*sqrt(G*cm*.5*(u0+u1)*r);}
    double t=0,o[6],E0=0,wm=0,dr=0,ek=0,hd=0;setx(1,lim(1),SC);rnd();accel(1,1,lim(1));energy(o);E0=o[0]+o[1]+o[2]+o[3]+o[5];wm=o[2];long k=0;double nx=0;
    while(t<tend){if(t>=nx){energy(o);double d=o[0]+o[1]+o[2]+o[3]+o[5]-E0,fs=0,ms=0,mt=0;for(int i=0;i<N;i++){fs+=s[i].m*s[i].f;ms+=s[i].m;mt+=s[i].m*s[i].th;}if(o[2]>wm)wm=o[2];if(fabs(d)>dr)dr=fabs(d);if(TR&&fmod(nx+1e-9,.5)<.02)printf("  t %.2f motion %.4e gravity %.4e field %.4e pools %.4e handed %.4e free cost %.4e stray %.4e calm share %.3f thrown %.3f\n",t,o[0],o[1],o[2],o[3],o[4],o[5],d,fs/ms,mt/ms);nx+=.02;}
      for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*cap*q->a;q->r+=cap*q->v;if(q->r<0){q->r=-q->r;q->v=-q->v;}}sortit();rnd();accel(1,1,lim(1));for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*cap*q->a;if(q->st==1&&q->v>0)q->st=2;}exchange(cap);t+=cap;k++;}
    energy(o);double led=(X.lost+X.freed-X.fromp-X.thr-o[3])/fmax(1,xhand(&X));printf("BALL stray %.5f of largest field energy %.4e plus handed over %.4e (motion lost %.3e, freed %.3e, paid by pools %.3e, by own motion %.3e; not paid %.3e; thrown %.3e in %ld throws; ledger gap %.1e)\n",dr/(wm+xhand(&X)),wm,xhand(&X),X.lost,X.freed,X.fromp,X.fromo,X.und,X.thr,X.nthr,led);return 0;}
  if(test==2){ /* two equal streams, no forces */ for(int i=0;i<N;i++){s[i].r=1e5+(i+.5)*2000./N;s[i].v=i%2?100:-60;s[i].m=1;}
    double dt=1e-3,T=TL,u0=160;for(double t=0;t<T-1e-12;t+=dt){common();double f=exp(-dt/TL);for(int i=0;i<N;i++){s[i].v=V[i]+(s[i].v-V[i])*f;s[i].r+=dt*s[i].v;}sortit();}
    double a=0,b=0,p=0;int na=0,nb=0;for(int i=N/4;i<3*N/4;i++){p+=s[i].v;if(s[i].v>20){a+=s[i].v;na++;}else{b+=s[i].v;nb++;}}
    double q=0;for(int i=0;i<N;i++)q+=s[i].v;printf("STREAMS tau=%g after one tau relative speed over exp(-1): %.5f, mean speed %.4f (20)\n",TL,(a/na-b/nb)/u0/exp(-1),q/N);return 0;}
  AH=(RH>0?RH:MB<3e9?2.:MB<3e10?4.:MB<2e11?8.:11.)/(1+sqrt(2.));double yR=Y0*Y0/(1+Y0),RL=1;for(int k=0;k<200;k++)RL=sqrt(G*hern(RL)/(A0*yR));
  double fc=FC/(1+FC),ai=1./41,M0=RAT*MB/fc,ti=tofa(ai),t=ti,rho=.5*H0*H0*OM/(ai*ai*ai)/G;
  if(test==5){for(int k=0;k<4;k++)printf("%.12g ",scz(1./(1+k))/1.022712);printf("\n");return 0;}int nt=300;static double ld[300];double d0=dfor(.5*tofa(1),ti,ai);for(int k=0;k<nt;k++)ld[k]=log(dfor(.5*tofa(1/(1+10.*k/(nt-1))),ti,ai));
  int Ni=.8*N;for(int i=0;i<N;i++){double f0,f1;if(i<Ni){f0=M0*pow(i/(double)Ni,GR);f1=M0*pow((i+1)/(double)Ni,GR);}else{double g=(i-Ni)/(double)(N-Ni),h=(i+1-Ni)/(double)(N-Ni),q=GR*(N-Ni)/(double)Ni;f0=M0*(1+q*g+(4-q)*g*g);f1=M0*(1+q*h+(4-q)*h*h);}
    double M=.5*(f0+f1),d;if(M>M0)d=d0*pow(M/M0,-.6);else{double z=log(M0/M)/AA;if(test==4)d=d0*pow(M/M0,-.03);else if(z>=10)d=exp(ld[nt-1]);else{double u=z/10*(nt-1);int k=u;d=exp(ld[k]+(u-k)*(ld[k+1]-ld[k]));}}
    s[i].m=(f1-f0)*fc;Mc[i]=M*fc;s[i].r=cbrt(M/(rho*(1+d)));s[i].v=Hof(ai)*s[i].r;s[i].id=i;if(test==3)tar[i]=tturn(d,ti,ai,60);}
  if(tend<=0)tend=tofa(1); if(test==4){TG=1e9;LIM=4;J=0;tend=8;}
  double rm[NR],sp[NR]={0},spk[NR]={0},su[NR]={0},lmin[NR],lmax[NR],offm=0,offt=0,lost=0,lostj=0;for(int k=0;k<NR-1;k++)rm[k]=2*pow(RL/4,k/(double)(NR-2));rm[NR-1]=RL;for(int k=0;k<NR;k++){lmin[k]=99;lmax[k]=-99;}
  int ns=0;double calmR=0,Y3=0;static char bs[4000];int bl=0;double next=tend-1;long st=0;
  while(t<tend){double dt=fmin(.001*t,cap);if(t+dt>tend)dt=tend-t+1e-9;
    for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*dt*q->a;q->r+=dt*q->v;if(q->r<0){q->r=-q->r;q->v=-q->v;}}
    sortit();rnd();double an=sc(t+dt),Dn=lim(an),wn=w(t+dt),SCT=scz(an);
    setx(an,Dn,SCT);accel(an,wn,Dn);
    for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*dt*q->a;
      if(q->st==0&&q->v<0){q->st=1;tt[q->id]=t+dt;double mean=.5*H0*H0/(an*an*an)*q->r*q->r*q->r;q->L=J*sqrt((G*Mc[i]+ordm(q->r,Mc[i],wn,mean))*q->r);}
      else if(q->st==1&&q->v>0)q->st=2;}
    exchange(dt);if(!X.free)accel(an,wn,Dn);
    t+=dt;st++;{static double nb=1;if(t>=nb&&nb<14){double fs=0,ms=0,mt=0,ym=0;for(int i=0;i<N&&s[i].r<RL;i++){fs+=s[i].m*s[i].f;ms+=s[i].m;mt+=s[i].m*s[i].th;if(yy[i]>ym)ym=yy[i];}bl+=snprintf(bs+bl,sizeof(bs)-bl,"%s%.0f:%.3f:%.2f:%.3f",bl?",":"",nb,ms>0?fs/ms:1,ym/(SCT*SCT),ms>0?mt/ms:0);nb+=1;}}
    if(TR){static double nt=0;if(t>=nt){nt=t+.5;double RV=0,mm=0,rm=0,off=0,al=0,wo=0,ro=1e9,rx=0;for(int i=0;i<N;i++)if(s[i].st==2&&s[i].r>RV)RV=s[i].r;
      for(int i=0;i<N&&s[i].r<=RV;i++){al+=s[i].m;if(ss[i]>mm){mm=ss[i];rm=s[i].r;}if(ss[i]>.7*SCT)wo+=s[i].m;if(ss[i]>SCT){off+=s[i].m;if(s[i].r<ro)ro=s[i].r;if(s[i].r>rx)rx=s[i].r;}}
      printf("t %.2f Gyr, halo out to %.0f kpc: largest s %.0f km/s at %.1f kpc; share of its cold matter with push off %.3f (from %.0f to %.0f kpc), with push cut by 5 per cent or more %.3f\n",t,RV,mm/1.022712,rm,al>0?off/al:0,off>0?ro:0,rx,al>0?wo/al:0);}}
    if(t>=next){next+=.01;ns++;double am=0,at=0;for(int i=0;i<N&&s[i].r<RL;i++){at+=s[i].m;if(ss[i]>SCT)am+=s[i].m;}offm+=am;offt+=at;{double fs=0,ms=0;for(int i=0;i<N&&s[i].r<RL;i++){fs+=s[i].m*s[i].f;ms+=s[i].m;if(yy[i]/SCT/SCT>Y3)Y3=yy[i]/SCT/SCT;}calmR+=ms>0?fs/ms:1;RFS+=X.rf;}for(int k=0;k<NR;k++){int c=idx(rm[k]);spk[k]+=ee[c]/A0;su[k]+=ss[c]/1.022712;double p,u;force(rm[k],itp(rm[k]),an,wn,Dn,&p,&u);double y=lawy(G*hern(rm[k])/(A0*rm[k]*rm[k]))*A0,x=p/y,l=log10(x);sp[k]+=x;if(l<lmin[k])lmin[k]=l;if(l>lmax[k])lmax[k]=l;}}
  }
  if(prof){FILE*g=fopen(prof,"w");for(int i=0;i<N;i++)fprintf(g,"%g %g %g %g %d %g %g %g %g %g\n",s[i].r,s[i].v,Mc[i],s[i].L,s[i].st,pl[i],ss[i]/1.022712,ee[i]/A0,s[i].f,yy[i]);fclose(g);}
  if(test==4){printf("BALL tl=%g vm=%d turnaround times",TL,VM);for(int k=1;k<8;k++)printf(" %.4f",tt[k*Ni/8]);printf("\n");return 0;}
  if(test==3){printf("TURN tl=%g",TL);double fr[5]={.05,.3,.6,1,1.5};for(int k=0;k<5;k++){int i=0;while(i<N-1&&(i<Ni?M0*(i+.5)/Ni:1e30)<fr[k]*M0&&!(i>=Ni&&fr[k]>1))i++;if(fr[k]>1)i=Ni+(N-Ni)/10;printf(" %.5f(%.4f)",tt[i],tt[i]/tar[i]);}printf("\n");return 0;}
  double Min=itp(RL)-.5*H0*H0*OM*fc/G*RL*RL*RL,MR=Y0/(1+Y0)*A0*RL*RL/G,Mout=0,cold=0,Mi=0;
  for(int i=0;i<N;i++){double vc2=s[i].r*pl[i],v2=s[i].v*s[i].v+s[i].L*s[i].L/(s[i].r*s[i].r+EPS*EPS);if(s[i].st==2&&s[i].r>RL)Mout+=s[i].m;if(s[i].r<RL){Mi+=s[i].m;if(v2<.01*vc2)cold+=s[i].m;}}
  int ok=1,iw=0;double lm[NR],wr=0;for(int k=0;k<NR;k++){lm[k]=log10(sp[k]/ns);if(fabs(lm[k])>.1)ok=0;if(fabs(lm[k])>fabs(wr)){wr=lm[k];iw=k;}}
  double smax=0;for(int k=0;k<NR;k++)smax=fmax(smax,su[k]/ns);
  printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f A=%.3f out=%.2f off=%.4f smax=%.1f steps=%ld lm=",RL,ok,wr,rm[iw],Min/MR,Mout/MB,offm/fmax(offt,1),smax,st);
  for(int k=0;k<NR;k++)printf("%s%.3f",k?",":"",lm[k]);printf(" r=");for(int k=0;k<NR;k++)printf("%s%.1f",k?",":"",rm[k]);printf(" s=");for(int k=0;k<NR;k++)printf("%s%.0f",k?",":"",su[k]/ns);printf(" E=");for(int k=0;k<NR;k++)printf("%s%.2f",k?",":"",spk[k]/ns);double ma=0,mg=0,thr=0,thin=0,mt=0;for(int i=0;i<N;i++){thr+=s[i].m*s[i].th;if(s[i].r<RL){ma+=s[i].m;thin+=s[i].m*s[i].th;}else if(s[i].th)mg+=s[i].m;}
  printf(" rfree=%.1f calm=%.4f ymax=%.3f thrown=%.3e thrin=%.4f throut=%.4f lost=%.3e freed=%.3e frompool=%.3e fromown=%.3e unpaid=%.3e thrE=%.3e pools=%.3e nthr=%ld led=%.1e hist=%s\n",RFS/ns,calmR/ns,Y3,thr,thin/fmax(1,ma),mg/fmax(1,ma),X.lost,X.freed,X.fromp,X.fromo,X.und,X.thr,xsum(&X),X.nthr,(X.lost+X.freed-X.fromp-X.thr-xsum(&X))/fmax(1,xhand(&X)),bs);
}
