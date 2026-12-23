/* HEQ5B side F, blind second program: crossing shells with a slow loss toward the common motion.
   Built on HEQ4B's kind M. Units kpc, Gyr, Msun. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NM 40000
static const double G=4.49852e-6, FC=5.41, HUB=0.674, OB=0.0224;
static double H0,OM,OL,A0,Y0=0.13,SL=0.003,EPS=0.1,MB=1e10,AH,RAT=20,AA=.5,TG=1.5,TAU=.3,J=.35,TL=1e30,WIN=.01;
static int LIM=2,N=4000,VM=1,LT=1,NMIN=16;
typedef struct{double r,v,m,L,a;int id,st;}S; static S s[NM]; /* st 0: spreading, 1: turned, 2: passed the centre */
static double Mc[NM],V[NM],pl[NM],P0[NM],P1[NM],P2[NM],Q0[NM],Q1[NM];
static double tt[NM],tar[NM];
static double sc(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}
static double tofa(double a){return asinh(sqrt(OL/OM)*pow(a,1.5))/(1.5*sqrt(OL)*H0);}
static double Hof(double a){return H0*sqrt(OM/(a*a*a)+OL);}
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
int main(int c,char**av){double cap=4e-4;int test=0;char*prof=0;A0=9.3603e-11;double tend=0;
  for(int i=1;i<c;i++){char*k=av[i],*e=strchr(k,'=');double z=e?atof(e+1):0;
#define P(n,var) if(!strncmp(k,n "=",sizeof(n)))var=z;
   P("lim",LIM)P("n",N)P("mb",MB)P("rat",RAT)P("aa",AA)P("tg",TG)P("tau",TAU)P("a0",A0)P("y0",Y0)P("sl",SL)P("eps",EPS)P("j",J)P("tl",TL)P("win",WIN)P("vm",VM)P("lt",LT)P("cap",cap)P("test",test)P("nmin",NMIN)P("tend",tend)
   if(!strncmp(k,"prof=",5))prof=e+1;}
  A0*=3.15576e16*3.15576e16/3.08568e19;H0=100*HUB*3.15576e16/3.08568e19;OM=OB*(1+FC)/HUB/HUB;OL=1-OM;
  if(test==2){ /* two equal streams, no forces */ for(int i=0;i<N;i++){s[i].r=1e5+(i+.5)*2000./N;s[i].v=i%2?100:-60;s[i].m=1;}
    double dt=1e-3,T=TL,u0=160;for(double t=0;t<T-1e-12;t+=dt){common();double f=exp(-dt/TL);for(int i=0;i<N;i++){s[i].v=V[i]+(s[i].v-V[i])*f;s[i].r+=dt*s[i].v;}sortit();}
    double a=0,b=0,p=0;int na=0,nb=0;for(int i=N/4;i<3*N/4;i++){p+=s[i].v;if(s[i].v>20){a+=s[i].v;na++;}else{b+=s[i].v;nb++;}}
    double q=0;for(int i=0;i<N;i++)q+=s[i].v;printf("STREAMS tau=%g after one tau relative speed over exp(-1): %.5f, mean speed %.4f (20)\n",TL,(a/na-b/nb)/u0/exp(-1),q/N);return 0;}
  AH=(MB<3e9?2.:MB<3e10?4.:8.)/(1+sqrt(2.));double yR=Y0*Y0/(1+Y0),RL=1;for(int k=0;k<200;k++)RL=sqrt(G*hern(RL)/(A0*yR));
  double fc=FC/(1+FC),ai=1./41,M0=RAT*MB/fc,ti=tofa(ai),t=ti,rho=.5*H0*H0*OM/(ai*ai*ai)/G;
  int nt=300;static double ld[300];double d0=dfor(.5*tofa(1),ti,ai);for(int k=0;k<nt;k++)ld[k]=log(dfor(.5*tofa(1/(1+10.*k/(nt-1))),ti,ai));
  int Ni=.8*N;for(int i=0;i<N;i++){double f0,f1;if(i<Ni){f0=M0*i/Ni;f1=M0*(i+1)/Ni;}else{double g=(i-Ni)/(double)(N-Ni),h=(i+1-Ni)/(double)(N-Ni),q=(N-Ni)/(double)Ni;f0=M0*(1+q*g+(4-q)*g*g);f1=M0*(1+q*h+(4-q)*h*h);}
    double M=.5*(f0+f1),d;if(M>M0)d=d0*pow(M/M0,-.6);else{double z=log(M0/M)/AA;if(test==4)d=d0*pow(M/M0,-.03);else if(z>=10)d=exp(ld[nt-1]);else{double u=z/10*(nt-1);int k=u;d=exp(ld[k]+(u-k)*(ld[k+1]-ld[k]));}}
    s[i].m=(f1-f0)*fc;Mc[i]=M*fc;s[i].r=cbrt(M/(rho*(1+d)));s[i].v=Hof(ai)*s[i].r;s[i].id=i;if(test==3)tar[i]=tturn(d,ti,ai,60);}
  if(tend<=0)tend=tofa(1); if(test==4){TG=1e9;LIM=4;J=0;tend=8;}
  double rm[4]={RL/8,RL/4,RL/2,RL},sp[4]={0},lmin[4],lmax[4],lost=0,lostj=0;for(int k=0;k<4;k++){lmin[k]=99;lmax[k]=-99;}
  int ns=0;double next=tend-1;long st=0;
  while(t<tend){double dt=fmin(.001*t,cap),f=exp(-dt/TL);if(t+dt>tend)dt=tend-t+1e-9;
    for(int i=0;i<N;i++){S*q=s+i;q->v+=.5*dt*q->a;q->r+=dt*q->v;if(q->r<0){q->r=-q->r;q->v=-q->v;}}
    sortit();double an=sc(t+dt),Dn=lim(an),wn=w(t+dt),L=OL*H0*H0,z=0;
    for(int i=0;i<N;i++){S*q=s+i;Mc[i]=z+.5*q->m;z+=q->m;double p,u;force(q->r,Mc[i],an,wn,Dn,&p,&u);pl[i]=p;double r2=q->r*q->r+EPS*EPS;
      q->a=-p+u+L*q->r+q->L*q->L/(r2*sqrt(r2));q->v+=.5*dt*q->a;
      if(q->st==0&&q->v<0){q->st=1;tt[q->id]=t+dt;double mean=.5*H0*H0/(an*an*an)*q->r*q->r*q->r;q->L=J*sqrt((G*Mc[i]+ordm(q->r,Mc[i],wn,mean))*q->r);}
      else if(q->st==1&&q->v>0)q->st=2;}
    if(TL<1e20){common();for(int i=0;i<N;i++){S*q=s+i;double vo=q->v;q->v=V[i]+(vo-V[i])*f;lost+=.5*q->m*(vo*vo-q->v*q->v);
      if((LT==1&&q->st==2)||(LT==2&&q->st>=1)){double r2=q->r*q->r+EPS*EPS,l=q->L;q->L*=f;lostj+=.5*q->m*(l*l-q->L*q->L)/r2;}}}
    t+=dt;st++;
    if(t>=next){next+=.01;ns++;for(int k=0;k<4;k++){double p,u;force(rm[k],itp(rm[k]),an,wn,Dn,&p,&u);double y=lawy(G*hern(rm[k])/(A0*rm[k]*rm[k]))*A0,x=p/y,l=log10(x);sp[k]+=x;if(l<lmin[k])lmin[k]=l;if(l>lmax[k])lmax[k]=l;}}
  }
  if(prof){FILE*g=fopen(prof,"w");for(int i=0;i<N;i++)fprintf(g,"%g %g %g %g %d %g\n",s[i].r,s[i].v,Mc[i],s[i].L,s[i].st,pl[i]);fclose(g);}
  if(test==4){printf("BALL tl=%g vm=%d turnaround times",TL,VM);for(int k=1;k<8;k++)printf(" %.4f",tt[k*Ni/8]);printf("\n");return 0;}
  if(test==3){printf("TURN tl=%g",TL);double fr[5]={.05,.3,.6,1,1.5};for(int k=0;k<5;k++){int i=0;while(i<N-1&&(i<Ni?M0*(i+.5)/Ni:1e30)<fr[k]*M0&&!(i>=Ni&&fr[k]>1))i++;if(fr[k]>1)i=Ni+(N-Ni)/10;printf(" %.5f(%.4f)",tt[i],tt[i]/tar[i]);}printf("\n");return 0;}
  double Min=itp(RL)-.5*H0*H0*OM*fc/G*RL*RL*RL,MR=Y0/(1+Y0)*A0*RL*RL/G,Mout=0,cold=0,Mi=0;
  for(int i=0;i<N;i++){double vc2=s[i].r*pl[i],v2=s[i].v*s[i].v+s[i].L*s[i].L/(s[i].r*s[i].r+EPS*EPS);if(s[i].st==2&&s[i].r>RL)Mout+=s[i].m;if(s[i].r<RL){Mi+=s[i].m;if(v2<.01*vc2)cold+=s[i].m;}}
  int ok=1,ok2=1;double lm[4],sw=0;for(int k=0;k<4;k++){lm[k]=log10(sp[k]/ns);if(rm[k]>=2){if(fabs(lm[k])>.1)ok=0;if(fabs(sp[k]/ns-1)>.1)ok2=0;sw=fmax(sw,lmax[k]-lmin[k]);}}
  double k2=1/(1.022712*1.022712);
  printf("RUN R=%.1f OK=%d OK10=%d lm=%.4f,%.4f,%.4f,%.4f swing=%.3f A=%.3f out=%.2f cold=%.3f eSN=%.3f eSNside=%.3f steps=%ld\n",RL,ok,ok2,lm[0],lm[1],lm[2],lm[3],sw,Min/MR,Mout/MB,cold/fmax(Mi,1),(lost+lostj)*k2/(MB*5.0288e5),lostj*k2/(MB*5.0288e5),st);
}
