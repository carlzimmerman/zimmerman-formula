/* HEQ4B blind second program. S: pressureless Lagrangian gas with implicit von Neumann viscosity. M: crossing shells.
   Units kpc, Gyr, Msun. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NM 40000
static const double G=4.49852e-6, FC=5.41, HUB=0.674, OB=0.0224;
static double H0,OM,OL,A0,Y0=0.13,SL=0.003,PS=1,DTF=1,EPS=0.1;
static int KIND=0,LIM=1,IC=0,N=400,ORD=0,EXPAND=1; static double MB=1e10,AH,RAT=20,AA=.5,TG=1.5,TAU=.3,X=1; static int OD=1;
static double r[NM],v[NM],m[NM],Mc[NM],acc[NM],pu[NM],pl[NM],w2[NM];
static int DBG=0;static double Elost=0,KICK=0;
static double scale(double t){return EXPAND?pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3):1e30;}
static double tofa(double a){return asinh(sqrt(OL/OM)*pow(a,1.5))/(1.5*sqrt(OL)*H0);}
static double Hof(double a){return H0*sqrt(OM/(a*a*a)+OL);}
static double lim(double a){double D=Y0/(1+Y0); if(!EXPAND||LIM==0)return LIM==3?0:D; if(LIM==1)return D*pow(a,-.8); if(LIM==2)return D*Hof(a)/H0; if(LIM==4) return 1e30; return 0;}
/* push E(D), and slope */
static double Eof(double D,double D0,double*s){ if(D<=D0){*s=0;return 0;}
  double E=(D-D0)/SL; if(D0<1 && E>D0/(1-D0)){ /* E/(1+E)+SL E = D -> SL E^2+(1+SL-D)E-D=0 */
    double b=1+SL-D; double q=sqrt(b*b+4*SL*D); E= b>0? 2*D/(b+q):(q-b)/(2*SL); *s=1/(1/((1+E)*(1+E))+SL);} else *s=1/SL; return E;}
static double w(double t){double x=(t-TG)/TAU+.5; if(x<=0)return 0; if(x>=1)return 1; return x*x*(3-2*x);}
static double hern(double x){double u=x/(x+AH);return MB*u*u;}
/* acceleration without push (positive inward pull), and push */
static void force(double R,double M,double t,double a,double wt,double D0,double*pull,double*push,double*om2){
  double R2=R*R+(KIND?EPS*EPS:0), mean=EXPAND?.5*H0*H0/(a*a*a)*R*R*R:0; /* G*mass per Omega */
  double ob=OM/(1+FC), oc=OM*FC/(1+FC);
  double ordm = wt*(G*hern(R)+ob*mean)+(1-wt)*(ORD? ob*mean : G*M/FC);
  double gm=G*M+ordm, D=(G*M-oc*mean)/(A0*R2), s;
  *pull=gm/R2; *push=PS*A0*Eof(D,D0,&s); *om2=A0*s*2*fabs(D)/R+2*gm/(R2*R);
}
/* turnaround time of a shell of mean overdensity d at ai, Hubble flow */
static double tturn(double d,double ti,double ai,double tmax){
  double k=.5*H0*H0*OM*(1+d)/(ai*ai*ai),x=1,u=Hof(ai),t=ti,L=OL*H0*H0;
#define F(x) (-k/((x)*(x))+L*(x))
  while(t<tmax){double h=.002*t; if(u/x*h>.02)h=.02*x/u; double a1=F(x),x2=x+.5*h*u,u2=u+.5*h*a1,a2=F(x2),x3=x+.5*h*u2,u3=u+.5*h*a2,a3=F(x3),x4=x+h*u3,u4=u+h*a3,a4=F(x4);
    double un=u+h*(a1+2*a2+2*a3+a4)/6; if(un<0) return t+h*u/(u-un); x+=h*(u+2*u2+2*u3+u4)/6;u=un;t+=h;} return tmax;}
static double dfor(double tt,double ti,double ai){double lo=1e-3,hi=30;for(int k=0;k<45;k++){double c=sqrt(lo*hi);if(tturn(c,ti,ai,60)>tt)lo=c;else hi=c;}return sqrt(lo*hi);}
static double Pf(double D,double D0){ /* int_0^D E dD */ if(D<=D0)return 0; int n=200;double s=0,h=(D-D0)/n,q;for(int i=0;i<n;i++)s+=Eof(D0+(i+.5)*h,D0,&q);return s*h;}
static double energy(double D0){ /* box without expansion: kinetic+gravity+push field */
  double K=0,U=0; static int id[NM];
  for(int i=0;i<N;i++){K+=.5*m[i]*v[i]*v[i];U-=m[i]*G*Mc[i]/sqrt(r[i]*r[i]+(KIND?EPS*EPS:0)); 
    if(KIND){/* softened hernquist potential by quadrature */ double s=0,lx=log(r[i]+1e-9),h=(log(1e5)-lx)/400;for(int k=0;k<400;k++){double x=exp(lx+(k+.5)*h);s+=G*hern(x)/(x*x+EPS*EPS)*x*h;}U-=m[i]*s;} else U-=m[i]*G*MB/(r[i]+AH);}
  for(int i=0;i<N;i++){double r1=i+1<N?r[i+1]:3000,M=Mc[i]+.5*m[i];int n=i+1<N?1:3000;double la=log(r[i]+1e-9),h=(log(r1)-la)/n;
    for(int k=0;k<n;k++){double x=exp(la+(k+.5)*h),x2=x*x+(KIND?EPS*EPS:0);U+=PS*A0*A0*x2/G*Pf(G*M/(A0*x2),D0)*x*h;}}
  return K+U;}
static double lawy(double yb){return .5*(yb+sqrt(yb*yb+4*yb));}
static double itp(double x,double*y){int lo=0,hi=N-1;if(x<=r[0])return y[0];if(x>=r[N-1])return y[N-1];while(hi-lo>1){int c=(lo+hi)/2;if(r[c]<=x)lo=c;else hi=c;}double f=(r[hi]>r[lo])?log(x/r[lo])/log(r[hi]/r[lo]):0;return y[lo]+f*(y[hi]-y[lo]);}
int main(int c,char**av){
  double ZE=0,tend=0,T0=0,qrest=1,cap=4e-4; int test=0; char*prof=0;
  A0=9.3603e-11;
  for(int i=1;i<c;i++){char*k=av[i],*e=strchr(k,'=');double z=e?atof(e+1):0;
#define P(n,var) if(!strncmp(k,n "=",sizeof(n)))var=z;
   P("kind",KIND)P("lim",LIM)P("ic",IC)P("n",N)P("ord",ORD)P("mb",MB)P("rat",RAT)P("aa",AA)P("tg",TG)P("tau",TAU)P("x",X)P("od",OD)P("a0",A0)P("y0",Y0)P("sl",SL)P("ps",PS)P("dtf",DTF)P("eps",EPS)P("test",test)P("q",qrest)P("cap",cap)P("zend",ZE)P("dbg",DBG)P("kick",KICK)
   if(!strncmp(k,"prof=",5))prof=e+1;}
  A0*=3.15576e16*3.15576e16/3.08568e19;
  H0=100*HUB*3.15576e16/3.08568e19; OM=OB*(1+FC)/HUB/HUB; OL=1-OM;
  AH=(MB<3e9?2.:MB<3e10?4.:8.)/(1+sqrt(2.));
  double yR=Y0*Y0/(1+Y0),RL=1; for(int k=0;k<200;k++)RL=sqrt(G*hern(RL)/(A0*yR)); 
  double t,a,fc=FC/(1+FC),tar[3]={0};int is[3]={0};
  if(test==1||test==3){ /* halo at rest / energy box */ EXPAND=0;TG=-10;TAU=.1;LIM=LIM==3?3:0;t=0;tend=test==1?5:3; 
    double D0=lim(1),MR=D0*A0*RL*RL/G,Mt=qrest*MR;
    for(int i=0;i<N;i++){double f0,f1; if(KIND){f0=Mt*i/N;f1=Mt*(i+1)/N;}else{double l0=log(1e-3*MB),l1=log(Mt);f0=i?exp(l0+(l1-l0)*i/N):0;f1=exp(l0+(l1-l0)*(i+1)/N);} m[i]=f1-f0;Mc[i]=.5*(f0+f1);
      double lo=1e-3,hi=1e5;for(int k=0;k<100;k++){double x=sqrt(lo*hi),p,q,o;force(x,Mc[i],0,1,1,D0,&p,&q,&o); if(p>q)hi=x;else lo=x;} r[i]=sqrt(lo*hi);v[i]=0; if(test==1&&KICK){r[i]*=1+KICK;} if(test==3){r[i]*=2;v[i]=0;}}
    if(PS<1&&test==1){double ps=PS;PS=1;for(int i=0;i<N;i++){double lo=1e-3,hi=1e5;for(int k=0;k<100;k++){double x=sqrt(lo*hi),p,q,o;force(x,Mc[i],0,1,1,D0,&p,&q,&o); if(p>q)hi=x;else lo=x;} r[i]=sqrt(lo*hi);}PS=ps;}
  } else if(IC==0){ double ai=1./41,M0=RAT*MB/fc,ti=tofa(ai);t=ti;double rho=.5*H0*H0*OM/(ai*ai*ai)/G; 
    int nt=300;static double lx[300],ld[300];double zc,d0=dfor(.5*tofa(1),ti,ai);
    for(int k=0;k<nt;k++){lx[k]=10.*k/(nt-1);ld[k]=log(dfor(.5*tofa(1/(1+lx[k])),ti,ai));}
    double cin=KIND?0:log(2e-3*MB/fc),Min=M0; int Ni=KIND?(int)(.8*N):N;
    for(int i=0;i<N;i++){double f0,f1; if(!KIND){double l1=log(5*M0);f0=i?exp(cin+(l1-cin)*i/N):0;f1=exp(cin+(l1-cin)*(i+1)/N);}
      else if(i<Ni){f0=Min*i/Ni;f1=Min*(i+1)/Ni;} else {double g=(i-Ni)/(double)(N-Ni),h=(i+1-Ni)/(double)(N-Ni),q=(N-Ni)/(double)Ni;f0=Min*(1+q*g+(4-q)*g*g);f1=Min*(1+q*h+(4-q)*h*h);}
      double M=.5*(f0+f1),d; m[i]=(f1-f0)*fc;Mc[i]=M*fc;
      if(M>M0)d=d0*pow(M/M0,-.6);else{zc=log(M0/M)/AA;if(zc>=10)d=exp(ld[nt-1]);else{double u=zc/10*(nt-1);int k=u;d=exp(ld[k]+(u-k)*(ld[k+1]-ld[k]));}}
      r[i]=cbrt(M/(rho*(1+d)));v[i]=Hof(ai)*r[i];}
    double fr[3]={.05,.3,1};for(int k=0;k<3;k++){int i=0;while(i<N-1&&Mc[i]<fr[k]*M0*fc)i++;is[k]=i;double d=k<2||Mc[i]/fc<=M0?dfor(.5*tofa(1/(1+fmin(10,log(M0*fc/Mc[i])/AA))),ti,ai):d0*pow(Mc[i]/fc/M0,-.6);tar[k]=tturn(d,ti,ai,60);}
    tend=tofa(1);
  } else if(IC==1){ double ai=1./21,ti=tofa(ai);t=ti;tend=tofa(1);double rho=.5*H0*H0*OM/(ai*ai*ai)/G,M0=X*MB/(1-fc),d=OD?dfor(TG,ti,ai):0,dM=M0*d/(1+d);
    double l0=log(2e-3*MB/fc),l1=log(12*M0);for(int i=0;i<N;i++){double f0,f1;if(KIND){f0=12*M0*i/N;f1=12*M0*(i+1)/N;}else{f0=i?exp(l0+(l1-l0)*i/N):0;f1=exp(l0+(l1-l0)*(i+1)/N);}double M=.5*(f0+f1);m[i]=(f1-f0)*fc;Mc[i]=M*fc;
      r[i]=cbrt((M<M0?M/(1+d):M-dM)/rho);v[i]=Hof(ai)*r[i];}
  } else { /* seed growth, EdS */ OM=1;OL=1e-9;LIM=4;TG=1e9;double ai=1e-3,ti=tofa(ai);t=ti;tend=tofa(1);double rho=.5*H0*H0*OM/(ai*ai*ai)/G; ORD=0;
    double l0=log(MB*1.),l1=log(570.*MB);for(int i=0;i<N;i++){double f1=exp(l0+(l1-l0)*(i+.5)/N);Mc[i]=(f1+MB)*fc;m[i]=0;m[i]=f1*(l1-l0)/N*fc;r[i]=cbrt(f1/rho);v[i]=Hof(ai)*r[i];}
    OL=1e-9; }
  /* output accumulators */
  int NG=24;double rg[24],spull[24]={0},spush[24]={0},sv[24]={0},sm[24]={0};int ns=0;for(int k=0;k<NG;k++)rg[k]=2*pow(RL/2/2,k/(NG-1.));
  double rm[4]={RL/8,RL/4,RL/2,RL},lm[4]={0},l2[4]={0},lmin[4],lmax[4];int nm=0;for(int k=0;k<4;k++){lmin[k]=99;lmax[k]=-99;}
  if(ZE>0)tend=tofa(1/(1+ZE));
  double ek0=0,tt[3]={0},maxv=0;long st=0;double nextS=tend-.5,nextM=tend-1,nextT=0;
  double r0[4];double E0=test==3?energy(lim(1)):0,Kmax=0; double D0,wt;
  static double A[NM],B[NM],C[NM],Dd[NM];
  static double seedt[100000],seedr[100000];int nse=0;
  double pull0[24];if(test==1){for(int k=0;k<NG;k++){double M=itp(rg[k],Mc),p,q,o;force(rg[k],M,0,1,1,lim(1),&p,&q,&o);pull0[k]=p;}}
  while(t<tend){
    a=scale(t);D0=lim(a);wt=w(t);double om=0;double L=EXPAND?OL*H0*H0:0,dt=EXPAND?.001*t:.01;
    if(!KIND){
      for(int i=0;i<N;i++){double o;force(r[i],Mc[i],t,a,wt,D0,&pl[i],&pu[i],&o);{if(!(LIM==4&&v[i]<=0&&acc[i]==0))acc[i]=-pl[i]+pu[i]+L*r[i];}w2[i]=o;if(LIM==4){if(v[i]<=0){if(v[i]<0||acc[i]!=0){seedt[nse]=log(t);seedr[nse++]=log(r[i]);}v[i]=0;acc[i]=0;continue;}}if(o>om)om=o;double q=.1*(r[i]+.1)/fabs(v[i]+1e-30);if(v[i]<0&&q<dt)dt=q;}
      if(om>0)dt=fmin(dt,.15*DTF/sqrt(om)); else dt=.001*t; if(IC==2)dt=1e-4*t;
      if(LIM!=4)
      for(int i=0;i<N-1;i++){double dv=v[i+1]-v[i];if(dv<0){double q=.3*DTF*(r[i+1]-r[i]+3e-4*r[i])/(-dv);if(q<dt)dt=q;}}
      if(dt<1e-7)dt=1e-7;
      if(LIM==4){for(int i=0;i<N;i++){v[i]+=dt*acc[i];r[i]+=dt*v[i];}t+=dt;for(int k=0;k<3;k++)if(!tt[k]&&v[is[k]]<=0)tt[k]=t;continue;}
      double KE0=0,KE1=0;
      for(int i=0;i<N;i++){v[i]+=dt*acc[i];KE0+=.5*m[i]*v[i]*v[i];A[i]=C[i]=0;B[i]=m[i];Dd[i]=m[i]*v[i];}
      for(int i=0;i<N-1;i++){double dv=v[i+1]-v[i];if(dv<0){double dr=fmax(r[i+1]-r[i],1e-9*r[i]),mz=.5*(m[i]+m[i+1]);double kk=mz/dr*(2.*(-dv)+.5);double th=3e-4*r[i]/dr;kk*=1+th*th*th;kk*=dt;B[i]+=kk;C[i]-=kk;B[i+1]+=kk;A[i+1]-=kk;}}
      for(int i=1;i<N;i++){double f=A[i]/B[i-1];B[i]-=f*C[i-1];Dd[i]-=f*Dd[i-1];}
      v[N-1]=Dd[N-1]/B[N-1];for(int i=N-2;i>=0;i--)v[i]=(Dd[i]-C[i]*v[i+1])/B[i];
      for(int i=0;i<N;i++)KE1+=.5*m[i]*v[i]*v[i];Elost+=KE0-KE1; if(KE1>Kmax)Kmax=KE1;
      for(int i=0;i<N;i++){double vo=v[i];r[i]+=dt*v[i];double fl=i?r[i-1]*(1+1e-7):.03;if(r[i]<fl){r[i]=fl;double vn=i?fmax(v[i],v[i-1]):fmax(0,v[i]);if(vn!=v[i]){Elost+=.5*m[i]*(v[i]*v[i]-vn*vn);v[i]=vn;}}}
    } else {
      dt=fmin(EXPAND?.001*t:1,cap*DTF);
      for(int i=0;i<N;i++){v[i]+=.5*dt*acc[i];r[i]+=dt*v[i];if(r[i]<0){r[i]=-r[i];v[i]=-v[i];}}
      for(int i=1;i<N;i++){double x=r[i],y=v[i],z=m[i];int j=i-1;if(r[j]<=x)continue;while(j>=0&&r[j]>x){r[j+1]=r[j];v[j+1]=v[j];m[j+1]=m[j];j--;}r[j+1]=x;v[j+1]=y;m[j+1]=z;}
      double s=0,K=0;double an=scale(t+dt),Dn=lim(an),wn=w(t+dt);for(int i=0;i<N;i++){Mc[i]=s+.5*m[i];s+=m[i];double o;force(r[i],Mc[i],t,an,wn,Dn,&pl[i],&pu[i],&o);acc[i]=-pl[i]+pu[i]+L*r[i];v[i]+=.5*dt*acc[i];K+=.5*m[i]*v[i]*v[i];}if(K>Kmax)Kmax=K;
    }
    t+=dt;st++;if(DBG&&st%200000==0){int q=0;double b=0;for(int i=0;i<N;i++)if(w2[i]>b){b=w2[i];q=i;}double bb=1e9;int z=0;for(int i=0;i<N-1;i++){double x=(r[i+1]-r[i])/(v[i]-v[i+1]);if(x>0&&x<bb){bb=x;z=i;}}fprintf(stderr,"t=%g dt=%g om %g at %d r=%g | %g at %d r=%g dr=%g dv=%g D0=%g E=%g\n",t,dt,.15/sqrt(b),q,r[q],.3*bb,z,r[z],r[z+1]-r[z],v[z+1]-v[z],D0,pu[q]/A0);} 
    if(IC==0&&!test&&!KIND)for(int k=0;k<3;k++)if(!tt[k]&&v[is[k]]<0)tt[k]=t;
    if(test==1&&t>nextT){nextT+=.01;for(int i=0;i<N;i++)if(r[i]>1&&r[i]<RL){double q=fabs(v[i])/sqrt(r[i]*pl[i]);if(q>maxv)maxv=q;}}
    if(t>=nextS&&!test){nextS+=.005;ns++;static double av_[NM],bin[NM];for(int i=0;i<N;i++)av_[i]=fabs(v[i])/sqrt(r[i]*pl[i]+1e-30);
      a=scale(t);for(int k=0;k<NG;k++){double M=itp(rg[k],Mc),p,q,o;force(rg[k],M,t,a,w(t),lim(a),&p,&q,&o);spull[k]+=p;double qq=itp(rg[k],pu);spush[k]+=qq;sv[k]+=itp(rg[k],av_);sm[k]+=M;}}
    if(t>=nextM&&!test){nextM+=.01;nm++;a=scale(t);for(int k=0;k<4;k++){double M=itp(rm[k],Mc),p,q,o;force(rm[k],M,t,a,w(t),lim(a),&p,&q,&o);double yl=lawy(G*hern(rm[k])/(A0*rm[k]*rm[k]))*A0,z=log10(p/yl);lm[k]+=z;l2[k]+=z*z;if(z<lmin[k])lmin[k]=z;if(z>lmax[k])lmax[k]=z;}}
    if(st>80000000){printf("STOP t=%g\n",t);return 1;}
  }
  a=scale(t);
  if(prof){FILE*f=fopen(prof,"w");for(int i=0;i<N;i++)fprintf(f,"%g %g %g %g %g %g\n",r[i],v[i],Mc[i],m[i],pl[i]/A0,pu[i]/A0);fclose(f);}
  if(test==1){double dm=0;for(int k=0;k<NG;k++){double M=itp(rg[k],Mc),p,q,o;force(rg[k],M,0,1,1,lim(1),&p,&q,&o);double z=fabs(p/pull0[k]-1);if(z>dm)dm=z;}printf("REST kind=%d mb=%g q=%g ps=%g dpull=%.4f maxspeed=%.4f\n",KIND,MB,qrest,PS,dm,maxv);return 0;}
  if(test==3){double E1=energy(lim(1));printf("BOX kind=%d E0=%g E1=%g lost=%g Kmax=%g err/exch=%.4f steps=%ld\n",KIND,E0,E1,Elost,Kmax,(E1+Elost-E0)/fmax(Kmax,Elost),st);return 0;}
  if(LIM==4&&IC==0){printf("DUST turnaround over target %.4f %.4f %.4f\n",tt[0]/tar[0],tt[1]/tar[1],tt[2]/tar[2]);return 0;}
  if(IC==2){double sx=0,sy=0,xx=0,xy=0;int n=0;for(int i=nse/2;i<nse;i++){n++;sx+=seedt[i];sy+=seedr[i];xx+=seedt[i]*seedt[i];xy+=seedt[i]*seedr[i];}printf("SEED slope=%.4f want=%.4f n=%d\n",(n*xy-sx*sy)/(n*xx-sx*sx),8./9,n);return 0;}
  /* FORMS, LAW */
  int forms=1,law=1;double worst=0,wp=0,wv=0;for(int k=0;k<NG;k++){double p=spull[k]/ns,q=spush[k]/ns,vv=sv[k]/ns,yl=lawy(G*hern(rg[k])/(A0*rg[k]*rg[k]))*A0;
    if(rg[k]<=RL/4*1.0001){if(q<=0||vv>=.1||fabs(q/p-1)>.1)forms=0;if(fabs(q/p-1)>wp)wp=fabs(q/p-1);if(vv>wv)wv=vv;} double z=p/yl-1;if(fabs(z)>.1)law=0;if(fabs(z)>fabs(worst))worst=z;}
  double Min=itp(RL,Mc)-.5*H0*H0*OM*fc/G*RL*RL*RL,MR=Y0/(1+Y0)*A0*RL*RL/G,Mrest=0,Rout=RL,Mall=0;for(int i=0;i<N;i++){int q=fabs(v[i])<.1*sqrt(r[i]*pl[i])&&pu[i]>0;if(q){Mall+=m[i];if(r[i]>RL){Mrest+=m[i];Rout=r[i];}}}
  int set=1,set2=1;for(int k=0;k<4;k++){lm[k]/=nm;l2[k]=sqrt(fmax(0,l2[k]/nm-lm[k]*lm[k]));if(rm[k]>=2){if(fabs(lm[k])>.1)set=set2=0;if((lmax[k]-lmin[k])/2>.1)set=0;if(l2[k]>.1)set2=0;}}
  double k2=1/(1.022712*1.022712);
  printf("RUN R=%.1f F=%d L=%d worst=%.3f wp=%.3f wv=%.3f A=%.3f restout=%.2f Rout=%.2f e=%.0f eSN=%.3f SET=%d SETsd=%d lm=%.3f,%.3f,%.3f,%.3f hr=%.3f,%.3f,%.3f,%.3f sd=%.3f,%.3f,%.3f,%.3f ta=%.4f,%.4f,%.4f steps=%ld\n",RL,forms,law,worst,wp,wv,Min/MR,Mrest/MB,Rout/RL,Mall>0?Elost/Mall*k2:0,Elost*k2/(MB*5.0288e5),set,set2,lm[0],lm[1],lm[2],lm[3],(lmax[0]-lmin[0])/2,(lmax[1]-lmin[1])/2,(lmax[2]-lmin[2])/2,(lmax[3]-lmin[3])/2,l2[0],l2[1],l2[2],l2[3],tar[0]>0?tt[0]/tar[0]:0,tar[1]>0?tt[1]/tar[1]:0,tar[2]>0?tt[2]/tar[2]:0,st);
}
