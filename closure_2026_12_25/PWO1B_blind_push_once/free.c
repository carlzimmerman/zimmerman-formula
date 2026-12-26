/* PWO1B: the hand-over and the free stage, written from the frozen page. Reads a state (r v m L calm st), hands the push's energy over once, runs the charge on freely in round shells.
   Units kpc, Gyr, Msun. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define KMS 1.022712
static const double G=4.49852e-6,GYR=3.15576e16,KPC=3.08568e19,FC=5.41;
static double H0,OM,OL,EPS=.1,MB,AH,TG=1.5,TAU=.3,JJ=.35,D00=.08/1.08,SL=.003,A0=9.3603e-11,SA=1;static int lone=0;
static int N;static double*r,*v,*m,*L,*f,*st;static uint64_t sd=1;
static double rnd(void){uint64_t z=(sd+=0x9E3779B97F4A7C15ull);z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;z^=z>>31;return ((z>>11)+.5)/9007199254740992.;}
static double afac(double t){return cbrt(OM/OL)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}
static double hub(double a){return H0*sqrt(OM/(a*a*a)+OL);}
static double gath(double t){double x=(t-TG)/TAU+.5;return x<=0?0:x>=1?1:x*x*(3-2*x);}
static double stars(double x){double u=x/(x+AH);return MB*u*u;}
/* the push: D(E) = max(D0, E/(1+E)) + SL E */
static double Eof(double D,double D0){if(D<=D0)return 0;double e0=D0<1?D0/(1-D0):1e300,E=(D-D0)/SL;if(SL>0&&E<=e0)return E;/* E/(1+E)+SL E = D */double b=1+SL-D;if(SL==0)return D/(1-D);return (-b+sqrt(b*b+4*SL*D))/(2*SL);}
static double Wof(double D,double D0,int full){double E=Eof(D,D0);if(E<=0)return 0;double e0=D0/(1-D0);if(full)e0=0;double I=(full?0:D0)*fmin(E,e0)+.5*SL*E*E;if(E>e0)I+=E-e0-log((1+E)/(1+e0));return D*E-I;}
static int cmp(const void*a,const void*b){double x=r[*(int*)a],y=r[*(int*)b];return (x>y)-(x<y);}
static void order(int*o){for(int i=0;i<N;i++)o[i]=i;qsort(o,N,sizeof(int),cmp);}
static double ordi(double x,double M,double w,double a){return lone?0:w*(G*stars(x)+OM/(1+FC)*.5*H0*H0/(a*a*a)*x*x*x)+(1-w)*G*M/FC;}
static void energies(double*K,double*U){int*o=malloc(N*4);order(o);double z=0;*K=*U=0;for(int q=0;q<N;q++){int i=o[q];double R2=r[i]*r[i]+EPS*EPS;*K+=.5*m[i]*(v[i]*v[i]+L[i]*L[i]/R2);*U-=G*m[i]*(z+.5*m[i])*(M_PI/2-atan(r[i]/EPS))/EPS;z+=m[i];}free(o);}
int main(int c,char**av){
  char*in=0,*prof=0,*shell=0;int mode=0,per=25,tab=0,full=0;double dtb=1e-3,eta=.04,tend=0,seed=1,hub_=0.674,RL=0,tm=0,y0=.08;
  for(int i=1;i<c;i++){char*k=av[i],*e=strchr(k,'=');if(!e)return 3;*e++=0;double z=atof(e);int h=0;
    #define P(n,x) if(!strcmp(k,n)){x=z;h=1;}
    P("mode",mode)P("per",per)P("tab",tab)P("dt",dtb)P("eta",eta)P("tend",tend)P("seed",seed)P("a0",A0)P("s",SA)P("tg",TG)P("tau",TAU)P("lone",lone)P("sl",SL)P("y0",y0)P("eps",EPS)P("dtm",tm)
    if(!strcmp(k,"in")){in=e;h=1;}if(!strcmp(k,"prof")){prof=e;h=1;}if(!strcmp(k,"shells")){shell=e;h=1;}if(!h){printf("unknown %s\n",k);return 3;}}
  D00=y0/(1+y0);sd=(uint64_t)seed*1000003ull;H0=100*hub_*GYR/KPC;OM=.0224*(1+FC)/hub_/hub_;OL=1-OM;A0*=GYR/KPC*GYR;double AP=A0*SA;
  FILE*g=fopen(in,"rb");if(!g){printf("no file\n");return 2;}double hd[8];fread(hd,8,8,g);double t=hd[0];N=hd[1];MB=hd[2];AH=hd[3];
  r=malloc(8*N);v=malloc(8*N);m=malloc(8*N);L=malloc(8*N);f=malloc(8*N);st=malloc(8*N);for(int i=0;i<N;i++){double z[6];fread(z,8,6,g);r[i]=z[0];v[i]=z[1];m[i]=z[2];L[i]=z[3];f[i]=z[4];st[i]=z[5];}fclose(g);
  if(!lone){double y=y0*y0/(1+y0);RL=1;for(int k=0;k<300;k++)RL=sqrt(G*stars(RL)/(A0*y));}
  if(tend<=0)tend=asinh(sqrt(OL/OM))/(1.5*sqrt(OL)*H0);
  int*o=malloc(4*N);order(o);double a=afac(t),w0=gath(t),D0=lone?D00:D00*hub(a)/H0,bg=lone?0:OM*FC/(1+FC)*.5*H0*H0/(a*a*a),K0,U0;energies(&K0,&U0);
  /* ---- the hand-over ---- */
  int nc=0;int*ci=malloc(4*N);double Mcalm=0;for(int q=0;q<N;q++)if(f[o[q]]>.5)ci[nc++]=o[q];
  double Wtot=0,Wout=0,given=0;double*w2=calloc(N,8),*C=malloc(8*(nc+1));for(int q=0;q<nc;q++){Mcalm+=m[ci[q]];C[q]=Mcalm;}
  double*Mall=calloc(N,8);{double z=0;for(int q=0;q<N;q++){Mall[o[q]]=z+.5*m[o[q]];z+=m[o[q]];}}
  double Wd[8]={0};
  if(nc){double*cell=calloc(nc/per+2,8);
    #define DD(Cx,x) ((G*(Cx)-bg*(x)*(x)*(x))/(AP*((x)*(x)+EPS*EPS)))
    #define UU(Cx,x) (((x)*(x)+EPS*EPS)*Wof(DD(Cx,x),D0,full))
    if(mode==5)full=1;
    int ncell=nc/per;if(ncell<1)ncell=1;
    for(int q=0;q<nc-1;q++){double p=r[ci[q]],b=r[ci[q+1]],h=.5*(b-p);for(int half=0;half<2;half++){double l=half?p+h:p;int n=2+(int)(20*h/(l+1e-3));if(n>200)n=200;n*=2;double d=h/n,s=UU(C[q],l)+UU(C[q],l+h);for(int k=1;k<n;k++)s+=(k&1?4:2)*UU(C[q],l+k*d);s*=d/3*AP*AP/G;int cq=(q+half)/per;if(cq>=ncell)cq=ncell-1;cell[cq]+=s;Wtot+=s;}}
    {double x=r[ci[nc-1]],u=UU(Mcalm,x);while(u>0){double b=x*1.001,q=UU(Mcalm,b);Wout+=.5*(u+q)*(b-x)*AP*AP/G;x=b;u=q;}}
    for(int k=0;k<ncell;k++){int q0=k*per,q1=k==ncell-1?nc:q0+per;double M=0;for(int q=q0;q<q1;q++)M+=m[ci[q]];for(int q=q0;q<q1;q++)w2[ci[q]]=2*cell[k]/M;}
    if(mode==4){ /* the same energy shared by depth */ double*y=calloc(nc,8),S=0;for(int q=nc-2;q>=0;q--){double p=r[ci[q]],b=r[ci[q+1]];y[q]=y[q+1]+.5*(b-p)*(Eof(DD(C[q],p),D0)+Eof(DD(C[q],b),D0));}for(int q=0;q<nc;q++)S+=y[q]*m[ci[q]];for(int q=0;q<nc;q++)w2[ci[q]]=2*Wtot*y[q]/S;free(y);}
  }
  double WR[2]={0},NR_[2]={0},KR[2]={0};
  for(int i=0;i<N;i++)if(f[i]>.5&&!lone){double R2=r[i]*r[i]+EPS*EPS,gg=(G*Mall[i]+ordi(r[i],Mall[i],w0,a))/R2;for(int k=0;k<2;k++)if(r[i]<(k?RL:.5*RL)){WR[k]+=.5*m[i]*w2[i];NR_[k]+=.5*m[i]*gg*r[i];KR[k]+=.5*m[i]*(v[i]*v[i]+L[i]*L[i]/R2);}}
  if(tab){for(int q=per/2;q<nc;q+=per){int i=ci[q];double x=r[i],E=Eof(DD(C[q]-.5*m[i],x),D0);printf("T %.6g %.6g %.6g %.6g\n",x,E,.5*w2[i],w2[i]/(E*AP*x));}return 0;}
  double Khand=0;
  if(mode!=1)for(int q=0;q<nc;q++){int i=ci[q];double w=sqrt(w2[i]),R=sqrt(r[i]*r[i]+EPS*EPS),mu=2*rnd()-1,ph=2*M_PI*rnd();if(mode==2)mu=mu>0?1:-1;if(mode==3)mu=0;
    double wt=w*sqrt(1-mu*mu),u=L[i]/R,x=u+wt*cos(ph),y=wt*sin(ph);v[i]+=w*mu;L[i]=R*sqrt(x*x+y*y);}
  for(int i=0;i<N;i++)f[i]=0;
  double K1,U1;energies(&K1,&U1);
  if(lone)printf("LONE t %.3f motion %.6e gravity %.6e push %.6e (beyond the last charge %.3e) sum %.6e | after: motion %.6e sum %.6e\n",t,K0,U0,Wtot,Wout,K0+U0+Wtot+Wout,K1,K1+U1);
  /* ---- the free stage ---- */
  double*x=malloc(8*N),*xs=malloc(8*N),*Mc=malloc(8*N);int*idx=malloc(4*N);memcpy(idx,o,4*N);
  double rm[11],sp[11]={0};for(int k=0;k<10;k++)rm[k]=2*pow(RL/4,k/9.);rm[10]=RL;double next=tend-1,nl=t;int ns=0;long sub=0,big=0;double emax=0;
  while(t<tend-1e-10){double dt=fmin(dtb,2e-3*t);if(lone)dt=dtb;if(t+dt>tend)dt=tend-t;double th=t+.5*dt,ah=afac(th),wh=gath(th),bgh=lone?0:OM/(1+FC)*.5*H0*H0/(ah*ah*ah),Lam=lone?0:OL*H0*H0;
    for(int i=0;i<N;i++){double q=fabs(r[i]+.5*dt*v[i]);x[i]=q;}
    for(int i=1;i<N;i++){int q=idx[i],j=i-1;double b=x[q];while(j>=0&&x[idx[j]]>b){idx[j+1]=idx[j];j--;}idx[j+1]=q;}
    double z=0;for(int q=0;q<N;q++){int i=idx[q];xs[q]=x[i];Mc[q]=z+.5*m[i];z+=m[i];}
    for(int q=0;q<N;q++){int i=idx[q],p=q;double R=r[i],V=v[i],l=L[i],l2=l*l,rem=dt;
      #define MASS(X) ({double X_=(X);while(p<N-1&&xs[p+1]<X_)p++;while(p>=0&&xs[p]>X_)p--;double M_;if(p<0){double u=X_/xs[0];M_=Mc[0]*u*u*u;p=0;}else if(p>=N-1)M_=z;else M_=Mc[p]+(X_-xs[p])/(xs[p+1]-xs[p]+1e-300)*(Mc[p+1]-Mc[p]);M_;})
      #define ACC(X) ({double x_=(X),M=MASS(x_),q2=x_*x_+EPS*EPS,S=lone?0:wh*(G*stars(x_)+bgh*x_*x_*x_)+(1-wh)*G*M/FC;-(G*M+S)/q2+Lam*x_+l2*x_/(q2*q2);})
      double A=ACC(R);while(rem>0){double q2=R*R+EPS*EPS,om=sqrt((V*V+l2/q2)/q2+fabs(A)/sqrt(q2)),h=eta/om;int last=0;if(h>=rem){h=rem;last=1;}else if(h>.5*rem)h=.5*rem;
        V+=.5*h*A;R+=h*V;if(R<0){R=-R;V=-V;}A=ACC(R);V+=.5*h*A;sub++;if(last)break;rem-=h;}
      r[i]=R;v[i]=V;if(!lone&&st[i]==0&&V<0){st[i]=1;double M=MASS(R),u=JJ*sqrt((G*M+wh*(G*stars(R)+bgh*R*R*R)+(1-wh)*G*M/FC)/R)*R;L[i]=sqrt(l2+u*u);}}
    t+=dt;big++;
    if(lone&&t>=nl){nl+=.05;double K,U;energies(&K,&U);double e=fabs(K+U-K1-U1);if(e>emax)emax=e;}
    if(!lone&&t>=next-1e-9){next+=.01;ns++;order(o);double an=afac(t),wn=gath(t);int k=0;double z=0,p0=0,m0=0;for(int q=0;q<N&&k<11;q++){int i=o[q];double M=z+.5*m[i];while(k<11&&r[i]>=rm[k]){double R=rm[k],Mx=m0+(M-m0)*(R-p0)/(r[i]-p0+1e-300),y=G*stars(R)/(A0*R*R),la=.5*(y+sqrt(y*y+4*y))*A0;sp[k]+=(G*Mx+ordi(R,Mx,wn,an))/(R*R+EPS*EPS)/la;k++;}p0=r[i];m0=M;z+=m[i];}}
  }
  if(shell){order(o);FILE*q=fopen(shell,"w");for(int k=0;k<N;k++){int i=o[k];fprintf(q,"%.8g %.8g %.8g %.8g 0 0 %d\n",r[i],v[i],L[i],m[i],st[i]>0);}fclose(q);}
  if(lone){printf("LONE stays within %.3e of itself = %.5f of the sum, for %.2f Gyr; books at the hand-over %.5f\n",emax,emax/fabs(K1+U1),t-hd[0],(K1+U1)/(K0+U0+Wtot+Wout)-1);return 0;}
  int ok=1,ih=1;for(int k=0;k<11;k++){sp[k]=log10(sp[k]/fmax(ns,1));if(!(fabs(sp[k])<=.1)){ok=0;if(k<10)ih=0;}}
  printf("FREE R=%.2f OK=%d IN=%d t0=%.3f sub=%ld ratio=%.4f ratioR=%.4f motion=%.4f motionR=%.4f out=%.4f calm=%.4f warm=%.4e heat=%.4e W=%.4e need=%.4e lm=",RL,ok,ih,hd[0],sub,WR[0]/NR_[0],WR[1]/NR_[1],KR[0]/NR_[0],KR[1]/NR_[1],Wout/(Wtot+Wout+1e-300),nc/(double)N,hd[6],hd[7],WR[1],NR_[1]);
  for(int k=0;k<11;k++)printf("%s%.4f",k?",":"",sp[k]);printf("\n");return 0;}
