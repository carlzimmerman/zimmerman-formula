/* TRN1B spin_b: how much turning does settled calm charge inherit? My own program, not a copy.
   Bits move in three dimensions; pull and push come from the round mean. Everything even round the axis.
   Units kpc, Gyr, Msun. kappa = 1/2, 5.41, K, q, w_b as set by the theory, not touched. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define G 4.49852e-6
#define KMS 1.022712
#define FC 5.41
static uint64_t gs=88172645463325252ULL;static double rn(void){gs^=gs<<13;gs^=gs>>7;gs^=gs<<17;return (gs>>11)*(1./9007199254740992.);}
static double gau(void){return sqrt(-2*log(1-rn()))*cos(2*M_PI*rn());}
static double H0,OM,OL,A0,AA=1,M0,MB=3e10,AH,LAM=.035,TG=3,TAU=1.5,SOFT=.2;
static double sc(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}
static double tof(double a){return asinh(sqrt(OL/OM)*pow(a,1.5))/(1.5*sqrt(OL)*H0);}
static double Hz(double z){return H0*sqrt(OM*pow(1+z,3)+OL);}
static double wof(double t){double x=(t-TG)/TAU+.5;return x<=0?0:x>=1?1:x*x*(3-2*x);}
static double hern(double r){double q=r/(r+AH);return MB*q*q;}
/* time at which a shell with excess d (at a_i) turns round */
static double tturn(double d,double ai){double r=1,v=Hz(1/ai-1),t=tof(ai),k=.5*H0*H0*OM/(ai*ai*ai)*(1+d),L=OL*H0*H0;while(t<40){double h=1e-3*fmin(t,r/fabs(v)+1e-9)*2;if(h<1e-7)h=1e-7;double a=-k/(r*r)+L*r,vm=v+.5*h*a,rm=r+.5*h*v,am=-k/(rm*rm)+L*rm;r+=h*vm;v+=h*am;t+=h;if(v<=0)return t;}return 40;}
static double dfor(double tt,double ai){double lo=1e-3,hi=30;for(int k=0;k<40;k++){double c=sqrt(lo*hi);if(tturn(c,ai)>tt)lo=c;else hi=c;}return sqrt(lo*hi);}
/* the halo's turning when it holds M: J = sqrt2 lam M V R, R at 200 critical */
static double Jof(double M){double z=M<M0?log(M0/M)/AA:0,H=Hz(z),R=cbrt(G*M/(100*H*H)),V=sqrt(G*M/R);return sqrt(2)*LAM*M*V*R;}
static double jof(double M){double h=.01*M;double z=0;(void)z;return (Jof(M+h)-Jof(M-h))/(2*h);}
#define NB 2400
static double lo_=-3,dl_;static int bin(double r){int k=(int)((log10(r)-lo_)/dl_);return k<0?0:k>=NB?NB-1:k;}
static double hb[NB+1],cb[NB+1],hc[NB+1],cc[NB+1],eb[NB+1];
static double D0,EPS=.003;static double Eof(double D){if(D<=D0)return 0;double E0=D0/(1-D0);if(D<D0+EPS*E0)return (D-D0)/EPS;double b=1+EPS-D;return (-b+sqrt(b*b+4*EPS*D))/(2*EPS);}
static double lawx(double gN){double x=gN/A0,y=.5*(x+sqrt(x*x+4*x));for(int k=0;k<60;k++){double f=y*y/(1+y)-EPS*y-x,d=(y*y+2*y)/((1+y)*(1+y))-EPS;y-=f/d;}return y*A0;}
typedef struct{float r;int p;}KP;static int cr(const void*a,const void*b){float x=((KP*)a)->r-((KP*)b)->r;return x<0?-1:x>0;}
static int N;static double *r,*mu,*vr,*vt,*vp,*jj;static signed char*st,*f;static double mc,KR,Q=.15,WB2;static long soft=0,brk=0;
static void meet(double dt){static KP*k=0,c[256];if(!k)k=malloc(N*sizeof*k);int m=0;for(int p=0;p<N;p++)if(st[p]){k[m].r=r[p];k[m++].p=p;}qsort(k,m,sizeof*k,cr);const int NG=64,NC=8;
  for(int g=0;g+NG<=m;g+=NG){double r1=g?.5*(k[g-1].r+k[g].r):0,r2=g+NG<m?.5*(k[g+NG-1].r+k[g+NG].r):k[g+NG-1].r;for(int i=0;i<NG;i++){c[i].p=k[g+i].p;c[i].r=mu[c[i].p];}qsort(c,NG,sizeof*c,cr);
    for(int s=0;s<NG;s+=NC){double a=s?.5*(c[s-1].r+c[s].r):-1,b=s+NC<NG?.5*(c[s+NC-1].r+c[s+NC].r):1,V=2*M_PI/3*(r2*r2*r2-r1*r1*r1)*(b-a);if(V<=0)continue;double q=.5*NC*(NC-1)*KR*mc*dt/V;if(q>100*NC)q=100*NC;long T=(long)q;if(rn()<q-T)T++;
      while(T-->0){int x=(int)(rn()*NC),y=(int)(rn()*(NC-1));if(y>=x)y++;int i=c[s+x].p,j=c[s+y].p;if(!f[i]&&!f[j])continue;double Ri=r[i]*sqrt(1-mu[i]*mu[i])+1e-9,Rj=r[j]*sqrt(1-mu[j]*mu[j])+1e-9,Rm=2*Ri*Rj/(Ri+Rj);double wr=vr[i]-vr[j],wt=vt[i]-vt[j],wp=Rm*(vp[i]/Ri-vp[j]/Rj),w2=wr*wr+wt*wt+wp*wp;
        if(w2>=WB2){brk++;f[i]=f[j]=0;continue;}if(!f[i]||!f[j])continue;double h=.5*Q;vr[i]-=h*wr;vr[j]+=h*wr;vt[i]-=h*wt;vt[j]+=h*wt;double dL=h*wp*Rm;vp[i]-=dL/Ri;vp[j]+=dL/Rj;soft++;}}}}
int main(int c,char**v){double same=0,a0=9.3603e-11,K=500,rat=20,nc=1e5,dt=.0005,seed=1,RL=31,wb=900,J=.35,fout=2.5,plant=0,ta=0,noK=0;
  for(int i=1;i<c;i++){char*e=strchr(v[i],'=');double x=e?atof(e+1):0;int hit=0;
#define P(s,var) if(!strncmp(v[i],s "=",sizeof(s))){var=x;hit=1;}
    P("a0",a0)P("k",K)P("rat",rat)P("nc",nc)P("dt",dt)P("seed",seed)P("rl",RL)P("mb",MB)P("lam",LAM)P("aa",AA)P("j",J)P("tg",TG)P("tau",TAU)P("plant",plant)P("t0",ta)P("q",Q)P("same",same)if(!hit){printf("unknown %s\n",v[i]);return 3;}}
  (void)noK;A0=a0*3.15576e16*3.15576e16/3.08568e19;H0=67.4*3.15576e16/3.08568e19;OM=.0224*(1+FC)/.674/.674;OL=1-OM;KR=K*2.0891e-10*200*KMS;WB2=wb*KMS*wb*KMS;M0=rat*MB*(1+FC)/FC;AH=(MB<3e9?2.:MB<3e10?4.:8.)/(1+sqrt(2.));
  gs^=(uint64_t)(seed*1e12);for(int i=0;i<50;i++)rn();dl_=8./NB;N=nc;
#define AL(x) x=calloc(N,sizeof*x)
  AL(r);AL(mu);AL(vr);AL(vt);AL(vp);AL(jj);AL(st);AL(f);double Mx=fout*M0,ai=1./41;mc=Mx*FC/(1+FC)/N;double T=tof(1);
  /* excess against mass: a shell falls in (twice its turning time) when the halo holds M */
  static double lm[121],ld[121];for(int k=0;k<=120;k++){double M=M0*pow(10,-4.5+k*(4.5+log10(fout))/120);lm[k]=log(M);double z=M<M0?log(M0/M)/AA:0;if(z>12)z=12;ld[k]=log(dfor(.5*tof(1/(1+z)),ai));}{double d0=ld[0];for(int k=0;k<=120;k++)if(exp(lm[k])<=M0*1.0001)d0=ld[k];for(int k=0;k<=120;k++)if(exp(lm[k])>M0*1.0001)ld[k]=d0-.6*(lm[k]-log(M0));}
  double rho=.5*H0*H0*OM/(ai*ai*ai)/G,Lin=0,Lnow=0;for(int p=0;p<N;p++){double M=Mx*(p+rn())/N,x=(log(M)-lm[0])/(lm[1]-lm[0]);int k=x<0?0:x>=120?119:(int)x;if(x<0)x=0;double d=exp(ld[k]+(x-k)*(ld[k+1]-ld[k]));r[p]=cbrt(M/(rho*(1+d)));vr[p]=Hz(1/ai-1)*r[p];mu[p]=2*rn()-1;f[p]=1;jj[p]=LAM>0?jof(M):0;}
  double t=tof(ai);double*acc=calloc(N,8);int first=1;static double sL[8],sm[8],se[8],sen[8],sd[8],gg[8],xs[8]={.25,.5,.75,1,1.5,2,3,4};int ns=0;double nx=T-1;long steps=0;double lamsum=0,jr=0;
  while(1){double h=t<.6?dt*.2:t<1.5?dt*.5:dt;if(t+h>T)h=T-t+1e-9;
    if(!first){for(int p=0;p<N;p++){vr[p]+=.5*h*acc[p];double s=sqrt(1-mu[p]*mu[p]),x=r[p]*s+h*(vr[p]*s+vt[p]*mu[p]),y=h*vp[p],z=r[p]*mu[p]+h*(vr[p]*mu[p]-vt[p]*s);/* theta grows downward from the pole */
        double wx=vr[p]*s+vt[p]*mu[p],wy=vp[p],wz=vr[p]*mu[p]-vt[p]*s,R=sqrt(x*x+y*y)+1e-12,q=sqrt(R*R+z*z),vR=(wx*x+wy*y)/R,vf=(wy*x-wx*y)/R;r[p]=q;mu[p]=z/q;double S=R/q;vr[p]=vR*S+wz*mu[p];vt[p]=vR*mu[p]-wz*S;vp[p]=vf;}t+=h;steps++;}
    double a=sc(t),w=wof(t),hm=.5*H0*H0/(a*a*a)/G,lam=OL*H0*H0;D0=.08/1.08*Hz(1/a-1)/H0;if(D0>.9)D0=.9;
    memset(hb,0,sizeof hb);memset(hc,0,sizeof hc);for(int p=0;p<N;p++){int k=bin(r[p]);hb[k]+=mc;if(f[p])hc[k]+=mc;}cb[0]=cc[0]=0;for(int k=0;k<NB;k++){cb[k+1]=cb[k]+hb[k];cc[k+1]=cc[k]+hc[k];double R=pow(10,lo_+(k+1)*dl_),D=G*(cc[k+1]-hm*OM*FC/(1+FC)*R*R*R)/(R*R+SOFT*SOFT)/A0;eb[k+1]=A0*Eof(D);}
    for(int p=0;p<N;p++){double R=r[p],x=(log10(R)-lo_)/dl_;int k=x<0?0:x>=NB?NB-1:(int)x;x-=k;if(x<0)x=0;double M=cb[k]+x*hb[k],e=f[p]?eb[k]+x*(eb[k+1]-eb[k]):0,R2=R*R+SOFT*SOFT;/* ordinary matter goes with the charge until it gathers */
      double Mo=w*(hern(R)+hm*OM/(1+FC)*R*R*R)+(1-w)*M/FC;acc[p]=-G*(M+Mo)*R/(R2*sqrt(R2))+e+lam*R;
      if(!first){vr[p]+=.5*h*acc[p];if(!st[p]&&vr[p]<0){st[p]=1;double vc=J*sqrt(G*(M+Mo)/R),q=2*M_PI*rn(),s=sqrt(1-mu[p]*mu[p]),ka=same?vc*cos(q):vc*gau()/sqrt(2),kb=same?vc*sin(q):vc*gau()/sqrt(2);/* same=1: every sideways push of one length */vt[p]+=ka;vp[p]+=kb+1.5*jj[p]*s/R;Lin+=r[p]*s*(kb+1.5*jj[p]*s/R)*mc;}}}
    first=0;if(plant>0&&t>=T-1&&t-h<T-1)for(int p=0;p<N;p++)if(st[p]&&f[p]){int k=bin(r[p]);vp[p]=plant*sqrt(G*(cb[k]+w*hern(r[p]))/r[p]);/* a planted share */}
    if(t>=nx-1e-9){nx+=.02;ns++;for(int k=0;k<8;k++){double R=xs[k]*RL,L=0,m=0,e=0,en=0,d=0;int q=bin(R);double M=cb[q],vc=sqrt(G*(M+hern(R))/R);gg[k]+=G*(M+hern(R))/(R*R)/lawx(G*hern(R)/(R*R));for(int p=0;p<N;p++)if(st[p]&&f[p]&&r[p]>.85*R&&r[p]<1.15*R){double s=sqrt(1-mu[p]*mu[p]);L+=s*vp[p]/vc;m++;d+=(vr[p]*vr[p])/(vc*vc);if(fabs(mu[p])<.3){e+=vp[p]/vc;en++;}}sL[k]+=L;sm[k]+=m;se[k]+=e;sen[k]+=en;sd[k]+=d;}
      double R2=0,M2=0;for(int k=0;k<NB;k++){double R=pow(10,lo_+(k+1)*dl_);if(cb[k+1]*(1+FC)/FC/(4*M_PI/3*R*R*R)>200*3*Hz(0)*Hz(0)/(8*M_PI*G)){R2=R;M2=cb[k+1];}}double Jz=0;for(int p=0;p<N;p++)if(r[p]<R2)Jz+=mc*r[p]*sqrt(1-mu[p]*mu[p])*vp[p];lamsum+=Jz/(M2*sqrt(2)*sqrt(G*M2*(1+FC)/FC/R2)*R2);jr=R2;}
    if(t>=T-1e-8)break;meet(h);}
  Lnow=0;for(int p=0;p<N;p++)if(st[p])Lnow+=mc*r[p]*sqrt(1-mu[p]*mu[p])*vp[p];
  printf("SPIN mb=%.3g a0=%.4g lam=%.3f aa=%.2g RL=%.1f R200=%.0f lam_measured=%.4f Lend/Lgiven=%.6f soft=%ld broken=%ld steps=%ld\n",MB,a0,LAM,AA,RL,jr,lamsum/ns,Lin!=0?Lnow/Lin:1,soft,brk,steps);
  for(int k=0;k<8;k++)printf("  at %.2f RL (%.1f kpc): b=%.4f  b_plane=%.4f  sigma_r/V=%.3f  pull/law=%.3f  bits=%.0f\n",xs[k],xs[k]*RL,1.5*sL[k]/fmax(sm[k],1),se[k]/fmax(sen[k],1),sqrt(sd[k]/fmax(sm[k],1)),gg[k]/ns,sm[k]/ns);
  return 0;}
