/* PWO1, the free stage in round shells: reads what the record's round program (GWP14's law, GWP14B's build) left at the hand-over, turns the push's energy into motion (FROZEN_CRITERIA.md, section 2)
   and runs on to today with gravity, expansion, Lambda and the ordinary matter alone. Own integrator: common steps with exact forces, the few fast shells near the centre in small steps of their own (own=1); own=0: one common step for all, as short as the fastest shell asks, slower, kept as a check.
   Units kpc, Gyr, Msun. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define NM 70000
#define NR 11
static const double G=4.49852e-6,FC=5.41,HUB=.674,OB=.0224,KMS=1.022712;
static double A0=9.3603e-11,S=1,MB=1e11,RH=0,AH,Y0=.08,SL=.003,EPS=.1,JJ=.35,TG=3,TAU=1.5,TEND=0,AD=.05,CAP=4e-4,TF=1e-3,EF=1,seed=1,H0,OM,OL,BALL=0,NOD0=0,RMAX=0;static int N=0,mode=0,WIN=10,BN=4000,OWN=1;
static int RAD=0;static uint64_t gs=88172645463325252ULL;static double rn(void){gs^=gs<<13;gs^=gs>>7;gs^=gs<<17;return (gs>>11)*(1./9007199254740992.);}
typedef struct{double r,v,L,m,f;int st;}SH;static SH s[NM];static double rs[NM],Mc[NM],eg[NM],kk[NM];
static double sc(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}static double Hof(double a){return H0*sqrt(OM/(a*a*a)+OL);}
static double wof(double t){if(BALL)return 1;double x=(t-TG)/TAU+.5;return x<=0?0:x>=1?1:x*x*(3-2*x);}
static double hern(double x){double u=x/(x+AH);return MB*u*u;}static double lawy(double y){return .5*(y+sqrt(y*y+4*y));}
/* the push over a0 for a flux D, and its energy over a0^2/G per area and length: D E less the integral of D dE; D0 0: no threshold */
static double Eof(double D,double D0){if(D<=D0)return 0;double E=(D-D0)/SL;if(D0>=1||E<=D0*(1+E))return E;double b=1+SL-D,q=sqrt(b*b+4*SL*D);return b>0?2*D/(b+q):(q-b)/(2*SL);}
static double Uof(double D,double D0){double E=Eof(D,D0);if(E<=0)return 0;double E0=D0/(1-D0),w=.5*SL*E*E;if(mode==5)E0=0;/* row (e): the threshold's share is not taken off */
  if(mode==5)w+=E-log1p(E);else if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));double De=mode==5?E/(1+E)+SL*E:D;return E*De-w;}
static double w_,om_,lam_;/* share gathered; mean ordinary matter times G over r^3; Lambda */
static inline double pull(double r,double M){return G*M+w_*(G*hern(r)+om_*r*r*r)+(1-w_)*G*M/FC;}
static void sett(double t){if(BALL){w_=1;om_=lam_=0;return;}double a=sc(t);w_=wof(t);om_=OM/(1+FC)*.5*H0*H0/(a*a*a);lam_=OL*H0*H0;}
static void order(void){for(int i=1;i<N;i++){if(s[i-1].r<=s[i].r)continue;SH x=s[i];int j=i-1;while(j>=0&&s[j].r>x.r){s[j+1]=s[j];j--;}s[j+1]=x;}double c=0;for(int i=0;i<N;i++){Mc[i]=c+.5*s[i].m;c+=s[i].m;rs[i]=s[i].r;}}
static double Mat(double r,int*j){int i=*j;while(i<N-1&&rs[i+1]<=r)i++;while(i>0&&rs[i]>r)i--;*j=i;if(r<=rs[0])return Mc[0]*(rs[0]>0?r/rs[0]:1);if(i>=N-1)return Mc[N-1];return Mc[i]+(r-rs[i])/(rs[i+1]-rs[i]+1e-300)*(Mc[i+1]-Mc[i]);}
/* energy: motion, gravity of the charge on itself and with the galaxy (ball only: no expansion, galaxy gathered) */
static double gself(double r){return (M_PI/2-atan(r/EPS))/EPS;}
static void energy(double*k,double*g){double c=0;*k=*g=0;static double tb[4001];static int made=0;const double lo=log(1e-3),dl=(log(1e5)-lo)/4000;if(!made){made=1;tb[4000]=-MB*G/1e5;for(int i=4000;i>0;i--){double z=0;for(int q=0;q<8;q++){double r=exp(lo+(i-1+(q+.5)/8)*dl);z+=G*hern(r)/(r*r+EPS*EPS)*r*dl/8;}tb[i-1]=tb[i]-z;}}
  for(int i=0;i<N;i++){SH*p=s+i;double q=p->r*p->r+EPS*EPS,x=(log(p->r+1e-3)-lo)/dl;int j=x;*k+=.5*p->m*(p->v*p->v+p->L*p->L/q);*g+=-G*p->m*(c+.5*p->m)*gself(p->r)+p->m*(tb[j]+(x-j)*(tb[j+1]-tb[j]));c+=p->m;}}
/* own steps (own=1). All shells drift to the middle of a common step, are put in order there, and get the exact pull of that moment; the few that would need a smaller step (near the centre) go back and
   walk through the step in steps of their own, in the charge as it lies in the middle. A shell must not be pulled by its own frozen mass (that acts like a drag: going out it feels a whole shell too many,
   coming in one too few), so its own share is taken out and put back by half, as in the exact force */
static double Rm[NM],Cm[NM];static int id_[NM],rk[NM];
static inline double Mown(double r,int*j,int o,double half){int k=*j;while(k<N-1&&Rm[k+1]<=r)k++;while(k>0&&Rm[k]>r)k--;*j=k;
  if(r<=Rm[0]){double q=Rm[0]>0?r/Rm[0]:1;return Cm[0]*q-(o==0?half*q:0)+half;}if(k>=N-1)return Cm[N-1]-(o==N-1?half:2*half)+half;double q=(r-Rm[k])/(Rm[k+1]-Rm[k]+1e-300);return Cm[k]+q*(Cm[k+1]-Cm[k])-(o<k?2*half:o==k?half+q*half:o==k+1?q*half:0)+half;}
static inline double accl(double r,double M,double l2){double q=1/(r*r+EPS*EPS);return -pull(r,M)*q+lam_*r+l2*r*q*q;}
static void walk(double*r_,double*v_,double l2,double half,int o,double T,int n){double r=*r_,v=*v_,h=T/n,g=.5*h;int j=o;for(int k=0;k<n;k++){r+=g*v;if(r<0){r=-r;v=-v;}v+=h*accl(r,Mown(r,&j,o,half),l2);r+=g*v;if(r<0){r=-r;v=-v;}}*r_=r;*v_=v;}
static double Wsum=0,Kneed=0,Rpush=0,Mpush=0,Kgot=0;
/* the hand-over: energy of the field between neighbouring calm shells, half to each, evened over WIN shells to both sides; then the motion */
static void hand(double t){double D0=NOD0?0:Y0/(1+Y0)*(BALL?1:Hof(sc(t))/H0),a0=S*A0,bg=BALL?0:OM*FC/(1+FC)*.5*H0*H0/pow(sc(t),3);static int id[NM];int n=0;for(int i=0;i<N;i++){eg[i]=0;if(s[i].f>0)id[n++]=i;}double C=0,Etot=0;static double yd[NM];
  for(int k=0;k<n;k++){C+=s[id[k]].m;double p=s[id[k]].r,q=k<n-1?s[id[k+1]].r:p*50,z=0;int m=1+(int)(60*(q-p)/(p+1e-3));if(m>4000)m=4000;double h=(q-p)/m,g=0;
    for(int j=0;j<m;j++){double r=p+(j+.5)*h,q2=r*r+EPS*EPS,D=(G*C-bg*r*r*r)/(a0*q2);double u=Uof(D,D0);z+=q2*u;g+=Eof(D,D0);if(u>0&&r>Rpush)Rpush=r;}z*=h*a0*a0/G;yd[k]=g*h*a0;Etot+=z;if(k<n-1){eg[id[k]]+=.5*z;eg[id[k+1]]+=.5*z;}else eg[id[k]]+=z;}
  /* W between the centre and the first shell is zero: no charge inside */
  if(mode==4){double d=0,z=0;for(int k=n-1;k>=0;k--){d+=yd[k];kk[id[k]]=d;z+=s[id[k]].m*d;}for(int k=0;k<n;k++)kk[id[k]]*=Etot/z;}
  else{/* every piece of energy is handed out exactly once, evenly by mass over the WIN shells to both sides of where it was */static double A[NM+2],B[NM+2];memset(A,0,sizeof A);B[0]=0;for(int k=0;k<n;k++)B[k+1]=B[k]+s[id[k]].m;for(int k=0;k<n;k++){int l=k-WIN<0?0:k-WIN,h=k+WIN>n-1?n-1:k+WIN;double q=eg[id[k]]/(B[h+1]-B[l]);A[l]+=q;A[h+1]-=q;}double z=0;for(int k=0;k<n;k++){z+=A[k];kk[id[k]]=z<0?0:z;}}
  if(mode==6)/* beside, no vote: whatever the books say, each charge under the push is given EF times half the square of the speed of a round orbit where it is */for(int k=0;k<n;k++){int i=id[k];double r=s[i].r;kk[i]=r<Rpush?.5*pull(r,Mc[i])/(r*r+EPS*EPS)*r:0;}
  Wsum=Etot;Kneed=Mpush=Kgot=0;
  for(int k=0;k<n;k++){SH*p=s+id[k];if(p->r<Rpush){Kneed+=.5*p->m*pull(p->r,Mc[id[k]])/(p->r*p->r+EPS*EPS)*p->r;Mpush+=p->m;}double e=EF*kk[id[k]];p->f=0;if(mode==1||e<=0)continue;double w=sqrt(2*e),mu=2*rn()-1,si=sqrt(1-mu*mu),ph=2*M_PI*rn(),R2=sqrt(p->r*p->r+EPS*EPS),u=p->L/R2;if(mode==2||RAD){mu=mu<0?-1:1;si=0;}if(mode==3){mu=0;si=1;}
    double k0=.5*p->m*(p->v*p->v+u*u),a=u+w*si*cos(ph),b=w*si*sin(ph);p->v+=w*mu;u=sqrt(a*a+b*b);p->L=u*R2;Kgot+=.5*p->m*(p->v*p->v+u*u)-k0;if(p->st==0&&p->r<Rpush)p->st=1;}}
int main(int c,char**v){char*in=0,*out=0;double hx=0,probe=0;for(int i=1;i<c;i++){char*q=v[i],*e=strchr(q,'=');if(!e){printf("? %s\n",q);return 3;}double x=atof(e+1);int hit=0;
#define P(n,var) if(!strncmp(q,n "=",sizeof(n))){var=x;hit=1;}
#define W(n,var) if(!strncmp(q,n "=",sizeof(n))){var=e+1;hit=1;}
    P("a0",A0)P("s",S)P("mb",MB)P("rh",RH)P("tg",TG)P("tau",TAU)P("t",TEND)P("ad",AD)P("cap",CAP)P("tf",TF)P("ef",EF)P("seed",seed)P("mode",mode)P("win",WIN)P("ball",BALL)P("n",BN)P("nod0",NOD0)P("eps",EPS)P("rmax",RMAX)P("own",OWN)P("probe",probe)W("in",in)W("out",out)if(!hit){printf("unknown %s\n",q);return 3;}}
  A0*=3.15576e16*3.15576e16/3.08568e19;H0=100*HUB*3.15576e16/3.08568e19;OM=OB*(1+FC)/HUB/HUB;OL=1-OM;AH=RH<0?0:(RH>0?RH:MB<3e9?2.:MB<3e10?4.:MB<2e11?8.:11.)/(1+sqrt(2.));gs^=(uint64_t)(seed*7919)*0x9E3779B97F4A7C15ULL;for(int i=0;i<30;i++)rn();
  double yR=Y0*Y0/(1+Y0),RL=1;for(int k=0;k<200;k++)RL=sqrt(G*hern(RL)/(A0*yR));double rm[NR],sp[NR]={0};for(int k=0;k<NR-1;k++)rm[k]=2*pow(RL/4,k/(double)(NR-2));rm[NR-1]=RL;if(mode==8){mode=5;RAD=1;}/* row (e)'s energy, all of it along the radius: the second sabotage against row (e) */double t=0,warm=0;
  if(BALL){/* known answers: charge exactly on the law round the galaxy, at rest, no expansion */N=BN;double Re=RMAX>0?RMAX:RL,g=lawy(G*hern(Re)/(A0*Re*Re))*A0,Mt=(g*Re*Re-G*hern(Re))/G;for(int i=0;i<N;i++){double q=(i+.5)/N*Mt,lo=1e-4,hi=Re;for(int k=0;k<70;k++){double r=sqrt(lo*hi),M=(lawy(G*hern(r)/(A0*r*r))*A0*r*r-G*hern(r))/G;if(M>q)hi=r;else lo=r;}s[i]=(SH){sqrt(lo*hi),0,0,Mt/N,1,1};}t=0;}
  else{FILE*g=fopen(in,"r");if(!g){printf("no shells %s\n",in);return 3;}double D,sp_;if(fscanf(g,"# %lf %lf %lf %lf",&t,&D,&warm,&sp_)!=4){printf("no header\n");return 3;}double r,vv,L,m,f,u;int st;while(fscanf(g,"%lf %lf %lf %lf %lf %lf %d",&r,&vv,&L,&m,&f,&u,&st)==7&&N<NM){s[N++]=(SH){r,vv,L,m,f,st};}fclose(g);}
  if(TEND<=0)TEND=BALL?3:asinh(sqrt(OL/OM))/(1.5*sqrt(OL)*H0);sett(t);order();double k0,g0,k1,g1,k2,g2;if(BALL)energy(&k0,&g0);double Mt0=t;if(mode>=0)hand(t);order();if(BALL)energy(&k1,&g1);
  if(probe>0){for(int i=0;i<N;i++){double q=s[i].r*s[i].r+EPS*EPS,x=pull(s[i].r,Mc[i])/q/A0;if(i%(int)probe==0)printf("PROBE r %.4g x %.4g ratio %.4f\n",s[i].r,x,kk[i]/(.5*pull(s[i].r,Mc[i])/q*s[i].r));}return 0;}
  /* the run: one common step with exact forces, separate arrays so that the machine can do several shells at once; no longer than AD of the shortest time in which any shell crosses its own radius or turns */
  static double r[NM],v_[NM],l2[NM],m[NM],ac[NM],cm[NM];static int st[NM];for(int i=0;i<N;i++){r[i]=s[i].r;v_[i]=s[i].v;l2[i]=s[i].L*s[i].L;m[i]=s[i].m;st[i]=s[i].st;}
  double next=TEND-1,edr=0;long steps=0;int ns=0;const double e2=EPS*EPS;
#define FORCE {double c=0;for(int i=0;i<N;i++){cm[i]=c+.5*m[i];c+=m[i];}const double wg=w_*MB*G,wo=w_*om_*1.0,gm=G*(1+(1-w_)/FC),la=lam_,ah=AH;for(int i=0;i<N;i++){double x=r[i],q=1/(x*x+e2),h=x/(x+ah);ac[i]=-(gm*cm[i]+wg*h*h+wo*x*x*x)*q+la*x+l2[i]*x*q*q;}}
  FORCE;
  if(!OWN)while(t<TEND-1e-12){double dt=BALL?CAP:fmin(TF*t,CAP),z=0;for(int i=0;i<N;i++){double q=1/(r[i]*r[i]+e2),x=(v_[i]*v_[i]+l2[i]*q)*q,y=ac[i]*ac[i]*q;x=x*x;x=x>y?x:y;z=z>x?z:x;}z=AD/sqrt(sqrt(z));if(z<dt)dt=z;if(t+dt>TEND)dt=TEND-t;const double hd=.5*dt;
    for(int i=0;i<N;i++){v_[i]+=hd*ac[i];r[i]+=dt*v_[i];}
    for(int i=0;i<N&&(i<64||r[i]<1);i++)if(r[i]<0){r[i]=-r[i];v_[i]=-v_[i];}
    for(int i=1;i<N;i++)if(r[i-1]>r[i]){double a0=r[i],a1=v_[i],a2=l2[i],a3=m[i];int a4=st[i],j=i-1;while(j>=0&&r[j]>a0){r[j+1]=r[j];v_[j+1]=v_[j];l2[j+1]=l2[j];m[j+1]=m[j];st[j+1]=st[j];j--;}r[j+1]=a0;v_[j+1]=a1;l2[j+1]=a2;m[j+1]=a3;st[j+1]=a4;}
    t+=dt;steps++;sett(t);FORCE;for(int i=0;i<N;i++)v_[i]+=hd*ac[i];
    for(int i=0;i<N;i++)if(st[i]==0&&v_[i]<0){st[i]=1;double L=JJ*sqrt(pull(r[i],cm[i])*r[i]),q=r[i]*r[i]+e2;ac[i]+=(L*L-l2[i])*r[i]/(q*q);l2[i]=L*L;}
    if(t>=next){next+=.01;ns++;for(int i=0;i<N;i++){rs[i]=r[i];Mc[i]=cm[i];}for(int k=0;k<NR;k++){double R=rm[k],q=R*R+EPS*EPS;int j=N/2;sp[k]+=pull(R,Mat(R,&j))/q/(lawy(G*hern(R)/(A0*R*R))*A0);}}
    if(BALL&&steps%250==0){for(int i=0;i<N;i++){s[i].r=r[i];s[i].v=v_[i];s[i].L=sqrt(l2[i]);s[i].m=m[i];}energy(&k2,&g2);double d=k2+g2-k1-g1;if(fabs(d)>fabs(edr))edr=d;}}
  if(OWN){static double rp[NM],wq[NM],fr[NM],fv[NM];static int fl[NM],fn[NM];double fast=0;for(int i=0;i<N;i++){id_[i]=rk[i]=i;Rm[i]=r[i];Cm[i]=cm[i];}
    while(t<TEND-1e-12){double dt=BALL?CAP:fmin(TF*t,CAP);if(t+dt>TEND)dt=TEND-t;const double hd=.5*dt;double lim=AD/dt;lim*=lim;lim*=lim;int nf=0;
      for(int i=0;i<N;i++){double q=1/(r[i]*r[i]+e2),x=(v_[i]*v_[i]+l2[i]*q)*q,y=ac[i]*ac[i]*q;x*=x;wq[i]=x>y?x:y;rp[i]=r[i]+hd*v_[i];}
      for(int i=0;i<N;i++)if(wq[i]>lim){fl[nf]=i;fr[nf]=r[i];fv[nf]=v_[i];fn[nf]=1+(int)(dt*sqrt(sqrt(wq[i]))/AD);nf++;}
      for(int f=0;f<nf;f++){int i=fl[f];double a=fr[f],b=fv[f];walk(&a,&b,l2[i],.5*m[i],rk[i],hd,(fn[f]+1)/2);rp[i]=a;}
      for(int k=0;k<N;k++)Rm[k]=rp[id_[k]];for(int k=1;k<N;k++)if(Rm[k-1]>Rm[k]){double x=Rm[k];int y=id_[k],j=k-1;while(j>=0&&Rm[j]>x){Rm[j+1]=Rm[j];id_[j+1]=id_[j];j--;}Rm[j+1]=x;id_[j+1]=y;}
      {double c=0;for(int k=0;k<N;k++){int i=id_[k];Cm[k]=cm[i]=c+.5*m[i];c+=m[i];rk[i]=k;}}
      sett(t+hd);{const double wg=w_*MB*G,wo=w_*om_,gm=G*(1+(1-w_)/FC),la=lam_,ah=AH;for(int i=0;i<N;i++){double x=rp[i],q=1/(x*x+e2),h=x/(x+ah);ac[i]=-(gm*cm[i]+wg*h*h+wo*x*x*x)*q+la*x+l2[i]*x*q*q;v_[i]+=dt*ac[i];r[i]=x+hd*v_[i];}}
      for(int f=0;f<nf;f++){int i=fl[f];double a=fr[f],b=fv[f];walk(&a,&b,l2[i],.5*m[i],rk[i],dt,fn[f]);r[i]=a;v_[i]=b;fast+=fn[f];}
      t+=dt;steps++;for(int i=0;i<N;i++)if(st[i]==0&&v_[i]<0){st[i]=1;double L=JJ*sqrt(pull(r[i],cm[i])*r[i]);l2[i]=L*L;}
      int look=t>=next,chk=BALL&&steps%250==0;if(look||chk||t>=TEND-1e-12){sett(t);for(int k=0;k<N;k++){int i=id_[k];s[k]=(SH){r[i],v_[i],sqrt(l2[i]),m[i],0,st[i]};}order();
        if(look){next+=.01;ns++;for(int k=0;k<NR;k++){double R=rm[k],q=R*R+EPS*EPS;int j=N/2;sp[k]+=pull(R,Mat(R,&j))/q/(lawy(G*hern(R)/(A0*R*R))*A0);}}
        if(chk){energy(&k2,&g2);double d=k2+g2-k1-g1;if(fabs(d)>fabs(edr))edr=d;}}}}
  else for(int i=0;i<N;i++){s[i].r=r[i];s[i].v=v_[i];s[i].L=sqrt(l2[i]);s[i].m=m[i];s[i].st=st[i];s[i].f=0;}
  if(out){FILE*g=fopen(out,"w");for(int i=0;i<N;i++)fprintf(g,"%.9g %.9g %.9g %.9g %g 0 %d\n",s[i].r,s[i].v,s[i].L,s[i].m,s[i].f,s[i].st);fclose(g);}
  if(BALL){energy(&k2,&g2);printf("BALL energy before %.6e (motion %.3e, push %.6e) after %.6e off %.5f; drift in %.1f Gyr %.5f of the push's energy, %.5f of gravity's; %ld steps\n",k0+g0+Wsum,k0,Wsum,k1+g1,(k1+g1-k0-g0-Wsum)/Wsum,TEND,edr/Wsum,edr/fabs(g1),steps);}
  double lm[NR],wr=0,wi=0;int ok=1,iw=0;for(int k=0;k<NR;k++){lm[k]=log10(sp[k]/ns);if(!(fabs(lm[k])<=.1))ok=0;if(fabs(lm[k])>fabs(wr)){wr=lm[k];iw=k;}if(k<NR-1&&fabs(lm[k])>fabs(wi))wi=lm[k];}
  printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f in=%.4f edge=%.4f th=%.4f push=%.4e need=%.4e got=%.4e rpush=%.1f mpush=%.4e warm=%.4e steps=%ld lm=",RL,ok,wr,rm[iw],wi,lm[NR-1],Mt0,Wsum,Kneed,Kgot,Rpush,Mpush,warm,steps);for(int k=0;k<NR;k++)printf("%s%.5f",k?",":"",lm[k]);printf(" r=");for(int k=0;k<NR;k++)printf("%s%.2f",k?",":"",rm[k]);printf("\n");return 0;}
