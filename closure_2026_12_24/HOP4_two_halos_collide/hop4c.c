/* HOP4: two finished halos fall into each other along a line. Everything is the same in all directions round that line (R, z grid); motion in three dimensions.
   Fields by bilinear finite elements, straight (band Cholesky): gravity of everything; for each mark k the potential Y_k of its own push, the lowest point of
   J = Int a0^2/(4 pi G) V(|grad Y|/a0) - sum m Y, V' = D(E) of the action; force -grad Y. Meetings in leaves of a k-d tree by OWH2's rule.
   Units kpc, Gyr, Msun. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. */
#include <Accelerate/Accelerate.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
static const double G=4.49852e-6,KMS=1.022712,CM=2.0891e-10;static double A0,Y0=.08,EPS=.003,DEL=.0015,D0,E0;
static uint64_t gs=88172645463325252ULL;static double rn(void){gs^=gs<<13;gs^=gs>>7;gs^=gs<<17;return (gs>>11)*(1./9007199254740992.);}
static double gau(void){return sqrt(-2*log(1-rn()))*cos(2*M_PI*rn());}
/* ---- the grid */
static int nr,nz,n,kd;static double *Rn,*zn,hf;static int *tR,*tz,nR_,nz_;static double z0;
static inline int cR(double R){int i=tR[(int)(R/hf)];while(R>=Rn[i+1])i++;return i;}
static inline int cz(double z){int j=tz[(int)((z-z0)/hf)];while(z>=zn[j+1])j++;return j;}
static void grid(double h,double zf,double Rf,double ext,double gr){hf=h;Rn=malloc(4000*8);zn=malloc(8000*8);double x=0,d=h;nr=0;while(1){Rn[nr++]=x;if(x>=ext)break;if(x>=Rf-1e-9)d*=gr;x+=d;}
  static double t[4000];int m=0;x=0;d=h;while(1){t[m++]=x;if(x>=ext)break;if(x>=zf-1e-9)d*=gr;x+=d;}nz=0;for(int i=m-1;i>0;i--)zn[nz++]=-t[i];for(int i=0;i<m;i++)zn[nz++]=t[i];n=nr*nz;kd=nr+1;z0=zn[0];
  nR_=(int)(Rn[nr-1]/h)+2;nz_=(int)((zn[nz-1]-z0)/h)+2;tR=malloc(nR_*4);tz=malloc(nz_*4);for(int k=0,i=0;k<nR_;k++){while(i<nr-2&&k*h>=Rn[i+1])i++;tR[k]=i;}for(int k=0,i=0;k<nz_;k++){while(i<nz-2&&z0+k*h>=zn[i+1])i++;tz[k]=i;}}
/* ---- the function of the action: D(E), its slope, V = Int D dE */
static inline void law(double e,double*c1,double*c2,double*V){double q=sqrt(e*e+DEL*DEL);*c1=D0/q+EPS;*c2=D0*DEL*DEL/(q*q*q)+EPS;*V=D0*(q-DEL)+.5*EPS*e*e;
  if(e>E0){*c1+=(e/(1+e)-D0)/e;*c2+=1/((1+e)*(1+e));*V+=(e-E0)-log((1+e)/(1+E0))-D0*(e-E0);}}
static const double gp[2]={.21132486540518712,.78867513459481288};
/* gradient and energy (and band matrix) of the field part at Y; lin: gravity, D = E */
static double *AB;static int bnd(int i,int j){return i==nr-1||j==0||j==nz-1;}
static double field(const double*Y,double*g,double*ab,int lin){double J=0;int ld=kd+1;if(g)memset(g,0,n*8);if(ab)memset(ab,0,(size_t)n*ld*8);const double ig=1/(4*M_PI*G);
  for(int j=0;j<nz-1;j++){double dz=zn[j+1]-zn[j];for(int i=0;i<nr-1;i++){double dR=Rn[i+1]-Rn[i];int a[4]={j*nr+i,j*nr+i+1,(j+1)*nr+i,(j+1)*nr+i+1};double y0=Y[a[0]],y1=Y[a[1]],y2=Y[a[2]],y3=Y[a[3]],K[4][4]={{0}},ge[4]={0};
    for(int s=0;s<2;s++)for(int t=0;t<2;t++){double S=gp[s],T=gp[t],w=2*M_PI*(Rn[i]+S*dR)*dR*dz*.25*ig;double r[4]={-(1-T)/dR,(1-T)/dR,-T/dR,T/dR},z[4]={-(1-S)/dz,-S/dz,(1-S)/dz,S/dz};
      double gR=r[0]*y0+r[1]*y1+r[2]*y2+r[3]*y3,gz=z[0]*y0+z[1]*y1+z[2]*y2+z[3]*y3,c1=1,c2=1,V,g2=gR*gR+gz*gz;if(lin)V=.5*g2;else{law(sqrt(g2)/A0,&c1,&c2,&V);V*=A0*A0;}J+=w*V;
      if(g)for(int p=0;p<4;p++)ge[p]+=w*c1*(gR*r[p]+gz*z[p]);
      if(ab){double c=g2>0?(c2-c1)/g2:0,b[4];for(int p=0;p<4;p++)b[p]=gR*r[p]+gz*z[p];for(int p=0;p<4;p++)for(int q=0;q<=p;q++)K[p][q]+=w*(c1*(r[p]*r[q]+z[p]*z[q])+c*b[p]*b[q]);}}
    if(g)for(int p=0;p<4;p++)g[a[p]]+=ge[p];
    if(ab)for(int p=0;p<4;p++)for(int q=0;q<=p;q++)ab[(size_t)a[q]*ld+a[p]-a[q]]+=K[p][q];}}
  if(ab)for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j)){int c=j*nr+i;for(int d=1;d<=kd;d++){ab[(size_t)c*ld+d]=0;if(c-d>=0)ab[(size_t)(c-d)*ld+d]=0;}ab[(size_t)c*ld]=1;}
  return J;}
static void fac(double*ab){int N_=n,k=kd,l=kd+1,info;dpbtrf_("L",&N_,&k,ab,&l,&info);if(info){printf("FACTOR %d\n",info);exit(4);}}
static void sol(double*ab,double*b){int N_=n,k=kd,l=kd+1,o=1,info;dpbtrs_("L",&N_,&k,&o,ab,&l,b,&N_,&info);}
/* the push's search step: single precision is enough, the energy it is judged by is not */
static float*AF,*bF;static int fsolve(const double*ab,double*b){int N_=n,k=kd,l=kd+1,o=1,info;if(!AF){AF=malloc((size_t)n*l*4);bF=malloc(n*4);}size_t m=(size_t)n*l;for(size_t i=0;i<m;i++)AF[i]=ab[i];for(int i=0;i<n;i++)bF[i]=b[i];
  spbtrf_("L",&N_,&k,AF,&l,&info);if(info)return 0;spbtrs_("L",&N_,&k,&o,AF,&l,bF,&N_,&info);for(int i=0;i<n;i++)b[i]=bF[i];return 1;}
static double dot(const double*a,const double*b){double s=0;for(int i=0;i<n;i++)s+=a[i]*b[i];return s;}
static long newtons=0;static int SP=0;static double NJ=.0002;static double lastdec=0;
/* lowest point of J from the last Y; returns the push's energy U = sum m Y - Int V */
static double push(double*Y,const double*rho,int itmax,double tol){static double*g=0,*d,*T;if(!g){g=malloc(n*8);d=malloc(n*8);T=malloc(n*8);}double m=0;for(int i=0;i<n;i++)m+=rho[i];if(m<=0){memset(Y,0,n*8);return 0;}double J=0,F=0;
  for(int it=0;it<itmax;it++){F=field(Y,g,AB,0);J=F-dot(rho,Y);for(int i=0;i<n;i++)d[i]=rho[i]-g[i];for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j))d[j*nr+i]=0;memcpy(T,d,n*8);if(!SP||!fsolve(AB,d)){fac(AB);sol(AB,d);}newtons++;double dec=dot(T,d),a=1;
    memcpy(g,Y,n*8);double Jn=0,Fn=0;for(int k=0;k<30;k++){for(int i=0;i<n;i++)Y[i]=g[i]+a*d[i];Fn=field(Y,0,0,0);Jn=Fn-dot(rho,Y);if(Jn<=J-1e-4*a*dec+1e-12*fabs(J))break;a*=.5;}F=Fn;J=Jn;lastdec=dec/(fabs(J)+1e-30);if(lastdec<tol)break;}
  return -J;}
/* ---- particles. kd: 1, 2 mark; 0 star. f: calm */
static int N,Nc;static double mc,ms;static double *R,*z,*vR,*vz,*vp,*u,*aR,*az,*dep1,*dep2;static signed char *k,*f,*home;static int *cell;static float *fr,*fz;
static double *PH,*Y[3],*rh[4],*GB;static int ONE=0,NOGO=0,ALONE=0,READ=1;static double REST2,WB2,KR,QQ=.15;static double Vk[3],Zk[3],RR[3];static double warm=0,paid=0,over=0,freed=0,UK[3],lostm=0;static long soft=0,nbrk=0,joins=0,rested=0,cross=0;static double unp=0,BOX=3.3,CTR=0,LAST=0,farm=0;
static void locate(void){for(int p=0;p<N;p++){if(home[p]<0)continue;int i=cR(R[p]),j=cz(z[p]);cell[p]=j*nr+i;fr[p]=(R[p]-Rn[i])/(Rn[i+1]-Rn[i]);fz[p]=(z[p]-zn[j])/(zn[j+1]-zn[j]);}}
static void deposit(void){for(int q=0;q<3;q++)memset(rh[q],0,n*8);for(int p=0;p<N;p++){if(home[p]<0)continue;int c=cell[p];double a=fr[p],b=fz[p],m=k[p]?mc:ms,w0=m*(1-a)*(1-b),w1=m*a*(1-b),w2=m*(1-a)*b,w3=m*a*b;
    double*h=rh[0];h[c]+=w0;h[c+1]+=w1;h[c+nr]+=w2;h[c+nr+1]+=w3;if(k[p]&&f[p]){h=rh[ONE?1:k[p]];h[c]+=w0;h[c+1]+=w1;h[c+nr]+=w2;h[c+nr+1]+=w3;}}}
static double at(const double*Q,int p){int c=cell[p];double a=fr[p],b=fz[p];return (1-b)*((1-a)*Q[c]+a*Q[c+1])+b*((1-a)*Q[c+nr]+a*Q[c+nr+1]);}
static double UG;static double *b_;
static void gravity(void){double M=0,Z=0;for(int i=0;i<n;i++){M+=rh[0][i];Z+=rh[0][i]*zn[i/nr];}Z/=M;for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j))PH[j*nr+i]=-G*M/sqrt(Rn[i]*Rn[i]+(zn[j]-Z)*(zn[j]-Z));
  field(PH,b_,0,1);for(int i=0;i<n;i++)b_[i]=-rh[0][i]-b_[i];for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j))b_[j*nr+i]=0;sol(GB,b_);for(int i=0;i<n;i++)PH[i]+=b_[i];UG=.5*dot(rh[0],PH);}
static int ITM=6;static double DET=0,sj=0,ss=0;static double TOL=1e-5;static double*Yo[3];static int XT=0;
#include <time.h>
static double tk[8];static double now(void){struct timespec q;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&q);return q.tv_sec+1e-9*q.tv_nsec;}
static void guess(void){if(!XT)return;for(int q=1;q<(ONE?2:3);q++){double*a=Y[q],*b=Yo[q];for(int i=0;i<n;i++){double x=a[i];a[i]=2*x-b[i];if(a[i]<0)a[i]=0;b[i]=x;}}}
static void pushes(int it){UK[1]=push(Y[1],rh[1],it,TOL);UK[2]=ONE?0:push(Y[2],rh[2],it,TOL);}
static void force(void){for(int p=0;p<N;p++){if(home[p]<0){aR[p]=az[p]=0;continue;}int c=cell[p],i=c%nr,j=c/nr;double a=fr[p],b=fz[p],iR=1/(Rn[i+1]-Rn[i]),iz=1/(zn[j+1]-zn[j]);const double*Q=PH;
    double gR=((1-b)*(Q[c+1]-Q[c])+b*(Q[c+nr+1]-Q[c+nr]))*iR,gz=((1-a)*(Q[c+nr]-Q[c])+a*(Q[c+nr+1]-Q[c+1]))*iz;
    if(k[p]&&f[p]){Q=Y[ONE?1:k[p]];gR+=((1-b)*(Q[c+1]-Q[c])+b*(Q[c+nr+1]-Q[c+nr]))*iR;gz+=((1-a)*(Q[c+nr]-Q[c])+a*(Q[c+nr+1]-Q[c+1]))*iz;}aR[p]=-gR;az[p]=-gz;}}
static void depth(void){for(int p=0;p<N;p++)if(k[p]&&home[p]>=0){dep1[p]=at(Y[1],p);dep2[p]=ONE?0:at(Y[2],p);}}
static void frames(void){for(int q=1;q<3;q++){double zc=Zk[q],V=0;for(int it=0;it<4;it++){double s=0,sv=0;long c=0;double rc=.15*RR[q],r2=rc*rc;for(int p=0;p<N;p++)if(k[p]==q&&f[p]&&home[p]>=0){double d=z[p]-zc;if(R[p]*R[p]+d*d<r2){s+=z[p];sv+=vz[p];c++;}}if(c<30)goto few;zc=s/c;V=sv/c;}Zk[q]=zc;Vk[q]=V;continue;
    few:{double s=0,sv=0;long c=0;for(int p=0;p<N;p++)if(!k[p]&&home[p]>=0){s+=z[p];sv+=vz[p];c++;}Zk[q]=Zk[3-q];Vk[q]=Vk[3-q];}}}
/* ---- meetings */
typedef struct{float R,z;int p;}KP;static KP*kp;static signed char*fl;static int*jl,*jo_;static float*jpay;static int nj;static double dtm;
static void leaf(int lo,int hi,double Ra,double Rb,double za,double zb){int m=hi-lo;if(m<2)return;double V=M_PI*(Rb*Rb-Ra*Ra)*(zb-za);if(V<=0)return;double q=.5*m*(m-1.)*KR*mc*dtm/V;if(q>200*m)q=200*m;long T=(long)q;if(rn()<q-T)T++;
  double sv[3][4]={{0}};if(READ==2)for(int s=lo;s<hi;s++){int p=kp[s].p;if(f[p]){double*w=sv[(int)k[p]];w[0]+=vR[p];w[1]+=vz[p];w[2]+=vp[p];w[3]++;}}
#define SPD(p,a) ({double x_=vR[p],y_=vz[p],w_=vp[p];if(READ==1)y_-=Vk[a];else if(READ==2&&sv[a][3]>1){double*w=sv[a];x_-=(w[0]-vR[p])/(w[3]-1);y_-=(w[1]-vz[p])/(w[3]-1);w_-=(w[2]-vp[p])/(w[3]-1);}x_*x_+y_*y_+w_*w_;})
  while(T-->0){int a=lo+(int)(rn()*m),b=lo+(int)(rn()*(m-1));if(b>=a)b++;int i=kp[a].p,j=kp[b].p,ci=f[i],cj=f[j];if(!ci&&!cj)continue;double dR=vR[i]-vR[j],dz=vz[i]-vz[j],dp=vp[i]-vp[j],w2=dR*dR+dz*dz+dp*dp;
    if(w2>=WB2){nbrk++;if(ci){f[i]=0;freed+=mc*(k[i]==1||ONE?dep1[i]:dep2[i]);}if(cj){f[j]=0;freed+=mc*(k[j]==1||ONE?dep1[j]:dep2[j]);}continue;}
    if(!ci||!cj)continue;int x=!ONE&&k[i]!=k[j];if(x&&(SPD(i,(int)k[i])<REST2||SPD(j,(int)k[j])<REST2)){continue;}
    double h=.5*QQ,E=.25*QQ*(2-QQ)*w2;vR[i]-=h*dR;vz[i]-=h*dz;vp[i]-=h*dp;vR[j]+=h*dR;vz[j]+=h*dz;vp[j]+=h*dp;soft++;warm+=mc*E;
    if(!x){u[i]+=.5*E;u[j]+=.5*E;continue;}cross++;int S=-1;if(fl[i]&&fl[j])S=-1;else if(fl[i])S=j;else if(fl[j])S=i;else{double gi=k[i]==1?dep2[i]-dep1[i]:dep1[i]-dep2[i],gj=k[j]==1?dep2[j]-dep1[j]:dep1[j]-dep2[j];S=gi>gj?i:j;}
    if(S<0){u[i]+=.5*E;u[j]+=.5*E;continue;}int t=S==i?j:i;u[S]+=E;if(NOGO)continue;double g=k[S]==1?dep2[S]-dep1[S]:dep1[S]-dep2[S],have=u[S]+(ALONE?0:fmax(u[t],0));
    if(g>=0&&have>=g){k[S]=3-k[S];fl[S]=1;jl[nj]=S;jo_[nj]=ALONE?-1:t;jpay[nj++]=g;joins++;paid+=mc*g;warm-=mc*g;u[S]-=g;if(u[S]<0&&!ALONE){u[t]+=u[S];u[S]=0;}}}
  if(!ONE&&!NOGO){int c[3]={0};for(int s=lo;s<hi;s++){int p=kp[s].p;if(f[p]&&!fl[p])c[(int)k[p]]++;}int g=c[1]>=c[2]?1:2,l=3-g;if(c[l]>0&&c[g]>c[l])for(int s=lo;s<hi;s++){int p=kp[s].p;if(f[p]&&!fl[p]&&k[p]==l&&SPD(p,l)<REST2){double w=g==1?dep1[p]-dep2[p]:dep2[p]-dep1[p];if(w>=0&&u[p]>=w){k[p]=g;fl[p]=1;jl[nj]=p;jo_[nj]=-1;jpay[nj++]=w;joins++;rested++;paid+=mc*w;warm-=mc*w;u[p]-=w;}}}}}
static void tree(int lo,int hi,double Ra,double Rb,double za,double zb){int m=hi-lo;if(m<=14){leaf(lo,hi,Ra,Rb,za,zb);return;}int ax=(zb-za)>(Rb-Ra),mid=lo+m/2,l=lo,r=hi-1;
#define KEY(s) (ax?kp[s].z:kp[s].R)
  while(l<r){float pv=KEY((l+r)/2);int i=l,j=r;while(i<=j){while(KEY(i)<pv)i++;while(KEY(j)>pv)j--;if(i<=j){KP t=kp[i];kp[i]=kp[j];kp[j]=t;i++;j--;}}if(mid<=j)r=j;else if(mid>=i)l=i;else break;}
  float a=-1e30;for(int s=lo;s<mid;s++)if(KEY(s)>a)a=KEY(s);double cut=.5*((double)a+KEY(mid));if(ax){tree(lo,mid,Ra,Rb,za,cut);tree(mid,hi,Ra,Rb,cut,zb);}else{tree(lo,mid,Ra,cut,za,zb);tree(mid,hi,cut,Rb,za,zb);}}
static void meet(double dt){int m=0;double Rx=0,zl=1e30,zh=-1e30;for(int p=0;p<N;p++)if(k[p]&&home[p]>=0){kp[m].R=R[p];kp[m].z=z[p];kp[m++].p=p;if(R[p]>Rx)Rx=R[p];if(z[p]<zl)zl=z[p];if(z[p]>zh)zh=z[p];}
  dtm=dt;nj=0;tree(0,m,0,Rx*1.0001,zl,zh);
  if(nj>NJ*m){deposit();pushes(2);for(int s=0;s<nj;s++){int p=jl[s],t=jo_[s];double g=k[p]==1?at(Y[1],p)-at(Y[2],p):at(Y[2],p)-at(Y[1],p),e=.5*(g-jpay[s]);u[p]-=e;warm-=mc*e;paid+=mc*e;if(u[p]<0&&t>=0){u[t]+=u[p];u[p]=0;if(u[t]<0)unp-=0;}}}
  for(int s=0;s<nj;s++)fl[jl[s]]=0;}
/* ---- */
static double hern(double M,double a,double x){double q=x/(x+a);return M*q*q;}static double lawy(double y){return .5*(y+sqrt(y*y+4*y));}
static double AHf(double M){return (M<3e9?2.:M<3e10?4.:M<2e11?8.:11.)/(1+sqrt(2.));}
static double Rlim(double M){double yR=Y0*Y0/(1+Y0),x=1;for(int i=0;i<300;i++)x=sqrt(G*hern(M,AHf(M),x)/(A0*yR));return x;}
static double kin(void){double s=0;for(int p=0;p<N;p++)if(home[p]>=0)s+=.5*(k[p]?mc:ms)*(vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p]);return s;}
int main(int c,char**v){double M1=5e10,M2=5e10,a0=9.3603e-11,K=500,wb=900,rest=1./6,T=6,h=0,dt=0,seed=1,nc=8e4,nst=2e4,start=1,orb=1,tr=0,cut=2.5,test=0,cold=0,gr=1.12,cad=.05;char*F1=0,*F2=0,*prof=0;
  for(int i=1;i<c;i++){char*q=v[i],*e=strchr(q,'=');if(!e){printf("? %s\n",q);return 3;}double x=atof(e+1);int hit=0;
#define P(s,var) if(!strncmp(q,s "=",sizeof(s))){var=x;hit=1;}
#define W(s,var) if(!strncmp(q,s "=",sizeof(s))){var=e+1;hit=1;}
    P("m1",M1)P("m2",M2)P("a0",a0)P("k",K)P("q",QQ)P("wb",wb)P("rest",rest)P("t",T)P("h",h)P("dt",dt)P("seed",seed)P("nc",nc)P("ns",nst)P("start",start)P("orb",orb)P("one",ONE)P("nogo",NOGO)P("alone",ALONE)P("read",READ)P("tr",tr)P("cut",cut)P("test",test)P("gr",gr)P("tol",TOL)P("itm",ITM)P("del",DEL)P("xt",XT)P("cold",cold)P("sp",SP)P("nj",NJ)P("det",DET)P("box",BOX)P("ctr",CTR)P("last",LAST)
    W("f1",F1)W("f2",F2)W("prof",prof)if(!hit){printf("unknown %s\n",q);return 3;}}
  A0=a0*3.15576e16*3.15576e16/3.08568e19;D0=Y0/(1+Y0);E0=D0/(1-D0);for(int i=0;i<(int)seed*7+20;i++)rn();gs^=(uint64_t)(seed*1e9);for(int i=0;i<20;i++)rn();
  double MB=M1+M2,RL=Rlim(MB);RR[1]=Rlim(M1);RR[2]=M2>0?Rlim(M2):RR[1];REST2=rest*rest*sqrt(G*MB*A0);WB2=wb*KMS*wb*KMS;KR=K*CM*200*KMS;if(h<=0)h=RL/104;if(dt<=0)dt=.0015*pow(MB/1e11,.25);
  double d=start*(RR[1]+RR[2]),z1=M2>0?-d*M2/MB:0,z2=d*M1/MB,far=fmax(fabs(z1)+cut*RR[1],M2>0?z2+cut*RR[2]:0);grid(h,M2>0?fmin(fmax(-z1,z2)+10*h,190*h):60*h,40*h,fmax(far*1.02,BOX*RL),gr);
  for(int i=0;i<4;i++)rh[i]=calloc(n,8);PH=calloc(n,8);Y[1]=calloc(n,8);Y[2]=calloc(n,8);Yo[1]=calloc(n,8);Yo[2]=calloc(n,8);b_=malloc(n*8);AB=malloc((size_t)n*(kd+1)*8);GB=malloc((size_t)n*(kd+1)*8);field(PH,0,GB,1);fac(GB);
  /* the two halos as shells: r v L m f u */
  static double S[2][6][60000];int ns_[2]={0,0};double Mt=0,mt[2]={0,0};char*F[2]={F1,F2};double Mb[2]={M1,M2};
  for(int q=0;q<2;q++)if(F[q]&&Mb[q]>0){FILE*g=fopen(F[q],"r");double a[7];if(!g){printf("no %s\n",F[q]);return 3;}while(fscanf(g,"%lf %lf %lf %lf %lf %lf %lf",a,a+1,a+2,a+3,a+4,a+5,a+6)==7){if(a[6]<1||a[0]>cut*RR[q+1])continue;int i=ns_[q]++;for(int s=0;s<6;s++)S[q][s][i]=a[s];mt[q]+=a[3];}fclose(g);Mt+=mt[q];}
  int cap=nc+nst+2000;mc=Mt/nc;ms=MB/nst;
#define AL(x) x=calloc(cap,sizeof*x)
  AL(R);AL(z);AL(vR);AL(vz);AL(vp);AL(u);AL(aR);AL(az);AL(dep1);AL(dep2);AL(k);AL(f);AL(home);AL(cell);AL(fr);AL(fz);AL(kp);AL(fl);jl=malloc(cap*4*20);jo_=malloc(cap*4*20);jpay=malloc(cap*4*20);
  double Vr=orb*sqrt(2*G*(Mt+MB)/fmax(d,1)),V[2]={0,0};if(M2>0){double A=mt[0]+M1,B=mt[1]+M2;z1=-d*B/(A+B);z2=d*A/(A+B);V[0]=Vr*B/(A+B);V[1]=-Vr*A/(A+B);}double zc[2]={M2>0?z1:0,z2};Zk[1]=zc[0];Zk[2]=zc[1];
#define PUT(X,vx,vy,vzz) {double w=sqrt(X[0]*X[0]+X[1]*X[1])+1e-12;R[N]=w;z[N]=X[2]+zc[q];vR[N]=(vx*X[0]+vy*X[1])/w;vp[N]=(-vx*X[1]+vy*X[0])/w;vz[N]=vzz+V[q];home[N]=q+1;}
  for(int q=0;q<2;q++){int m=ns_[q];if(!m)continue;double carry=rn();for(int i=0;i<m;i++){carry+=S[q][3][i]/mc;while(carry>=1&&N<cap-10){carry-=1;double a=2*rn()-1,b=2*M_PI*rn(),s=sqrt(1-a*a),e[3]={s*cos(b),s*sin(b),a},p1[3]={-sin(b),cos(b),0},p2[3]={-a*cos(b),-a*sin(b),s},g=2*M_PI*rn(),r=S[q][0][i],vt=S[q][2][i]/r,X[3],U[3];
        for(int s_=0;s_<3;s_++){X[s_]=r*e[s_];U[s_]=S[q][1][i]*e[s_]+vt*(cos(g)*p1[s_]+sin(g)*p2[s_]);}PUT(X,U[0],U[1],U[2]);k[N]=q+1;f[N]=S[q][4][i]>0;u[N]=cold>0?0:S[q][5][i];N++;}}
    /* stars: Hernquist to 20 a, Jeans in the whole pull */
    double A=AHf(Mb[q]);int nb=400;static double rb[401],sg[401],Mc[401];int i=0;double cum=0;for(int b=0;b<=nb;b++){rb[b]=.02*pow(1.5e3*A/.02,b/(double)nb);while(i<m&&S[q][0][i]<rb[b])cum+=S[q][3][i++];Mc[b]=cum;}
    double Ij=0;sg[nb]=0;for(int b=nb-1;b>=0;b--){double w=0;for(int s=0;s<2;s++){double r=rb[b+s];w+=.5*1/(r*pow(r+A,3))*G*(hern(Mb[q],A,r)+Mc[b+s])/(r*r);}Ij+=w*(rb[b+1]-rb[b]);sg[b]=sqrt(Ij*rb[b]*pow(rb[b]+A,3));}
    int m2=(int)(nst*Mb[q]/MB+.5);for(int s=0;s<m2;s++){double w=sqrt(rn()*hern(1,1,20)),r=A*w/(1-w),a=2*rn()-1,b=2*M_PI*rn(),q_=sqrt(1-a*a),X[3]={r*q_*cos(b),r*q_*sin(b),r*a};int l=0;while(l<nb-1&&rb[l+1]<r)l++;double sd=sg[l],x=sd*gau(),y=sd*gau(),w_=sd*gau();PUT(X,x,y,w_);k[N]=0;f[N]=0;N++;}}
  static char tag[400000];for(int p=0;p<N;p++){double d_=z[p]-zc[home[p]-1];tag[p]=!k[p]&&R[p]*R[p]+d_*d_<25?home[p]:0;}double crash=-1;
  double Rout=Rn[nr-1]*.999,zout=zn[nz-1]*.999;for(int p=0;p<N;p++)if(R[p]>=Rout||fabs(z[p])>=zout)home[p]=-1;
  if(test==1){ /* known answer 1: one round halo: fields against the round formulas */
    int m=0;static double r_[400000];locate();deposit();gravity();double t0=0;pushes(60);double U=UK[1];printf("GRID %d x %d h %.3f; newtons %ld dec %.1e U %.5e\n",nr,nz,h,newtons,lastdec,U);
    for(double r=3*h/1.35;r<1.5*RL;r*=1.35){double C=0,A=0;for(int p=0;p<N;p++){double x=sqrt(R[p]*R[p]+z[p]*z[p]);double w=k[p]?mc:ms;if(x<r){A+=w;if(k[p]&&f[p])C+=mc;}}double gp_=0,gy=0;int nd=64;for(int q=0;q<nd;q++){double a=-1+(2*q+1.)/nd,s=sqrt(1-a*a),x1=r-.5*h,x2=r+.5*h,W[2][2];for(int e=0;e<2;e++){double x=e?x2:x1;double RR_=x*s,zz=x*a;int i=cR(RR_),j=cz(zz),cc=j*nr+i;double A_=(RR_-Rn[i])/(Rn[i+1]-Rn[i]),B_=(zz-zn[j])/(zn[j+1]-zn[j]);for(int g=0;g<2;g++){double*Q=g?Y[1]:PH;W[g][e]=(1-B_)*((1-A_)*Q[cc]+A_*Q[cc+1])+B_*((1-A_)*Q[cc+nr]+A_*Q[cc+nr+1]);}}gp_+=(W[0][1]-W[0][0])/(x2-x1)/nd;gy-=(W[1][1]-W[1][0])/(x2-x1)/nd;}
      double E=0,gb=0;for(int q=0;q<20;q++){double x=r+h*((q+.5)/20-.5),Cx=0,Ax=0;for(int p=0;p<N;p++)if(R[p]*R[p]+z[p]*z[p]<x*x){Ax+=k[p]?mc:ms;if(k[p]&&f[p])Cx+=mc;}gb+=G*Ax/(x*x)/20;double D=G*Cx/(x*x*A0),e=0;if(D>D0){e=(D-D0)/EPS;if(e>E0){double B=1+EPS-D,Q=sqrt(B*B+4*EPS*D);e=B>0?2*D/(B+Q):(Q-B)/(2*EPS);}}E+=e/20;}
      printf("r %.2f gravity %.4f of round; push %.4f a0, round %.4f, off %.4f of gravity\n",r,gp_/gb,gy/A0,E,(gy/A0-E)/(gb/A0));}
    return 0;}
  locate();deposit();gravity();pushes(80);memcpy(Yo[1],Y[1],n*8);memcpy(Yo[2],Y[2],n*8);force();depth();frames();double Ein=kin()+UG+UK[1]+UK[2],Kin0=kin(),str=0,t=0,nx=0,nb=T-1;double rm[11],sp[11]={0},sb=0;int ns=0;for(int i=0;i<10;i++)rm[i]=2*pow(RL/4,i/9.);rm[10]=RL;static char hs[4000],hg[4000];int gl=0;double nr_=1,s1[11]={0};int n1=0;if(BOX>3.3)nb=0;int hl=0;double nh=0,les=0;
  double zS=0;
  while(t<T){double cl=now();for(int p=0;p<N;p++){if(home[p]<0)continue;vR[p]+=.5*dt*aR[p];vz[p]+=.5*dt*az[p];double x=R[p]+dt*vR[p],y=dt*vp[p],r=sqrt(x*x+y*y)+1e-12,a=(vR[p]*x+vp[p]*y)/r,b=(vp[p]*x-vR[p]*y)/r;R[p]=r;vR[p]=a;vp[p]=b;z[p]+=dt*vz[p];if(r>=Rout||fabs(z[p])>=zout){home[p]=-1;lostm+=k[p]?mc:ms;}}
    double c0=now(),c1;tk[0]+=c0-cl;locate();deposit();c1=now();tk[1]+=c1-c0;gravity();c0=now();tk[2]+=c0-c1;guess();pushes(ITM);c1=now();tk[3]+=c1-c0;force();c0=now();tk[4]+=c0-c1;for(int p=0;p<N;p++){vR[p]+=.5*dt*aR[p];vz[p]+=.5*dt*az[p];}
    double e1=0;if(DET>0){e1=kin()+UG+UK[1]+UK[2]+warm+freed;}if(K>0){depth();if(!ONE)frames();c1=now();tk[5]+=c1-c0;meet(dt);tk[6]+=now()-c1;if(DET>0){deposit();pushes(12);double e2=kin()+UG+UK[1]+UK[2]+warm+freed;sj+=e2-e1;}}t+=dt;
    if(t>=nx){nx+=.05;double E=kin()+UG+UK[1]+UK[2]+warm+freed-Ein;if(fabs(E)>fabs(str))str=E;if(tr>0&&fmod(nx+1e-9,tr)<.05)printf("  t %.2f middles %.1f %.1f speeds %.0f %.0f motion %.3e gravity %.3e push %.3e %.3e warmth %.3e paid %.3e stray %.2e joins %ld (rest %ld) cross %ld soft %ld broken %ld its %.2f dec %.0e out %.1e meets %.2e\n",t,Zk[1],Zk[2],Vk[1]/KMS,Vk[2]/KMS,kin(),UG,UK[1],UK[2],warm,paid,E,joins,rested,cross,soft,nbrk,newtons/(2*t/dt),lastdec,lostm,sj),fflush(stdout);}
    if(t>=nh||t>=nb){ /* middle of the stars: a window that shrinks */double w=RL;zS=0;{double s=0;long m=0;for(int p=0;p<N;p++)if(!k[p]&&home[p]>=0){s+=z[p];m++;}zS=s/m;}if(CTR>0){locate();int b=-1;double lo=1e99;for(int p=0;p<N;p++)if(!k[p]&&home[p]>=0){double x=at(PH,p);if(x<lo){lo=x;b=p;}}zS=z[b];w=.1*RL;}for(int it=0;it<14;it++){double s=0;long m=0;for(int p=0;p<N;p++)if(!k[p]&&home[p]>=0){double d_=z[p]-zS;if(R[p]*R[p]+d_*d_<w*w){s+=z[p];m++;}}if(m<200)break;zS=s/m;w*=.75;}
      double A[11]={0},B[11]={0},L[3]={0};for(int p=0;p<N;p++){if(home[p]<0)continue;double d_=z[p]-zS,r=sqrt(R[p]*R[p]+d_*d_);if(r>=RL)continue;double m=k[p]?mc:ms;for(int i=10;i>=0&&r<rm[i];i--){A[i]+=m;if(!k[p])B[i]+=m;}if(k[p]&&f[p])L[(int)k[p]]+=m;}
      double q=fmin(L[1],L[2])/fmax(L[1]+L[2],1);if(t>=nh){hl+=snprintf(hs+hl,sizeof hs-hl,"%s%.3f",hl?",":"",q);nh+=.5;}
      if(t>=nb){double sz[3]={0},c_[3]={0};for(int p=0;p<N;p++)if(tag[p]&&home[p]>=0){sz[(int)tag[p]]+=z[p];c_[(int)tag[p]]++;}double s1_=sz[1]/c_[1],s2_=sz[2]/c_[2];if(crash<0&&s1_>=s2_)crash=t;
        static const double rq[4]={15,20,27,40};double Aq[4]={0},Bq[4]={0};for(int p=0;p<N;p++)if(home[p]>=0){double d_=z[p]-zS,r=sqrt(R[p]*R[p]+d_*d_);for(int i=0;i<4;i++)if(r<rq[i]){double m=k[p]?mc:ms;Aq[i]+=m;if(!k[p])Bq[i]+=m;}}
        printf("B %.3f crash %.3f stars %.1f %.1f middle %.1f lesser %.4f e",t,crash,s1_,s2_,zS,q);for(int i=0;i<4;i++)printf(" %.4f",log10(Aq[i]/(lawy(G*Bq[i]/(A0*rq[i]*rq[i]))*A0*rq[i]*rq[i]/G)));printf(" books %.4f\n",(kin()+UG+UK[1]+UK[2]+warm+freed-Ein)/fabs(UG+kin()+UK[1]+UK[2]));fflush(stdout);}
      if(t>=nb){nb+=cad;double e[11];for(int i=0;i<11;i++)e[i]=A[i]/(lawy(G*B[i]/(A0*rm[i]*rm[i]))*A0*rm[i]*rm[i]/G);if(t>=(LAST>0?T*(1-LAST):T-1)){ns++;les+=q;{double w_=lostm;for(int p=0;p<N;p++)if(home[p]>=0){double d_=z[p]-zS;if(R[p]*R[p]+d_*d_>4*RL*RL)w_+=k[p]?mc:ms;}farm+=w_/(Mt+MB);}for(int i=0;i<11;i++)sp[i]+=e[i];}
        n1++;for(int i=0;i<11;i++)s1[i]+=e[i];if(t>=nr_-1e-9){int w_=0;double x_=0;for(int i=0;i<11;i++)if(rm[i]>=3*h){double l=log10(s1[i]/n1);if(!(fabs(l)<=fabs(x_))){x_=l;w_=i;}}gl+=snprintf(hg+gl,sizeof hg-gl,"%s%.3f@%.0f/%.3f/%.3f",gl?",":"",x_,rm[w_],log10(s1[9]/n1),log10(s1[10]/n1));nr_+=1;n1=0;for(int i=0;i<11;i++)s1[i]=0;}}}}
  double wr=0;int iw=0,ok=1;double lm[11];for(int i=0;i<11;i++){lm[i]=log10(sp[i]/ns);if(rm[i]<3*h)continue;if(!(fabs(lm[i])<=.1))ok=0;if(fabs(lm[i])>fabs(wr)){wr=lm[i];iw=i;}}
  double neg=0,fr_=0,nm=0;for(int p=0;p<N;p++)if(k[p]&&home[p]>=0){if(u[p]<0)neg-=mc*u[p];fr_+=!f[p];nm++;}
  printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f half=%.4f edge=%.4f lesser=%.4f free=%.5f stray=%.4f joins=%ld rested=%ld cross=%ld soft=%ld broken=%ld paid=%.3e warm=%.3e overdrawn=%.2e motion0=%.3e motion1=%.3e grav=%.3e out=%.3f h=%.3f lm=",RL,ok,wr,rm[iw],lm[9],lm[10],les/ns,fr_/nm,str/fabs(UG+kin()+UK[1]+UK[2]),joins,rested,cross,soft,nbrk,paid,warm,neg,Kin0,kin(),UG,lostm/(Mt+MB),h);
  for(int i=0;i<11;i++)printf("%s%.4f",i?",":"",lm[i]);printf(" r=");for(int i=0;i<11;i++)printf("%s%.1f",i?",":"",rm[i]);printf(" hist=%s reads=%s zs=%.1f far=%.4f\n",hs,hg,zS,farm/ns);
  if(tr>0)printf("seconds: move %.1f deposit %.1f gravity %.1f push %.1f force %.1f depth %.1f meet %.1f; grid %d x %d, newtons per push %.2f\n",tk[0],tk[1],tk[2],tk[3],tk[4],tk[5],tk[6],nr,nz,newtons/(T/dt)/(ONE?1:2));
  if(prof){FILE*g=fopen(prof,"w");for(int p=0;p<N;p++)if(home[p]>=0)fprintf(g,"%.3f %.3f %.2f %.2f %.2f %d %d %.4g %d\n",R[p],z[p]-zS,vR[p],vz[p],vp[p],k[p],f[p],u[p],home[p]);fclose(g);}
  return 0;}
