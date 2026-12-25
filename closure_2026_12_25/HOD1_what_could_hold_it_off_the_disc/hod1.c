/* HOD1: a copy with one law added: two calm parts that meet slower than a floor pass without loss (FL: 0 off). Floor^2 = V^2 + lam y + (C y / wb)^2, y the push's depth, mean of the two. BN 1: below the floor they bounce, no loss, direction at random. YC: a depth given by hand, tests only. */
/* FDS1: a galaxy with flat ordinary matter run forward in time under the law on record (one push for all calm charge, GWP14's meetings).
   Everything is the same all round the axis and the same above and below the plane: bits live at z >= 0, each stands for itself and its mirror image. Motion in three dimensions.
   Field solver and meetings after HOP4's hop4a.c. Units kpc, Gyr, Msun. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. */
#include <Accelerate/Accelerate.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
static const double G=4.49852e-6,KMS=1.022712,CM=2.0891e-10,FC=5.41,HUB=.674,OB=.0224;
static double A0,Y0=.08,EPS=.003,DEL=.0015,D0,E0,H0,OM,OL;
static uint64_t gs=88172645463325252ULL;static double rn(void){gs^=gs<<13;gs^=gs>>7;gs^=gs<<17;return (gs>>11)*(1./9007199254740992.);}
/* ---- expansion, threshold, gathering of the ordinary matter: as in the round program */
static double sc(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*sqrt(OL)*H0*t),2./3);}static double tofa(double a){return asinh(sqrt(OL/OM)*pow(a,1.5))/(1.5*sqrt(OL)*H0);}
static double Hof(double a){return H0*sqrt(OM/(a*a*a)+OL);}static double TG=3,TAU=1.5;static double wof(double t){double x=(t-TG)/TAU+.5;return x<=0?0:x>=1?1:x*x*(3-2*x);}
/* ---- grid: even steps in the middle, then growing */
static int nr,nz,n,kd,*tR,*tz;static double Rn[2000],zn[2000],hR=.3,hZ=.2;
static int axis(double*x,double h,double flat,double ext,double gr){int m=0;double q=0,d=h;while(1){x[m++]=q;if(q>=ext)break;if(q>=flat-1e-9)d*=gr;q+=d;}return m;}
static int*look(double*x,int m,double h){int k=(int)(x[m-1]/h)+2,*t=malloc(k*4);for(int q=0,i=0;q<k;q++){while(i<m-2&&q*h>=x[i+1])i++;t[q]=i;}return t;}
static inline int cR(double R){int i=tR[(int)(R/hR)];while(R>=Rn[i+1])i++;return i;}static inline int cz(double z){int j=tz[(int)(z/hZ)];while(z>=zn[j+1])j++;return j;}
/* ---- three laws: 0 the push, D(E) of the action; 1 gravity, D = E; 2 the state at rest, g mu(g), E - D(E) */
static inline void law(int L,double e,double*c1,double*c2,double*V){
  if(L==1){*c1=*c2=1;*V=.5*e*e;return;}
  if(L==2){double q=e/.08,s=q<1?q*q:1,mu=e/(1+e)-EPS*s;*c1=mu;*c2=mu+e/((1+e)*(1+e))-(q<1?2*EPS*s:0);*V=.5*e*e-e+log(1+e)-(q<1?EPS*e*e*s/4:EPS*(.08*.08/4+.5*(e*e-.08*.08)));return;}
  double q=sqrt(e*e+DEL*DEL);*c1=D0/q+EPS;*c2=D0*DEL*DEL/(q*q*q)+EPS;*V=D0*(q-DEL)+.5*EPS*e*e;if(e>E0){*c1+=(e/(1+e)-D0)/e;*c2+=1/((1+e)*(1+e));*V+=(e-E0)-log((1+e)/(1+E0))-D0*(e-E0);}}
static const double gp[2]={.21132486540518712,.78867513459481288};static double*AB,*GB;static int bnd(int i,int j){return i==nr-1||j==nz-1;}
static double field(const double*Y,double*g,double*ab,int L){double J=0;int ld=kd+1;if(g)memset(g,0,n*8);if(ab)memset(ab,0,(size_t)n*ld*8);const double ig=1/(4*M_PI*G);
  for(int j=0;j<nz-1;j++){double dz=zn[j+1]-zn[j];for(int i=0;i<nr-1;i++){double dR=Rn[i+1]-Rn[i];int a[4]={j*nr+i,j*nr+i+1,(j+1)*nr+i,(j+1)*nr+i+1};double y0=Y[a[0]],y1=Y[a[1]],y2=Y[a[2]],y3=Y[a[3]],K[4][4]={{0}},ge[4]={0};
    for(int s=0;s<2;s++)for(int t=0;t<2;t++){double S=gp[s],T=gp[t],w=4*M_PI*(Rn[i]+S*dR)*dR*dz*.25*ig;/* 4 pi: both sides of the plane */
      double r[4]={-(1-T)/dR,(1-T)/dR,-T/dR,T/dR},z[4]={-(1-S)/dz,-S/dz,(1-S)/dz,S/dz},gR=r[0]*y0+r[1]*y1+r[2]*y2+r[3]*y3,gz=z[0]*y0+z[1]*y1+z[2]*y2+z[3]*y3,c1,c2,V,g2=gR*gR+gz*gz;
      if(L==1){c1=c2=1;V=.5*g2;}else{law(L,sqrt(g2)/A0,&c1,&c2,&V);V*=A0*A0;}J+=w*V;if(g)for(int p=0;p<4;p++)ge[p]+=w*c1*(gR*r[p]+gz*z[p]);
      if(ab){double c=g2>0?(c2-c1)/g2:0,b[4];for(int p=0;p<4;p++)b[p]=gR*r[p]+gz*z[p];for(int p=0;p<4;p++)for(int q=0;q<=p;q++)K[p][q]+=w*(c1*(r[p]*r[q]+z[p]*z[q])+c*b[p]*b[q]);}}
    if(g)for(int p=0;p<4;p++)g[a[p]]+=ge[p];if(ab){int m=i*nz+j,o[4]={m,m+nz,m+1,m+nz+1};/* the matrix is numbered along z first: the narrower band */for(int p=0;p<4;p++)for(int q=0;q<=p;q++){int x=o[p],y=o[q];if(x<y){int t=x;x=y;y=t;}ab[(size_t)y*ld+x-y]+=K[p][q];}}}}
  if(ab)for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j)){int c=i*nz+j;for(int d=1;d<=kd;d++){ab[(size_t)c*ld+d]=0;if(c-d>=0)ab[(size_t)(c-d)*ld+d]=0;}ab[(size_t)c*ld]=1;}
  return J;}
static void fac(double*ab){int N_=n,k=kd,l=kd+1,info;dpbtrf_("L",&N_,&k,ab,&l,&info);if(info){printf("FACTOR %d\n",info);exit(4);}}
static void sol(double*ab,double*b){static double*q=0;if(!q)q=malloc(n*8);for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)q[i*nz+j]=b[j*nr+i];int N_=n,k=kd,l=kd+1,o=1,info;dpbtrs_("L",&N_,&k,&o,ab,&l,q,&N_,&info);for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)b[j*nr+i]=q[i*nz+j];}
static double dot(const double*a,const double*b){double s=0;for(int i=0;i<n;i++)s+=a[i]*b[i];return s;}static long newtons=0;static double lastdec=0;
/* lowest point of J = Int V - sum m Y from the last Y, edge values kept; returns -J */
static double solve(double*Y,const double*rho,int L,int itmax,double tol){static double*g=0,*d,*T;if(!g){g=malloc(n*8);d=malloc(n*8);T=malloc(n*8);}double J=0;
  for(int it=0;it<itmax;it++){J=field(Y,g,AB,L)-dot(rho,Y);for(int i=0;i<n;i++)d[i]=rho[i]-g[i];for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j))d[j*nr+i]=0;memcpy(T,d,n*8);fac(AB);sol(AB,d);newtons++;double dec=dot(T,d),a=1,Jn=J;memcpy(g,Y,n*8);
    for(int k=0;k<30;k++){for(int i=0;i<n;i++)Y[i]=g[i]+a*d[i];Jn=field(Y,0,0,L)-dot(rho,Y);if(Jn<=J-1e-4*a*dec+1e-12*fabs(J))break;a*=.5;}J=Jn;lastdec=dec/(fabs(J)+1e-30);if(lastdec<tol)break;}
  return -J;}
static double*PH,*Y,*rb,*rc,*rq,*tot,*b_,*vol;
static void gravity(double*P,const double*m){double M=0;for(int i=0;i<n;i++)M+=m[i];for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j))P[j*nr+i]=-G*M/sqrt(Rn[i]*Rn[i]+zn[j]*zn[j]);
  field(P,b_,0,1);for(int i=0;i<n;i++)b_[i]=-m[i]-b_[i];for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)if(bnd(i,j))b_[j*nr+i]=0;sol(GB,b_);for(int i=0;i<n;i++)P[i]+=b_[i];}
static void drop(double*h,double R,double z,double m){if(R>=Rn[nr-1]||z>=zn[nz-1])return;int i=cR(R),j=cz(z),c=j*nr+i;double a=(R-Rn[i])/(Rn[i+1]-Rn[i]),b=(z-zn[j])/(zn[j+1]-zn[j]);h[c]+=m*(1-a)*(1-b);h[c+1]+=m*a*(1-b);h[c+nr]+=m*(1-a)*b;h[c+nr+1]+=m*a*b;}
static double val(const double*Q,double R,double z){int i=cR(R),j=cz(z),c=j*nr+i;double a=(R-Rn[i])/(Rn[i+1]-Rn[i]),b=(z-zn[j])/(zn[j+1]-zn[j]);return (1-b)*((1-a)*Q[c]+a*Q[c+1])+b*((1-a)*Q[c+nr]+a*Q[c+nr+1]);}
/* pulls at MWF1's places: 0..10 down at 1.1 kpc, 11..13 inward in the plane; P is a potential (sign +1) or a depth (-1) */
#define NP 14
static double PR[NP],ERR[NP];static void pulls(const double*P,double sg,double*o){for(int k=0;k<11;k++)o[k]=sg*(val(P,PR[k],1.2)-val(P,PR[k],1.0))/.2;for(int k=11;k<NP;k++){double d=fmax(.3,.05*PR[k]);o[k]=sg*(val(P,PR[k]+d,0)-val(P,PR[k]-d,0))/(2*d);}}
static double lawr(double gN){double x=gN>0?sqrt(gN*A0)+gN:0;for(int k=0;k<60;k++){double c1,c2,V;law(2,x/A0,&c1,&c2,&V);x-=(c1*x-gN)/c2;if(x<1e-12)x=1e-12;}return x;}
static double lawy(double g){double y=g/A0;return .5*A0*(y+sqrt(y*y+4*y));}/* the galaxy law as the round program reads it */
/* ---- bits. f: calm; st: 0 still spreading, 1 has turned; in: on the grid */
static int N;static double mc;static double*R,*z,*vR,*vz,*vp,*u,*aR,*az;static signed char*f,*st,*in;static double WB2,KR,QQ=.15,warm=0,freed=0,dtm;static long soft=0,nbrk=0;
static double FLV=0,FLY=0,FLS=0,BN=0,YC=-1;static int FL=0;static long nfl=0;
typedef struct{float R,z;int p;}KP;static KP*kp;
static void leaf(int lo,int hi,double Ra,double Rb,double za,double zb){int m=hi-lo;if(m<2)return;double V=2*M_PI*(Rb*Rb-Ra*Ra)*(zb-za);if(V<=0)return;double q=.5*m*(m-1.)*KR*mc*dtm/V;if(q>200*m)q=200*m;long T=(long)q;if(rn()<q-T)T++;
  while(T-->0){int a=lo+(int)(rn()*m),b=lo+(int)(rn()*(m-1));if(b>=a)b++;int i=kp[a].p,j=kp[b].p;if(!f[i]&&!f[j])continue;double dR=vR[i]-vR[j],dz=vz[i]-vz[j],dp=vp[i]-vp[j],w2=dR*dR+dz*dz+dp*dp;
    if(w2>=WB2){nbrk++;if(f[i]){f[i]=0;freed+=mc*val(Y,R[i],z[i]);}if(f[j]){f[j]=0;freed+=mc*val(Y,R[j],z[j]);}continue;}if(!f[i]||!f[j])continue;
    if(FL){double yb=YC>0?YC:FLY<=0&&FLS<=0?0:.5*(fmax(val(Y,R[i],z[i]),0)+fmax(val(Y,R[j],z[j]),0)),cs=FLS*yb/sqrt(WB2);if(w2<FLV*FLV+FLY*yb+cs*cs){nfl++;
      if(BN>0){double a=.5*(vR[i]+vR[j]),b_=.5*(vz[i]+vz[j]),e=.5*(vp[i]+vp[j]),wh=.5*sqrt(w2),k=2*rn()-1,s=sqrt(1-k*k),ph=2*M_PI*rn(),x=wh*k,y=wh*s*cos(ph),q=wh*s*sin(ph);vR[i]=a+x;vR[j]=a-x;vz[i]=b_+y;vz[j]=b_-y;vp[i]=e+q;vp[j]=e-q;}continue;}}
    double h=.5*QQ,E=.25*QQ*(2-QQ)*w2;vR[i]-=h*dR;vz[i]-=h*dz;vp[i]-=h*dp;vR[j]+=h*dR;vz[j]+=h*dz;vp[j]+=h*dp;soft++;warm+=mc*E;}}
static void tree(int lo,int hi,double Ra,double Rb,double za,double zb){int m=hi-lo;if(m<=14){leaf(lo,hi,Ra,Rb,za,zb);return;}int ax=(zb-za)>(Rb-Ra),mid=lo+m/2,l=lo,r=hi-1;
#define KEY(s) (ax?kp[s].z:kp[s].R)
  while(l<r){float pv=KEY((l+r)/2);int i=l,j=r;while(i<=j){while(KEY(i)<pv)i++;while(KEY(j)>pv)j--;if(i<=j){KP t=kp[i];kp[i]=kp[j];kp[j]=t;i++;j--;}}if(mid<=j)r=j;else if(mid>=i)l=i;else break;}
  float a=-1e30;for(int s=lo;s<mid;s++)if(KEY(s)>a)a=KEY(s);double cut=.5*((double)a+KEY(mid));if(ax){tree(lo,mid,Ra,Rb,za,cut);tree(mid,hi,Ra,Rb,cut,zb);}else{tree(lo,mid,Ra,cut,za,zb);tree(mid,hi,cut,Rb,za,zb);}}
static void meet(double dt){int m=0;double Rx=0,zh=0;for(int p=0;p<N;p++)if(st[p]&&in[p]){kp[m].R=R[p];kp[m].z=z[p];kp[m++].p=p;if(R[p]>Rx)Rx=R[p];if(z[p]>zh)zh=z[p];}dtm=dt;if(m>1)tree(0,m,0,Rx*1.0001,0,zh*1.0001);}
static double AH,MB;static double hern(double x){double q=x/(x+AH);return MB*q*q;}
static double gau(void){return sqrt(-2*log(1-rn()))*cos(2*M_PI*rn());}static int cmpd(const void*a,const void*b){double x=*(double*)a-*(double*)b;return x<0?-1:x>0;}
#define NB 1500
int main(int c,char**v){double a0=9.3603e-11,K=500,wb=900,T0=3,T=0,dt=.0005,itm=40,seed=1,nc=1.2e5,rat=20,flat=1,rest=0,pushon=1,tr=0,ext=300,keep=1.15,JJ=.35,rf=12,zf=1.6,cad=.02,ref=0,outer=0,spin=0,gas=0,need=-1;char*sh=0,*mat=0,*dump=0;
  for(int i=1;i<c;i++){char*q=v[i],*e=strchr(q,'=');if(!e){printf("? %s\n",q);return 3;}double x=atof(e+1);int hit=0;
#define P(s,var) if(!strncmp(q,s "=",sizeof(s))){var=x;hit=1;}
#define W(s,var) if(!strncmp(q,s "=",sizeof(s))){var=e+1;hit=1;}
    P("a0",a0)P("k",K)P("q",QQ)P("wb",wb)P("t0",T0)P("t",T)P("dt",dt)P("seed",seed)P("nc",nc)P("rat",rat)P("flat",flat)P("rest",rest)P("push",pushon)P("tr",tr)P("ext",ext)P("hr",hR)P("hz",hZ)P("tg",TG)P("tau",TAU)P("keep",keep)P("cad",cad)P("ref",ref)P("outer",outer)P("spin",spin)P("itm",itm)P("fv",FLV)P("fy",FLY)P("fs",FLS)P("bn",BN)P("yc",YC)P("gas",gas)P("need",need)W("shells",sh)W("matter",mat)W("dump",dump)if(!hit){printf("unknown %s\n",q);return 3;}}
  A0=a0*3.15576e16*3.15576e16/3.08568e19;H0=100*HUB*3.15576e16/3.08568e19;OM=OB*(1+FC)/HUB/HUB;OL=1-OM;D0=Y0/(1+Y0);E0=D0/(1-D0);WB2=wb*KMS*wb*KMS;KR=K*CM*200*KMS;FLV*=KMS;if(YC>0)YC*=KMS*KMS;FL=FLV>0||FLY>0||FLS>0;if(T<=0)T=rest?T0+2:tofa(1);
  for(int i=0;i<(int)seed*7+20;i++)rn();gs^=(uint64_t)(seed*1e9);for(int i=0;i<20;i++)rn();
  if(gas>0){ /* HOD1: gas with one spread of speeds in a drum, one short step at a time: warmth against the textbook */
    N=20000;int cap=N+10;R=calloc(cap,8);z=calloc(cap,8);vR=calloc(cap,8);vz=calloc(cap,8);vp=calloc(cap,8);f=calloc(cap,1);st=calloc(cap,1);in=calloc(cap,1);kp=calloc(cap,sizeof*kp);double M=1e10,h=2e-4,S_=gas*KMS,RB=10,ZB=5,V=2*M_PI*RB*RB*ZB;mc=M/N;
    for(int t=0;t<3000;t++){for(int i=0;i<N;i++){R[i]=RB*sqrt(rn());z[i]=ZB*rn();vR[i]=S_*gau();vz[i]=S_*gau();vp[i]=S_*gau();f[i]=st[i]=in[i]=1;}meet(h);}
    double cs=YC>0?FLS*YC/sqrt(WB2):0,c2=FLV*FLV+(YC>0?FLY*YC:0)+cs*cs,x=c2/(2*S_*S_),q=sqrt(x/2),P5=erfc(q)+sqrt(2*x/M_PI)*exp(-x/2)*(1+x/3),all=.5*N*(N-1.)*KR*mc*h/V*3000*.25*QQ*(2-QQ)*mc*6*S_*S_;
    printf("GAS floor %.1f km/s warmth %.6e textbook %.6e ratio %.4f touches %ld passed %ld\n",sqrt(c2)/KMS,warm,all*P5,warm/(all*P5),soft,nfl);return 0;}
  double gr=1+.08*(outer?1:hR/.3),gz=1+.1*(outer?1:hZ/.2);/* outer=1: only the middle is finer */nr=axis(Rn,hR,rf,ext,gr);nz=axis(zn,hZ,zf,ext,gz);n=nr*nz;kd=nz+1;tR=look(Rn,nr,hR);tz=look(zn,nz,hZ);
#define VEC(x) x=calloc(n,8)
  VEC(PH);VEC(Y);VEC(rb);VEC(rc);VEC(rq);VEC(tot);VEC(b_);VEC(vol);AB=malloc((size_t)n*(kd+1)*8);GB=malloc((size_t)n*(kd+1)*8);field(PH,0,GB,1);fac(GB);
  for(int j=0;j<nz-1;j++)for(int i=0;i<nr-1;i++){double dR=Rn[i+1]-Rn[i],dz=zn[j+1]-zn[j];for(int s=0;s<2;s++)for(int t=0;t<2;t++){double S=gp[s],Q=gp[t],w=4*M_PI*(Rn[i]+S*dR)*dR*dz*.25;int a=j*nr+i;vol[a]+=w*(1-S)*(1-Q);vol[a+1]+=w*S*(1-Q);vol[a+nr]+=w*(1-S)*Q;vol[a+nr+1]+=w*S*Q;}}
  /* ordinary matter: MWF1's Milky Way ring by ring, or a round body of the same mass */
  static double mr[NB+1];double lr=log(2e3/.05)/NB;{FILE*g=fopen(mat,"r");double a,b,m;if(!g){printf("no matter\n");return 3;}while(fscanf(g,"%lf %lf %lf",&a,&b,&m)==3){MB+=m;if(flat){drop(rb,a,b,m);double r=sqrt(a*a+b*b);int k=(int)(log(r/.05)/lr);mr[k<0?0:k>=NB?NB-1:k]+=m;}}fclose(g);}
  AH=(MB<3e9?2.:MB<3e10?4.:MB<2e11?8.:11.)/(1+sqrt(2.));if(!flat)for(int s=0;s<4000;s++){double w=sqrt((s+.5)/4000),r=AH*w/(1-w);for(int t=0;t<64;t++){double x=(t+.5)/64;drop(rb,r*sqrt(1-x*x),r*x,MB/4000/64);}}
  double yR=Y0*Y0/(1+Y0),RL=1;for(int k=0;k<200;k++)RL=sqrt(G*hern(RL)/(A0*yR));
  /* the two references on this grid for the full ordinary matter */
  for(int k=0;k<11;k++){PR[k]=4.4+.5*k;ERR[k]=.03;}PR[11]=8.122;PR[12]=20;PR[13]=50;ERR[11]=.015;ERR[12]=.037;ERR[13]=.15;
  double*PN,*YT;VEC(PN);VEC(YT);gravity(PN,rb);double pN[NP],pF[NP],pO[NP];pulls(PN,1,pN);
  {double rx=sqrt(2)*Rn[nr-1]*1.3,acc=0;static double yb[4001];int m=4000;for(int k=m;k>0;k--){double r=rx*k/m,q=rx*(k-1)/m;yb[k]=acc;if(q>20)acc+=.5*(lawr(G*MB/(r*r))+lawr(G*MB/(q*q)))*(r-q);yb[k-1]=acc;}for(int j=0;j<nz;j++)for(int i=0;i<nr;i++){double r=sqrt(Rn[i]*Rn[i]+zn[j]*zn[j]),x=fmin(r/rx*m,m-1);int k=x;YT[j*nr+i]=yb[k]+(x-k)*(yb[k+1]-yb[k]);}
   solve(YT,rb,2,200,1e-13);pulls(YT,-1,pF);}
  for(int k=0;k<NP;k++){double zz=k<11?1.1:0,r=sqrt(PR[k]*PR[k]+zz*zz),M=0;if(flat){int q=(int)(log(r/.05)/lr);for(int s=0;s<q;s++)M+=mr[s];M+=mr[q]*(log(r/.05)/lr-q);}else M=hern(r);double gN=G*M/(r*r),e=lawr(gN)-gN;pO[k]=e*(k<11?zz:PR[k])/r;pF[k]-=pN[k];}
  if(ref||tr>0){printf("REF grid %d x %d; ordinary %.4e Msun, R %.1f; newton %.2e after %ld\n",nr,nz,MB,RL,lastdec,newtons);const char*nm[3]={"ordinary","flat","round"};for(int s=0;s<3;s++){printf("REF %s",nm[s]);for(int k=0;k<NP;k++){double x=(s==0?pN[k]:s==1?pF[k]+pN[k]:pO[k]+pN[k])/KMS/KMS;printf(" %.3f",k<11?x:sqrt(x*PR[k]));}printf("\n");}}
  if(ref)return 0;
  if(need>=0){ /* HOD1 part A2: cold charge of a given share of the flat shape, strength 1: its density, the push it makes, and the force still missing for rest. Lines: R z density hold_R hold_z ordinary_R ordinary_z gravity_R gravity_z */
    double rx=sqrt(2)*Rn[nr-1]*1.3,acc=0;static double cm_[4001];int m=4000;double*TT,*m_;VEC(TT);VEC(m_);
    #define BM(r_,o_) {double M_=0,x_=(r_);int q_=(int)(log(x_/.05)/lr);if(q_>=NB)q_=NB-1;for(int s_=0;s_<q_;s_++)M_+=mr[s_];if(q_>=0)M_+=mr[q_]*(log(x_/.05)/lr-q_);double gN_=G*M_/(x_*x_);o_=lawr(gN_)-gN_;}
    cm_[m]=0;for(int k=m;k>1;k--){double r=rx*k/m,q=rx*(k-1)/m,a_,b_2;BM(r,a_)BM(q,b_2)acc+=.5*(a_+b_2)*(r-q);cm_[k-1]=acc;}cm_[0]=acc+(cm_[1]-cm_[2]);
    for(int j=0;j<nz;j++)for(int i=0;i<nr;i++){double r=sqrt(Rn[i]*Rn[i]+zn[j]*zn[j]),x=fmin(r/rx*m,m-1);int k=x,a=j*nr+i;double yc=cm_[k]+(x-k)*(cm_[k+1]-cm_[k]);TT[a]=need*YT[a]+(1-need)*(yc-PN[a]);}
    field(TT,m_,0,1);D0=Y0/(1+Y0);E0=D0/(1-D0);double*src;VEC(src);for(int j=0;j<nz;j++)for(int i=0;i<nr;i++){int a=j*nr+i;double r=sqrt(Rn[i]*Rn[i]+zn[j]*zn[j]);src[a]=bnd(i,j)||r>RL?0:m_[a]-rb[a];}
    solve(Y,src,0,200,1e-12);for(int j=1;j<nz-1;j++)for(int i=1;i<nr-1;i++){if(Rn[i]>30||zn[j]>30)continue;int a=j*nr+i;double dR=Rn[i+1]-Rn[i-1],dz=zn[j+1]-zn[j-1],gR=(TT[a+1]-TT[a-1])/dR,gz_=(TT[a+nr]-TT[a-nr])/dz,eR=-(Y[a+1]-Y[a-1])/dR,ez=-(Y[a+nr]-Y[a-nr])/dz;
      printf("NEED %.3f %.3f %.5e %.4f %.4f %.4f %.4f %.4f %.4f\n",Rn[i],zn[j],src[a]/vol[a],-(gR+eR)/KMS/KMS,-(gz_+ez)/KMS/KMS,-(PN[a+1]-PN[a-1])/dR/KMS/KMS,-(PN[a+nr]-PN[a-nr])/dz/KMS/KMS,gR/KMS/KMS,gz_/KMS/KMS);}
    return 0;}
  /* the cold charge: the round program's shells broken into bits, or the flat state at rest */
  int cap=nc+5000;
#define AL(x) x=calloc(cap,sizeof*x)
  AL(R);AL(z);AL(vR);AL(vz);AL(vp);AL(u);AL(aR);AL(az);AL(f);AL(st);AL(in);AL(kp);
  if(rest){double*g=malloc(n*8),M=0;field(YT,g,0,1);for(int j=0;j<nz;j++)for(int i=0;i<nr;i++){int a=j*nr+i;double r=sqrt(Rn[i]*Rn[i]+zn[j]*zn[j]);g[a]=bnd(i,j)||r>.95*RL?0:fmax(0,g[a]-rb[a]);M+=g[a];}mc=M/nc;double carry=rn();
    for(int j=0;j<nz-1;j++)for(int i=0;i<nr-1;i++){int a=j*nr+i;carry+=g[a]/mc;while(carry>=1&&N<cap){carry-=1;double x,y,q;/* a place under the node's hat, weighted with the ring's size */
        do{q=rn()-rn();x=q<0?(i?Rn[i]+q*(Rn[i]-Rn[i-1]):-q*Rn[1]):Rn[i]+q*(Rn[i+1]-Rn[i]);}while(rn()*(Rn[i+1])>x);q=rn()-rn();y=q<0?(j?zn[j]+q*(zn[j]-zn[j-1]):-q*zn[1]):zn[j]+q*(zn[j+1]-zn[j]);R[N]=x+1e-9;z[N]=y;f[N]=st[N]=1;N++;}}free(g);}
  else{FILE*g=fopen(sh,"r");static double S[7][70000];int m=0;double M=0;if(!g){printf("no shells\n");return 3;}while(fscanf(g,"%lf %lf %lf %lf %lf %lf %lf",S[0]+m,S[1]+m,S[2]+m,S[3]+m,S[4]+m,S[5]+m,S[6]+m)==7){if(M+S[3][m]>keep*rat*MB)break;M+=S[3][m];m++;}fclose(g);mc=M/nc;double carry=rn();
    for(int i=0;i<m;i++){carry+=S[3][i]/mc;while(carry>=1&&N<cap){carry-=1;double a=2*rn()-1,s=sqrt(1-a*a),q=2*M_PI*rn(),r=S[0][i],vt=S[6][i]>0?S[2][i]/r:0;/* along r, along the meridian, round the axis */
        double vr=S[1][i],vm=vt*cos(q);R[N]=r*s+1e-9;z[N]=r*a;vR[N]=vr*s-vm*a;vz[N]=vr*a+vm*s;vp[N]=vt*sin(q);if(spin>0&&rn()<spin)vp[N]=fabs(vp[N]);/* this share of the bits goes round the same way */if(z[N]<0){z[N]=-z[N];vz[N]=-vz[N];}f[N]=S[4][i]>0;u[N]=0;st[N]=S[6][i]>0;N++;}}}
  double Ro=Rn[nr-1]*.999,zo=zn[nz-1]*.999,rin=fmin(Ro,zo);static double hb[NB+1],hc[NB+1];double lo=log(1e4/50.)/NB;
  double t=T0,UK=0,Ein=0,stray=0,UG=0,win[NP]={0},last[NP]={0};int nw=0,nl=0;double*PA;VEC(PA);double nx=T0,nt=T0;long steps=0,bad=0;double wdec=0;double sh_[40]={0};int ns_=0;double nextw=T0+1;static double mg[11],me[11];int nm_=0;double rm[11];for(int i=0;i<10;i++)rm[i]=2*pow(RL/4,i/9.);rm[10]=RL;
  double sz[2]={0},sR[2]={0},sv[2]={0},vm[2]={0},hz_[2]={0},cf=0,ct=0;long sn[2]={0};int nh=0;
  for(int first=1;;first=0){
    if(!first){for(int p=0;p<N;p++){vR[p]+=.5*dt*aR[p];vz[p]+=.5*dt*az[p];double x=R[p]+dt*vR[p],y=dt*vp[p],r=sqrt(x*x+y*y)+1e-12,a=(vR[p]*x+vp[p]*y)/r,b=(vp[p]*x-vR[p]*y)/r;R[p]=r;vR[p]=a;vp[p]=b;z[p]+=dt*vz[p];if(z[p]<0){z[p]=-z[p];vz[p]=-vz[p];}}t+=dt;steps++;}
    double a=rest?1:sc(t),w=rest?1:wof(t),mean=rest?0:.5*H0*H0/(a*a*a),lam=rest?0:OL*H0*H0-w*OM/(1+FC)*mean,cg=1+(1-w)/FC,bg=mean*OM*FC/(1+FC)*3/(4*M_PI*G);D0=Y0/(1+Y0)*(rest?1:Hof(a)/H0);E0=D0/(1-D0);
    memset(rc,0,n*8);memset(rq,0,n*8);memset(hb,0,sizeof hb);double Min=0;for(int p=0;p<N;p++){in[p]=R[p]<Ro&&z[p]<zo;if(in[p]){int i=cR(R[p]),j=cz(z[p]),k=j*nr+i;double x=(R[p]-Rn[i])/(Rn[i+1]-Rn[i]),y=(z[p]-zn[j])/(zn[j+1]-zn[j]),q[4]={mc*(1-x)*(1-y),mc*x*(1-y),mc*(1-x)*y,mc*x*y};rc[k]+=q[0];rc[k+1]+=q[1];rc[k+nr]+=q[2];rc[k+nr+1]+=q[3];if(f[p]){rq[k]+=q[0];rq[k+1]+=q[1];rq[k+nr]+=q[2];rq[k+nr+1]+=q[3];}Min+=mc;}
      else{double r=sqrt(R[p]*R[p]+z[p]*z[p]);int k=(int)(log(r/50.)/lo);hb[k<0?0:k>=NB?NB-1:k]+=mc;}}
    hc[0]=Min;for(int k=0;k<NB;k++)hc[k+1]=hc[k]+hb[k];
    for(int i=0;i<n;i++){tot[i]=cg*rc[i]+w*rb[i];rq[i]-=bg*vol[i];}gravity(PH,tot);if(pushon)UK=solve(Y,rq,0,first?200:itm,first?1e-12:1e-7);if(pushon&&!first){if(lastdec>1e-7)bad++;if(lastdec>wdec)wdec=lastdec;}
    for(int p=0;p<N;p++){double r=sqrt(R[p]*R[p]+z[p]*z[p]);if(in[p]){int i=cR(R[p]),j=cz(z[p]),k=j*nr+i;double x=(R[p]-Rn[i])/(Rn[i+1]-Rn[i]),y=(z[p]-zn[j])/(zn[j+1]-zn[j]),iR=1/(Rn[i+1]-Rn[i]),iz=1/(zn[j+1]-zn[j]);const double*Q=PH;double gR=((1-y)*(Q[k+1]-Q[k])+y*(Q[k+nr+1]-Q[k+nr]))*iR,gz_=((1-x)*(Q[k+nr]-Q[k])+x*(Q[k+nr+1]-Q[k+1]))*iz;
        if(f[p]&&pushon){Q=Y;gR+=((1-y)*(Q[k+1]-Q[k])+y*(Q[k+nr+1]-Q[k+nr]))*iR;gz_+=((1-x)*(Q[k+nr]-Q[k])+x*(Q[k+nr+1]-Q[k+1]))*iz;}aR[p]=lam*R[p]-gR;az[p]=lam*z[p]-gz_;}
      else{double x=log(r/50.)/lo;int k=x<0?0:x>=NB?NB-1:(int)x;double M=cg*(hc[k]+(x-k)*hb[k])+w*MB,g=G*M/(r*r*r)-lam;aR[p]=-g*R[p];az[p]=-g*z[p];}
      if(!first){vR[p]+=.5*dt*aR[p];vz[p]+=.5*dt*az[p];if(!st[p]&&(R[p]*vR[p]+z[p]*vz[p])<0){/* turns round: the round program's sideways push, any direction */st[p]=1;double k_=log(r/50.)/lo,M=in[p]?0:cg*(hc[(int)k_])+w*MB;if(in[p])M=cg*Min+w*MB;double vt=JJ*sqrt(G*M/r),q=2*M_PI*rn(),s=R[p]/r,e=z[p]/r,vm_=vt*cos(q);double sq=sin(q);if(spin>0&&rn()<spin)sq=fabs(sq);vR[p]-=vm_*e;vz[p]+=vm_*s;vp[p]+=vt*sq;}}}
    if(rest){double k_=0;for(int p=0;p<N;p++)k_+=.5*mc*(vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p]);UG=.5*dot(tot,PH);double e=k_+UG+UK+warm+freed;if(first)Ein=e;if(fabs(e-Ein)>fabs(stray))stray=e-Ein;}
    if(t>=nx-1e-9){nx+=cad;double q[NP];pulls(PH,1,q);for(int k=0;k<NP;k++)win[k]+=q[k]-w*pN[k];nw++;if(t>=T-1-1e-9){for(int k=0;k<NP;k++)last[k]+=q[k]-w*pN[k];nl++;for(int i=0;i<n;i++)PA[i]+=PH[i];
        for(int p=0;p<N;p++){if(!in[p]||!st[p])continue;double r=sqrt(R[p]*R[p]+z[p]*z[p]);if(r<RL){ct++;cf+=f[p];}int s=fabs(R[p]-8)<1?0:fabs(R[p]-20)<2?1:-1;if(s>=0&&f[p]&&z[p]<3){sn[s]++;sz[s]+=vz[p]*vz[p];sR[s]+=vR[p]*vR[p];sv[s]+=vp[p]*vp[p];vm[s]+=vp[p];}}
        for(int s=0;s<2;s++){static double zz[400000];int m=0;for(int p=0;p<N&&m<400000;p++)if(in[p]&&st[p]&&fabs(R[p]-(s?20:8))<(s?2:1)&&z[p]<(s?20:8))zz[m++]=z[p];if(m>4){qsort(zz,m,8,cmpd);hz_[s]+=zz[m/2];}}nh++;
        for(int i=0;i<11;i++){double M=0;for(int p=0;p<N;p++)M+=R[p]*R[p]+z[p]*z[p]<rm[i]*rm[i];me[i]+=M*mc;}nm_++;}}
#define FIT(D,nn,s_,a_,s1_) {double AA=0,BB=0,AB_=0,AD=0,BD=0;for(int k=0;k<NP;k++){double w_=1/(ERR[k]*(pF[k]+pN[k]));w_*=w_;double x=pO[k],y=pF[k],d=(D)[k]/(nn);AA+=w_*x*x;BB+=w_*y*y;AB_+=w_*x*y;AD+=w_*x*d;BD+=w_*y*d;}double q=AA*BB-AB_*AB_,A=(AD*BB-BD*AB_)/q,B=(BD*AA-AD*AB_)/q;a_=A+B;s_=B/a_;double n_=0,m_=0;for(int k=0;k<NP;k++){double w_=1/(ERR[k]*(pF[k]+pN[k]));w_*=w_;n_+=w_*(pF[k]-pO[k])*((D)[k]/(nn)-pO[k]);m_+=w_*(pF[k]-pO[k])*(pF[k]-pO[k]);}s1_=n_/m_;}
    if(t>=nextw-1e-9||t>=T-1e-9){double s,b,s1;FIT(win,nw,s,b,s1);if(ns_<40)sh_[ns_++]=s;if(tr>0)printf("  t %.2f share %.3f strength %.3f (strength 1: %.3f) at the Sun %.1f km/s; soft %ld broken %ld newtons/step %.2f unsolved %ld worst %.0e stray %.2e\n",t,s,b,s1,sqrt((win[11]/nw+w*pN[11])*PR[11])/KMS,soft,nbrk,newtons/(steps+1.),bad,wdec,stray),fflush(stdout);nextw+=1;nw=0;memset(win,0,sizeof win);}
    if(t>=T-1e-9)break;if(K>0)meet(dt);}
  double s,b,s1;FIT(last,nl,s,b,s1);double res=0;for(int k=0;k<NP;k++){double m=b*((1-s)*pO[k]+s*pF[k]),e=(last[k]/nl-m)/(ERR[k]*(pF[k]+pN[k]));res+=e*e;}
  printf("RUN flat=%d share=%.4f strength=%.4f share1=%.4f misfit=%.2f calm=%.4f broken=%ld soft=%ld unsolved=%ld worst=%.1e stray=%.5f V8=%.1f V20=%.1f V50=%.1f flatV8=%.1f flatV20=%.1f roundV8=%.1f roundV20=%.1f",(int)flat,s,b,s1,res,cf/fmax(ct,1),nbrk,soft,bad,wdec,stray/fabs(UG+UK+1e-30),
    sqrt((last[11]/nl+pN[11])*PR[11])/KMS,sqrt((last[12]/nl+pN[12])*PR[12])/KMS,sqrt((last[13]/nl+pN[13])*PR[13])/KMS,sqrt((pF[11]+pN[11])*PR[11])/KMS,sqrt((pF[12]+pN[12])*PR[12])/KMS,sqrt((pO[11]+pN[11])*PR[11])/KMS,sqrt((pO[12]+pN[12])*PR[12])/KMS);
  for(int q=0;q<2;q++)printf(" half%d=%.3f sz%d=%.1f sR%d=%.1f sp%d=%.1f vp%d=%.1f n%d=%ld",q?20:8,hz_[q]/fmax(nh,1),q?20:8,sqrt(sz[q]/fmax(sn[q],1))/KMS,q?20:8,sqrt(sR[q]/fmax(sn[q],1))/KMS,q?20:8,sqrt(sv[q]/fmax(sn[q],1))/KMS,q?20:8,vm[q]/fmax(sn[q],1)/KMS,q?20:8,sn[q]/(nh>0?nh:1));
  printf(" hist=");for(int k=0;k<ns_;k++)printf("%s%.3f",k?",":"",sh_[k]);printf(" cold=");for(int k=0;k<NP;k++)printf("%s%.2f",k?",":"",last[k]/nl/KMS/KMS);
  if(!flat){printf(" lm=");for(int i=0;i<11;i++){double M=me[i]/nm_+hern(rm[i]);printf("%s%.4f",i?",":"",log10(G*M/(rm[i]*rm[i])/lawy(G*hern(rm[i])/(rm[i]*rm[i]))));}printf(" r=");for(int i=0;i<11;i++)printf("%s%.1f",i?",":"",rm[i]);}printf("\n");
  if(dump){FILE*g=fopen(dump,"w");for(int j=0;j<nz;j++)for(int i=0;i<nr;i++)fprintf(g,"%g %g %.8g %.8g\n",Rn[i],zn[j],PA[j*nr+i]/nl,PN[j*nr+i]);fclose(g);}
  return 0;}
