// shells of cold and ordinary matter round one centre, with crossing. Units: Mpc, 1/H0, mass = G M/(H0^2 Mpc^3)
#include <math.h>
#include <stdlib.h>
#define NR 100
static double tab(const double*T,double L,double l0,double dl,int nt,double slope){double f=(L-l0)/dl;if(f<=0)return T[0]*exp(slope*(L-l0));if(f>=nt-1)return T[nt-1];int i=(int)f;f-=i;return (1-f)*T[i]+f*T[i+1];}
typedef struct{int on;double X,al;const double*e,*I,*inv;double le0,de;int ne;double emax;}Term;   // al = a0 in Mpc H0^2
static double L0,DL;static int NT;
// state: r,v,m (sorted by r each call), b flag (1 ordinary), out: inward pull g
static void force(int n,const double*r,const double*m,const char*b,int nsp,double t_rhob,const Term*T1,const Term*T2,double eps,int big,double*g){
  static double cM[200000],cB[200000];double M=0,B=0;for(int i=0;i<n;i++){cM[i]=M+m[i]/2;M+=m[i];if(b[i]){cB[i]=B+m[i]/2;B+=m[i];}else cB[i]=B;}
  const double fb=0.0493/0.315,FP=4*M_PI/3;double rho=t_rhob;            // mean of all matter, G rho/H0^2
  for(int i=0;i<n;i++){double q=r[i]*r[i]+eps*eps;g[i]=cM[i]*r[i]/(q*sqrt(q));}
  if(!T1->on&&!T2->on)return;
  // ladder
  double lo=log(eps*.7),hi=log(r[n-1]*.95),dl=(hi-lo)/(NR-1),R=r[n-1];static double rj[NR],MM[NR],MB[NR],S[2][NR],Q[2][NR];int k=0;
  for(int j=0;j<NR;j++){rj[j]=exp(lo+j*dl);while(k<n&&r[k]<rj[j])k++;double f,a,c;if(k==0){f=rj[j]/r[0];f=f*f*f;a=cM[0]*f;c=cB[0]*f;}else{f=(rj[j]-r[k-1])/(r[k]-r[k-1]+1e-300);a=cM[k-1]+f*(cM[k]-cM[k-1]);c=cB[k-1]+f*(cB[k]-cB[k-1]);}MM[j]=a;MB[j]=c;}
  // bins for the blurred sums: shells gathered on a fine grid in ln r
  enum{NB=350};static double bm[2][NB],bq[2][NB];double blo=log(eps*.03),bdl=(log(R)+1e-9-blo)/NB;for(int j=0;j<NB;j++)bm[0][j]=bm[1][j]=bq[0][j]=bq[1][j]=0;
  for(int i=0;i<n;i++){int j=(int)((log(r[i]+1e-300)-blo)/bdl);if(j<0)j=0;if(j>=NB)j=NB-1;bm[0][j]+=m[i];bq[0][j]+=m[i]*r[i]*r[i];if(b[i]){bm[1][j]+=m[i];bq[1][j]+=m[i]*r[i]*r[i];}}
  static double br[2][NB];for(int c=0;c<2;c++)for(int j=0;j<NB;j++)br[c][j]=bm[c][j]>0?bq[c][j]/bm[c][j]:0;
  for(int j=0;j<NR;j++){double s=rj[j]*rj[j]/3,n0=pow(2*M_PI*s,-1.5);for(int c=0;c<2;c++){double a=0,q=0,hs=.5/s,ts=1/(3*s);for(int i=0;i<NB;i++){if(br[c][i]>70*s)break;if(bm[c][i]==0)continue;double w=bm[c][i]*exp(-br[c][i]*hs);a+=w;q+=w*(1-br[c][i]*ts);}
      double x=R/sqrt(2*s),rm=c?rho*fb:rho;S[c][j]=n0*a+rm*(erfc(x)+2*x/sqrt(M_PI)*exp(-x*x));Q[c][j]=n0*q-rm*FP*R*R*R*n0*exp(-x*x);}}
  static double A2[NR],A1[NR],AC[NR],W2[NR],W1[NR],SN[NR];for(int j=0;j<NR;j++)SN[j]=1.5*pow(2*M_PI*rj[j]*rj[j]/3,-1.5)*rj[j]*dl;
  for(int j=0;j<NR;j++){double r2=rj[j]*rj[j],r3=r2*rj[j],mt=MM[j]-FP*rho*r3,mb=MB[j]-FP*rho*fb*r3,mc=mt-mb;A2[j]=A1[j]=AC[j]=W2[j]=W1[j]=0;
    if(T2->on&&mt>0&&Q[0][j]>0){double D=pow(Q[0][j]/(S[0][j]+T2->X*rho),1.5),L=log(mt/(r2*T2->al));A2[j]=D*T2->al*tab(T2->e,L,L0,DL,NT,.5);W2[j]=D*T2->al*T2->al*r2*tab(T2->I,L,L0,DL,NT,1.5);}
    if(T1->on&&mb>0&&Q[1][j]>0){double D=pow(Q[1][j]/(S[1][j]+T1->X*rho*fb),1.5),L=log(mb/(r2*T1->al)),e=tab(T1->e,L,L0,DL,NT,.5),I=tab(T1->I,L,L0,DL,NT,1.5),y=exp(L),c=mc>0?mc/(r2*T1->al):0,y1=0,I1=0;
      if(c>=e)continue;if(c>0){double lc=log(c),f=(lc-T1->le0)/T1->de,L1;if(f<=0)L1=T1->inv[0]+2*(lc-T1->le0);else{if(f>T1->ne-1.001)f=T1->ne-1.001;int i=(int)f;f-=i;L1=(1-f)*T1->inv[i]+f*T1->inv[i+1];}y1=exp(L1);I1=tab(T1->I,L1,L0,DL,NT,1.5);}
      A1[j]=D*T1->al*(e-c);AC[j]=D*T1->al*(y-y1);double w=I-I1-c*(y-y1);W1[j]=w>0?D*T1->al*T1->al*r2*w:0;}}
  if(big){for(int j=0;j<NR;j++){if(A1[j]>A2[j])A2[j]=0;else A1[j]=0;}}      // "larger of the two", for ordinary matter; no variation of its own
  // the centre factor's push, on the ladder
  static double P2[NR],P1[NR];for(int i=0;i<NR;i++){double a=0,c=0,x=rj[i],x2=x*x;for(int j=0;j<NR;j++){if(W2[j]==0&&W1[j]==0)continue;double s=rj[j]*rj[j]/3;if(x2>80*s)continue;double w=SN[j]*(x/s)*exp(-x2/(2*s)),t=5./3-x2/(3*s);
      if(W2[j]>0)a+=W2[j]*w*(t/Q[0][j]-1/(S[0][j]+T2->X*rho));if(W1[j]>0)c+=W1[j]*w*(t/Q[1][j]-1/(S[1][j]+T1->X*rho*fb));}P2[i]=a;P1[i]=c;}
  for(int i=0;i<n;i++){double f=(log(r[i]+1e-300)-lo)/dl,w;int j;if(f<0){double u=r[i]/rj[0];g[i]+=u*(A2[0]+P2[0]+(b[i]?A1[0]+P1[0]:-AC[0]));continue;}if(f>NR-1.001)f=NR-1.001;j=(int)f;w=f-j;
#define IP(A) ((1-w)*A[j]+w*A[j+1])
    g[i]+=IP(A2)+IP(P2)+(b[i]?IP(A1)+IP(P1):-IP(AC));}
}
static void sortr(int n,double*r,double*v,double*m,double*L,double*rt,char*b,int*id){for(int i=1;i<n;i++){if(r[i]>=r[i-1])continue;double a=r[i],c=v[i],d=m[i],e=L[i],f=rt[i];char g=b[i];int h=id[i],j=i-1;while(j>=0&&r[j]>a){r[j+1]=r[j];v[j+1]=v[j];m[j+1]=m[j];L[j+1]=L[j];rt[j+1]=rt[j];b[j+1]=b[j];id[j+1]=id[j];j--;}r[j+1]=a;v[j+1]=c;m[j+1]=d;L[j+1]=e;rt[j+1]=f;b[j+1]=g;id[j+1]=h;}}
// integrates from a0 to a1. tin[id]: scale factor of first fall to 0.3 of the largest radius. rec: at each of nz scale factors az: M200c, r200c, ordinary mass inside. stop: id of a shell; stops when it has fallen in
int run(int n,double*r,double*v,double*m,char*b,double ai,double a1,double OmL,double Omm,const Term*T1,const Term*T2,double eps_com,double eps_max,double j2,double eta,int big,double l0,double dl,int nt,int nz,const double*az,double*rec,double*tin,int stop,int*steps){
  L0=l0;DL=dl;NT=nt;double a=ai,*L=calloc(n,8),*rt=calloc(n,8),*g=malloc(8*n);int*id=malloc(4*n);for(int i=0;i<n;i++){id[i]=i;tin[i]=0;}int iz=0,st=0;const double G8=3/(8*M_PI);
#define EPS (eps_com*a<eps_max?eps_com*a:eps_max)
  force(n,r,m,b,0,G8*Omm/(a*a*a),T1,T2,EPS,big,g);
  while(a<a1*(1-1e-12)&&st<400000){double H=sqrt(Omm/(a*a*a)+OmL),dt=.02/H;for(int i=0;i<n;i++){double q=eta*sqrt((r[i]+EPS*.3)/(fabs(g[i])+1e-300));if(q<dt)dt=q;}
    double lim=iz<nz?az[iz]:a1;double da=a*H*dt,an=a+da;if(an>lim){an=lim;}
    {double am=.5*(a+an);dt=(an-a)/(am*sqrt(Omm/(am*am*am)+OmL));}
    for(int i=0;i<n;i++){double x=r[i];v[i]+=.5*dt*(-g[i]+OmL*x+L[i]/(x*x*x+1e-6*EPS*EPS*EPS));}
    for(int i=0;i<n;i++){double o=v[i];r[i]+=dt*v[i];if(r[i]<1e-3*EPS){r[i]=2e-3*EPS-r[i];if(r[i]<1e-3*EPS)r[i]=1e-3*EPS;v[i]=fabs(o);}}
    a=an;sortr(n,r,v,m,L,rt,b,id);force(n,r,m,b,0,G8*Omm/(a*a*a),T1,T2,EPS,big,g);
    int done=0;for(int i=0;i<n;i++){double x=r[i],o=v[i];v[i]+=.5*dt*(-g[i]+OmL*x+L[i]/(x*x*x+1e-6*EPS*EPS*EPS));if(rt[i]==0&&v[i]<0){rt[i]=x;L[i]=j2*g[i]*x*x*x;}if(tin[id[i]]==0&&rt[i]>0&&x<.3*rt[i]){tin[id[i]]=a;if(id[i]==stop)done=1;}}
    st++;
    while(iz<nz&&a>=az[iz]*(1-1e-12)){double rc=G8*(Omm/(a*a*a)+OmL)*200*4*M_PI/3,M=0,B=0,R2=0,MO=0,BO=0;for(int i=0;i<n;i++){M+=m[i];if(b[i])B+=m[i];if(i>5&&M>rc*r[i]*r[i]*r[i]){MO=M;BO=B;R2=r[i];}}rec[3*iz]=MO;rec[3*iz+1]=R2;rec[3*iz+2]=BO;iz++;}
    if(done){break;}}
  *steps=st;free(L);free(rt);free(g);free(id);return a>=a1*(1-1e-12)?0:1;}
// pull of a given set of shells, for controls
void pull(int n,const double*r,const double*m,const char*b,double rho,const Term*T1,const Term*T2,double eps,double l0,double dl,int nt,double*g){L0=l0;DL=dl;NT=nt;force(n,r,m,b,0,rho,T1,T2,eps,0,g);}
