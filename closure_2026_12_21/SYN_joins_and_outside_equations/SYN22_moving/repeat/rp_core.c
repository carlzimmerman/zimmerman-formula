// blind repeat of SYN22: two round bodies, each a sum of Gaussians, on an axis. Body 0 centre at z=0, body 1 at z=d.
// U_extra = -Int ds Sum_p F D, F = G rho^2 s^1.5 E(u), u = G rho sqrt(s)/a0, D = -s^3 det H / rho^3 at each maximum.
#include <math.h>
#include <stdlib.h>
#define PI 3.14159265358979323846
typedef struct {int n[2]; const double *m[2],*v[2]; double d,G,a0; const double *le,*ne; double lu0,dlu; int nu; int noshift;} P;
typedef struct {double f,f1,f2,f3,hx,t1; double b[2][6];} J;
static void jet(const P*q,double z,double s,J*o){
  double *t=(double*)o; for(int i=0;i<18;i++)t[i]=0;
  for(int k=0;k<2;k++){double x=z-(k?q->d:0); for(int i=0;i<q->n[k];i++){double S=s+q->v[k][i],e=x*x/2/S; if(e>700)continue;
    double g=q->m[k][i]*pow(2*PI*S,-1.5)*exp(-e),y=x/S; double*b=o->b[k];
    b[0]+=g; b[1]-=y*g; b[2]+=(y*y-1/S)*g; b[3]+=(-y*y*y+3*y/S)*g; b[4]-=g/S; b[5]+=y/S*g;}
  }
  o->f=o->b[0][0]+o->b[1][0];o->f1=o->b[0][1]+o->b[1][1];o->f2=o->b[0][2]+o->b[1][2];o->f3=o->b[0][3]+o->b[1][3];o->hx=o->b[0][4]+o->b[1][4];o->t1=o->b[0][5]+o->b[1][5];
}
static double vmin(const P*q,int k){double v=1e300;for(int i=0;i<q->n[k];i++)if(q->v[k][i]<v)v=q->v[k][i];return v;}
static double polish(const P*q,double a,double b,double s){ // f1(a)>0>f1(b)
  J j; double z=.5*(a+b); for(int i=0;i<200;i++){jet(q,z,s,&j); if(j.f1>0)a=z;else b=z; double zn=j.f2<0?z-j.f1/j.f2:a-1; if(!(zn>a&&zn<b))zn=.5*(a+b); if(fabs(zn-z)<1e-15*(q->d+1)||b-a<1e-15*(q->d+1)){z=zn;break;} z=zn;} return z;}
static double primary(const P*q,double s){ // first maximum met going from body 0 towards body 1
  J j; double h=.2*sqrt(s+vmin(q,0)),a=0,b; jet(q,0,s,&j); if(j.f1<=0)return 0; for(;;){b=a+h; if(b>q->d)b=q->d; jet(q,b,s,&j); if(j.f1<=0||b>=q->d)break; a=b;} return polish(q,a,b,s);}
// largest f1 left of body 1; returns 1 if a turning point of f1 exists
static int infl(const P*q,double s,double*zi,double*val){
  J j; double h=.1*sqrt(s+vmin(q,1)),b=q->d,a; jet(q,b,s,&j); if(j.f2>=0)return 0;
  for(;;){a=b-h; if(a<0)return 0; jet(q,a,s,&j); if(j.f2>0)break; b=a;}
  for(int i=0;i<100;i++){double z=.5*(a+b); jet(q,z,s,&j); if(j.f2>0)a=z;else b=z; if(b-a<1e-15*(q->d+1))break;}
  *zi=.5*(a+b); jet(q,*zi,s,&j); *val=j.f1; return 1;}
static int has(const P*q,double s,double*zi){double v;return infl(q,s,zi,&v)&&v>0;}
double sstar(const P*q){ double z,a=1e-9*q->d*q->d,b=4*q->d*q->d; if(!has(q,a,&z))return 0; 
  for(int i=0;i<200;i++){double c=sqrt(a*b); if(has(q,c,&z))a=c;else b=c; if(b/a-1<3e-16)break;} return a;}
static double GX[16],GW[16]; static int NG=0;
static void gl(int n){ if(NG==n)return; for(int i=0;i<n;i++){double x=cos(PI*(i+.75)/(n+.5)),p0,p1,pp; for(int k=0;k<100;k++){p0=1;p1=x;for(int m=2;m<=n;m++){double p2=((2*m-1)*x*p1-(m-1)*p0)/m;p0=p1;p1=p2;} pp=n*(x*p1-p0)/(x*x-1); double dx=p1/pp; x-=dx; if(fabs(dx)<1e-16)break;} GX[i]=x;GW[i]=2/((1-x*x)*pp*pp);} NG=n;}
// node row: s,z,A(=ds F D),n,rho,Hx,Hz,T1,T3, forces on body 0 and 1 along z, C0,Cx,Cz,C1, branch
#define NC 16
static void node(const P*q,double s,double ds,double z,int br,double*r){
  J j; jet(q,z,s,&j); double u=q->G*j.f*sqrt(s)/q->a0,x=(log(u)-q->lu0)/q->dlu; int i=(int)x; if(i<0)i=0; if(i>q->nu-2)i=q->nu-2; x-=i;
  double le=q->le[i]*(1-x)+q->le[i+1]*x,n=q->ne[i]*(1-x)+q->ne[i+1]*x; if(x<0||x>1){}
  double F=q->G*j.f*j.f*pow(s,1.5)*exp(le),D=-s*s*s*j.hx*j.hx*j.f2/(j.f*j.f*j.f),A=ds*F*D; if(!(D>0))A=0;
  double H=j.f2,X=j.hx; r[0]=s;r[1]=z;r[2]=A;r[3]=n;r[4]=j.f;r[5]=X;r[6]=H;r[7]=j.t1;r[8]=j.f3;
  double hz=H; int sh=!q->noshift; double sp=sh?(j.f3/hz+2*j.t1/X):0;
  for(int k=0;k<2;k++){double*b=j.b[k]; double dl=(n-3)/j.f*(-b[1])-b[3]/hz-2*b[5]/X+sp*b[2]/hz; r[9+k]=A*dl;}
  r[11]=(n-3)/j.f-(2/X+1/hz)/s; r[12]=1/(s*s*X); r[13]=1/(s*s*hz); r[14]=sp/(s*hz); r[15]=br;}
// dens: panels per e-fold. returns node count
int nodes(const P*q,double slo,double shi,double dens,int ng,double*out,int nmax,double*sst){
  gl(ng); int c=0; double S=sstar(q); *sst=S; double cuts[4]; int nc=0; cuts[nc++]=log(slo); if(S>slo&&S<shi){cuts[nc++]=log(S);} cuts[nc++]=log(shi);
  for(int k=0;k+1<nc;k++){double a=cuts[k],b=cuts[k+1]; int m=(int)ceil((b-a)*dens); for(int p=0;p<m;p++)for(int i=0;i<ng;i++){ if(c>=nmax)return -1;
     double w=(b-a)/m,l=a+w*(p+.5+.5*GX[i]),s=exp(l); node(q,s,s*w*.5*GW[i],primary(q,s),0,out+NC*c);c++;}}
  if(S>slo){ double top=S/4; if(top>slo){double a=log(slo),b=log(top); int m=(int)ceil((b-a)*dens); for(int p=0;p<m;p++)for(int i=0;i<ng;i++){ if(c>=nmax)return -1;
        double w=(b-a)/m,s=exp(a+w*(p+.5+.5*GX[i])),zi; if(!has(q,s,&zi))continue; node(q,s,s*w*.5*GW[i],polish(q,zi,q->d,s),1,out+NC*c);c++;}} else top=slo;
     double T=sqrt(S-top); int m=2; for(int p=0;p<m;p++)for(int i=0;i<ng;i++){ if(c>=nmax)return -1; double t=T*(p+.5+.5*GX[i])/m,s=S-t*t,zi; if(!has(q,s,&zi))continue; node(q,s,2*t*T/m*.5*GW[i],polish(q,zi,q->d,s),1,out+NC*c);c++;}}
  return c;}
// extra pull at points x (relative to body 0), axis unit e
void pull(const double*nd,int n,const double*e,const double*x,int N,double*a){
  double*w=malloc(sizeof(double)*n); for(int k=0;k<n;k++)w[k]=nd[NC*k+2]*pow(2*PI*nd[NC*k],-1.5);
  for(int i=0;i<N;i++){const double*X=x+3*i; double xz=X[0]*e[0]+X[1]*e[1]+X[2]*e[2],R[3],R2=0; for(int c=0;c<3;c++){R[c]=X[c]-xz*e[c];R2+=R[c]*R[c];}
    double aR=0,aZ=0; for(int k=0;k<n;k++){const double*r=nd+NC*k; double wz=r[1]-xz,q=(R2+wz*wz)/2/r[0]; if(q>32||w[k]==0)continue; double K=w[k]*exp(-q),Q=r[11]+r[12]*R2+r[13]*wz*wz+r[14]*wz;
      aR-=K*(Q/r[0]-2*r[12]); aZ+=K*(wz*Q/r[0]-2*r[13]*wz-r[14]);}
    for(int c=0;c<3;c++)a[3*i+c]=aR*R[c]+aZ*e[c];}
  free(w);}
// Newton of a sum of Gaussians, by table of g/r uniform in ln(r^2)
void newt(const double*tab,double l0,double dl,int nt,const double*c,const double*x,int N,double*a){
  for(int i=0;i<N;i++){double y[3],r2=1e-12;for(int k=0;k<3;k++){y[k]=x[3*i+k]-c[k];r2+=y[k]*y[k];} double t=(log(r2)-l0)/dl;int j=(int)t;if(j<0){j=0;t=0;}if(j>nt-2){j=nt-2;t=j+1;}t-=j;double g=exp(tab[j]*(1-t)+tab[j+1]*t);for(int k=0;k<3;k++)a[3*i+k]-=g*y[k];}}
