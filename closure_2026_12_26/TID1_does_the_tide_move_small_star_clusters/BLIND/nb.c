#include <math.h>
#include <stdlib.h>
#include <string.h>
/* split step: half kick by the stars' own pull, exact epicycle drift (matrix), half kick */
static void acc(int n,const double*x,const float*m,float eps2,float*buf,double*a){
  float*X=buf,*Y=buf+n,*Z=buf+2*n;
  for(int i=0;i<n;i++){X[i]=x[6*i];Y[i]=x[6*i+1];Z[i]=x[6*i+2];}
  for(int i=0;i<n;i++){float ax=0,ay=0,az=0,xi=X[i],yi=Y[i],zi=Z[i];
    for(int j=0;j<n;j++){float dx=X[j]-xi,dy=Y[j]-yi,dz=Z[j]-zi;
      float r2=dx*dx+dy*dy+dz*dz+eps2;float q=1.0f/sqrtf(r2);float w=m[j]*q*q*q;
      ax+=w*dx;ay+=w*dy;az+=w*dz;}
    a[3*i]=ax;a[3*i+1]=ay;a[3*i+2]=az;}
}
typedef struct{double r;int i;}ri;
static int cmp(const void*a,const void*b){double d=((ri*)a)->r-((ri*)b)->r;return (d>0)-(d<0);}
/* round pull of the law about the densest place (centre given by a shrinking mean) */
static void acclaw(int n,const double*x,const float*m,float eps2,double a0,double*c,ri*o,double*a){
  for(int k=0;k<3;k++){double s=0,q[3]={0,0,0};
    for(int i=0;i<n;i++){double r2=0;for(int j=0;j<3;j++){double d=x[6*i+j]-c[j];r2+=d*d;}
      double w=m[i]*exp(-r2/0.32);s+=w;for(int j=0;j<3;j++)q[j]+=w*x[6*i+j];}
    if(s>0)for(int j=0;j<3;j++)c[j]=q[j]/s;}
  for(int i=0;i<n;i++){double r2=0;for(int j=0;j<3;j++){double d=x[6*i+j]-c[j];r2+=d*d;}o[i].r=r2;o[i].i=i;}
  qsort(o,n,sizeof(ri),cmp);double M=0;
  for(int k=0;k<n;k++){int i=o[k].i;double r=sqrt(o[k].r+eps2);double gn=(M+0.5*m[i])/(r*r)*sqrt(o[k].r)/r;M+=m[i];
    double g=0.5*(gn+sqrt(gn*gn+4*gn*a0));for(int j=0;j<3;j++)a[3*i+j]=-g*(x[6*i+j]-c[j])/r;}
}
static void allacc(int n,const double*x,const float*m,float e2,double a0,double*c,ri*o,float*buf,double*a){
  if(a0>0)acclaw(n,x,m,e2,a0,c,o,a);else acc(n,x,m,e2,buf,a);
}
void run(int n,double*x,const float*m,double eps,double dt,long ns,int every,const double*P,double a0,double*out){
  float*buf=malloc(3*n*sizeof(float));double*a=malloc(3*n*sizeof(double));ri*o=malloc(n*sizeof(ri));double c[3]={0,0,0};float e2=eps*eps;
  allacc(n,x,m,e2,a0,c,o,buf,a);int k=0;
  for(long s=1;s<=ns;s++){
    for(int i=0;i<n;i++)for(int j=0;j<3;j++)x[6*i+3+j]+=0.5*dt*a[3*i+j];
    for(int i=0;i<n;i++){double y[6];for(int p=0;p<6;p++){double t=0;for(int q=0;q<6;q++)t+=P[6*p+q]*x[6*i+q];y[p]=t;}memcpy(x+6*i,y,48);}
    allacc(n,x,m,e2,a0,c,o,buf,a);
    for(int i=0;i<n;i++)for(int j=0;j<3;j++)x[6*i+3+j]+=0.5*dt*a[3*i+j];
    if(s%every==0){memcpy(out+(size_t)k*6*n,x,6*n*sizeof(double));k++;}
  }
  free(buf);free(a);free(o);
}
