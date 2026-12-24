/* LGR1B: meetings of pairs of equal weight, one after the other. calm: 1 calm, 0 free. y: depth. led: soft, breaking, on a free one, warmth (per unit charge), energy freed, worst change of momentum */
#include <math.h>
void meet(int np,const int*I,const int*J,const double*x,double*v,unsigned char*calm,const double*y,double H,double wb,const double*u,int nohand,int half,double*led,int*broke){
 for(int p=0;p<np;p++){int i=I[p],j=J[p],ci=calm[i],cj=calm[j];broke[p]=0;if(!ci&&!cj)continue;double h[3],w[3],c[3],w2=0,*a=v+3*i,*b=v+3*j;
  for(int k=0;k<3;k++){h[k]=.5*H*(x[3*i+k]-x[3*j+k]);w[k]=a[k]-b[k]-2*h[k];c[k]=.5*(a[k]+b[k]);w2+=w[k]*w[k];}
  double n[3]={0,0,0},s=0;
  if(w2<wb*wb){if(!(ci&&cj))continue;led[0]++;led[3]+=.25*w2;}
  else{double Y=(ci?y[i]:0)+(cj?y[j]:0),z=2*u[2*p]-1,q=sqrt(1-z*z),f=2*M_PI*u[2*p+1];s=.5*sqrt(w2+(nohand?0:4*Y));n[0]=q*cos(f);n[1]=q*sin(f);n[2]=z;
   led[1]++;if(!(ci&&cj))led[2]++;led[4]+=Y;calm[i]=calm[j]=0;broke[p]=1;}
  for(int k=0;k<3;k++){double t=a[k]+b[k];a[k]=c[k]+h[k]+s*n[k];if(!(half&&s==0))b[k]=c[k]-h[k]-s*n[k];double e=fabs(a[k]+b[k]-t);if(e>led[5])led[5]=e;}}
}
