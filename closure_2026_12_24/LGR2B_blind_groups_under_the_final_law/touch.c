/* LGR2B: the final law, pairs of equal weight, one after the other. calm: 1 calm, 0 free. led: touches, breakings, those on a free one, warmth of touches (sum of both, per unit charge), -, worst change of a pair's momentum */
#include <math.h>
void touch(int np,const int*I,const int*J,const double*x,double*v,unsigned char*calm,double H,double wb,double q,int half,double*led,int*kind){
 for(int p=0;p<np;p++){int i=I[p],j=J[p],ci=calm[i],cj=calm[j];kind[p]=0;if(!ci&&!cj)continue;double w[3],w2=0,*a=v+3*i,*b=v+3*j;
  for(int k=0;k<3;k++){w[k]=a[k]-b[k]-H*(x[3*i+k]-x[3*j+k]);w2+=w[k]*w[k];}
  if(w2>=wb*wb){led[1]++;if(!(ci&&cj))led[2]++;calm[i]=calm[j]=0;kind[p]=2;continue;}
  if(!(ci&&cj))continue;
  led[0]++;led[3]+=.25*q*(2-q)*w2;kind[p]=1;
  for(int k=0;k<3;k++){double t=a[k]+b[k],d=.5*q*w[k];a[k]-=d;if(!half)b[k]+=d;double e=fabs(a[k]+b[k]-t);if(e>led[5])led[5]=e;}}
}
