/* GFL2B: meetings worked off one after the other (GWP14's law, pairs of equal weight). calm: 1 calm, 0 free.
   led: touches, breakings, breakings on a free one, warmth of touches, -, worst change of a pair's momentum. one: sabotage, only one of the two is moved */
#include <math.h>
void pairs(int np,const int*I,const int*J,double*v,unsigned char*calm,double wb,double q,int one,double*led){
 for(int p=0;p<np;p++){int ci=calm[I[p]],cj=calm[J[p]];if(!ci&&!cj)continue;double*a=v+3*I[p],*b=v+3*J[p],w[3],w2=0;
  for(int k=0;k<3;k++){w[k]=a[k]-b[k];w2+=w[k]*w[k];}
  if(w2>=wb*wb){led[1]++;if(!(ci&&cj))led[2]++;calm[I[p]]=calm[J[p]]=0;continue;}
  if(!(ci&&cj))continue;
  led[0]++;led[3]+=.25*q*(2-q)*w2;
  for(int k=0;k<3;k++){double t=a[k]+b[k],d=.5*q*w[k];a[k]-=d;if(!one)b[k]+=d;double e=fabs(a[k]+b[k]-t);if(e>led[5])led[5]=e;}}
}
