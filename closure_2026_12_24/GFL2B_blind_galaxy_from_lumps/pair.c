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
/* friends of friends: cells of side link/root 3 (all in one cell are friends); points sorted by cell: key (sorted), first point of each cell in st; lab: a root for each point */
static int root(int*p,int i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;}
static int find(const long long*k,int n,long long a){int lo=0,hi=n-1;while(lo<=hi){int m=(lo+hi)/2;if(k[m]==a)return m;if(k[m]<a)lo=m+1;else hi=m-1;}return -1;}
void fof(int nc,const long long*key,const int*st,const double*x,double link,long long N,int*lab){
 for(int c=0;c<nc;c++)lab[c]=c;double l2=link*link;
 for(int c=0;c<nc;c++)for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int d=-2;d<=2;d++){long long o=(a*N+b)*N+d;if(o<=0)continue;int e=find(key,nc,key[c]+o);if(e<0||root(lab,c)==root(lab,e))continue;int hit=0;
  for(int i=st[c];i<st[c+1]&&!hit;i++)for(int j=st[e];j<st[e+1];j++){double s=0;for(int k=0;k<3;k++){double u=x[3*i+k]-x[3*j+k];s+=u*u;}if(s<l2){hit=1;break;}}
  if(hit)lab[root(lab,e)]=root(lab,c);}
 for(int c=0;c<nc;c++)lab[c]=root(lab,c);}
