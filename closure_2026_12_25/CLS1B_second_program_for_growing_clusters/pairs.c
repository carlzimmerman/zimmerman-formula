/* CLS1B. fof: friends of friends on a grid of cells link/sqrt(3) wide. meet: the set's meetings, pairs of equal weight, one after the other.
 calm 1 calm 0 free; mov 1: faster than a sixth of its halo's round speed; own: its halo, 0 none; all 1: LGR2B's law (everything breaks, everything touches).
 led (as LGR2B): touches, fast meetings with a calm one, those on a free one, warmth of touches, -, worst change of a pair's momentum
 ex: calm charges broken, settled ones spared at a fast meeting, touches between two halos, slow meetings between two halos barred */
#include <math.h>
#include <stdlib.h>
static int find(int*p,int i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;}
static void join(int*p,int a,int b){a=find(p,a);b=find(p,b);if(a<b)p[b]=a;else p[a]=b;}
typedef struct{long k;int i;}ki;
static int cmp(const void*a,const void*b){long x=((ki*)a)->k,y=((ki*)b)->k;if(x!=y)return x<y?-1:1;return ((ki*)a)->i-((ki*)b)->i;}
void fof(int n,const double*x,double link,int*p){
 double c=link/sqrt(3.)*.999999,lo[3]={1e300,1e300,1e300};long B=1L<<20;for(int i=0;i<n;i++)for(int k=0;k<3;k++)if(x[3*i+k]<lo[k])lo[k]=x[3*i+k];
 ki*s=malloc(sizeof(ki)*(n+1));for(int i=0;i<n;i++){p[i]=i;long q[3];for(int k=0;k<3;k++)q[k]=(long)((x[3*i+k]-lo[k])/c)+3;s[i].k=(q[0]*B+q[1])*B+q[2];s[i].i=i;}
 qsort(s,n,sizeof(ki),cmp);int*st=malloc(sizeof(int)*(n+1)),nc=0;for(int i=0;i<n;i++)if(!i||s[i].k!=s[i-1].k)st[nc++]=i;st[nc]=n;
 for(int a=0;a<nc;a++)for(int i=st[a]+1;i<st[a+1];i++)join(p,s[st[a]].i,s[i].i);
 for(int dx=0;dx<=2;dx++)for(int dy=-2;dy<=2;dy++)for(int dz=-2;dz<=2;dz++){long d=(dx*B+dy)*B+dz;if(d<=0)continue;int b=0;
  for(int a=0;a<nc;a++){long w=s[st[a]].k+d;while(b<nc&&s[st[b]].k<w)b++;if(b==nc)break;if(s[st[b]].k!=w)continue;if(find(p,s[st[a]].i)==find(p,s[st[b]].i))continue;
   for(int i=st[a];i<st[a+1];i++){int hit=0;for(int j=st[b];j<st[b+1];j++){double r=0;for(int k=0;k<3;k++){double q=x[3*s[i].i+k]-x[3*s[j].i+k];r+=q*q;}if(r<=link*link){join(p,s[i].i,s[j].i);hit=1;break;}}if(hit)break;}}}
 for(int i=0;i<n;i++)p[i]=find(p,i);free(s);free(st);}
void meet(int np,const int*I,const int*J,const double*x,double*v,unsigned char*calm,const unsigned char*mov,const int*own,double H,double wb,double q,int all,double*led,double*ex,int*kind){
 for(int p=0;p<np;p++){int i=I[p],j=J[p],ci=calm[i],cj=calm[j];kind[p]=0;if(!ci&&!cj)continue;double w[3],w2=0,*a=v+3*i,*b=v+3*j;
  for(int k=0;k<3;k++){w[k]=a[k]-b[k]-H*(x[3*i+k]-x[3*j+k]);w2+=w[k]*w[k];}
  if(w2>=wb*wb){led[1]++;if(!(ci&&cj))led[2]++;if(ci){if(all||mov[i]){calm[i]=0;ex[0]++;kind[p]=2;}else ex[1]++;}if(cj){if(all||mov[j]){calm[j]=0;ex[0]++;kind[p]=2;}else ex[1]++;}continue;}
  if(!(ci&&cj))continue;
  if(own[i]!=own[j]){if(!all&&!(mov[i]&&mov[j])){ex[3]++;continue;}ex[2]++;}
  led[0]++;led[3]+=.25*q*(2-q)*w2;kind[p]=1;
  for(int k=0;k<3;k++){double t=a[k]+b[k],d=.5*q*w[k];a[k]-=d;b[k]+=d;double e=fabs(a[k]+b[k]-t);if(e>led[5])led[5]=e;}}
}
