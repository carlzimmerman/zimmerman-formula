/* GWP9B: the state each cold shell carries, its price and the pools. Arrays are in order of radius. */
#include <stdint.h>
#define NPL 600
typedef struct{double G,a0,e2,bg,D0,sl,tau,tx,sct,exn;int nopay,nothrow,free;uint64_t g;
  double pool[NPL],lost,freed,fromp,fromo,thr,und,want;long nthr;}XC;
static double xrnd(XC*x){x->g^=x->g<<13;x->g^=x->g>>7;x->g^=x->g<<17;return (x->g>>11)*(1./9007199254740992.);}
static double xE(double D,double D0,double e){if(D<=D0)return 0;double E=(D-D0)/e;if(D0>=1||E<=D0*(1+E))return E;double B=1+e-D,S=sqrt(B*B+4*e*D);return B>0?2*D/(B+S):(S-B)/(2*e);}
static inline double xD(const XC*x,double C,double r){return (x->G*C-x->bg*r*r*r)/(x->a0*(r*r+x->e2));}
static inline double xEr(const XC*x,double C,double r){return xE(xD(x,C,r),x->D0,x->sl);}
/* energy density over a0^2/G per area: integral of E dD */
static double xU(const XC*x,double C,double r){double D=xD(x,C,r),E=xE(D,x->D0,x->sl),D0=x->D0;if(E<=0)return 0;double E0=D0/(1-D0),w=.5*x->sl*E*E;
  if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}
static int xsub(double a,double b){int k=1+(int)(25*(b-a)/(a+1e-3));return k>60?60:k;}
/* depth of the push at each shell, outward to where it ends */
static void xdepth(const XC*x,int n,const double*r,const double*m,const double*f,double*C,double*y){double c=0;for(int i=0;i<n;i++){c+=m[i]*f[i];C[i]=c;}
  double t=0,a=r[n-1],e=xEr(x,c,a);for(int k=0;k<2000&&e>0;k++){double b=a*1.01,g=xEr(x,c,b);t+=.5*(e+g)*(b-a);a=b;e=g;}y[n-1]=t*x->a0;
  for(int i=n-2;i>=0;i--){double p=r[i],q=r[i+1],e0=xEr(x,C[i],p),e1=xEr(x,C[i],q),z=0;if(e0>0||e1>0){int k=xsub(p,q);double h=(q-p)/k;z=.5*(e0+e1);for(int j=1;j<k;j++)z+=xEr(x,C[i],p+j*h);z*=h;}y[i]=y[i+1]+x->a0*z;}}
static double xfield(const XC*x,int n,const double*r,const double*C){double t=0,c=C[n-1],a=r[n-1];
#define UU(c,r) (((r)*(r)+x->e2)*xU(x,c,r))
  double e=UU(c,a);for(int k=0;k<20000&&e>0;k++){double b=a*1.001,g=UU(c,b);t+=.5*(e+g)*(b-a);a=b;e=g;}
  for(int i=0;i<n-1;i++){double p=r[i],q=r[i+1];int k=4*xsub(p,q);double h=(q-p)/k,z=.5*(UU(C[i],p)+UU(C[i],q));for(int j=1;j<k;j++)z+=UU(C[i],p+j*h);t+=z*h;}return t*x->a0*x->a0/x->G;}
static double xF(const XC*x,double s){double z=s/x->sct;if(x->exn==8){z*=z;z*=z;z*=z;}else z=pow(z,x->exn);return 1/(1+z);}
static double xsum(const XC*x){double t=0;for(int i=0;i<NPL;i++)t+=x->pool[i];return t;}
static double xhand(const XC*x){return x->lost+x->freed+x->fromo;}
/* one exchange: loss, state, payment, throws. V common motion, s random speed, y depth */
static void xstep(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,const double*s,const double*y,const double*V,char*st,char*th,double dt,double*w,int*b){
  double dem[NPL]={0};int lo[NPL],cnt[NPL]={0};const double l10=1/log(1.1);
  for(int i=0;i<n;i++){int k=(int)(l10*log(r[i]/.01+1e-9));k=k<0?0:k>=NPL?NPL-1:k;b[i]=k;if(!cnt[k]++)lo[k]=i;
    double r2=r[i]*r[i]+x->e2;
    if(x->tau>0){double g=exp(-dt*f[i]/x->tau),k0=v[i]*v[i]+L[i]*L[i]/r2;v[i]=V[i]+(v[i]-V[i])*g;if(st[i]==2)L[i]*=g;double e=.5*m[i]*(k0-v[i]*v[i]-L[i]*L[i]/r2);x->pool[k]+=e;x->lost+=e;}
    w[i]=0;if(x->free)continue;
    double d=(1-exp(-dt*s[i]/(x->tx*.1*r[i]+1e-12)))*(xF(x,s[i])-f[i]);
    if(d<0){f[i]+=d;if(!x->nopay){x->pool[k]-=m[i]*y[i]*d;x->freed-=m[i]*y[i]*d;}}
    else if(x->nopay||y[i]<=0)f[i]+=d;else{w[i]=d;dem[k]+=m[i]*y[i]*d;}}
  if(!x->free&&!x->nopay){double sh[NPL];for(int k=0;k<NPL;k++)sh[k]=dem[k]>0?fmin(1,fmax(x->pool[k],0)/dem[k]):0;
    for(int i=0;i<n;i++)if(w[i]>0){int k=b[i];double c=m[i]*y[i]*w[i],a=c*sh[k],need=c-a,p=0;x->pool[k]-=a;x->fromp+=a;x->want+=c;
      if(need>1e-14*c){double r2=r[i]*r[i]+x->e2,u=v[i]-V[i],l=st[i]==2?L[i]:0,av=.5*m[i]*(u*u+l*l/r2);p=fmin(need,av);
        if(p>0){double g=sqrt(fmax(0,1-p/av)),k0=v[i]*v[i]+L[i]*L[i]/r2;v[i]=V[i]+u*g;if(st[i]==2)L[i]*=g;x->pool[k]+=.5*m[i]*(k0-v[i]*v[i]-L[i]*L[i]/r2)-p;x->fromo+=p;}}
      f[i]+=w[i]*(a+p)/c;x->und+=c-a-p;}}
  if(!x->nothrow){double vt=sqrt(3.)*x->sct;for(int k=0;k<NPL;k++)if(cnt[k])for(int q=0;q<200;q++){
      int i=lo[k]+(int)(xrnd(x)*cnt[k]);if(x->pool[k]<.5*m[i]*vt*vt)break;
      double r2=r[i]*r[i]+x->e2,u=v[i]-V[i];if(u*u+L[i]*L[i]/r2>=vt*vt)continue;
      double k0=v[i]*v[i]+L[i]*L[i]/r2,c=2*xrnd(x)-1;v[i]=V[i]+vt*c;L[i]=vt*sqrt(1-c*c)*sqrt(r2);st[i]=2;th[i]=1;
      double e=.5*m[i]*(v[i]*v[i]+L[i]*L[i]/r2-k0);x->pool[k]-=e;x->thr+=e;x->nthr++;}}}
