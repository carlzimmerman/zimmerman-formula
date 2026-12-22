// Gaussian stream + power-law background in distance on a window [a,b]; maximum likelihood by Nelder-Mead.
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef struct {const double*d; const double*ld; int n; double a,b,smin,smax,dlo,dhi;} dat;
static double nll(const double*p, const dat*q){
  // p0 = logit f, p1 = D, p2 = ln sigma, p3 = alpha (background ~ d^alpha)
  double f=1/(1+exp(-p[0])), D=p[1], s=exp(p[2]), al=p[3], pen=0;
  if(D<q->dlo) pen+=pow((q->dlo-D),2)*10; if(D>q->dhi) pen+=pow(D-q->dhi,2)*10;
  if(s<q->smin){pen+=1e3*pow(log(q->smin/s),2); s=q->smin;} if(s>q->smax){pen+=1e3*pow(log(s/q->smax),2); s=q->smax;}
  if(fabs(al)>12) pen+=10*pow(fabs(al)-12,2);
  if(fabs(p[0])>8) pen+=pow(fabs(p[0])-8,2);
  double ng=0.5*(erf((q->b-D)/(s*M_SQRT2))-erf((q->a-D)/(s*M_SQRT2))); if(ng<1e-6) return 1e9+pen;
  double c=al+1, nb=fabs(c)<1e-6? log(q->b/q->a) : (pow(q->b,c)-pow(q->a,c))/c;
  double cg=f/(ng*s*sqrt(2*M_PI)), cb=(1-f)/nb, L=0;
  for(int i=0;i<q->n;i++){ double u=(q->d[i]-D)/s; L-=log(cg*exp(-0.5*u*u)+cb*exp(al*q->ld[i])+1e-300);} 
  return L+pen;
}
static double nm(double*x,const double*st,const dat*q,int itmax){
  enum{N=4}; double s[N+1][N],f[N+1];
  for(int i=0;i<=N;i++){memcpy(s[i],x,sizeof(double)*N); if(i) s[i][i-1]+=st[i-1]; f[i]=nll(s[i],q);} 
  for(int it=0;it<itmax;it++){
    int lo=0,hi=0,nh; for(int i=1;i<=N;i++){if(f[i]<f[lo])lo=i; if(f[i]>f[hi])hi=i;} nh=lo; for(int i=0;i<=N;i++) if(i!=hi&&f[i]>f[nh]) nh=i;
    if(f[hi]-f[lo]<1e-7) break;
    double c[N]={0},t[N],t2[N]; for(int i=0;i<=N;i++) if(i!=hi) for(int j=0;j<N;j++) c[j]+=s[i][j]/N;
    for(int j=0;j<N;j++) t[j]=2*c[j]-s[hi][j]; double ft=nll(t,q);
    if(ft<f[lo]){ for(int j=0;j<N;j++) t2[j]=3*c[j]-2*s[hi][j]; double f2=nll(t2,q); if(f2<ft){memcpy(s[hi],t2,sizeof t2);f[hi]=f2;} else {memcpy(s[hi],t,sizeof t);f[hi]=ft;} }
    else if(ft<f[nh]){memcpy(s[hi],t,sizeof t);f[hi]=ft;}
    else { double w=ft<f[hi]?0.5:-0.5; for(int j=0;j<N;j++) t2[j]=c[j]+w*(c[j]-s[hi][j]); double f2=nll(t2,q);
      if(f2<f[hi]&&f2<=ft){memcpy(s[hi],t2,sizeof t2);f[hi]=f2;} else for(int i=0;i<=N;i++) if(i!=lo){for(int j=0;j<N;j++) s[i][j]=0.5*(s[i][j]+s[lo][j]); f[i]=nll(s[i],q);} }
  }
  int lo=0; for(int i=1;i<=N;i++) if(f[i]<f[lo]) lo=i; memcpy(x,s[lo],sizeof(double)*N); return f[lo];
}
// out: f, D, sigma, alpha, nll ; starts: nstart distances (if x0 given (use0=1) start from it only)
double fitmix(const double*d,int n,double a,double b,double smin,double smax,int nstart,int use0,double*out){
  double*ld=malloc(sizeof(double)*n); for(int i=0;i<n;i++) ld[i]=log(d[i]);
  dat q={d,ld,n,a,b,smin,smax,a-5,b+5}; double best=1e99,bx[4]={0,0,0,0},st[4]={0.7,3,0.4,1.0};
  int ns=use0?1:nstart;
  for(int k=0;k<ns;k++){ double x[4]; if(use0){x[0]=log(fmin(fmax(out[0],0.02),0.98)/(1-fmin(fmax(out[0],0.02),0.98)));x[1]=out[1];x[2]=log(out[2]);x[3]=out[3];}
    else {x[0]=0;x[1]=a+(b-a)*(k+0.5)/ns;x[2]=log(4.0);x[3]=-1.5;}
    double f=nm(x,st,&q,600); f=nm(x,st,&q,600); if(f<best){best=f;memcpy(bx,x,sizeof x);} }
  free(ld); out[0]=1/(1+exp(-bx[0])); out[1]=bx[1]; out[2]=fmin(fmax(exp(bx[2]),smin),smax); out[3]=bx[3]; out[4]=best; return best;
}
