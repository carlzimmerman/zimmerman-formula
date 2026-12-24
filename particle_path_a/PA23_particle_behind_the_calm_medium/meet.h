/* PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory. */
/* GWP14B: the push (functions of GWP9B's xch.h, unchanged) and the law of meetings. Arrays are in order of radius; f = 1 calm, 0 free. */
#include <stdint.h>
typedef struct{double G,a0,e2,bg,D0,sl,k,wb,wid,r0;double q,heat,broke;int nohand,law,cancel,rdir,both0;uint64_t g;double warm,freed,wsoft,wbrk;long soft,brk,uneq,alt,bfree;double s,b2,cf,v200;int form,iso,soft_thr,bad,bl,fs;}XC;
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
typedef struct{int i,j;double vc,tc,w2;}BR;
/* one step of meetings. it, B: work space (n). y: work space (n). Returns the number of meetings */
static long xmeet(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,int*it,BR*B,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,p=0;const double lw=log(1+x->wid);
  while(1){while(p<n&&!f[p])p++;if(p>=n)break;
    /* place: grid cells r0 (1+wid)^c, joined until six calm shells */
    double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0,um=0,v0=1e300,v1=-1e300;int N=0;
    while(1){while(p<n&&r[p]<hi){if(f[p]){it[N++]=p;double u=fabs(L[p])/sqrt(r[p]*r[p]+x->e2);if(u>um)um=u;if(v[p]<v0)v0=v[p];if(v[p]>v1)v1=v[p];if(m[p]>mm)mm=m[p];}p++;}
      if(N>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    if(N<2)continue;
    double wm=sqrt((v1-v0)*(v1-v0)+4*um*um)*(1+1e-12),q=.5*N*(N-1.)*x->k*mm*wm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)q;if(xrnd(x)<q-T)T++;
    while(T-->0&&N>1){int a=(int)(xrnd(x)*N),b=(int)(xrnd(x)*(N-1));if(b>=a)b++;int i=it[a],j=it[b];
      if(m[i]>m[j]){int c=i;i=j;j=c;c=a;a=b;b=c;} /* j the heavier */
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      if(xrnd(x)*mm*wm>=m[j]*sqrt(w2))continue;if(st[i]==0&&st[j]==0)continue;
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;x->alt+=1+both;
      double vc=.5*(v[i]+v[j]),t2=ui*ui+uj*uj+2*ui*uj*c,tc=.5*sqrt(t2>0?t2:0);st[i]=2;if(both)st[j]=2;
      if(w2<x->wb*x->wb){double e=.5*m[i]*(v[i]*v[i]+ui*ui-vc*vc-tc*tc);v[i]=vc;L[i]=tc*Ri;if(both){e+=.5*m[j]*(v[j]*v[j]+uj*uj-vc*vc-tc*tc);v[j]=vc;L[j]=tc*Rj;}x->warm+=e;x->soft++;x->wsoft+=w2;}
      else{x->brk++;x->wbrk+=w2;BR z={i,both?j:-1-j,vc,tc,w2};B[nb++]=z;f[i]=2;if(both)f[j]=2; /* 2: breaking in this step */
        if(both){if(a<b){int c=a;a=b;b=c;}it[a]=it[--N];it[b]=it[--N];}else it[a]=it[--N];}
    }}
  if(nb){for(int s=0;s<nb;s++){f[B[s].i]=1;if(B[s].j>=0)f[B[s].j]=1;}xdepth(x,n,r,m,f,C,yo);
    for(int s=0;s<nb;s++){f[B[s].i]=0;if(B[s].j>=0)f[B[s].j]=0;}xdepth(x,n,r,m,f,C,y);
    for(int s=0;s<nb;s++){int i=B[s].i,j=B[s].j,o=j>=0;if(!o)j=-1-j;double y1=.5*(y[i]+yo[i]),y2=.5*(y[j]+yo[j]),w=.5*sqrt(B[s].w2+(x->nohand?0:4*(y1+y2)));
      double c=2*xrnd(x)-1,sn=sqrt(1-c*c),ph=2*M_PI*xrnd(x),a1=w*sn*cos(ph),a2=w*sn*sin(ph);
      v[i]=B[s].vc+w*c;L[i]=sqrt((B[s].tc+a1)*(B[s].tc+a1)+a2*a2)*sqrt(r[i]*r[i]+x->e2);x->freed+=m[i]*y1;
      if(o){v[j]=B[s].vc-w*c;L[j]=sqrt((B[s].tc-a1)*(B[s].tc-a1)+a2*a2)*sqrt(r[j]*r[j]+x->e2);x->freed+=m[j]*y2;}}}
  return nm;}
/* GWP13's law (law=1): x->k is k x 200 km/s; odds do not depend on w; free shells are met too; at w_b or faster each calm one of the pair breaks.
   Shells that take part in a breaking are out for the rest of the step. f: 1 calm, 0 free; 2 and 3 in this step only: was calm, was free */
static long xmeet13(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,BR*B,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,p=0;const double lw=log(1+x->wid);
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];Nc+=f[p]==1;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;
    double q=.5*N*(N-1.)*x->k*mm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)q;if(xrnd(x)<q-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;if(f[i]>1||f[j]>1||f[i]+f[j]==0||(st[i]==0&&st[j]==0))continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;} /* j the heavier */
      if(m[j]<mm&&xrnd(x)*mm>=m[j])continue;
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      int slow=w2<x->wb*x->wb,cc=f[i]==1&&f[j]==1;if(slow&&!cc)continue;
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;x->alt+=1+both;
      double vc=.5*(v[i]+v[j]),t2=ui*ui+uj*uj+2*ui*uj*c,tc=.5*sqrt(t2>0?t2:0);st[i]=2;if(both)st[j]=2;
      if(slow){double e=.5*m[i]*(v[i]*v[i]+ui*ui-vc*vc-tc*tc);v[i]=vc;L[i]=tc*Ri;if(both){e+=.5*m[j]*(v[j]*v[j]+uj*uj-vc*vc-tc*tc);v[j]=vc;L[j]=tc*Rj;}x->warm+=e;x->soft++;x->wsoft+=w2;}
      else{x->brk++;if(!cc)x->bfree++;x->wbrk+=w2;BR b={i,both?j:-1-j,vc,tc,w2};B[nb++]=b;f[i]=f[i]==1?2:3;if(both)f[j]=f[j]==1?2:3;}}}
  if(nb){ /* wi: which of the pair had a depth to give; a heavier partner left unchanged still counts its depth */
    char*wi=malloc(2*nb);for(int s=0;s<nb;s++){int j=B[s].j;wi[2*s]=f[B[s].i]==2;wi[2*s+1]=j>=0?f[j]==2:f[-1-j]==1||f[-1-j]==2;}
    for(int i=0;i<n;i++)if(f[i]>1)f[i]=f[i]==2;
    xdepth(x,n,r,m,f,C,yo);
    for(int s=0;s<nb;s++){f[B[s].i]=0;if(B[s].j>=0)f[B[s].j]=0;}
    xdepth(x,n,r,m,f,C,y);
    for(int s=0;s<nb;s++){int i=B[s].i,j=B[s].j,o=j>=0;if(!o)j=-1-j;double y1=wi[2*s]?.5*(y[i]+yo[i]):0,y2=wi[2*s+1]?.5*(y[j]+yo[j]):0,w=.5*sqrt(B[s].w2+(x->nohand?0:4*(y1+y2)));
      double c=2*xrnd(x)-1,sn=sqrt(1-c*c),ph=2*M_PI*xrnd(x),a1=w*sn*cos(ph),a2=w*sn*sin(ph);
      v[i]=B[s].vc+w*c;L[i]=sqrt((B[s].tc+a1)*(B[s].tc+a1)+a2*a2)*sqrt(r[i]*r[i]+x->e2);x->freed+=m[i]*y1;
      if(o){v[j]=B[s].vc-w*c;L[j]=sqrt((B[s].tc-a1)*(B[s].tc-a1)+a2*a2)*sqrt(r[j]*r[j]+x->e2);x->freed+=m[j]*y2;}}
    free(wi);}
  return nm;}
/* GWP14's law (law=2): odds as in xmeet13, k times 200 km/s. Slow and both calm: a touch, w' = (1 - q) w along the same line. Fast: each calm one becomes free at once, no speed changes,
   m y goes into warmth (heat), y the mean of the depths before and after the step's breakings. A meeting never touches the sideways motion that is given at the first turn.
   rdir: after a breaking the two part in a direction at random, as fast as they came. cancel, nohand: the two sabotages. both0: two shells that never turned may meet too. f 2 in this step only: just broken */
static long xmeet14(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,int*bi,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,p=0;const double lw=log(1+x->wid),qa=1-.5*x->q,qb=.5*x->q;
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];Nc+=f[p]==1;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;
    double u=.5*N*(N-1.)*x->k*mm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;} /* j the heavier */
      if(m[j]<mm&&xrnd(x)*mm>=m[j])continue;
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;if(x->cancel){if(!st[i])st[i]=2;if(both&&!st[j])st[j]=2;}
      if(slow){double a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui,ti=a*a+b*b+2*a*b*c,tj=d*d+g*g+2*d*g*c,vi=qa*v[i]+qb*v[j],vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;
        double e=.5*m[i]*(v[i]*v[i]+ui*ui-vi*vi-ti);v[i]=vi;L[i]=sqrt(ti)*Ri;if(both){e+=.5*m[j]*(v[j]*v[j]+uj*uj-vj*vj-tj);v[j]=vj;L[j]=sqrt(tj)*Rj;}x->warm+=e;x->soft++;x->wsoft+=w2;}
      else{x->brk++;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(ci){f[i]=2;bi[nb++]=i;}if(cj&&both){f[j]=2;bi[nb++]=j;}
        if(x->rdir){double vc=.5*(v[i]+v[j]),t2=ui*ui+uj*uj+2*ui*uj*c,tc=.5*sqrt(t2>0?t2:0),w=.5*sqrt(w2),k=2*xrnd(x)-1,sn=sqrt(1-k*k),ph=2*M_PI*xrnd(x),a1=w*sn*cos(ph),a2=w*sn*sin(ph);
          v[i]=vc+w*k;L[i]=sqrt((tc+a1)*(tc+a1)+a2*a2)*Ri;if(both){v[j]=vc-w*k;L[j]=sqrt((tc-a1)*(tc-a1)+a2*a2)*Rj;}}}}}
  if(nb){for(int s=0;s<nb;s++)f[bi[s]]=1;xdepth(x,n,r,m,f,C,yo);for(int s=0;s<nb;s++)f[bi[s]]=0;xdepth(x,n,r,m,f,C,y);
    for(int s=0;s<nb;s++){int i=bi[s];x->broke+=m[i];if(!x->nohand)x->heat+=m[i]*.5*(y[i]+yo[i]);}}
  return nm;}

/* PA23, law=3: real particles. Rate factor F(w) = (w/200) size(w)/size(200). form 1: size ~ w^-s (floor 20 km/s); form 2: short-range field of strength b2 at 200 km/s.
   Every meeting is a touch: relative speed (1 - q) w; iso: direction at random, else along the old line. A calm one breaks with odds 1 - (w0/w)^2 (soft) or 1 (sharp) at w >= w0.
   cf: how strongly a calm one meets a broken one. Two broken ones never meet. bad: sabotage, the pair's own motion is not kept. */
#define NF 600
static double Ft[NF],Fm_[NF];static int Fok=0;
static double Bof(const XC*x,double w){double B=pow(w/x->wb,x->s);return B>10?10:B;} /* form 3, ATOM: stripping, over a touch; s is the power */
static double Fof(const XC*x,double w){double u=w/x->v200;if(x->form==3)return 1+Bof(x,w);if(x->form==2){if(u<1e-3)u=1e-3;double b=x->b2/(u*u),c=x->b2;return u*(b*b/(1+1.5*pow(b,1.65)))/(c*c/(1+1.5*pow(c,1.65)));}if(u<.1)u=.1;return pow(u,1-x->s);}
static void Fset(const XC*x){double m=0;for(int i=0;i<NF;i++){Ft[i]=Fof(x,x->v200*exp((i-300)*.02));if(Ft[i]>m)m=Ft[i];Fm_[i]=m;}Fok=1;}
static inline double Fmx(const XC*x,double w){int i=300+(int)ceil(log(w/x->v200+1e-9)*50);return Fm_[i<0?0:i>=NF?NF-1:i];}
static double sp2[70000];
static long xmeetP(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,int*bi,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;if(!Fok)Fset(x);const double iw2=1/(x->wb*x->wb);long nm=0;int nb=0,p=0;const double lw=log(1+x->wid);
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0,um=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];double u=v[p]*v[p]+L[p]*L[p]/(r[p]*r[p]+x->e2);sp2[p]=u;if(u>um)um=u;Nc+=f[p]==1;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;double FM=Fmx(x,(x->iso?2.6:2.0001)*sqrt(um));
    double u=.5*N*(N-1.)*x->k*mm*FM*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;double xi=xrnd(x)*mm*FM;if(x->form==3&&xi>=mm){double z2=2*(sp2[i]+sp2[j])*iw2;if(z2<1){double z4=z2*z2,g=x->s>=6?z4*z2:x->s>=4?z4:1;if(xi>=mm*(1+g))continue;}}int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;}
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;double w=sqrt(w2);
      if(xi>=m[j]*Fof(x,w)*(ci&&cj?1:x->cf))continue;
      int fast;if(x->form==3){double B=Bof(x,w);fast=xrnd(x)*(1+B)<B;}else fast=w>=x->wb&&(!x->soft_thr||xrnd(x)>x->wb*x->wb/w2);
      if(!fast&&!x->fs&&!(ci&&cj))continue;int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;
      if(!fast||x->bl){double vc=.5*(v[i]+v[j]),t2=ui*ui+uj*uj+2*ui*uj*c,tc=.5*sqrt(t2>0?t2:0),vi,vj,ti,tj,wn=.5*(1-x->q)*w;
      if(x->iso){double k=2*xrnd(x)-1,sn=sqrt(1-k*k),ph=2*M_PI*xrnd(x),a1=wn*sn*cos(ph),a2=wn*sn*sin(ph);if(x->bad)tc*=.9;
        vi=vc+wn*k;vj=vc-wn*k;ti=(tc+a1)*(tc+a1)+a2*a2;tj=(tc-a1)*(tc-a1)+a2*a2;}
      else{double qa=1-.5*x->q,qb=.5*x->q,a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui;ti=a*a+b*b+2*a*b*c;tj=d*d+g*g+2*d*g*c;vi=qa*v[i]+qb*v[j];vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;}
      double lost=x->q*(2-x->q)*w2/8;v[i]=vi;L[i]=sqrt(ti)*Ri;x->warm+=m[i]*lost;if(both){v[j]=vj;L[j]=sqrt(tj)*Rj;x->warm+=m[j]*lost;}sp2[i]=v[i]*v[i]+ti;sp2[j]=v[j]*v[j]+L[j]*L[j]/(Rj*Rj);}
      if(!fast){x->soft++;x->wsoft+=w2;}
      else{x->brk++;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(ci){f[i]=2;bi[nb++]=i;}if(cj&&both){f[j]=2;bi[nb++]=j;}}}}
  if(nb){for(int s=0;s<nb;s++)f[bi[s]]=1;xdepth(x,n,r,m,f,C,yo);for(int s=0;s<nb;s++)f[bi[s]]=0;xdepth(x,n,r,m,f,C,y);
    for(int s=0;s<nb;s++){int i=bi[s];x->broke+=m[i];x->heat+=m[i]*.5*(y[i]+yo[i]);}}
  return nm;}
