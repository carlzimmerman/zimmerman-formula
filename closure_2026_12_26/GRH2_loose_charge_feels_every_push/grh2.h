/* GRH2: one energy, F = U[rho_0] + (U[rho_0 + rho_1] - U[rho_0] - b S[rho_1]) for one halo (FROZEN_CRITERIA.md section 2), and the law of meetings with it.
   Sits on GWP14B's meet.h, not changed: xE, xU, xdepth, xfield are the push of ALL calm charge. Here: the wall of settled charge and the meetings.
   f: 1 settled, -1 loose, 0 free; inside one step 2 = was settled, now free; 4 = was loose, now free; 3 = was loose, now settled. */
static double KB=.0752,KB0=.0752,K00=.08/1.08;static int KIN=0,KSC=0,KCONV=1,KREST=1;static long KGO=0,KNB=0;static double KH2=0;
#define KMAX 130000
static double kC[KMAX],kW0[KMAX],kW1[KMAX],kY0[KMAX],kY1[KMAX],kF[KMAX];
static inline double kDk(const XC*x,double C,double r){return x->G*C/(x->a0*(r*r+x->e2));}
static inline double kS(double D,double D0){double t=2*D/D0-1;return t<=0?0:t>=1?1:t*t*(3-2*t);}
static inline double kS1(double D,double D0){double t=2*D/D0-1;return t<=0||t>=1?0:12*t*(1-t)/D0;}
static inline double kwall(const XC*x,double C,double r){return -KB*kS1(kDk(x,C,r),x->D0);}   /* over a0, outward */
/* depth of the wall at each shell (0 or below), charge as it was when the step began (after 0) or is now (1) */
static void kdepth(const XC*x,int n,const double*r,const double*m,const double*f,int after,double*w){double c=0;for(int i=0;i<n;i++){if(f[i]==1||f[i]==(after?3:2))c+=m[i];kC[i]=c;}
  double t=0,a=r[n-1];while(kDk(x,c,a)>.5*x->D0){double b=a*1.005;t+=.5*(kwall(x,c,a)+kwall(x,c,b))*(b-a);a=b;}w[n-1]=t*x->a0;
  for(int i=n-2;i>=0;i--){double p=r[i],q=r[i+1],z=0;if(kDk(x,kC[i],p)>.5*x->D0&&kDk(x,kC[i],q)<x->D0){int k=4*xsub(p,q);double h=(q-p)/k;z=.5*(kwall(x,kC[i],p)+kwall(x,kC[i],q));for(int j=1;j<k;j++)z+=kwall(x,kC[i],p+j*h);z*=h;}w[i]=w[i+1]+x->a0*z;}}
static double kfield(const XC*x,int n,const double*r,const double*m,const double*f){double c=0,t=0;for(int i=0;i<n;i++){if(f[i]==1)c+=m[i];kC[i]=c;}
#define KS_(c,r) (((r)*(r)+x->e2)*-KB*kS(kDk(x,c,r),x->D0))
  double a=r[n-1];while(kDk(x,c,a)>.5*x->D0){double b=a*1.001;t+=.5*(KS_(c,a)+KS_(c,b))*(b-a);a=b;}
  for(int i=0;i<n-1;i++){double p=r[i],q=r[i+1];if(kDk(x,kC[i],p)<=.5*x->D0)continue;int k=4*xsub(p,q);double h=(q-p)/k,z=.5*(KS_(kC[i],p)+KS_(kC[i],q));for(int j=1;j<k;j++)z+=KS_(kC[i],p+j*h);t+=z*h;}return t*x->a0*x->a0/x->G;}
static void kall(int n,const double*f,int after){for(int i=0;i<n;i++)kF[i]=f[i]!=0&&!(after&&(f[i]==2||f[i]==4));}
/* one step of meetings. vr: square of the speed below which charge is at rest */
static long kmeet(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,int*bi,double*C,const double*vr){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,p=0,dw=0,dy=0,brk=0,any=0;const double lw=log(1+x->wid);for(int i=0;i<n&&!any;i++)any=f[i]==1;
#define NEEDW if(!dw){kdepth(x,n,r,m,f,0,kW0);dw=1;}
#define NEEDY if(!dy){kall(n,f,0);xdepth(x,n,r,m,kF,C,kY0);dy=1;}
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];Nc+=f[p]!=0;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;
    double u=.5*N*(N-1.)*x->k*mm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;
#define CALM(a) (f[a]==1||f[a]==-1||f[a]==3)
      int ci=CALM(i),cj=CALM(j);if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;}
      if(m[j]<mm&&xrnd(x)*mm>=m[j])continue;
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i],bri=0,brj=0;double q=x->q,e=0;
      if(!slow){bri=ci&&(!KREST||v[i]*v[i]+ui*ui>vr[i]);brj=cj&&both&&(!KREST||v[j]*v[j]+uj*uj>vr[j]);
        double P=0,A=.5*m[i]*m[j]/(m[i]+m[j])*w2;int ki=bri&&f[i]!=-1,kj=brj&&f[j]!=-1; /* settled charge that lies lower than empty space: the two pay from their motion, or it stays (GRH1 D1) */
        if((ki||kj)&&KB0>0){NEEDW NEEDY double a=ki?kY0[i]+kW0[i]:0,b=kj?kY0[j]+kW0[j]:0;if(a<0)P-=m[i]*a;if(b<0)P-=m[j]*b;}
        if(P>0&&(!both||P>A)){KNB++;if(ki)bri=0;if(kj)brj=0;P=0;}
        if(!bri&&!brj)continue;q=P>0?1-sqrt(1-P/A):0;}
      nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;
      if(q>0){double qa=1-.5*q,qb=.5*q,a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui,ti=a*a+b*b+2*a*b*c,tj=d*d+g*g+2*d*g*c,vi=qa*v[i]+qb*v[j],vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;
        e=.5*m[i]*(v[i]*v[i]+ui*ui-vi*vi-ti);v[i]=vi;L[i]=sqrt(ti)*Ri;if(both){e+=.5*m[j]*(v[j]*v[j]+uj*uj-vj*vj-tj);v[j]=vj;L[j]=sqrt(tj)*Rj;}x->warm+=e;}
      if(slow){x->soft++;x->wsoft+=w2;
        if(KCONV)for(int k=0;k<1+both;k++){int a=k?j:i;if(f[a]!=-1)continue;if(any&&KB0>0){NEEDW if(kW0[a]>=0)continue;}f[a]=3;bi[nb++]=a;KGO++;}}   /* settle: downhill, or nothing is settled yet */
      else{x->brk++;brk=1;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(bri){f[i]=f[i]==1?2:4;bi[nb++]=i;}if(brj){f[j]=f[j]==1?2:4;bi[nb++]=j;}}
    }}
  if(nb){if(KB0>0){NEEDW kdepth(x,n,r,m,f,1,kW1);for(int s=0;s<nb;s++){int i=bi[s];double o=m[i]*.5*(kW0[i]+kW1[i]);if(f[i]==2)x->heat+=o;else if(f[i]==3)x->heat-=o;}}
    if(brk){NEEDY kall(n,f,1);xdepth(x,n,r,m,kF,C,kY1);for(int s=0;s<nb;s++){int i=bi[s];if(f[i]==2||f[i]==4){x->heat+=m[i]*.5*(kY0[i]+kY1[i]);x->broke+=m[i];}}}
    for(int i=0;i<n;i++)if(f[i]>1)f[i]=f[i]==3;}
  return nm;}
