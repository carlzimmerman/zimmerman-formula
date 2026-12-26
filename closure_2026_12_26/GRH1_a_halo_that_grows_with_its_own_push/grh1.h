/* GRH1: the push of one halo's own charge with OWH10's wall, and the law of meetings with loose charge (FROZEN_CRITERIA.md section 2, DEPARTURES.md D1).
   Sits on GWP14B's meet.h, which is not changed. f: 1 of the kind, -1 loose, 0 free; inside one step 2 = was of the kind, now free; 4 = was loose, now free; 3 = was loose, now of the kind. */
static double KB=.0752,KB0=.0752,K00=.08/1.08;static int KIN=0,KSC=0,KCONV=1,KREST=1,KBORN=0;static long KGO=0,KNO=0,KNB=0;
static inline double kS(double D,double D0){double t=2*D/D0-1;return t<=0?0:t>=1?1:t*t*(3-2*t);}
static inline double kS1(double D,double D0){double t=2*D/D0-1;return t<=0||t>=1?0:12*t*(1-t)/D0;}
static inline double kE(const XC*x,double C,double r){double D=xD(x,C,r);return xE(D,x->D0,x->sl)-KB*kS1(D,x->D0);}
static inline double kU(const XC*x,double C,double r){return xU(x,C,r)-KB*kS(xD(x,C,r),x->D0);}
/* potential of the kind at each shell. after = 0: the charge as it was when the step began; 1: as it is now */
static inline int kis(double f,int after){return f==1||f==(after?3:2);}
static void kdepth(const XC*x,int n,const double*r,const double*m,const double*f,int after,double*C,double*y){double c=0;for(int i=0;i<n;i++){if(kis(f[i],after))c+=m[i];C[i]=c;}
  double t=0,a=r[n-1];for(int k=0;k<4000&&xD(x,c,a)>.5*x->D0;k++){double b=a*1.005;t+=.5*(kE(x,c,a)+kE(x,c,b))*(b-a);a=b;}y[n-1]=t*x->a0;
  for(int i=n-2;i>=0;i--){double p=r[i],q=r[i+1],z=0;if(xD(x,C[i],p)>.5*x->D0){int k=3*xsub(p,q);double h=(q-p)/k;z=.5*(kE(x,C[i],p)+kE(x,C[i],q));for(int j=1;j<k;j++)z+=kE(x,C[i],p+j*h);z*=h;}y[i]=y[i+1]+x->a0*z;}}
static double kfield(const XC*x,int n,const double*r,const double*C){double t=0,c=C[n-1],a=r[n-1];
#define KU_(c,r) (((r)*(r)+x->e2)*kU(x,c,r))
  for(int k=0;k<20000&&xD(x,c,a)>.5*x->D0;k++){double b=a*1.001;t+=.5*(KU_(c,a)+KU_(c,b))*(b-a);a=b;}
  for(int i=0;i<n-1;i++){double p=r[i],q=r[i+1];if(xD(x,C[i],p)<=.5*x->D0)continue;int k=4*xsub(p,q);double h=(q-p)/k,z=.5*(KU_(C[i],p)+KU_(C[i],q));for(int j=1;j<k;j++)z+=KU_(C[i],p+j*h);t+=z*h;}return t*x->a0*x->a0/x->G;}
/* one step of meetings. vr: square of the speed below which charge counts as at rest */
static long kmeet(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,int*bi,double*C,double*y,double*yo,const double*vr){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,p=0,dep=0;const double lw=log(1+x->wid);
#define DEP if(!dep){kdepth(x,n,r,m,f,0,C,yo);dep=1;}
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];Nc+=f[p]!=0;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;
    double u=.5*N*(N-1.)*x->k*mm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;
#define CALM(a) (f[a]==1||f[a]==-1||f[a]==3)
      int ci=CALM(i),cj=CALM(j);if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;} /* j the heavier */
      if(m[j]<mm&&xrnd(x)*mm>=m[j])continue;
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];double q=x->q,e=0;int bri=0,brj=0;
      if(!slow){bri=ci&&(!KREST||v[i]*v[i]+ui*ui>vr[i]);brj=cj&&both&&(!KREST||v[j]*v[j]+uj*uj>vr[j]);
        /* charge of the kind that lies low inside its halo has to be paid out; the two pay from their motion against each other, or it stays (D1) */
        double P=0,A=.5*m[i]*m[j]/(m[i]+m[j])*w2;int ki=bri&&f[i]!=-1,kj=brj&&f[j]!=-1;if(ki||kj){DEP if(ki&&yo[i]<0)P-=m[i]*yo[i];if(kj&&yo[j]<0)P-=m[j]*yo[j];}
        if(P>0&&(!both||P>A)){KNB++;if(ki)bri=0;if(kj)brj=0;P=0;}
        if(!bri&&!brj)continue;q=P>0?1-sqrt(1-P/A):0;}
      nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;
      if(q>0){double qa=1-.5*q,qb=.5*q,a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui,ti=a*a+b*b+2*a*b*c,tj=d*d+g*g+2*d*g*c,vi=qa*v[i]+qb*v[j],vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;
        e=.5*m[i]*(v[i]*v[i]+ui*ui-vi*vi-ti);v[i]=vi;L[i]=sqrt(ti)*Ri;if(both){e+=.5*m[j]*(v[j]*v[j]+uj*uj-vj*vj-tj);v[j]=vj;L[j]=sqrt(tj)*Rj;}x->warm+=e;}
      if(slow){x->soft++;x->wsoft+=w2;
        if(KCONV)for(int k=0;k<1+both;k++){int a=k?j:i;if(f[a]!=-1)continue;DEP double c_=m[a]*yo[a];if(c_<=e){f[a]=3;e-=c_>0?c_:0;bi[nb++]=a;KGO++;}else KNO++;}}
      else{x->brk++;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(bri){int o=f[i];f[i]=o==1?2:4;if(o==1)bi[nb++]=i;}if(brj){int o=f[j];f[j]=o==1?2:4;if(o==1)bi[nb++]=j;}}
    }}
  if(nb){DEP kdepth(x,n,r,m,f,1,C,y);for(int s=0;s<nb;s++){int i=bi[s];double o=m[i]*.5*(y[i]+yo[i]);if(f[i]==2){x->heat+=o;x->broke+=m[i];}else if(f[i]==3)x->heat-=o;}}
  for(int i=0;i<n;i++)if(f[i]>1)f[i]=f[i]==3;
  return nm;}
