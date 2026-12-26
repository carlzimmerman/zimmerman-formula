/* GRH4: two halos in one place. kd: 1 or 2 for settled charge. F = U[0+1] + U[0+2] - U[0] - b S[1] - b S[2]. */
static int K2=0,KX=1,K6=1;static int kd[KMAX],two_c[KMAX],two_n=0,two_ok=0;static long KW=0,KU=0;static double tH[3][KMAX],tC[KMAX],tM[KMAX],tY[3][KMAX],tw[KMAX];
/* the charge that counts for the push of halo k (0: loose only), and settled charge of k alone. Codes inside a step: 2 and 4 were calm at its beginning, 3 was loose */
static void two_mask(int n,const double*f,int k,int set){for(int i=0;i<n;i++){int lo=f[i]==-1||f[i]==3||f[i]==4,se=(f[i]==1||f[i]==2)&&kd[i]==k;tM[i]=set?se:lo||se;}}
static void two_cum(int n,const double*m){double c=0;for(int i=0;i<n;i++){c+=m[i]*tM[i];tC[i]=c;}}
/* height of settled charge of halo k: push of 0+k and wall of k */
static void two_need(const XC*x,int n,const double*r,const double*m,const double*f){if(two_ok)return;two_ok=1;for(int k=1;k<3;k++){two_mask(n,f,k,0);xdepth(x,n,r,m,tM,tC,tY[k]);two_mask(n,f,k,1);kdepth(x,n,r,m,tM,0,tw);for(int i=0;i<n;i++)tH[k][i]=tY[k][i]+tw[i];}}
static double two_U(const XC*x,int n,const double*r,const double*m,const double*f){double u=0;for(int k=0;k<3;k++){two_mask(n,f,k,0);two_cum(n,m);u+=(k?1:-1)*xfield(x,n,r,tC);}return u;}
static double two_F(const XC*x,int n,const double*r,const double*m,const double*f){double u=two_U(x,n,r,m,f);for(int k=1;k<3;k++){two_mask(n,f,k,1);u+=kfield(x,n,r,m,tM);}return u;}
/* end of a step: labels of settling and breaking are booked by the whole energy before and after; then going over, in small lots, each kept only if the whole energy is lower */
static void two_end(XC*x,int n,const double*r,const double*v,const double*L,const double*m,double*f,const double*vr,int nb){
  double F0=0;int have=0;if(nb){F0=two_F(x,n,r,m,f);for(int i=0;i<n;i++)if(f[i]>1){if(f[i]!=3)x->broke+=m[i];f[i]=f[i]==3;}double F1=two_F(x,n,r,m,f);x->heat+=F0-F1;F0=F1;have=1;}
  if(!KX)return;double a[3]={0,0,0};for(int i=0;i<n;i++)if(f[i]==1)a[kd[i]]+=m[i];if(a[1]<=0||a[2]<=0)return;
  static int tick=0;if(K6&&++tick%10==0){int g=a[1]>=a[2]?1:2,l=3-g;two_ok=0;two_need(x,n,r,m,f);for(int i=0;i<n&&two_n<KMAX-1;i++)if(f[i]==1&&kd[i]==l){double R2=r[i]*r[i]+x->e2;if(v[i]*v[i]+L[i]*L[i]/R2<=vr[i]&&tH[l][i]>tH[g][i])two_c[two_n++]=i;}}
  if(!two_n)return;if(!have)F0=two_F(x,n,r,m,f);int lot=n/400;if(lot<1)lot=1;for(int i=two_n-1;i>0;i--){int j=(int)(xrnd(x)*(i+1)),t=two_c[i];two_c[i]=two_c[j];two_c[j]=t;}
  for(int p=0;p<two_n;p+=lot){int q=p+lot<two_n?p+lot:two_n,c=0;for(int i=p;i<q;i++)if(f[two_c[i]]==1){kd[two_c[i]]=3-kd[two_c[i]];c++;}if(!c)continue;double F1=two_F(x,n,r,m,f);
    if(F1<F0){x->heat+=F0-F1;F0=F1;KW+=c;}else{for(int i=p;i<q;i++)if(f[two_c[i]]==1)kd[two_c[i]]=3-kd[two_c[i]];KU+=c;break;}}}
