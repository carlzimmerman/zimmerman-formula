/* PWO1: the hand-over in GWP14B's cluster program (FROZEN_CRITERIA.md section 2). Put into its text (read only) by pwo1_build.py. Units 1e12 Msun, kpc, Gyr. k: shells in order of radius.
   Same as in pwo1_orbits.c: the push's energy between two calm shells goes half to each, then evenly by mass over the PWO_WIN shells to both sides, every piece exactly once; each calm shell gets the speed in a direction even over the sphere; then everything is free. */
double PWO_TH=0,PWO_S=1,PWO_EF=1,PWO_OUT[8];int PWO_MODE=0,PWO_WIN=10;
static void pwo_hand(XC*X,const KEY*k,int n,const double*r,double*v,const double*m,double*L,double*f,char*st,double*rt){
  int*id=malloc((n+1)*sizeof(int)),nc=0;for(int s=0;s<n;s++)if(f[k[s].i]>0)id[nc++]=k[s].i;double*e=calloc(nc+2,8),*A=calloc(nc+2,8),*B=calloc(nc+2,8),C=0,W=0,Rp=0,need=0,mp=0,gave=0;const double a0=X->a0;
  for(int j=0;j<nc;j++){C+=m[id[j]];double p=r[id[j]],q=j<nc-1?r[id[j+1]]:p*50,z=0;int n1=1+(int)(60*(q-p)/(p+1e-3));if(n1>4000)n1=4000;double h=(q-p)/n1;for(int i=0;i<n1;i++){double x=p+(i+.5)*h,u=xU(X,C,x);z+=(x*x+X->e2)*u;if(u>0&&x>Rp)Rp=x;}z*=h*a0*a0/X->G;W+=z;if(j<nc-1){e[j]+=.5*z;e[j+1]+=.5*z;}else e[j]+=z;}
  for(int j=0;j<nc;j++)B[j+1]=B[j]+m[id[j]];for(int j=0;j<nc;j++){int l=j-PWO_WIN<0?0:j-PWO_WIN,h=j+PWO_WIN>nc-1?nc-1:j+PWO_WIN;double q=e[j]/(B[h+1]-B[l]);A[l]+=q;A[h+1]-=q;}
  double z=0;for(int j=0;j<nc;j++){int i=id[j];z+=A[j];double w=sqrt(2*PWO_EF*(z>0?z:0)),mu=2*xrnd(X)-1,si=sqrt(1-mu*mu),ph=2*M_PI*xrnd(X),u=L[i]/r[i];f[i]=0;if(r[i]<Rp){mp+=m[i];}if(PWO_MODE==1||w<=0)continue;if(PWO_MODE==2){mu=mu<0?-1:1;si=0;}if(PWO_MODE==3){mu=0;si=1;}
    double k0=.5*m[i]*(v[i]*v[i]+u*u),a=u+w*si*cos(ph),b=w*si*sin(ph);v[i]+=w*mu;u=sqrt(a*a+b*b);L[i]=u*r[i];gave+=.5*m[i]*(v[i]*v[i]+u*u)-k0;if(!st[i]&&r[i]<Rp){st[i]=1;rt[i]=r[i];}}
  PWO_OUT[0]=W;PWO_OUT[1]=gave;PWO_OUT[2]=Rp;PWO_OUT[3]=mp;PWO_OUT[4]=nc;PWO_OUT[6]=X->warm;PWO_OUT[7]=X->heat;(void)need;free(id);free(e);free(A);free(B);}
