/* SYN22: the peaks law on a grid. Matter = point masses on the nodes. For each size sqrt(s) all maxima of the blurred matter are found, refined, and their full variation added to the potential.
   Coarser copies of the blurred matter (levels) make the large sizes cheap; the sums stay exact to about 1e-8. Information only. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
typedef struct { int n[3]; double h,o[3],var,*a; } Lev;
static void gaus(double p,double o,double h,int n,double v,int *lo,int *hi,double *g,int ord,double R){ int a=(int)ceil((p-R-o)/h),b=(int)floor((p+R-o)/h); if(a<0)a=0; if(b>n-1)b=n-1; *lo=a; *hi=b; double c=1/sqrt(2*PI*v); for(int i=a;i<=b;i++){ double d=p-(o+i*h),e=c*exp(-d*d/2/v); g[i-a]=e; if(ord){ g[i-a+4096]=-d/v*e; g[i-a+8192]=(d*d/v-1)/v*e; g[i-a+12288]=(-d*d/v+3)*d/v/v*e; } } }
/* blur a level onto nodes o2+i*h2 */
static void blur(const Lev *L,double rv,const int *n2,const double *o2,double h2,double *out,double f){
  double R=5.7*sqrt(rv); static __thread double g[16384]; const int *n=L->n; int lo,hi;
  double *t1=calloc((size_t)n[0]*n[1]*n2[2],8),*t2=calloc((size_t)n[0]*n2[1]*n2[2],8);
  for(int k=0;k<n2[2];k++){ gaus(o2[2]+k*h2,L->o[2],L->h,n[2],rv,&lo,&hi,g,0,R); int m=hi-lo+1; if(m<=0)continue; for(long q=0;q<(long)n[0]*n[1];q++){ const double *a=L->a+q*n[2]+lo; double s=0; for(int i=0;i<m;i++)s+=a[i]*g[i]; t1[q*n2[2]+k]=s; } }
  for(int j=0;j<n2[1];j++){ gaus(o2[1]+j*h2,L->o[1],L->h,n[1],rv,&lo,&hi,g,0,R); for(int x=0;x<n[0];x++){ double *b=t2+((long)x*n2[1]+j)*n2[2]; for(int i=lo;i<=hi;i++){ const double *a=t1+((long)x*n[1]+i)*n2[2]; double w=g[i-lo]; for(int k=0;k<n2[2];k++)b[k]+=w*a[k]; } } }
  long m2=(long)n2[1]*n2[2]; memset(out,0,(size_t)n2[0]*m2*8);
  for(int x=0;x<n2[0];x++){ gaus(o2[0]+x*h2,L->o[0],L->h,n[0],rv,&lo,&hi,g,0,R); double *b=out+x*m2; for(int i=lo;i<=hi;i++){ const double *a=t2+i*m2; double w=g[i-lo]*f; for(long k=0;k<m2;k++)b[k]+=w*a[k]; } }
  free(t1); free(t2); }
/* density and derivatives up to third order at p: r[0]; d1[3]; d2[xx,yy,zz,xy,xz,yz]; d3[xxx,yyy,zzz,xxy,xxz,xyy,yyz,xzz,yzz,xyz] */
static void deriv(const Lev *L,double rv,const double *p,double *r,double *d1,double *d2,double *d3){
  static __thread double gx[16384],gy[16384],gz[16384]; int lx,hx,ly,hy,lz,hz; double R=6*sqrt(rv); gaus(p[0],L->o[0],L->h,L->n[0],rv,&lx,&hx,gx,1,R); gaus(p[1],L->o[1],L->h,L->n[1],rv,&ly,&hy,gy,1,R); gaus(p[2],L->o[2],L->h,L->n[2],rv,&lz,&hz,gz,1,R); int mz=hz-lz+1; double T[4][4][4]; memset(T,0,sizeof T);
  for(int x=lx;x<=hx;x++){ double A[4][4]; memset(A,0,sizeof A); for(int y=ly;y<=hy;y++){ const double *a=L->a+((long)x*L->n[1]+y)*L->n[2]+lz; double s0=0,s1=0,s2=0,s3=0; for(int k=0;k<mz;k++){ double q=a[k]; s0+=q*gz[k]; s1+=q*gz[k+4096]; s2+=q*gz[k+8192]; s3+=q*gz[k+12288]; } double s[4]={s0,s1,s2,s3}; for(int j=0;j<4;j++){ double w=gy[y-ly+4096*j]; for(int k=0;k+j<4;k++)A[j][k]+=w*s[k]; } }
    for(int i=0;i<4;i++){ double w=gx[x-lx+4096*i]; for(int j=0;i+j<4;j++)for(int k=0;i+j+k<4;k++)T[i][j][k]+=w*A[j][k]; } }
  *r=T[0][0][0]; d1[0]=T[1][0][0]; d1[1]=T[0][1][0]; d1[2]=T[0][0][1]; d2[0]=T[2][0][0]; d2[1]=T[0][2][0]; d2[2]=T[0][0][2]; d2[3]=T[1][1][0]; d2[4]=T[1][0][1]; d2[5]=T[0][1][1];
  d3[0]=T[3][0][0]; d3[1]=T[0][3][0]; d3[2]=T[0][0][3]; d3[3]=T[2][1][0]; d3[4]=T[2][0][1]; d3[5]=T[1][2][0]; d3[6]=T[0][2][1]; d3[7]=T[1][0][2]; d3[8]=T[0][1][2]; d3[9]=T[1][1][1]; }
static void jacobi(const double *d,double *l,double Q[3][3]){ double A[3][3]={{d[0],d[3],d[4]},{d[3],d[1],d[5]},{d[4],d[5],d[2]}}; for(int i=0;i<3;i++)for(int j=0;j<3;j++)Q[i][j]=i==j; for(int it=0;it<30;it++){ int p=0,q=1; double m=fabs(A[0][1]); if(fabs(A[0][2])>m){m=fabs(A[0][2]);p=0;q=2;} if(fabs(A[1][2])>m){m=fabs(A[1][2]);p=1;q=2;} if(m<1e-15*(fabs(A[0][0])+fabs(A[1][1])+fabs(A[2][2])))break; double t=(A[q][q]-A[p][p])/(2*A[p][q]); t=(t>=0?1:-1)/(fabs(t)+sqrt(t*t+1)); double c=1/sqrt(t*t+1),s=t*c; for(int k=0;k<3;k++){double a=A[k][p],b=A[k][q];A[k][p]=c*a-s*b;A[k][q]=s*a+c*b;} for(int k=0;k<3;k++){double a=A[p][k],b=A[q][k];A[p][k]=c*a-s*b;A[q][k]=s*a+c*b;} for(int k=0;k<3;k++){double a=Q[k][p],b=Q[k][q];Q[k][p]=c*a-s*b;Q[k][q]=s*a+c*b;} } for(int i=0;i<3;i++)l[i]=A[i][i]; }
/* potential phi is added to; returns the extra energy; pk gets (size, x, y, z, energy share, mass seen) for up to maxpk peaks */
double extra(const double *rho,const int *n,double h,const double *o,double G,double a0,const double *lE,const double *kE,double lu0,double dlu,int nu,double s0,double dl,int ns,double m1,double *phi,double *pk,int maxpk,int *npk){
  Lev L[14]; int nl=1; L[0].h=h; L[0].var=0; L[0].a=(double*)rho; for(int i=0;i<3;i++){L[0].n[i]=n[i];L[0].o[i]=o[i];}
  double U=0; *npk=0; double *b=0; long cap=0;
  for(int is=0;is<ns;is++){ double s=s0*exp(is*dl),sg=sqrt(s);
    while(nl<14&&4*pow(4,nl)*h*h<=s){ Lev *A=&L[nl-1],*B=&L[nl]; B->h=2*A->h; B->var=pow(4,nl)*h*h; double pad=5*sqrt(B->var); long tot=1; for(int i=0;i<3;i++){ double w=(A->n[i]-1)*A->h; double e=nl==1?pad:3*B->h; B->n[i]=(int)ceil((w+2*e)/B->h)+1; B->o[i]=A->o[i]+w/2-(B->n[i]-1)*B->h/2; tot*=B->n[i]; } B->a=malloc(tot*8); blur(A,B->var-A->var,B->n,B->o,B->h,B->a,B->h*B->h*B->h); nl++; }
    int lv=0; for(int i=1;i<nl;i++) if(4*L[i].var<=s) lv=i; Lev *A=&L[lv]; double rv=s-A->var; int st=(lv==0&&sg>=3*h)?2:1; int ne[3]; double oe[3],he=st*A->h; long tot=1; for(int i=0;i<3;i++){ ne[i]=(A->n[i]-1)/st+1; oe[i]=A->o[i]; tot*=ne[i]; }
    if(tot>cap){ free(b); b=malloc(tot*8); cap=tot; } blur(A,rv,ne,oe,he,b,1.); double fl=m1/pow(2*PI*s,1.5); long sy=ne[2],sx=(long)ne[1]*ne[2]; double found[600][3]; int nf=0;
    for(int x=0;x<ne[0];x++)for(int y=0;y<ne[1];y++)for(int z=0;z<ne[2];z++){ long c=x*sx+y*sy+z; double v=b[c]; if(v<fl)continue; int ok=1; for(int i=-1;i<2&&ok;i++){ if(x+i<0||x+i>=ne[0])continue; for(int j=-1;j<2&&ok;j++){ if(y+j<0||y+j>=ne[1])continue; for(int k=-1;k<2;k++){ if(z+k<0||z+k>=ne[2]||(!i&&!j&&!k))continue; double w=b[c+i*sx+j*sy+k]; if(w>v||(w==v&&(i*9+j*3+k)<0)){ok=0;break;} } } } if(!ok)continue;
      double p[3]={oe[0]+x*he,oe[1]+y*he,oe[2]+z*he},r,d1[3],d2[6],d3[10],l[3],Q[3][3]; int good=0;
      for(int it=0;it<14;it++){ deriv(A,rv,p,&r,d1,d2,d3); jacobi(d2,l,Q); double q[3]={0,0,0},nn=0; int nd=1; for(int i=0;i<3;i++){ double g=Q[0][i]*d1[0]+Q[1][i]*d1[1]+Q[2][i]*d1[2]; double e; if(l[i]<-1e-9*r/s)e=-g/l[i]; else {nd=0;e=g*s/r*2;} for(int k=0;k<3;k++)q[k]+=Q[k][i]*e; } for(int k=0;k<3;k++)nn+=q[k]*q[k]; nn=sqrt(nn); if(nd&&nn<1e-7*sg){good=1;break;} double c2=nn>.4*sg?.4*sg/nn:1; for(int k=0;k<3;k++)p[k]+=c2*q[k]; }
      if(!good)continue; int dup=0; for(int i=0;i<nf;i++){ double q=0; for(int k=0;k<3;k++)q+=(p[k]-found[i][k])*(p[k]-found[i][k]); if(q<1e-6*s)dup=1; } if(dup||nf>=600)continue; for(int k=0;k<3;k++)found[nf][k]=p[k]; nf++;
      double mp=r/fl/2; double t=1,tl=0; if(mp<=.5)continue; if(mp<1){ double q=(mp-.5)*2; t=q*q*(3-2*q); tl=6*q*(1-q)*2*mp/t; }        /* particle noise: peaks that see less than m1..2 m1 fade out, in the energy itself */
      double D=-s*s*s*l[0]*l[1]*l[2]/(r*r*r); if(D<=0)continue; double lu=log(G*r*sg/a0),fu=(lu-lu0)/dlu; int iu=(int)fu; if(iu<0)iu=0; if(iu>nu-2)iu=nu-2; fu-=iu; double E=exp(lE[iu]+fu*(lE[iu+1]-lE[iu])),nn=2+kE[iu]+fu*(kE[iu+1]-kE[iu])+tl; double q=s*dl*G*r*r*s*sg*E*t*D; U-=q;
      double H3[3][3][3]; H3[0][0][0]=d3[0];H3[1][1][1]=d3[1];H3[2][2][2]=d3[2]; 
#define S3(i,j,k,v) H3[i][j][k]=H3[i][k][j]=H3[j][i][k]=H3[j][k][i]=H3[k][i][j]=H3[k][j][i]=v
      S3(0,0,1,d3[3]);S3(0,0,2,d3[4]);S3(0,1,1,d3[5]);S3(1,1,2,d3[6]);S3(0,2,2,d3[7]);S3(1,2,2,d3[8]);S3(0,1,2,d3[9]);
      double Hi[3][3],T[3]={0,0,0},HT[3]={0,0,0}; int w=0; for(int i=1;i<3;i++)if(l[i]>l[w])w=i; for(int i=0;i<3;i++)for(int j=0;j<3;j++){Hi[i][j]=0;for(int k=0;k<3;k++)Hi[i][j]+=Q[i][k]*Q[j][k]/l[k];}
      for(int c1=0;c1<3;c1++)for(int i=0;i<3;i++)for(int j=0;j<3;j++)T[c1]+=Hi[i][j]*H3[i][j][c1];
      double hw=0,gl=0; for(int i=0;i<3;i++){ gl+=Q[i][w]*(H3[0][0][i]+H3[1][1][i]+H3[2][2][i]); for(int j=0;j<3;j++)for(int k=0;k<3;k++)hw+=Q[i][w]*Q[j][w]*Q[k][w]*H3[i][j][k]; } double lc=fabs(hw*gl)*s*dl/64;      /* a peak about to die: the pull goes as 1/sqrt(distance to its end); average it over the step in size */
      for(int k=0;k<3;k++){ double g=Q[0][k]*T[0]+Q[1][k]*T[1]+Q[2][k]*T[2]; double iv=k==w?l[k]/(l[k]*l[k]+lc):1/l[k]; for(int i=0;i<3;i++)HT[i]+=Q[i][k]*g*iv; }
      double k0=(nn-3)/r-(Hi[0][0]+Hi[1][1]+Hi[2][2])/s; if(*npk<maxpk){ double *u=pk+6*(*npk)++; u[0]=sg;u[1]=p[0];u[2]=p[1];u[3]=p[2];u[4]=q;u[5]=r*pow(2*PI*s,1.5); }
      double R=6.5*sg; int lo[3],hi[3]; for(int i=0;i<3;i++){ lo[i]=(int)ceil((p[i]-R-o[i])/h); hi[i]=(int)floor((p[i]+R-o[i])/h); if(lo[i]<0)lo[i]=0; if(hi[i]>n[i]-1)hi[i]=n[i]-1; }
      static __thread double gz[4096],az[4096]; for(int k=lo[2];k<=hi[2];k++){ az[k]=p[2]-(o[2]+k*h); gz[k]=exp(-az[k]*az[k]/2/s); } double cq=-q*pow(2*PI*s,-1.5);
      for(int i=lo[0];i<=hi[0];i++){ double ax=p[0]-(o[0]+i*h),ex=exp(-ax*ax/2/s); for(int j=lo[1];j<=hi[1];j++){ double ay=p[1]-(o[1]+j*h),e=cq*ex*exp(-ay*ay/2/s); double c0=k0+(Hi[0][0]*ax*ax+Hi[1][1]*ay*ay+2*Hi[0][1]*ax*ay)/s/s+(HT[0]*ax+HT[1]*ay)/s,c1=2*(Hi[0][2]*ax+Hi[1][2]*ay)/s/s+HT[2]/s,c2=Hi[2][2]/s/s; double *f=phi+((long)i*n[1]+j)*n[2]; for(int k=lo[2];k<=hi[2];k++)f[k]+=e*gz[k]*(c0+az[k]*(c1+c2*az[k])); } }
    } }
  for(int i=1;i<nl;i++)free(L[i].a); free(b); return U; }
void deposit(long N,const double *x,double m,const int *n,double h,const double *o,double *rho,unsigned char *in){ memset(rho,0,(size_t)n[0]*n[1]*n[2]*8); for(long q=0;q<N;q++){ double f[3]; int i[3],ok=1; for(int k=0;k<3;k++){ double u=(x[3*q+k]-o[k])/h; i[k]=(int)floor(u); f[k]=u-i[k]; if(i[k]<1||i[k]>n[k]-3)ok=0; } in[q]=ok; if(!ok)continue; for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++)rho[((long)(i[0]+a)*n[1]+i[1]+b)*n[2]+i[2]+c]+=m*(a?f[0]:1-f[0])*(b?f[1]:1-f[1])*(c?f[2]:1-f[2]); } }
void force(long N,const double *x,const int *n,double h,const double *o,const double *phi,const unsigned char *in,double *acc,double *pot){ long sy=n[2],sx=(long)n[1]*n[2]; for(long q=0;q<N;q++){ double g[3]={0,0,0},P=0; if(in[q]){ double f[3]; int i[3],ok=1; for(int k=0;k<3;k++){ double u=(x[3*q+k]-o[k])/h; i[k]=(int)floor(u); f[k]=u-i[k]; if(i[k]<1||i[k]>n[k]-3)ok=0; } if(ok)for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++){ double w=(a?f[0]:1-f[0])*(b?f[1]:1-f[1])*(c?f[2]:1-f[2]); const double *z=phi+(long)(i[0]+a)*sx+(i[1]+b)*sy+i[2]+c; P+=w**z; g[0]-=w*(z[sx]-z[-sx])/2/h; g[1]-=w*(z[sy]-z[-sy])/2/h; g[2]-=w*(z[1]-z[-1])/2/h; } } acc[3*q]=g[0];acc[3*q+1]=g[1];acc[3*q+2]=g[2];pot[q]=P; } }
