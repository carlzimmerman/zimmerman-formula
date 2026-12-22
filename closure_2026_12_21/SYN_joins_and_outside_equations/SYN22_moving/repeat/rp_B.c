// Blind repeat of SYN22 B: particles on a grid under U = U_Newton + U_extra(peaks of the blurred matter), full variation.
// Matter goes to the grid with quadratic splines (variance h^2/4) and to coarser grids with [1 4 6 4 1]/8 (variance H^2 each), so every
// blur has exactly total variance s: Gaussian of variance t = s - v(level) (Newton: s - 2v, as reading the potential back blurs once more). Newton uses 1/r = Int 2 pi g_s(r) ds over the same sizes.
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
#define ML 9
typedef double D;
static int NL,n[ML][3],NS,NU,lev[200]; static D H[ML],x0[ML][3],V[ML],S[200],DL,G,A0,EPS,LU0,DLU; static const D*LE,*NE;
static D *m[ML],*fN[ML],*fE[ML],*B,*T1,*T2; static size_t sz[ML];
D UN,UE; int NPK[200]; D PKmain[4]; int NOSHIFT=0,EXTRA=1; D LF[ML]={0,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2}; void setlf(D a,D b,D c){LF[1]=a;LF[2]=b;for(int i=3;i<ML;i++)LF[i]=c;}
D *grid(int l,int w){return w==0?m[l]:w==1?fN[l]:fE[l];}
void counts(int*o){for(int i=0;i<NS;i++)o[i]=NPK[i];}
void energies(D*o){o[0]=UN;o[1]=UE;}
void flags(int ns,int ex){NOSHIFT=ns;EXTRA=ex;}
int setup(int nx,int ny,int nz,D h,int nl,D amin,D amax,D dl,D g,D a0,D eps,const D*le,const D*ne,D lu0,D dlu,int nu){
  NL=nl;DL=dl;G=g;A0=a0;EPS=eps;LE=le;NE=ne;LU0=lu0;DLU=dlu;NU=nu; int N[3]={nx,ny,nz};
  for(int l=0;l<nl;l++){sz[l]=1;H[l]=h*(1<<l);V[l]=l?V[l-1]+H[l-1]*H[l-1]:h*h/4; for(int c=0;c<3;c++){n[l][c]=l?n[l-1][c]/2+4:N[c]; x0[l][c]=l?x0[l-1][c]-2*H[l]:-h*(N[c]-1)/2.; sz[l]*=n[l][c];}
    free(m[l]);free(fN[l]);free(fE[l]); m[l]=calloc(sz[l],8);fN[l]=calloc(sz[l],8);fE[l]=calloc(sz[l],8);}
  free(B);free(T1);free(T2);B=malloc(sz[0]*8+8000);T1=malloc(sz[0]*8+8000);T2=malloc(sz[0]*8+8000);
  NS=0; for(D l=2*log(amin);l<2*log(amax)&&NS<200;l+=dl){S[NS]=exp(l);int L=0;while(L+1<nl&&sqrt(S[NS])>=LF[L+1]*H[L+1])L++;lev[NS++]=L;} return NS;}
static void conv(const D*in,D*o,const int*N,int ax,const D*k,int r){ // symmetric kernel k[0..r] along ax
  size_t st=ax==2?1:ax==1?N[2]:(size_t)N[1]*N[2],outer=ax==0?1:ax==1?N[0]:(size_t)N[0]*N[1]; int L=N[ax];
  for(size_t q=0;q<outer;q++){const D*a=in+q*L*st;D*b=o+q*L*st;
    if(ax==2){for(int i=0;i<L;i++)b[i]=k[0]*a[i]; for(int d=1;d<=r&&d<L;d++){D w=k[d];for(int i=0;i<L-d;i++)b[i]+=w*a[i+d];for(int i=d;i<L;i++)b[i]+=w*a[i-d];}}
    else for(int i=0;i<L;i++){D*bi=b+i*st;const D*a0_=a+i*st;for(size_t z=0;z<st;z++)bi[z]=k[0]*a0_[z];for(int d=1;d<=r;d++){D w=k[d];
      if(i-d>=0&&i+d<L){const D*p=a+(i-d)*st,*u=a+(i+d)*st;for(size_t z=0;z<st;z++)bi[z]+=w*(p[z]+u[z]);}else if(i-d>=0){const D*p=a+(i-d)*st;for(size_t z=0;z<st;z++)bi[z]+=w*p[z];}else if(i+d<L){const D*p=a+(i+d)*st;for(size_t z=0;z<st;z++)bi[z]+=w*p[z];}}}}}
static const D RW[5]={.125,.5,.75,.5,.125};
static void restr(int l){ // m[l] -> m[l+1]
  int*a=n[l],*b=n[l+1]; memset(m[l+1],0,sz[l+1]*8);
  // z, then y, then x
  D*t1=calloc((size_t)a[0]*a[1]*b[2],8),*t2=calloc((size_t)a[0]*b[1]*b[2],8);
  for(size_t q=0;q<(size_t)a[0]*a[1];q++){const D*p=m[l]+q*a[2];D*o=t1+q*b[2];for(int j=0;j<b[2];j++)for(int e=-2;e<=2;e++){int i=2*(j-2)+e;if(i>=0&&i<a[2])o[j]+=RW[e+2]*p[i];}}
  for(int x=0;x<a[0];x++)for(int j=0;j<b[1];j++)for(int e=-2;e<=2;e++){int i=2*(j-2)+e;if(i>=0&&i<a[1]){D*o=t2+((size_t)x*b[1]+j)*b[2];const D*p=t1+((size_t)x*a[1]+i)*b[2];for(int z=0;z<b[2];z++)o[z]+=RW[e+2]*p[z];}}
  size_t P=(size_t)b[1]*b[2]; for(int j=0;j<b[0];j++)for(int e=-2;e<=2;e++){int i=2*(j-2)+e;if(i>=0&&i<a[0]){D*o=m[l+1]+j*P;const D*p=t2+i*P;for(size_t z=0;z<P;z++)o[z]+=RW[e+2]*p[z];}}
  free(t1);free(t2);}
static void prol(D**f,int l){ // f[l+1] added into f[l], transpose of restr
  int*a=n[l],*b=n[l+1]; size_t P=(size_t)b[1]*b[2]; D*t2=calloc(a[0]*P,8),*t1=calloc((size_t)a[0]*a[1]*b[2],8);
  for(int j=0;j<b[0];j++)for(int e=-2;e<=2;e++){int i=2*(j-2)+e;if(i>=0&&i<a[0]){const D*o=f[l+1]+j*P;D*p=t2+i*P;for(size_t z=0;z<P;z++)p[z]+=RW[e+2]*o[z];}}
  for(int x=0;x<a[0];x++)for(int j=0;j<b[1];j++)for(int e=-2;e<=2;e++){int i=2*(j-2)+e;if(i>=0&&i<a[1]){const D*o=t2+((size_t)x*b[1]+j)*b[2];D*p=t1+((size_t)x*a[1]+i)*b[2];for(int z=0;z<b[2];z++)p[z]+=RW[e+2]*o[z];}}
  for(size_t q=0;q<(size_t)a[0]*a[1];q++){D*p=f[l]+q*a[2];const D*o=t1+q*b[2];for(int j=0;j<b[2];j++)for(int e=-2;e<=2;e++){int i=2*(j-2)+e;if(i>=0&&i<a[2])p[i]+=RW[e+2]*o[j];}}
  free(t1);free(t2);}
typedef struct{int lo[3],hi[3];D g[3][4][400];}W;
static void win(int l,const D*p,D t,W*w){D c=1/sqrt(2*PI*t),R=5*sqrt(t);for(int a=0;a<3;a++){int lo=(int)ceil((p[a]-R-x0[l][a])/H[l]),hi=(int)floor((p[a]+R-x0[l][a])/H[l]);if(lo<0)lo=0;if(hi>n[l][a]-1)hi=n[l][a]-1;w->lo[a]=lo;w->hi[a]=hi;
  for(int i=lo;i<=hi;i++){D y=p[a]-(x0[l][a]+i*H[l]),u=y/t,g=c*exp(-y*u/2);int j=i-lo;w->g[a][0][j]=g;w->g[a][1][j]=-u*g;w->g[a][2][j]=(u*u-1/t)*g;w->g[a][3][j]=(-u*u*u+3*u/t)*g;}}}
// moments q[a][b][c], a+b+c<=3
static void mom(int l,const W*w,D q[4][4][4]){memset(q,0,64*8);const D*M=m[l];int nz=w->hi[2]-w->lo[2]+1;
  for(int i=w->lo[0];i<=w->hi[0];i++){D r[4][4]={{0}};for(int j=w->lo[1];j<=w->hi[1];j++){const D*p=M+((size_t)i*n[l][1]+j)*n[l][2]+w->lo[2];D z0=0,z1=0,z2=0,z3=0;const D*g0=w->g[2][0],*g1=w->g[2][1],*g2=w->g[2][2],*g3=w->g[2][3];
      for(int k=0;k<nz;k++){D v=p[k];z0+=v*g0[k];z1+=v*g1[k];z2+=v*g2[k];z3+=v*g3[k];} D z[4]={z0,z1,z2,z3};int jj=j-w->lo[1];for(int b=0;b<4;b++)for(int c=0;b+c<4;c++)r[b][c]+=w->g[1][b][jj]*z[c];}
    int ii=i-w->lo[0];for(int a=0;a<4;a++)for(int b=0;a+b<4;b++)for(int c=0;a+b+c<4;c++)q[a][b][c]+=w->g[0][a][ii]*r[b][c];}}
static D inv3(const D h[3][3],D v[3][3]){D c0=h[1][1]*h[2][2]-h[1][2]*h[1][2],c1=h[0][2]*h[1][2]-h[0][1]*h[2][2],c2=h[0][1]*h[1][2]-h[0][2]*h[1][1],d=h[0][0]*c0+h[0][1]*c1+h[0][2]*c2;
  v[0][0]=c0/d;v[0][1]=v[1][0]=c1/d;v[0][2]=v[2][0]=c2/d;v[1][1]=(h[0][0]*h[2][2]-h[0][2]*h[0][2])/d;v[1][2]=v[2][1]=(h[0][2]*h[0][1]-h[0][0]*h[1][2])/d;v[2][2]=(h[0][0]*h[1][1]-h[0][1]*h[0][1])/d;return d;}
static int neg(const D h[3][3],D d){return h[0][0]<0&&h[0][0]*h[1][1]-h[0][1]*h[0][1]>0&&d<0;}
static W w;
static int peak(int l,D s,D t,D wt,D*p,D(*seen)[3],int ns){
  D q[4][4][4],h[3][3],v[3][3],d; D st[3]={p[0],p[1],p[2]}; int ok=0;
  for(int it=0;it<40;it++){win(l,p,t,&w);mom(l,&w,q);D g[3]={q[1][0][0],q[0][1][0],q[0][0][1]};h[0][0]=q[2][0][0];h[1][1]=q[0][2][0];h[2][2]=q[0][0][2];h[0][1]=h[1][0]=q[1][1][0];h[0][2]=h[2][0]=q[1][0][1];h[1][2]=h[2][1]=q[0][1][1];d=inv3(h,v);
    D dx[3],a=0;if(neg(h,d)){for(int c=0;c<3;c++)dx[c]=-(v[c][0]*g[0]+v[c][1]*g[1]+v[c][2]*g[2]);}else{D tr=fabs(h[0][0])+fabs(h[1][1])+fabs(h[2][2]);for(int c=0;c<3;c++)dx[c]=g[c]/tr;}
    for(int c=0;c<3;c++)a+=dx[c]*dx[c];a=sqrt(a);if(a<1e-9*H[l]&&neg(h,d)){ok=1;break;}D f=a>.5*H[l]?.5*H[l]/a:1;for(int c=0;c<3;c++)p[c]+=f*dx[c];
    if(fabs(p[0]-st[0])>4*H[l]||fabs(p[1]-st[1])>4*H[l]||fabs(p[2]-st[2])>4*H[l])return 0;}
  if(!ok)return 0; for(int i=0;i<ns;i++){D a=0;for(int c=0;c<3;c++)a+=pow(seen[i][c]-p[c],2);if(a<1e-6*H[l]*H[l])return 0;}
  D r=q[0][0][0],u=G*r*sqrt(s)/A0,x=(log(u)-LU0)/DLU;int i=(int)x;if(i<0)i=0;if(i>NU-2)i=NU-2;x-=i;D e=exp(LE[i]*(1-x)+LE[i+1]*x),nn=NE[i]*(1-x)+NE[i+1]*x;
  D F=G*r*r*pow(s,1.5)*e,Dt=-s*s*s*d/(r*r*r),e2=EPS*EPS,D2=Dt*Dt,Dr=Dt*D2/(D2+e2),Dp=(D2*D2+3*D2*e2)/((D2+e2)*(D2+e2));
  UE-=wt*F*Dr; D c0=-wt*(F*nn/r*Dr-3*F*Dp*Dt/r),c2=-wt*F*Dp*Dt;
  // t_c = v_ab T_abc
  D T[3][3][3];for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++){int k[3]={0,0,0};k[a]++;k[b]++;k[c]++;T[a][b][c]=q[k[0]][k[1]][k[2]];}
  D tt[3]={0,0,0},qq[3];for(int c=0;c<3;c++)for(int a=0;a<3;a++)for(int b=0;b<3;b++)tt[c]+=v[a][b]*T[a][b][c];for(int c=0;c<3;c++)qq[c]=NOSHIFT?0:v[c][0]*tt[0]+v[c][1]*tt[1]+v[c][2]*tt[2];
  D K[3][3][3];memset(K,0,sizeof K);K[0][0][0]=c0;K[2][0][0]=c2*v[0][0];K[0][2][0]=c2*v[1][1];K[0][0][2]=c2*v[2][2];K[1][1][0]=2*c2*v[0][1];K[1][0][1]=2*c2*v[0][2];K[0][1][1]=2*c2*v[1][2];K[1][0][0]=-c2*qq[0];K[0][1][0]=-c2*qq[1];K[0][0][1]=-c2*qq[2];
  int nz=w.hi[2]-w.lo[2]+1;for(int a=w.lo[0];a<=w.hi[0];a++){int ia=a-w.lo[0];D R[3][3]={{0}};for(int k=0;k<3;k++)for(int b=0;k+b<3;b++)for(int c=0;k+b+c<3;c++)R[b][c]+=K[k][b][c]*w.g[0][k][ia];
    for(int b=w.lo[1];b<=w.hi[1];b++){int ib=b-w.lo[1];D z[3]={0,0,0};for(int k=0;k<3;k++)for(int c=0;k+c<3;c++)z[c]+=R[k][c]*w.g[1][k][ib];D*o=fE[l]+((size_t)a*n[l][1]+b)*n[l][2]+w.lo[2];for(int k=0;k<nz;k++)o[k]+=z[0]*w.g[2][0][k]+z[1]*w.g[2][1][k]+z[2]*w.g[2][2][k];}}
  return 1;}
static D SEEN[200000][3];
void field(void){ // from m[0]: potentials fN[0], fE[0] per unit mass, UN, UE
  UN=UE=0;for(int l=0;l+1<NL;l++)restr(l);for(int l=0;l<NL;l++){memset(fN[l],0,sz[l]*8);memset(fE[l],0,sz[l]*8);}
  for(int j=0;j<NS;j++){int l=lev[j],*N=n[l];D s=S[j],t=s-V[l],tn=t-V[l],wt=s*DL,k[400];int r=(int)(5*sqrt(tn)/H[l])+1;if(r>399)r=399;for(int i=0;i<=r;i++)k[i]=exp(-i*i*H[l]*H[l]/2/tn)/sqrt(2*PI*tn);
    conv(m[l],T1,N,2,k,r);conv(T1,T2,N,1,k,r);conv(T2,B,N,0,k,r);D c=-2*PI*G*wt,mx=0;for(size_t i=0;i<sz[l];i++){fN[l][i]+=c*B[i];if(B[i]>mx)mx=B[i];}
    NPK[j]=0;if(!EXTRA)continue;{D k2[4],z=0;for(int i=0;i<4;i++){k2[i]=exp(-i*i*H[l]*H[l]/2/V[l]);z+=i?2*k2[i]:k2[i];}for(int i=0;i<4;i++)k2[i]/=z;conv(B,T1,N,2,k2,3);conv(T1,T2,N,1,k2,3);conv(T2,B,N,0,k2,3);}int P=N[2],Q=N[1]*N[2],ns=0;D cut=1e-8*mx;
    for(int x=1;x<N[0]-1;x++)for(int y=1;y<N[1]-1;y++){const D*b=B+(size_t)x*Q+y*P;for(int z=1;z<P-1;z++){D v=b[z];if(v<cut||v<b[z-1]||v<=b[z+1]||v<b[z-P]||v<=b[z+P]||v<b[z-Q]||v<=b[z+Q])continue;
        int bad=0;for(int a=-1;a<=1&&!bad;a++)for(int e=-1;e<=1&&!bad;e++)for(int f=-1;f<=1;f++)if(b[z+a*Q+e*P+f]>v){bad=1;break;}if(bad)continue;
        D h2=H[l]*H[l],hx=(b[z+Q]+b[z-Q]-2*v)/h2,hy=(b[z+P]+b[z-P]-2*v)/h2,hz=(b[z+1]+b[z-1]-2*v)/h2,hxy=(b[z+Q+P]+b[z-Q-P]-b[z+Q-P]-b[z-Q+P])/4/h2;D De=-s*s*s*(hx*hy-hxy*hxy)*hz/(v*v*v);if(De<EPS*.03)continue;
        D p[3]={x0[l][0]+x*H[l],x0[l][1]+y*H[l],x0[l][2]+z*H[l]};if(ns<200000&&peak(l,s,t,wt,p,SEEN,ns)){memcpy(SEEN[ns++],p,24);}}}
    NPK[j]=ns;}
  for(size_t l=0;l<NL;l++)for(size_t i=0;i<sz[l];i++)UN+=.5*m[l][i]*fN[l][i];
  for(int l=NL-2;l>=0;l--){prol(fN,l);if(EXTRA)prol(fE,l);}}
static inline int spl(const D*x,int*i0,D wv[3][3],D dw[3][3]){for(int c=0;c<3;c++){D f=(x[c]-x0[0][c])/H[0];int i=(int)floor(f+.5);if(!(i>=1&&i<=n[0][c]-2))return 0;D d=f-i;i0[c]=i-1;wv[c][0]=.5*(.5-d)*(.5-d);wv[c][1]=.75-d*d;wv[c][2]=.5*(.5+d)*(.5+d);dw[c][0]=-(.5-d)/H[0];dw[c][1]=-2*d/H[0];dw[c][2]=(.5+d)/H[0];}return 1;}
int deposit(const D*x,const D*mp,int N){memset(m[0],0,sz[0]*8);int out=0;for(int i=0;i<N;i++){int k[3];D a[3][3],b[3][3];if(!spl(x+3*i,k,a,b)){out++;continue;}for(int u=0;u<3;u++)for(int v=0;v<3;v++){D q=mp[i]*a[0][u]*a[1][v];D*o=m[0]+((size_t)(k[0]+u)*n[0][1]+k[1]+v)*n[0][2]+k[2];o[0]+=q*a[2][0];o[1]+=q*a[2][1];o[2]+=q*a[2][2];}}return out;}
void sample(const D*f,const D*x,int N,D*acc,D*pot){ // adds -grad f and f
  for(int i=0;i<N;i++){int k[3];D a[3][3],b[3][3];if(!spl(x+3*i,k,a,b))continue;D g[3]={0,0,0},p=0;for(int u=0;u<3;u++)for(int v=0;v<3;v++){const D*o=f+((size_t)(k[0]+u)*n[0][1]+k[1]+v)*n[0][2]+k[2];D z=o[0]*a[2][0]+o[1]*a[2][1]+o[2]*a[2][2],dz=o[0]*b[2][0]+o[1]*b[2][1]+o[2]*b[2][2];g[0]+=b[0][u]*a[1][v]*z;g[1]+=a[0][u]*b[1][v]*z;g[2]+=a[0][u]*a[1][v]*dz;p+=a[0][u]*a[1][v]*z;}
    for(int c=0;c<3;c++)acc[3*i+c]-=g[c];pot[i]+=p;}}
