/* CXC3B: blind second program. Smoothed particle hydrodynamics (SPH) + kd-tree gravity.
   Species 0 = clock (P=K rho^(1+1/n), K carried by each particle, no heat at shocks) or bodies (no pressure);
   species 1 = hot gas (gamma 5/3, entropy variable A, shock heat kept). Two galaxy points. Species meet only through gravity.
   Units kpc, km/s, 1e10 Msun. Usage: cxc3b_sph IC.bin OUT.txt key=value ... */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define G 43009.17
#ifndef LEAF
#define LEAF 8
#endif
#ifndef GL
#define GL 2
#endif
#define NGBT 50.0
#define CW 3.3422538049298023   /* 21/(2 pi) */
#define MAXC 200000
typedef struct {int n,sph,lev,nn; double gam; double *x,*v,*m,*A,*H,*rho,*a,*ag,*dA,*vp,*zeta,*pr,*cs,*bal,*divv; int*id;
  float *nb; /* node: cx cy cz hx hy hz comx comy comz mass size hmax */ int *lo,*hi;} Sp;
static Sp S[2]; static double gx[6],gv[6],ga[6],gm[2]; static double eps=20,theta=0.6,hmin=15,alpha=1,cour=0.3,box[3]={0,0,0};static int noself=0,rigid=0;
static double vsmax_dt;
static double wt(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static double T_[6];
/* ---------- tree ---------- */
static int *ix; static double *kx;
static void sel(int*a,int l,int r,int k,int d,double*x){while(l<r){double p=x[3*a[(l+r)/2]+d];int i=l,j=r;while(i<=j){while(x[3*a[i]+d]<p)i++;while(x[3*a[j]+d]>p)j--;if(i<=j){int t=a[i];a[i]=a[j];a[j]=t;i++;j--;}}if(k<=j)r=j;else if(k>=i)l=i;else return;}}
static void split(Sp*s,int nd,int lo,int hi,int lev){s->lo[nd]=lo;s->hi[nd]=hi;if(lev==s->lev)return;
  double mn[3]={1e30,1e30,1e30},mx[3]={-1e30,-1e30,-1e30};for(int i=lo;i<hi;i++)for(int k=0;k<3;k++){double q=s->x[3*ix[i]+k];if(q<mn[k])mn[k]=q;if(q>mx[k])mx[k]=q;}
  int d=0;for(int k=1;k<3;k++)if(mx[k]-mn[k]>mx[d]-mn[d])d=k;int m=(lo+hi)/2;sel(ix,lo,hi-1,m,d,s->x);split(s,2*nd+1,lo,m,lev+1);split(s,2*nd+2,m,hi,lev+1);}
static void perm(double*a,int n,int w){for(int i=0;i<n;i++)for(int k=0;k<w;k++)kx[w*i+k]=a[w*ix[i]+k];memcpy(a,kx,sizeof(double)*n*w);}
static void moments(Sp*s){for(int nd=s->nn-1;nd>=0;nd--){float*b=s->nb+12*nd;double mn[3]={1e30,1e30,1e30},mx[3]={-1e30,-1e30,-1e30},c[3]={0,0,0},M=0,h=0;
  if(2*nd+2<s->nn){for(int q=1;q<3;q++){float*e=s->nb+12*(2*nd+q);for(int k=0;k<3;k++){if(e[k]-e[3+k]<mn[k])mn[k]=e[k]-e[3+k];if(e[k]+e[3+k]>mx[k])mx[k]=e[k]+e[3+k];c[k]+=e[9]*(double)e[6+k];}M+=e[9];if(e[11]>h)h=e[11];}}
  else for(int i=s->lo[nd];i<s->hi[nd];i++){for(int k=0;k<3;k++){double q=s->x[3*i+k];if(q<mn[k])mn[k]=q;if(q>mx[k])mx[k]=q;c[k]+=s->m[i]*q;}M+=s->m[i];if(s->H[i]>h)h=s->H[i];}
  double sz=0;for(int k=0;k<3;k++){b[k]=.5*(mn[k]+mx[k]);b[3+k]=.5*(mx[k]-mn[k])+1e-3;b[6+k]=c[k]/M;if(mx[k]-mn[k]>sz)sz=mx[k]-mn[k];}b[9]=M;b[10]=sz;b[11]=h;}}
static void build(Sp*s){int n=s->n;if(!n)return;for(int i=0;i<n;i++)ix[i]=i;split(s,0,0,n,0);
  perm(s->x,n,3);perm(s->v,n,3);perm(s->ag,n,3);perm(s->m,n,1);perm(s->A,n,1);perm(s->H,n,1);perm(s->dA,n,1);perm(s->divv,n,1);
  int*t=(int*)kx;for(int i=0;i<n;i++)t[i]=s->id[ix[i]];memcpy(s->id,t,sizeof(int)*n);moments(s);}
/* ---------- gravity ---------- */
static float Lx[MAXC],Ly[MAXC],Lz[MAXC],Lm[MAXC];
static void gravlist(double*c,double*h,int*nl){for(int q=0;q<2;q++){Sp*s=&S[q];if(!s->n)continue;int st[128],sp=0;st[sp++]=0;
  while(sp){int nd=st[--sp];float*b=s->nb+12*nd;double d2=0;for(int k=0;k<3;k++){double d=fabs(b[6+k]-c[k])-h[k];if(d>0)d2+=d*d;}
    if(b[10]*b[10]<theta*theta*d2){int l=(*nl)++;Lx[l]=b[6]-c[0];Ly[l]=b[7]-c[1];Lz[l]=b[8]-c[2];Lm[l]=b[9];}
    else if(2*nd+2<s->nn){st[sp++]=2*nd+1;st[sp++]=2*nd+2;}
    else for(int i=s->lo[nd];i<s->hi[nd];i++){int l=(*nl)++;Lx[l]=s->x[3*i]-c[0];Ly[l]=s->x[3*i+1]-c[1];Lz[l]=s->x[3*i+2]-c[2];Lm[l]=s->m[i];}}}
  for(int g=0;g<2;g++)if(gm[g]>0){int l=(*nl)++;Lx[l]=gx[3*g]-c[0];Ly[l]=gx[3*g+1]-c[1];Lz[l]=gx[3*g+2]-c[2];Lm[l]=gm[g];}
  if(*nl>MAXC-1000){fprintf(stderr,"list overflow\n");exit(3);}}
static void geval(float x,float y,float z,int nl,double*a){float ax=0,ay=0,az=0,e2=eps*eps;
  #pragma clang loop vectorize(enable) interleave_count(4)
  for(int l=0;l<nl;l++){float dx=Lx[l]-x,dy=Ly[l]-y,dz=Lz[l]-z,r2=dx*dx+dy*dy+dz*dz,i2=1.f/(r2+e2),f=Lm[l]*i2*sqrtf(i2)*(r2+2.5f*e2)*i2;ax+=f*dx;ay+=f*dy;az+=f*dz;}
  a[0]=G*ax;a[1]=G*ay;a[2]=G*az;}
static void gravity(void){if(noself)return;for(int q=0;q<2;q++){Sp*s=&S[q];if(!s->n)continue;int glev=s->lev>GL?s->lev-GL:0;int f=(1<<glev)-1,e=(2<<glev)-1;
  for(int nd=f;nd<e;nd++){float*b=s->nb+12*nd;double c[3]={b[0],b[1],b[2]},h[3]={b[3],b[4],b[5]};int nl=0;gravlist(c,h,&nl);
    for(int i=s->lo[nd];i<s->hi[nd];i++){double a[3];geval(s->x[3*i]-c[0],s->x[3*i+1]-c[1],s->x[3*i+2]-c[2],nl,a);for(int k=0;k<3;k++)s->ag[3*i+k]=a[k];}}}
  for(int g=0;g<2;g++){double h[3]={0,0,0};int nl=0;double st=theta;theta=.4;gravlist(gx+3*g,h,&nl);theta=st;geval(0,0,0,nl,ga+3*g);}}
/* ---------- SPH ---------- */
static int cid[MAXC];static float cdx[MAXC],cdy[MAXC],cdz[MAXC];
static int cand(Sp*s,double*c,double*h,double Hs,int useh){int n=0;int px=box[0]>0,py=box[1]>0,pz=box[2]>0;
  for(int a=-px;a<=px;a++)for(int b=-py;b<=py;b++)for(int d=-pz;d<=pz;d++){double sh[3]={a*box[0],b*box[1],d*box[2]};int st[128],sp=0;st[sp++]=0;
   while(sp){int nd=st[--sp];float*q=s->nb+12*nd;double r=Hs;if(useh&&q[11]>r)r=q[11];double d2=0;for(int k=0;k<3;k++){double t=fabs(q[k]+sh[k]-c[k])-h[k]-q[3+k];if(t>0)d2+=t*t;}
    if(d2>r*r)continue;if(2*nd+2<s->nn){st[sp++]=2*nd+1;st[sp++]=2*nd+2;continue;}
    for(int i=s->lo[nd];i<s->hi[nd];i++){double r1=useh&&s->H[i]>Hs?s->H[i]:Hs,D[3],e2=0;for(int k=0;k<3;k++){D[k]=s->x[3*i+k]+sh[k]-c[k];double t=fabs(D[k])-h[k];if(t>0)e2+=t*t;}
      if(e2>r1*r1)continue;cid[n]=i;cdx[n]=D[0];cdy[n]=D[1];cdz[n]=D[2];n++;if(n>=MAXC){fprintf(stderr,"cand overflow\n");exit(3);}}}}
  return n;}
static float Cm[MAXC],Cvx[MAXC],Cvy[MAXC],Cvz[MAXC],Cr[MAXC],Cp[MAXC],Cc[MAXC],CH[MAXC],Cz[MAXC],Cb[MAXC];
static void density(Sp*s){int f=(1<<s->lev)-1;
 for(int nd=f;nd<s->nn;nd++){float*b=s->nb+12*nd;double c[3]={b[0],b[1],b[2]},h[3]={b[3],b[4],b[5]};int lo=s->lo[nd],hi=s->hi[nd];
  double Hs=0;for(int i=lo;i<hi;i++)if(s->H[i]>Hs)Hs=s->H[i];Hs*=1.1;int n=cand(s,c,h,Hs,0);
  for(int l=0;l<n;l++){int j=cid[l];Cm[l]=s->m[j];Cvx[l]=s->vp[3*j];Cvy[l]=s->vp[3*j+1];Cvz[l]=s->vp[3*j+2];}
  for(int i=lo;i<hi;i++){double H=s->H[i];float x=s->x[3*i]-c[0],y=s->x[3*i+1]-c[1],z=s->x[3*i+2]-c[2],vx=s->vp[3*i],vy=s->vp[3*i+1],vz=s->vp[3*i+2];
   for(int it=0;;it++){ if(H>Hs){Hs=H*1.1;n=cand(s,c,h,Hs,0);for(int l=0;l<n;l++){int j=cid[l];Cm[l]=s->m[j];Cvx[l]=s->vp[3*j];Cvy[l]=s->vp[3*j+1];Cvz[l]=s->vp[3*j+2];}}
    float iH=1./H,sn=0,sr=0,dn=0,dr=0,dv=0,wx=0,wy=0,wz=0;
    #pragma clang loop vectorize(enable) interleave_count(4)
    for(int l=0;l<n;l++){float dx=x-cdx[l],dy=y-cdy[l],dz=z-cdz[l],r2=(dx*dx+dy*dy+dz*dz)*iH*iH,q=sqrtf(r2);float u=1.f-q;u=u>0?u:0;float u3=u*u*u,w=u3*u*(1.f+4.f*q),g=-20.f*u3;
      sn+=w;sr+=Cm[l]*w;dn+=g*r2;dr+=Cm[l]*g*r2;float mg=Cm[l]*g,ux=vx-Cvx[l],uy=vy-Cvy[l],uz=vz-Cvz[l];dv+=mg*(ux*dx+uy*dy+uz*dz);wx+=mg*(uy*dz-uz*dy);wy+=mg*(uz*dx-ux*dz);wz+=mg*(ux*dy-uy*dx);}
    double iH3=CW/(H*H*H),num=sn*iH3,rho=sr*iH3,dndH=-(3*sn+dn)*iH3/H,drdH=-(3*sr+dr)*iH3/H;
    double N=4.18879020*H*H*H*num;int fl=(H<=hmin*1.000001);
    double Om=1+H/(3*num)*dndH; /* dlnN/dlnH=3*Om */
    if(!((fl&&N>=NGBT)||fabs(N/NGBT-1)<0.03||it>40)){double fac=pow(NGBT/N,1/(3*(Om>0.3?Om:0.3)));if(fac>1.5)fac=1.5;if(fac<.67)fac=.67;if(it>12)fac=sqrt(fac);H*=fac;if(H<hmin)H=hmin;continue;}
    s->H[i]=H;s->rho[i]=rho;s->zeta[i]=fl?0:(H/(3*num)*drdH)/Om;double g5=iH3/(H*H)/rho;double D=-dv*g5,C=sqrt(wx*wx+wy*wy+wz*wz)*fabs(g5);
    double P=s->A[i]*pow(rho,s->gam);double cs=sqrt(s->gam*P/rho);s->pr[i]=P/(rho*rho);s->cs[i]=cs;s->divv[i]=D;s->bal[i]=fabs(D)/(fabs(D)+C+1e-3*cs/H+1e-30);break;}
  }}}
static void hydro(Sp*s,int heat){int f=(1<<s->lev)-1;moments(s);
 for(int nd=f;nd<s->nn;nd++){float*b=s->nb+12*nd;double c[3]={b[0],b[1],b[2]},h[3]={b[3],b[4],b[5]};int lo=s->lo[nd],hi=s->hi[nd];double Hs=b[11];
  int n=cand(s,c,h,Hs,1);
  for(int l=0;l<n;l++){int j=cid[l];Cm[l]=s->m[j];Cvx[l]=s->vp[3*j];Cvy[l]=s->vp[3*j+1];Cvz[l]=s->vp[3*j+2];Cr[l]=s->rho[j];Cp[l]=s->pr[j];Cc[l]=s->cs[j];CH[l]=1./s->H[j];Cz[l]=s->zeta[j];Cb[l]=s->bal[j];}
  for(int i=lo;i<hi;i++){float x=s->x[3*i]-c[0],y=s->x[3*i+1]-c[1],z=s->x[3*i+2]-c[2],vx=s->vp[3*i],vy=s->vp[3*i+1],vz=s->vp[3*i+2],iHi=1./s->H[i],pi=s->pr[i],ri=s->rho[i],ci=s->cs[i],bi=s->bal[i],zi=s->zeta[i],imi=1./s->m[i];
   float ax=0,ay=0,az=0,de=0,vs=0,iH5=iHi*iHi*iHi*iHi*iHi,al=alpha;
   #pragma clang loop vectorize(enable) interleave_count(2)
   for(int l=0;l<n;l++){float dx=x-cdx[l],dy=y-cdy[l],dz=z-cdz[l],r2=dx*dx+dy*dy+dz*dz,r=sqrtf(r2);
     float u=1.f-r*iHi;u=u>0?u:0;float hj=CH[l],w=1.f-r*hj;w=w>0?w:0;float gi=u*u*u*iH5,h2=hj*hj,gj=w*w*w*h2*h2*hj;
     float ux=vx-Cvx[l],uy=vy-Cvy[l],uz=vz-Cvz[l],vr=ux*dx+uy*dy+uz*dz;float mu=vr/(r+1e-6f);mu=mu<0?mu:0;
     float sig=ci+Cc[l]-3.f*mu;float on=(gi+gj)>0?1.f:0.f;vs=fmaxf(vs,sig*on);
     float Pi=-al*.5f*(bi+Cb[l])*sig*mu/(ri+Cr[l]);
     float gb=.5f*(gi+gj);float F=Cm[l]*(pi*(1.f-zi/Cm[l])*gi+Cp[l]*(1.f-Cz[l]*imi)*gj+Pi*gb);
     ax+=F*dx;ay+=F*dy;az+=F*dz;de+=Cm[l]*Pi*gb*vr;}
   double k=20*CW;s->a[3*i]+=k*ax;s->a[3*i+1]+=k*ay;s->a[3*i+2]+=k*az;s->dA[i]=heat?-(s->gam-1)*.5*pow(ri,1-s->gam)*k*de:0;
   double dt=cour*s->H[i]/(vs>2*ci?vs:2*ci);if(dt<vsmax_dt)vsmax_dt=dt;}}}
static void trees(void){double t0=wt();for(int q=0;q<2;q++){Sp*s=&S[q];if(!s->n)continue;build(s);memset(s->a,0,sizeof(double)*3*s->n);}T_[0]+=wt()-t0;}
static void grav(void){double t0=wt();memset(ga,0,sizeof ga);gravity();T_[1]+=wt()-t0;}
static void sph(double hdt){vsmax_dt=1e30;if(rigid)return;for(int q=0;q<2;q++){Sp*s=&S[q];if(!s->n||!s->sph)continue;
   for(int i=0;i<3*s->n;i++)s->vp[i]=s->v[i];
   double t0=wt();density(s);T_[2]+=wt()-t0;t0=wt();hydro(s,q==1);T_[3]+=wt()-t0;}}
/* ---------- look ---------- */
static int NP=400;static double PX=12.5;
static int uf(int*p,int i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;}
static double*sortm;static int cmpd(const void*a,const void*b){double x=sortm[*(int*)a],y=sortm[*(int*)b];return x<y?1:x>y?-1:0;}
static void peaks(FILE*o,const char*tag,double*M,double cx,double cy){int n=NP*NP;static int*p,*od,*pk;static double*pm;if(!p){p=malloc(4*n);od=malloc(4*n);pk=malloc(4*n);pm=malloc(8*n);}
  double top=0;for(int i=0;i<n;i++){p[i]=-1;od[i]=i;pm[i]=0;if(M[i]>top)top=M[i];}sortm=M;qsort(od,n,4,cmpd);int np=0;
  for(int t=0;t<n;t++){int i=od[t];if(M[i]<1e-3*top)break;p[i]=i;pk[i]=i;int X=i%NP,Y=i/NP,any=0;
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){if(!a&&!b)continue;int u=X+a,w=Y+b;if(u<0||w<0||u>=NP||w>=NP)continue;int j=w*NP+u;if(p[j]<0)continue;int r=uf(p,j),q=uf(p,i);if(r==q)continue;
      if(q==i&&!any){p[i]=r;any=1;continue;}int hiR=r,loR=q;if(M[pk[q]]>M[pk[r]]){hiR=q;loR=r;}pm[pk[loR]]=M[pk[loR]]-M[i];p[loR]=hiR;}
    if(!any){od[np++]=i;pm[i]=M[i];} }
  /* od[0..np) now holds the maxima */
  fprintf(o,"%s",tag);for(int t=0;t<np;t++){int i=od[t];if(pm[i]<3e-3*M[i]||M[i]<0.01*top)continue;int X=i%NP,Y=i/NP;double fx=0,fy=0;if(X>0&&X<NP-1){double d=M[i-1]-2*M[i]+M[i+1];if(d<0)fx=.5*(M[i-1]-M[i+1])/d;}if(Y>0&&Y<NP-1){double d=M[i-NP]-2*M[i]+M[i+NP];if(d<0)fy=.5*(M[i-NP]-M[i+NP])/d;}
    fprintf(o," %.1f,%.1f,%.4g,%.4f",cx+(X+fx-NP/2+.5)*PX,cy+(Y+fy-NP/2+.5)*PX,M[i],pm[i]/M[i]);}fprintf(o,"\n");}
static void smooth(double*I,double*O,double sg){static double*T;if(!T)T=malloc(8*NP*NP);int k=(int)(4*sg/PX)+1;double w[400],s=0;for(int a=-k;a<=k;a++)s+=w[a+k]=exp(-.5*a*a*PX*PX/sg/sg);for(int a=0;a<=2*k;a++)w[a]/=s;
  for(int y=0;y<NP;y++)for(int x=0;x<NP;x++){double q=0;int a0=x-k<0?-x:-k,a1=x+k>=NP?NP-1-x:k;for(int a=a0;a<=a1;a++)q+=w[a+k]*I[y*NP+x+a];T[y*NP+x]=q;}
  memset(O,0,8*NP*NP);for(int y=0;y<NP;y++){int a0=y-k<0?-y:-k,a1=y+k>=NP?NP-1-y:k;for(int a=a0;a<=a1;a++){double*t=T+(y+a)*NP,*o=O+y*NP,ww=w[a+k];for(int x=0;x<NP;x++)o[x]+=ww*t[x];}}}
static void cic(double*M,double x,double y,double m,double cx,double cy){double u=(x-cx)/PX+NP/2-.5,w=(y-cy)/PX+NP/2-.5;int i=floor(u),j=floor(w);if(i<0||j<0||i>=NP-1||j>=NP-1)return;double a=u-i,b=w-j;M[j*NP+i]+=m*(1-a)*(1-b);M[j*NP+i+1]+=m*a*(1-b);M[(j+1)*NP+i]+=m*(1-a)*b;M[(j+1)*NP+i+1]+=m*a*b;}
static double Pi0[3],Ms0;
static void consv(double*P,double*Pabs,double*Et,double*com){double p[3]={0,0,0},ab=0,E=0,M=0,c[3]={0,0,0};for(int q=0;q<2;q++){Sp*s=&S[q];for(int i=0;i<s->n;i++){double v2=0;for(int k=0;k<3;k++){p[k]+=s->m[i]*s->v[3*i+k];v2+=s->v[3*i+k]*s->v[3*i+k];c[k]+=s->m[i]*s->x[3*i+k];}ab+=s->m[i]*sqrt(v2);E+=.5*s->m[i]*v2;M+=s->m[i];}}
  for(int g=0;g<2;g++)for(int k=0;k<3;k++){p[k]+=gm[g]*gv[3*g+k];c[k]+=gm[g]*gx[3*g+k];}M+=gm[0]+gm[1];for(int k=0;k<3;k++){P[k]=p[k];com[k]=c[k]/M;}*Pabs=ab;*Et=E;}
static void vline(FILE*o,double t){fprintf(o,"V %.5f",t);for(int g=0;g<2;g++){double f=0,k=0,e2=eps*eps;for(int q=0;q<2;q++)for(int i=0;i<S[q].n;i++){double r2=0;for(int d=0;d<3;d++){double z=gx[3*g+d]-S[q].x[3*i+d];r2+=z*z;}f-=G*S[q].m[i]*(r2+1.5*e2)/pow(r2+e2,1.5);}for(int d=0;d<3;d++)k+=.5*gv[3*g+d]*gv[3*g+d];fprintf(o," %.6e %.6e %.2f",k,f,sqrt(gx[3*g]*gx[3*g]+gx[3*g+1]*gx[3*g+1]));}fprintf(o,"\n");}
static void look(FILE*o,double t,double D){if(rigid){vline(o,t);return;}static double*A,*B;if(!A){A=malloc(8*NP*NP);B=malloc(8*NP*NP);}double cx=.5*(gx[0]+gx[3]),cy=.5*(gx[1]+gx[4]);double P[3],ab,E,com[3];consv(P,&ab,&E,com);
  double dv=0,dr=0;for(int k=0;k<3;k++)dv+=(gv[k]-gv[3+k])*(gx[k]-gx[3+k]);
  fprintf(o,"L %.5f %.2f %.1f %.2f %.2f %.2f %.2f %.3e %.1f %.1f %.1f\n",t,D,dv/D,gx[0],gx[1],gx[3],gx[4],sqrt((P[0]-Pi0[0])*(P[0]-Pi0[0])+(P[1]-Pi0[1])*(P[1]-Pi0[1])+(P[2]-Pi0[2])*(P[2]-Pi0[2])),com[0],com[1],com[2]);
  memset(A,0,8*NP*NP);for(int q=0;q<2;q++)for(int i=0;i<S[q].n;i++)cic(A,S[q].x[3*i],S[q].x[3*i+1],S[q].m[i],cx,cy);for(int g=0;g<2;g++)cic(A,gx[3*g],gx[3*g+1],gm[g],cx,cy);
  double sg[3]={50,100,150};char tg[8];for(int q=0;q<3;q++){smooth(A,B,sg[q]);sprintf(tg,"M%d",(int)sg[q]);peaks(o,tg,B,cx,cy);}
  /* X-ray: sum m rho, each particle spread by 30 kpc (and by its own kernel width when that is wider than the pixel) */
  if(S[1].n){memset(B,0,8*NP*NP);for(int i=0;i<S[1].n;i++){double x=(S[1].x[3*i]-cx)/PX+NP/2-.5,y=(S[1].x[3*i+1]-cy)/PX+NP/2-.5;double hh=S[1].H[i]*0.29;if(hh>60)hh=60;double s2=(900+hh*hh)/(PX*PX),sd=3*sqrt(s2);int a0=ceil(x-sd),a1=floor(x+sd),b0=ceil(y-sd),b1=floor(y+sd);if(a0<0||b0<0||a1>=NP||b1>=NP)continue;double am=S[1].m[i]*S[1].rho[i]/s2;double ex[64];for(int a=a0;a<=a1;a++)ex[a-a0]=exp(-.5*(a-x)*(a-x)/s2);
    for(int b=b0;b<=b1;b++){double e=am*exp(-.5*(b-y)*(b-y)/s2);double*r=B+b*NP;for(int a=a0;a<=a1;a++)r[a]+=e*ex[a-a0];}}peaks(o,"X30",B,cx,cy);}
  fflush(o);}
static void dump(const char*fn){FILE*f=fopen(fn,"wb");for(int q=0;q<2;q++)for(int i=0;i<S[q].n;i++){double r[10]={q,S[q].id[i],S[q].x[3*i],S[q].x[3*i+1],S[q].x[3*i+2],S[q].v[3*i],S[q].v[3*i+1],S[q].v[3*i+2],S[q].rho[i],S[q].A[i]};fwrite(r,8,10,f);}fclose(f);}
int main(int c,char**v){double tend=1,dlook=25,Dstop=2150,tlook=0,dtmax=.01;int bodies=0,after=1;double n=1;char*dumpf=0;
  for(int i=3;i<c;i++){char*e=strchr(v[i],'=');*e=0;double q=atof(e+1);char*k=v[i];if(!strcmp(k,"tend"))tend=q;else if(!strcmp(k,"bodies"))bodies=q;else if(!strcmp(k,"n"))n=q;else if(!strcmp(k,"eps"))eps=q;else if(!strcmp(k,"theta"))theta=q;else if(!strcmp(k,"hmin"))hmin=q;else if(!strcmp(k,"alpha"))alpha=q;else if(!strcmp(k,"cour"))cour=q;else if(!strcmp(k,"noself"))noself=q;else if(!strcmp(k,"rigid"))rigid=q;else if(!strcmp(k,"dtmax"))dtmax=q;else if(!strcmp(k,"boxx"))box[0]=q;else if(!strcmp(k,"boxy"))box[1]=q;else if(!strcmp(k,"boxz"))box[2]=q;else if(!strcmp(k,"tlook"))tlook=q;else if(!strcmp(k,"Dstop"))Dstop=q;else if(!strcmp(k,"dump"))dumpf=e+1;else if(!strcmp(k,"after"))after=q;else{fprintf(stderr,"key %s\n",k);return 2;}}
  FILE*f=fopen(v[1],"rb");double hd[4];fread(hd,8,4,f);int nm=0;for(int q=0;q<2;q++){Sp*s=&S[q];s->n=hd[q];s->sph=(q==1||!bodies);s->gam=q?5./3:1+1/n;int N=s->n;if(N>nm)nm=N;
    double**p[]={&s->x,&s->v,&s->m,&s->A,&s->H,&s->rho,&s->a,&s->ag,&s->dA,&s->vp,&s->zeta,&s->pr,&s->cs,&s->bal,&s->divv};for(int k=0;k<15;k++)*p[k]=calloc(3*N+3,8);s->id=malloc(4*N+4);
    s->lev=0;while((N>>s->lev)>LEAF)s->lev++;s->nn=(2<<s->lev)-1;s->nb=malloc(48*s->nn);s->lo=malloc(4*s->nn);s->hi=malloc(4*s->nn);
    double r[9];for(int i=0;i<N;i++){fread(r,8,9,f);for(int k=0;k<3;k++){s->x[3*i+k]=r[k];s->v[3*i+k]=r[3+k];}s->m[i]=r[6];s->A[i]=r[7];s->H[i]=r[8];s->id[i]=i;}}
  for(int g=0;g<2;g++){double r[7];fread(r,8,7,f);for(int k=0;k<3;k++){gx[3*g+k]=r[k];gv[3*g+k]=r[3+k];}gm[g]=r[6];}fclose(f);
  ix=malloc(4*nm+4);kx=malloc(24*nm+24);FILE*o=fopen(v[2],"w");double ab,E,com[3];consv(Pi0,&ab,&E,com);fprintf(o,"# sumabsP %.6e E0kin %.6e bodies %d n %g eps %g theta %g hmin %g\n",ab,E,bodies,n,eps,theta,hmin);
  double t=0,Dl=0,tl=0,w0=wt();int st=0,phase=0;trees();grav();sph(0);double Dp=sqrt(pow(gx[0]-gx[3],2)+pow(gx[1]-gx[4],2)+pow(gx[2]-gx[5],2));double dt;const char*why="tend";
  if(tlook>0)look(o,0,Dp);
  while(t<tend){ /* outer step T: gravity; inner steps: pressure (reversible two-rate leapfrog) */
    double am=0;for(int q=0;q<2;q++)for(int i=0;i<S[q].n;i++){double*a=S[q].ag+3*i,z=a[0]*a[0]+a[1]*a[1]+a[2]*a[2];if(z>am)am=z;}
    double T=noself?1e9:sqrt(.05*eps/sqrt(am+1e-30));if(T>.005&&!noself)T=.005;if(T>5*vsmax_dt)T=noself?vsmax_dt:5*vsmax_dt;if(T>dtmax)T=dtmax;if(t+T>tend)T=tend-t;
    #define KICKG for(int q=0;q<2&&!rigid;q++){Sp*s=&S[q];for(int i=0;i<3*s->n;i++)s->v[i]+=.5*T*s->ag[i];}for(int i=0;i<6;i++)gv[i]+=.5*T*ga[i];
    KICKG double left=T;
    while(left>1e-12){dt=vsmax_dt;if(dt>=left)dt=left;else if(dt>.5*left)dt=.5*left;left-=dt;st++;
      for(int q=0;q<2&&!rigid;q++){Sp*s=&S[q];for(int i=0;i<3*s->n;i++){s->v[i]+=.5*dt*s->a[i];s->x[i]+=dt*s->v[i];}if(s->sph)for(int i=0;i<s->n;i++){s->A[i]+=dt*s->dA[i];double ff=1+dt*s->divv[i]/3;if(ff<.8)ff=.8;if(ff>1.25)ff=1.25;s->H[i]*=ff;if(s->H[i]<hmin)s->H[i]=hmin;}
        if(box[0]>0)for(int i=0;i<s->n;i++)for(int k=0;k<3;k++)if(box[k]>0)s->x[3*i+k]-=box[k]*floor(s->x[3*i+k]/box[k]);}
      for(int i=0;i<6;i++)gx[i]+=dt*gv[i];
      trees();sph(0);for(int q=0;q<2&&!rigid;q++){Sp*s=&S[q];for(int i=0;i<3*s->n;i++)s->v[i]+=.5*dt*s->a[i];}
      if(st%200==0)fprintf(stderr,"%s t %.3f dt %.5f D %.0f ph %d st %d w %.0f | tree %.1f grav %.1f dens %.1f hyd %.1f\n",v[2],t,dt,Dp,phase,st,wt()-w0,T_[0],T_[1],T_[2],T_[3]);}
    grav();KICKG
    t+=T;double D=sqrt(pow(gx[0]-gx[3],2)+pow(gx[1]-gx[4],2)+pow(gx[2]-gx[5],2));
    if(tlook>0){if(t-tl>=tlook-1e-9){look(o,t,D);tl=t;}}
    else{ /* phases: 0 inward, 1 out, 2 back, 3 out again, 4 back again */
      int out=D>Dp;if((phase%2==0&&out)||(phase%2==1&&!out)){if(phase%2==0||D>60){phase++;fprintf(o,"P %d %.5f %.2f\n",phase,t,Dp);look(o,t,D);Dl=D;}}
      if(phase>0&&fabs(D-Dl)>=dlook){look(o,t,D);Dl=D;}
      if(phase==4||(phase==3&&!after)){why="met again";break;}
      if(D>Dstop&&phase){double M=gm[0]+gm[1];for(int q=0;q<2;q++)for(int i=0;i<S[q].n;i++)M+=S[q].m[i];double vv=0;for(int k=0;k<3;k++)vv+=pow(gv[k]-gv[3+k],2);if(.5*vv>G*M/D||D>3500){why="gone";break;}}
      Dp=D;}
  }
  double P[3];consv(P,&ab,&E,com);double Mt=0;for(int q=0;q<2;q++)for(int i=0;i<S[q].n;i++)Mt+=S[q].m[i];
  fprintf(o,"E %s t %.4f steps %d wall %.1f mass %.6e dP %.3e sumabsP %.4e\n",why,t,st,wt()-w0,Mt,sqrt(pow(P[0]-Pi0[0],2)+pow(P[1]-Pi0[1],2)+pow(P[2]-Pi0[2],2)),ab);fclose(o);if(dumpf)dump(dumpf);return 0;}
