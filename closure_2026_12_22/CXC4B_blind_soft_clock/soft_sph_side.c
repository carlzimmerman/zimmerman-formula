/* CXC4 blind program: smoothed particles for the cold matter and for the gas, multigrid for gravity and for the push of the soft clock.
   Units Mpc, 1000 km/s, 1e14 Msun. usage: soft_sph in out mode mu theta a0 G nx ny nz dx settle tmax alpha
   mode 0 soft clock, 1 plain clock (nu = 0, w = 1), 2 bodies that pass through each other */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
typedef float R;
#define PI4 12.566370614
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int mode; static double mu,th,a0,G,alpha;
/* ---------- multigrid for  -div(c grad x) + d x = b, zero outside (ghost cells) ---------- */
typedef struct{int nx,ny,nz;long sx,sy,n;double dx;R*x,*b,*r,*c,*d;}Lev;
typedef struct{int nl;Lev l[8];int unit;}MG;
#define ID(L,i,j,k) ((i)*(L)->sx+(j)*(L)->sy+(k))
static void mgnew(MG*M,int nx,int ny,int nz,double dx,int unit){M->nl=0;M->unit=unit;
  while(1){Lev*L=&M->l[M->nl++];L->nx=nx;L->ny=ny;L->nz=nz;L->sy=nz+2;L->sx=(long)(ny+2)*(nz+2);L->n=(nx+2)*L->sx;L->dx=dx;
    L->x=calloc(L->n,sizeof(R));L->b=calloc(L->n,sizeof(R));L->r=calloc(L->n,sizeof(R));L->c=calloc(L->n,sizeof(R));L->d=calloc(L->n,sizeof(R));
    for(long i=0;i<L->n;i++)L->c[i]=1;
    if(nx%2||ny%2||nz%2||nx<6||ny<6||nz<6||M->nl==7)break;nx/=2;ny/=2;nz/=2;dx*=2;}}
static void smooth(Lev*L,int ns,int unit){double q=1/(L->dx*L->dx);long sx=L->sx,sy=L->sy;R*x=L->x,*b=L->b,*c=L->c,*d=L->d;
  for(int s=0;s<2*ns;s++)for(int i=1;i<=L->nx;i++)for(int j=1;j<=L->ny;j++){long o=ID(L,i,j,0);
    if(unit){R id=1/(6*q),qq=q;for(int k=1+((i+j+s)&1);k<=L->nz;k+=2){long p=o+k;x[p]=id*(b[p]+qq*(x[p+sx]+x[p-sx]+x[p+sy]+x[p-sy]+x[p+1]+x[p-1]));}}
    else{R h=.5*q;for(int k=1+((i+j+s)&1);k<=L->nz;k+=2){long p=o+k;R c0=c[p],a=h*(c0+c[p+sx]),e=h*(c0+c[p-sx]),f=h*(c0+c[p+sy]),g=h*(c0+c[p-sy]),u=h*(c0+c[p+1]),v=h*(c0+c[p-1]);
      x[p]=(b[p]+a*x[p+sx]+e*x[p-sx]+f*x[p+sy]+g*x[p-sy]+u*x[p+1]+v*x[p-1])/(a+e+f+g+u+v+d[p]);}}}}
static double resid(Lev*L,int unit){double q=1/(L->dx*L->dx);long sx=L->sx,sy=L->sy;R*x=L->x,*b=L->b,*c=L->c,*d=L->d,*r=L->r;double s=0;
  for(int i=1;i<=L->nx;i++)for(int j=1;j<=L->ny;j++){long o=ID(L,i,j,0);R t=0;
    if(unit){R qq=q;for(int k=1;k<=L->nz;k++){long p=o+k;r[p]=b[p]-qq*(6*x[p]-x[p+sx]-x[p-sx]-x[p+sy]-x[p-sy]-x[p+1]-x[p-1]);t+=r[p]*r[p];}}
    else{R h=.5*q;for(int k=1;k<=L->nz;k++){long p=o+k;R c0=c[p],a=h*(c0+c[p+sx]),e=h*(c0+c[p-sx]),f=h*(c0+c[p+sy]),g=h*(c0+c[p-sy]),u=h*(c0+c[p+1]),v=h*(c0+c[p-1]);
      r[p]=b[p]-d[p]*x[p]-a*(x[p]-x[p+sx])-e*(x[p]-x[p-sx])-f*(x[p]-x[p+sy])-g*(x[p]-x[p-sy])-u*(x[p]-x[p+1])-v*(x[p]-x[p-1]);t+=r[p]*r[p];}}
    s+=t;}return sqrt(s);}
static void down(Lev*F,Lev*C,R*f,R*c,int ghost){for(int i=1;i<=C->nx;i++)for(int j=1;j<=C->ny;j++)for(int k=1;k<=C->nz;k++){R s=0;
    for(int a=0;a<2;a++)for(int b=0;b<2;b++){long p=ID(F,2*i-1+a,2*j-1+b,2*k-1);s+=f[p]+f[p+1];}c[ID(C,i,j,k)]=.125f*s;}
  if(ghost){int nx=C->nx,ny=C->ny,nz=C->nz;for(int j=0;j<=ny+1;j++)for(int k=0;k<=nz+1;k++){c[ID(C,0,j,k)]=c[ID(C,1,j,k)];c[ID(C,nx+1,j,k)]=c[ID(C,nx,j,k)];}
    for(int i=0;i<=nx+1;i++){for(int k=0;k<=nz+1;k++){c[ID(C,i,0,k)]=c[ID(C,i,1,k)];c[ID(C,i,ny+1,k)]=c[ID(C,i,ny,k)];}for(int j=0;j<=ny+1;j++){c[ID(C,i,j,0)]=c[ID(C,i,j,1)];c[ID(C,i,j,nz+1)]=c[ID(C,i,j,nz)];}}}}
static void up(Lev*C,Lev*F){long sx=C->sx,sy=C->sy;R*x=C->x;for(int i=1;i<=F->nx;i++)for(int j=1;j<=F->ny;j++){int I=(i+1)/2,J=(j+1)/2;long di=(i&1)?-sx:sx,dj=(j&1)?-sy:sy,o=ID(F,i,j,0);
    for(int k=1;k<=F->nz;k++){int K=(k+1)/2;long dk=(k&1)?-1:1,p=ID(C,I,J,K);
      F->x[o+k]+=.015625f*(27*x[p]+9*(x[p+di]+x[p+dj]+x[p+dk])+3*(x[p+di+dj]+x[p+di+dk]+x[p+dj+dk])+x[p+di+dj+dk]);}}}
static void coefs(MG*M){for(int l=0;l+1<M->nl;l++){down(&M->l[l],&M->l[l+1],M->l[l].c,M->l[l+1].c,1);down(&M->l[l],&M->l[l+1],M->l[l].d,M->l[l+1].d,0);}}
static void vcyc(MG*M,int l){Lev*L=&M->l[l];if(l==M->nl-1){smooth(L,20,M->unit);return;}smooth(L,2,M->unit);resid(L,M->unit);Lev*C=&M->l[l+1];down(L,C,L->r,C->b,0);memset(C->x,0,C->n*sizeof(R));vcyc(M,l+1);up(C,L);smooth(L,2,M->unit);}
/* ---------- the soft term ---------- */
#define NT 8192
static double tl0,tdl;static R T1[NT+2];
static double Sof(double u1){double k=u1/(1+u1);double e=u1<.02?u1*u1*u1*(2./3-1.25*u1+1.8*u1*u1):u1-log1p(u1)-.5*k*k;return sqrt(2*th*e);}
static void table(void){tl0=log(1e-6);tdl=(log(1e5)-tl0)/NT;for(int i=0;i<=NT+1;i++){double S=exp(tl0+i*tdl),a=1e-9,b=1e12;for(int k=0;k<200;k++){double m=sqrt(a*b);if(Sof(m)<S)a=m;else b=m;}T1[i]=log(a);}}
static inline R u1of(R S){if(S<1.1e-6f)S=1.1e-6f;R q=(logf(S)-(R)tl0)/(R)tdl;int i=q;if(i>NT)i=NT;q-=i;return expf(T1[i]*(1-q)+T1[i+1]*q);}
/* ---------- grid state ---------- */
static MG P,X;static R*rhoA,*rhoN,*g[3],*e[3];static int nx,ny,nz;static double dx,half[3],mtot,cm[3];
static R*RL,*LS;static double lastres=0,maxres=0;
static void nuw(double relax){Lev*L=&X.l[0];R q=.5/(dx*a0),t=th,m=mu/a0,m2=mu*mu;long sx=L->sx,sy=L->sy;R*x=L->x;
  for(int i=1;i<=nx;i++)for(int j=1;j<=ny;j++){long o=ID(L,i,j,0);for(int k=1;k<=nz;k++){long p=o+k;R a=x[p+sx]-x[p-sx],b=x[p+sy]-x[p-sy],c=x[p+1]-x[p-1],u=q*sqrtf(a*a+b*b+c*c)+1e-9f,S=m*fabsf(x[p]),u1=u1of(S),uc=u1*u1/(1+u1),s,w;
      if(u<uc){s=t*u/(1+u);w=1;}else if(u<u1){s=t*(uc-u*u/(1+u));w=(u1-u)/(u1-uc);}else s=w=0;R nu=1/(1+u)-s/u;if(nu<1e-3f)nu=1e-3f;
      R dn=nu-L->c[p],dd=m2*w-L->d[p],q2=fabsf(dn)*m2>fabsf(dd)*2*nu?dn:-dd;if(relax>=1){L->c[p]=nu;L->d[p]=m2*w;}else{R rl=RL[p];rl=q2*LS[p]<0?fmaxf(.5f*rl,.06f):fminf(1.4f*rl,(R)relax);RL[p]=rl;LS[p]=q2;L->c[p]+=rl*dn;L->d[p]+=rl*dd;}}}
  R*c=L->c;for(int j=0;j<=ny+1;j++)for(int k=0;k<=nz+1;k++){c[ID(L,0,j,k)]=c[ID(L,1,j,k)];c[ID(L,nx+1,j,k)]=c[ID(L,nx,j,k)];}
  for(int i=0;i<=nx+1;i++){for(int k=0;k<=nz+1;k++){c[ID(L,i,0,k)]=c[ID(L,i,1,k)];c[ID(L,i,ny+1,k)]=c[ID(L,i,ny,k)];}for(int j=0;j<=ny+1;j++){c[ID(L,i,j,0)]=c[ID(L,i,j,1)];c[ID(L,i,j,nz+1)]=c[ID(L,i,j,nz)];}}}
static double bnorm(Lev*L){double s=0;for(long i=0;i<L->n;i++)s+=(double)L->b[i]*L->b[i];return sqrt(s);}
static void grad(R*x,R**g,Lev*L){R q=.5/dx;long s[3]={L->sx,L->sy,1};for(int a=0;a<3;a++)for(int i=1;i<=nx;i++)for(int j=1;j<=ny;j++){long o=ID(L,i,j,0);for(int k=1;k<=nz;k++)g[a][o+k]=q*(x[o+k+s[a]]-x[o+k-s[a]]);}}
/* ---------- particles ---------- */
typedef struct{int n,heat,cold;double gam,Hmin,nn;R*a[24];}Fl; /* 0-2 x,3-5 v,6 m,7 K,8 H,9-11 acc,12 dK,13 rho,14 om,15 P,16 c,17 bal,18 tag,19-21 vp */
enum{H_=8,DK=12,RO=13,OM=14,PR=15,CS=16,BA=17,TG=18,NA=22};
static Fl F[2];static double gal[2][3],gv[2][3],ga[2][3],mg;static int ngal;
#define LEAF 8
typedef struct{int a,b,l,r;R lo[3],hi[3],h;}Nd;
static Nd*N_[2];static int nn_[2];
static R*key;static int*ix;
static void nth(int*v,int n,int k){int l=0,r=n-1;while(l<r){R p=key[v[(l+r)/2]];int i=l,j=r;while(i<=j){while(key[v[i]]<p)i++;while(key[v[j]]>p)j--;if(i<=j){int t=v[i];v[i]=v[j];v[j]=t;i++;j--;}}if(k<=j)r=j;else if(k>=i)l=i;else return;}}
static int build(Fl*f,Nd*N,int*cnt,int a,int b){int id=(*cnt)++;N[id].a=a;N[id].b=b;N[id].l=-1;if(b-a<=LEAF)return id;R lo[3],hi[3];for(int c=0;c<3;c++){lo[c]=1e9;hi[c]=-1e9;for(int i=a;i<b;i++){R q=f->a[c][ix[i]];if(q<lo[c])lo[c]=q;if(q>hi[c])hi[c]=q;}}
  int c=0;for(int q=1;q<3;q++)if(hi[q]-lo[q]>hi[c]-lo[c])c=q;key=f->a[c];int m=(a+b)/2;nth(ix+a,b-a,m-a);int l=build(f,N,cnt,a,m),r=build(f,N,cnt,m,b);N[id].l=l;N[id].r=r;return id;}
static void tree(int q,int re){Fl*f=&F[q];if(!f->n)return;if(re){if(!N_[q])N_[q]=malloc(sizeof(Nd)*(4*f->n/LEAF+64)*2);ix=malloc(4*f->n);for(int i=0;i<f->n;i++)ix[i]=i;nn_[q]=0;build(f,N_[q],&nn_[q],0,f->n);R*t=malloc(sizeof(R)*f->n);for(int k=0;k<NA;k++){for(int i=0;i<f->n;i++)t[i]=f->a[k][ix[i]];memcpy(f->a[k],t,sizeof(R)*f->n);}free(t);free(ix);}
  Nd*N=N_[q];for(int id=nn_[q]-1;id>=0;id--){Nd*z=&N[id];if(z->l<0){z->h=0;for(int c=0;c<3;c++){z->lo[c]=1e9;z->hi[c]=-1e9;for(int i=z->a;i<z->b;i++){R w=f->a[c][i];z->lo[c]=fminf(z->lo[c],w);z->hi[c]=fmaxf(z->hi[c],w);}}for(int i=z->a;i<z->b;i++)z->h=fmaxf(z->h,f->a[H_][i]);}
    else{Nd*l=&N[z->l],*r=&N[z->r];z->h=fmaxf(l->h,r->h);for(int c=0;c<3;c++){z->lo[c]=fminf(l->lo[c],r->lo[c]);z->hi[c]=fmaxf(l->hi[c],r->hi[c]);}}}}
#define MB 200000
static R B[16][MB];
static int gather(Fl*f,Nd*N,Nd*z,R h,int sym,const int*w,int nw){int st[128],sp=0,n=0;st[sp++]=0;while(sp){Nd*q=&N[st[--sp]];R d2=0;for(int c=0;c<3;c++){R d=fmaxf(0,fmaxf(q->lo[c]-z->hi[c],z->lo[c]-q->hi[c]));d2+=d*d;}R r=sym?fmaxf(h,q->h):h;if(d2>=r*r)continue;
    if(q->l<0){int m=q->b-q->a;if(n+m>MB){fprintf(stderr,"overflow\n");exit(3);}int o=n;R*x0=f->a[0],*x1=f->a[1],*x2=f->a[2],*hh=f->a[H_];int sel[LEAF];int ns=0;for(int i=q->a;i<q->b;i++){R a=fmaxf(0,fmaxf(x0[i]-z->hi[0],z->lo[0]-x0[i])),b=fmaxf(0,fmaxf(x1[i]-z->hi[1],z->lo[1]-x1[i])),c=fmaxf(0,fmaxf(x2[i]-z->hi[2],z->lo[2]-x2[i])),rr=sym?fmaxf(h,hh[i]):h;sel[ns]=i;ns+=(a*a+b*b+c*c<rr*rr);}for(int k=0;k<nw;k++){R*s=f->a[w[k]];for(int i=0;i<ns;i++)B[k][o+i]=s[sel[i]];}n+=ns;}else{st[sp++]=q->l;st[sp++]=q->r;}}return n;}
static void dens(int q){Fl*f=&F[q];Nd*N=N_[q];static const int w[]={0,1,2,6,19,20,21};const R sg=2.5464790895f;
  for(int id=0;id<nn_[q];id++){Nd*z=&N[id];if(z->l>=0)continue;R hm=z->h*1.1f;int n=gather(f,N,z,hm,0,w,7);
    for(int i=z->a;i<z->b;i++){R h=f->a[H_][i],X0=f->a[0][i],Y=f->a[1][i],Z=f->a[2][i],mi=f->a[6][i],rho=0,dr=0,hu=h;
      for(int it=0;it<8;it++){hu=h;R ih=1/h;rho=dr=0;for(int j=0;j<n;j++){R a=X0-B[0][j],b=Y-B[1][j],c=Z-B[2][j],u=sqrtf(a*a+b*b+c*c)*ih,p=fmaxf(1-u,0),s=fmaxf(.5f-u,0),W=2*p*p*p-8*s*s*s,D=-6*p*p+24*s*s;rho+=W*B[3][j];dr+=(3*W+u*D)*B[3][j];}
        R i3=sg*ih*ih*ih;rho*=i3;dr*=-i3*ih;R cn=4.18879f*h*h*h/mi,gg=rho*cn-f->nn,dg=3*rho*cn*ih+dr*cn;R hn=h-gg/fmaxf(dg,1e-3f*ih*rho*cn);hn=fminf(fmaxf(hn,.8f*h),1.25f*h);hn=fminf(fmaxf(hn,f->Hmin),hm);if(fabsf(hn-h)<1e-2f*h)break;h=hn;}
      R ih=1/hu,dv=0,c1=0,c2=0,c3=0,V0=f->a[19][i],V1=f->a[20][i],V2=f->a[21][i];
      for(int j=0;j<n;j++){R a=X0-B[0][j],b=Y-B[1][j],c=Z-B[2][j],r=sqrtf(a*a+b*b+c*c)+1e-9f,u=r*ih,p=fmaxf(1-u,0),s=fmaxf(.5f-u,0),D=(-6*p*p+24*s*s)*B[3][j]/r,A=V0-B[4][j],E=V1-B[5][j],Q=V2-B[6][j];dv-=D*(a*A+b*E+c*Q);c1+=D*(E*c-Q*b);c2+=D*(Q*a-A*c);c3+=D*(A*b-E*a);}
      R k=sg*ih*ih*ih*ih/rho;dv=fabsf(dv)*k;R cu=sqrtf(c1*c1+c2*c2+c3*c3)*k,Pq,cs;if(f->cold){Pq=0;cs=mode==1?sqrt(PI4*G*rho)/mu:f->a[7][i];}else{Pq=f->a[7][i]*powf(rho,f->gam);cs=sqrtf(f->gam*Pq/rho);}
      f->a[H_][i]=hu;f->a[RO][i]=rho;f->a[OM][i]=fminf(fmaxf(1+hu/(3*rho)*dr,.2f),3.f);f->a[PR][i]=Pq;f->a[CS][i]=cs;f->a[BA][i]=dv/(dv+cu+1e-4f*cs*ih+1e-8f);}}}
static double force(int q){Fl*f=&F[q];Nd*N=N_[q];double dtm=1e9;static const int w[]={0,1,2,6,19,20,21,RO,CS,BA,H_,PR,OM};const R sg=2.5464790895f;R al=alpha,be=2*alpha;
  for(int id=0;id<nn_[q];id++){Nd*z=&N[id];if(z->l>=0)continue;int n=gather(f,N,z,z->h,1,w,13);
    for(int j=0;j<n;j++){R h=B[10][j];B[13][j]=1/h;B[14][j]=sg/(h*h*h*h);B[15][j]=B[11][j]/(B[12][j]*B[7][j]*B[7][j]);}
    for(int i=z->a;i<z->b;i++){R X0=f->a[0][i],Y=f->a[1][i],Z=f->a[2][i],V0=f->a[19][i],V1=f->a[20][i],V2=f->a[21][i],h=f->a[H_][i],ih=1/h,i4=sg*ih*ih*ih*ih,ro=f->a[RO][i],cs=f->a[CS][i],ba=f->a[BA][i],fi=f->a[PR][i]/(f->a[OM][i]*ro*ro),ax=0,ay=0,az=0,ud=0,mm=0;
      for(int j=0;j<n;j++){R a=X0-B[0][j],b=Y-B[1][j],c=Z-B[2][j],r2=a*a+b*b+c*c,r=sqrtf(r2)+1e-9f,u=r*ih,p=fmaxf(1-u,0),s=fmaxf(.5f-u,0),gi=(-6*p*p+24*s*s)*i4/r;u=r*B[13][j];p=fmaxf(1-u,0);s=fmaxf(.5f-u,0);R gj=(-6*p*p+24*s*s)*B[14][j]/r;
        R vr=(V0-B[4][j])*a+(V1-B[5][j])*b+(V2-B[6][j])*c,hb=.25f*(h+B[10][j]),m=-fminf(vr,0)*hb/(r2+.01f*hb*hb);m=(gi+gj)<0?m:0;R cb=.5f*(cs+B[8][j]),Pi=(al*cb*m+be*m*m)/(.5f*(ro+B[7][j]))*.5f*(ba+B[9][j]),gb=.5f*(gi+gj);mm=fmaxf(mm,m);
        R t=B[3][j]*(fi*gi+B[15][j]*gj+Pi*gb);ax-=t*a;ay-=t*b;az-=t*c;ud+=.5f*B[3][j]*Pi*vr*gb;}
      f->a[9][i]=ax;f->a[10][i]=ay;f->a[11][i]=az;f->a[DK][i]=f->heat?(f->gam-1)*ud/powf(ro,f->gam-1):0;double d=.5*h/(cs+.6*(al*cs+be*mm));if(d<dtm)dtm=d;}}
  return dtm*.4;}
/* three-point cloud, the same for laying down and for reading */
static inline int tsc(const double*x,int*i,R w[3][3]){for(int c=0;c<3;c++){double q=(x[c]+half[c])/dx+.5;int k=(int)floor(q+.5);int n=c==0?nx:c==1?ny:nz;if(k<2||k>n-1)return 0;R d=q-k;w[c][0]=.5f*(.5f-d)*(.5f-d);w[c][1]=.75f-d*d;w[c][2]=.5f*(.5f+d)*(.5f+d);i[c]=k;}return 1;}
static void lay(R*r,const double*x,double m){int i[3];R w[3][3];if(!tsc(x,i,w))return;Lev*L=&P.l[0];for(int a=0;a<3;a++)for(int b=0;b<3;b++){long p=ID(L,i[0]+a-1,i[1]+b-1,i[2]);R q=m*w[0][a]*w[1][b];for(int c=0;c<3;c++)r[p+c-1]+=q*w[2][c];}}
static void rd(R**g,const double*x,double*o,int grav){int i[3];R w[3][3];o[0]=o[1]=o[2]=0;if(!tsc(x,i,w)){if(grav){double d[3],r2=1e-6;for(int c=0;c<3;c++){d[c]=x[c]-cm[c];r2+=d[c]*d[c];}for(int c=0;c<3;c++)o[c]=G*mtot*d[c]/(r2*sqrt(r2));}return;}Lev*L=&P.l[0];for(int a=0;a<3;a++)for(int b=0;b<3;b++){long p=ID(L,i[0]+a-1,i[1]+b-1,i[2]);R q=w[0][a]*w[1][b];for(int c=0;c<3;c++){R t=q*w[2][c];for(int s=0;s<3;s++)o[s]+=t*g[s][p+c-1];}}}
static R at(R*f,const double*x){int i[3];R w[3][3];if(!tsc(x,i,w))return .25f;return f[ID(&P.l[0],i[0],i[1],i[2])];}
static int stepno=0,every=1,side=0;static double skyd=0;static double tf=0,ts=0;
static void ghosts(void){ /* potential on the ghost cells from blocks of matter */
  Lev*L=&P.l[0];int bs=8;static double (*bl)[4];static int nb;if(!bl)bl=malloc(sizeof(double)*4*(nx/bs+1)*(ny/bs+1)*(nz/bs+1));nb=0;
  for(int I=0;I<nx;I+=bs)for(int J=0;J<ny;J+=bs)for(int K=0;K<nz;K+=bs){double s=0,a=0,b=0,c=0;for(int i=I+1;i<=I+bs&&i<=nx;i++)for(int j=J+1;j<=J+bs&&j<=ny;j++)for(int k=K+1;k<=K+bs&&k<=nz;k++){double m=rhoA[ID(L,i,j,k)];s+=m;a+=m*i;b+=m*j;c+=m*k;}if(s>0){bl[nb][0]=a/s;bl[nb][1]=b/s;bl[nb][2]=c/s;bl[nb++][3]=s;}}
  R bx[4096],by[4096],bz[4096],bm[4096];if(nb>4096)exit(4);for(int q=0;q<nb;q++){bx[q]=bl[q][0];by[q]=bl[q][1];bz[q]=bl[q][2];bm[q]=-G*bl[q][3]/dx;}
  for(int i=0;i<=nx+1;i++)for(int j=0;j<=ny+1;j++){int e=(i==0)+(i==nx+1)+(j==0)+(j==ny+1);if(e>1)continue;for(int k=0;k<=nz+1;k+=e?1:nz+1){if(e&&(k==0||k==nz+1))continue;R s=0;for(int q=0;q<nb;q++){R a=i-bx[q],b=j-by[q],c=k-bz[q];s+=bm[q]/sqrtf(a*a+b*b+c*c);}L->x[ID(L,i,j,k)]=s;}}}
static void field(int cyc){Lev*L=&P.l[0];memset(rhoA,0,L->n*sizeof(R));memset(rhoN,0,L->n*sizeof(R));mtot=0;cm[0]=cm[1]=cm[2]=0;
  for(int q=0;q<2;q++)for(int i=0;i<F[q].n;i++){double x[3]={F[q].a[0][i],F[q].a[1][i],F[q].a[2][i]},m=F[q].a[6][i];lay(q?rhoA:rhoN,x,m);mtot+=m;for(int c=0;c<3;c++)cm[c]+=m*x[c];}
  if(mg>0)for(int i=0;i<ngal;i++){lay(rhoA,gal[i],mg);mtot+=mg;for(int c=0;c<3;c++)cm[c]+=mg*gal[i][c];}for(int c=0;c<3;c++)cm[c]/=mtot;
  for(long i=0;i<L->n;i++)rhoA[i]+=rhoN[i];if(stepno%8==0||cyc>3)ghosts();
  R k=PI4*G/(dx*dx*dx);for(long i=0;i<L->n;i++)L->b[i]=-k*rhoA[i];for(int c=0;c<cyc;c++)vcyc(&P,0);grad(L->x,g,L);
  if(mode==2)return;Lev*Q=&X.l[0];
  if(mode==1){for(long i=0;i<L->n;i++)Q->x[i]=-k*rhoN[i]/(mu*mu);grad(Q->x,e,L);return;}
  for(long i=0;i<L->n;i++)Q->b[i]=-k*rhoN[i];int np=cyc>3?40:6;for(int c=0;c<np;c++){nuw(stepno==0&&c==0?1:.5);coefs(&X);vcyc(&X,0);if(cyc>3&&c>5)vcyc(&X,0);}
  if(cyc>3||stepno%12==0){R*sc=malloc(Q->n*sizeof(R)),*sd=malloc(Q->n*sizeof(R));memcpy(sc,Q->c,Q->n*sizeof(R));memcpy(sd,Q->d,Q->n*sizeof(R));nuw(1);lastres=resid(Q,0)/bnorm(Q);if(stepno>0&&lastres>maxres)maxres=lastres;memcpy(Q->c,sc,Q->n*sizeof(R));memcpy(Q->d,sd,Q->n*sizeof(R));free(sc);free(sd);}
  grad(Q->x,e,L);}
static double allforce(int re,int cyc){double dt=1e9,b0=now();for(int q=0;q<2;q++){Fl*f=&F[q];if(!f->n)continue;if(mode==2&&q==0){for(int c=9;c<13;c++)memset(f->a[c],0,f->n*sizeof(R));continue;}tree(q,re);dens(q);/* boxes carry the new reach */Nd*N=N_[q];for(int id=nn_[q]-1;id>=0;id--){Nd*z=&N[id];if(z->l<0){z->h=0;for(int i=z->a;i<z->b;i++)z->h=fmaxf(z->h,f->a[H_][i]);}else z->h=fmaxf(N[z->l].h,N[z->r].h);}double d=force(q);if(d<dt)dt=d;}
  double c0=now();ts+=c0-b0;if(cyc>3||stepno%every==0)field(cyc);tf+=now()-c0;for(int q=0;q<2;q++)for(int i=0;i<F[q].n;i++){double x[3]={F[q].a[0][i],F[q].a[1][i],F[q].a[2][i]},o[3],h[3]={0,0,0};rd(g,x,o,1);if(q==0&&mode<2)rd(e,x,h,0);if(q==0&&mode==0)F[0].a[7][i]=sqrtf(fabsf(at(X.l[0].x,x)));for(int c=0;c<3;c++)F[q].a[9+c][i]+=h[c]-o[c];}
  for(int i=0;i<ngal;i++){double o[3];rd(g,gal[i],o,1);for(int c=0;c<3;c++)ga[i][c]=-o[c];}
  if(dt>.006)dt=.006;if(dt<2e-5)dt=2e-5;return dt;}
static void mom(double*p){p[0]=p[1]=p[2]=0;for(int q=0;q<2;q++)for(int i=0;i<F[q].n;i++)for(int c=0;c<3;c++)p[c]+=(double)F[q].a[6][i]*F[q].a[3+c][i];for(int i=0;i<ngal;i++)for(int c=0;c<3;c++)p[c]+=mg*gv[i][c];}
static double m300(double*c){double s=0;for(int q=0;q<2;q++)for(int i=0;i<F[q].n;i++){double a=F[q].a[0][i]-c[0],b=F[q].a[1][i]-c[1];if(a*a+b*b<.09)s+=F[q].a[6][i];}return s;}
int main(int ac,char**av){if(ac<15)return 1;mode=atoi(av[3]);if(ac>15)every=atoi(av[15]);if(ac>16)side=atoi(av[16]);mu=atof(av[4]);th=atof(av[5]);a0=atof(av[6]);G=atof(av[7]);nx=atoi(av[8]);ny=atoi(av[9]);nz=atoi(av[10]);dx=atof(av[11]);int settle=atoi(av[12]);double tmax=atof(av[13]);alpha=atof(av[14]);
  half[0]=nx*dx/2;half[1]=ny*dx/2;half[2]=nz*dx/2;FILE*f=fopen(av[1],"rb");int hd[3];fread(hd,4,3,f);double hh[4];fread(hh,8,4,f);ngal=hd[2];mg=hh[0];
  for(int i=0;i<ngal;i++){fread(gal[i],8,3,f);fread(gv[i],8,3,f);}
  for(int q=0;q<2;q++){F[q].n=hd[q];F[q].cold=q==0;F[q].heat=q==1&&!settle;F[q].gam=5./3;F[q].nn=45;F[q].Hmin=q?.024:hh[1];for(int k=0;k<NA;k++)F[q].a[k]=calloc(hd[q]+1,sizeof(R));for(int k=0;k<9;k++)fread(F[q].a[k],4,hd[q],f);fread(F[q].a[TG],4,hd[q],f);for(int c=0;c<3;c++)memcpy(F[q].a[19+c],F[q].a[3+c],4*hd[q]);}fclose(f);
  mgnew(&P,nx,ny,nz,dx,1);mgnew(&X,nx,ny,nz,dx,0);long n=P.l[0].n;rhoA=calloc(n,4);RL=calloc(n,4);LS=calloc(n,4);for(long i=0;i<n;i++)RL[i]=.5f;rhoN=calloc(n,4);for(int c=0;c<3;c++){g[c]=calloc(n,4);e[c]=calloc(n,4);}table();
  double p0[3],p1[3],t=0,T0=now(),smin=9,vp=0,tp=0,sep=0,rate=0;mom(p0);double dt=allforce(1,14);if(mode==0)dt=allforce(0,3);printf("# start: residue of the hold equation %.4f, dt %.5f, %.1f s\n",lastres,dt,now()-T0);int scene=0,redo=0;
  double m0=m300(gal[0]);if(settle<0){} 
  if(settle!=0&&settle!=-1)for(stepno=1;stepno<=abs(settle);stepno++){ /* rest with friction */
      for(int q=0;q<2;q++)for(int c=0;c<3;c++)for(int i=0;i<F[q].n;i++){F[q].a[3+c][i]=.88f*(F[q].a[3+c][i]+dt*F[q].a[9+c][i]);F[q].a[c][i]+=dt*F[q].a[3+c][i];F[q].a[19+c][i]=F[q].a[3+c][i];}
      dt=allforce(stepno%8==0,2);if(stepno%20==0){double v=0,m=0;for(int i=0;i<F[0].n;i++)for(int c=0;c<3;c++)v+=F[0].a[3+c][i]*F[0].a[3+c][i];printf("# settle %d dt %.4f rms speed %.4f M300 %.4f (start %.4f) residue %.4f %.0f s\n",stepno,dt,sqrt(v/F[0].n),m300(gal[0]),m0,lastres,now()-T0);fflush(stdout);}}
  else{int alone=ngal<2;double Tn=0;for(stepno=1;stepno<20000;stepno++){double hd_=.5*dt,h0=dt;
      for(int q=0;q<2;q++){for(int c=0;c<3;c++){R*x=F[q].a[c],*v=F[q].a[3+c],*a=F[q].a[9+c],*w=F[q].a[19+c];for(int i=0;i<F[q].n;i++){v[i]+=hd_*a[i];x[i]+=dt*v[i];w[i]=v[i]+hd_*a[i];}}if(q)for(int i=0;i<F[q].n;i++)F[q].a[7][i]=fmaxf(F[q].a[7][i]+hd_*F[q].a[DK][i],1e-7f);}
      for(int i=0;i<ngal;i++)for(int c=0;c<3;c++){gv[i][c]+=hd_*ga[i][c];gal[i][c]+=dt*gv[i][c];}
      dt=allforce(stepno%5==0,2);
      for(int q=0;q<2;q++){for(int c=0;c<3;c++){R*v=F[q].a[3+c],*a=F[q].a[9+c];for(int i=0;i<F[q].n;i++)v[i]+=hd_*a[i];}if(q)for(int i=0;i<F[q].n;i++)F[q].a[7][i]=fmaxf(F[q].a[7][i]+hd_*F[q].a[DK][i],1e-7f);}
      for(int i=0;i<ngal;i++)for(int c=0;c<3;c++)gv[i][c]+=hd_*ga[i][c];t+=h0;
      if(alone){if(t>=Tn){Tn+=.05;printf("# t %.3f M300 %.4f of start, residue %.4f\n",t,m300(gal[0])/m0,lastres);fflush(stdout);}if(t>tmax)break;continue;}
      double d[3],v[3],s=0,r=0,vv=0;for(int c=0;c<3;c++){d[c]=gal[0][c]-gal[1][c];v[c]=gv[0][c]-gv[1][c];s+=d[c]*d[c];r+=d[c]*v[c];vv+=v[c]*v[c];}sep=sqrt(s);rate=r/sep;double sky=sep;if(side){sky=sqrt(d[0]*d[0]+d[2]*d[2]);rate=(d[0]*v[0]+d[2]*v[2])/sky;}skyd=sky;if(!isfinite(sep)){redo=1;break;}if(sep<smin){smin=sep;vp=sqrt(vv);tp=t;}
      if(stepno%100==0){printf("# step %d t %.3f sep %.3f rate %.2f dt %.5f residue %.4f %.0f s\n",stepno,t,sep,rate,dt,lastres,now()-T0);fflush(stdout);}
      if(sep>smin+.02&&rate>0&&sky>=.721){scene=1;break;}if((rate<0&&t>tp+(side?.06:.03)&&sep>smin+.02)||t>tmax)break;}}
  mom(p1);double dp=0;for(int c=0;c<3;c++)dp=fmax(dp,fabs(p1[c]-p0[c]));
  printf("RESULT {\"scene\": %d, \"sep\": %.5f, \"skysep\": %.5f, \"rate\": %.5f, \"smin\": %.5f, \"vpass\": %.4f, \"tpass\": %.4f, \"t\": %.4f, \"dp\": %.6f, \"steps\": %d, \"maxres\": %.5f, \"wall\": %.1f, \"grid_s\": %.1f, \"sph_s\": %.1f, \"nan\": %d}\n",scene,sep,skyd,rate,smin,vp,tp,t,dp,stepno,maxres,now()-T0,tf,ts,redo);
  f=fopen(av[2],"wb");fwrite(hd,4,3,f);fwrite(hh,8,4,f);for(int i=0;i<ngal;i++){fwrite(gal[i],8,3,f);fwrite(gv[i],8,3,f);}for(int q=0;q<2;q++){for(int k=0;k<9;k++)fwrite(F[q].a[k],4,hd[q],f);fwrite(F[q].a[TG],4,hd[q],f);fwrite(F[q].a[RO],4,hd[q],f);}
  if(settle||ngal<2){for(int c=0;c<3;c++){fwrite(e[c],4,n,f);}fwrite(X.l[0].x,4,n,f);}fclose(f);return 0;}
