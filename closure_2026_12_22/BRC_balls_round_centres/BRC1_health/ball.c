/* BRC1: one term of the ball energy on Gaussian lumps: value, slope in every lump's place, added potential at given points.
   The same equations as class Term in brc1_lib.py (which checks this file). Built by brc1_fast.py. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
typedef struct {int which,lessb,noshift,nt,nseg,cap; double G,a0,rb,rc,X,L,rmax,step,q,ly0,dly; const double *K,*I; const int *seg;} Tm;
typedef struct {double a,b,ta,tb,D,T;} Br;
static double lut(const double*f,int n,double u){int i=(int)floor(u);if(i<1)i=1;if(i>n-3)i=n-3;double t=u-i;return -t*(t-1)*(t-2)/6*f[i-1]+(t+1)*(t-1)*(t-2)/2*f[i]-(t+1)*t*(t-2)/2*f[i+1]+(t+1)*t*(t-1)/6*f[i+2];}
static double kk(const Tm*T,double y){if(y<=0)return 0;double u=(log(y)-T->ly0)/T->dly;if(u<0)return T->K[0]*exp(.5*u*T->dly);if(u>T->nt-1)u=T->nt-1;return lut(T->K,T->nt,u);}
static double ii(const Tm*T,double y){if(y<=0)return 0;double u=(log(y)-T->ly0)/T->dly;if(u<0)return T->I[0]*exp(1.5*u*T->dly);if(u>T->nt-1)u=T->nt-1;return lut(T->I,T->nt,u);}
static void openp(const Tm*T,double yb,double c,double*tot,double*len){ /* Int_0^yb [H-c]_+ and length of the open part */
  if(c<=0){*tot=ii(T,yb)-c*yb;*len=yb;return;}
  double S=0,Ln=0;const double*K=T->K;
  for(int j=0;j<T->nseg;j++){int a=T->seg[j],b=T->seg[j+1],up=(j%2==0);double ya=j?exp(T->ly0+a*T->dly):0,ye=exp(T->ly0+b*T->dly),lo,hi,x;if(ya>=yb)break;
    double ka=K[a],kb=K[b];
    if(up?c>=kb:c>=ka)continue;
    if(up?c<=ka:c<=kb)x=-1;
    else{int p=a,q=b;while(q-p>1){int m=(p+q)/2;if((K[m]<=c)==up)p=m;else q=m;}double u0=p,u1=q;for(int z=0;z<45;z++){double um=(u0+u1)/2;if((lut(K,T->nt,um)<=c)==up)u0=um;else u1=um;}x=exp(T->ly0+(u0+u1)/2*T->dly);}
    if(up){lo=x<0?(j?ya:exp(T->ly0)*(c/K[0])*(c/K[0])):x;hi=ye;}else{lo=ya;hi=x<0?ye:x;}
    if(hi>yb)hi=yb;if(hi>lo){S+=ii(T,hi)-ii(T,lo)-c*(hi-lo);Ln+=hi-lo;}}
  *tot=S;*len=Ln;}
void vfun(const Tm*T,double Mb,double C,double r,double*V,double*vM,double*vC){
  double u=T->a0*r*r/T->G,yb=Mb>0?Mb/u:0;
  if(T->which==2){*V=T->a0*u*ii(T,yb);*vM=T->a0*kk(T,yb);*vC=0;return;}
  double t,l,c=C/u,h;openp(T,yb,c,&t,&l);h=kk(T,yb)-c;*V=T->a0*u*t;*vM=yb>0&&h>0?T->a0*h:0;*vC=-T->a0*l;}
static void ballf(double r,double d,double v,double*F,double*Fd){
  double sg=sqrt(v),c=1/sqrt(2*PI);
  if(d<1e-3*sg){double e=exp(-r*r/2/v),F0=erf(r/sqrt(2.)/sg)-2*c*r/sg*e,F1=-4*PI/3*r*r*r*pow(2*PI*v,-1.5)*e/v;*F=F0+F1*d*d/2;*Fd=F1*d;return;}
  double Em=exp(-(r-d)*(r-d)/2/v),Ep=exp(-(r+d)*(r+d)/2/v);*F=.5*(erf((r+d)/sqrt(2.)/sg)+erf((r-d)/sqrt(2.)/sg))-sg*c/d*(Em-Ep);*Fd=c/sg*(Ep-Em)+sg*c/d/d*(Em-Ep)-c/sg/d*((r-d)*Em+(r+d)*Ep);}
static void sums(int n,const double*M,const double*X,const double*V,const double*p,double s,double*rho,double*g,double*H){ /* H: xx yy zz xy xz yz */
  *rho=0;for(int i=0;i<3;i++)g[i]=0;for(int i=0;i<6;i++)H[i]=0;
  for(int l=0;l<n;l++){double vt=V[l]+s,z0=p[0]-X[3*l],z1=p[1]-X[3*l+1],z2=p[2]-X[3*l+2],w=M[l]*pow(2*PI*vt,-1.5)*exp(-(z0*z0+z1*z1+z2*z2)/2/vt),a=z0/vt,b=z1/vt,c=z2/vt,e=1/vt;*rho+=w;g[0]-=a*w;g[1]-=b*w;g[2]-=c*w;H[0]+=w*(a*a-e);H[1]+=w*(b*b-e);H[2]+=w*(c*c-e);H[3]+=w*a*b;H[4]+=w*a*c;H[5]+=w*b*c;}}
static int inv6(const double*h,double*o,double*det){double a=h[0],b=h[1],c=h[2],d=h[3],e=h[4],f=h[5],A=b*c-f*f,D=e*f-d*c,E=d*f-b*e,dt=a*A+d*D+e*E;*det=dt;if(dt==0)return 0;o[0]=A/dt;o[1]=(a*c-e*e)/dt;o[2]=(a*b-d*d)/dt;o[3]=D/dt;o[4]=E/dt;o[5]=(d*e-a*f)/dt;return 1;}
static int negdef(const double*h){double a=-h[0],m2=h[0]*h[1]-h[3]*h[3],o[6],dt;inv6(h,o,&dt);return a>0&&m2>0&&dt<0;}
static int newt(int n,const double*M,const double*X,const double*V,double vmin,double*p,double s,int it){ /* 1 = converged at a true maximum */
  double sv=sqrt(s+vmin),rho,g[3],H[6],h[6],o[6],dt,G[3];
  for(int k=0;k<it;k++){sums(n,M,X,V,p,s,&rho,g,H);if(!(rho>0))return 0;for(int i=0;i<3;i++)G[i]=g[i]/rho;h[0]=H[0]/rho-G[0]*G[0];h[1]=H[1]/rho-G[1]*G[1];h[2]=H[2]/rho-G[2]*G[2];h[3]=H[3]/rho-G[0]*G[1];h[4]=H[4]/rho-G[0]*G[2];h[5]=H[5]/rho-G[1]*G[2];
    if(!negdef(h))return 0;double gn=sqrt(G[0]*G[0]+G[1]*G[1]+G[2]*G[2])*sv;if(gn<3e-14)return 1;inv6(h,o,&dt);double st[3]={-(o[0]*G[0]+o[3]*G[1]+o[4]*G[2]),-(o[3]*G[0]+o[1]*G[1]+o[5]*G[2]),-(o[4]*G[0]+o[5]*G[1]+o[2]*G[2])},nn=sqrt(st[0]*st[0]+st[1]*st[1]+st[2]*st[2]),f=nn>.5*sv?.5*sv/nn:1;
    for(int i=0;i<3;i++)p[i]+=f*st[i];if(nn<1e-15*sv)return gn<1e-9;if(k==it-1)return gn<1e-10;}
  return 0;}
static int climb(int n,const double*M,const double*X,const double*V,double vmin,double*p,double s){
  for(int big=0;big<12;big++){for(int k=0;k<40;k++){double sw=0,a[3]={0,0,0},lm=-1e300,lw[512];for(int l=0;l<n;l++){double vt=V[l]+s,z0=p[0]-X[3*l],z1=p[1]-X[3*l+1],z2=p[2]-X[3*l+2];lw[l]=log(M[l])-1.5*log(vt)-(z0*z0+z1*z1+z2*z2)/2/vt;if(lw[l]>lm)lm=lw[l];}
      for(int l=0;l<n;l++){double w=exp(lw[l]-lm)/(V[l]+s);sw+=w;for(int i=0;i<3;i++)a[i]+=w*X[3*l+i];}double mv=0;for(int i=0;i<3;i++){double q=a[i]/sw;mv+=(q-p[i])*(q-p[i]);p[i]=q;}if(mv<1e-14*(s+vmin))break;}
    double q[3]={p[0],p[1],p[2]};if(newt(n,M,X,V,vmin,q,s,30)){double d=0;for(int i=0;i<3;i++)d+=(q[i]-p[i])*(q[i]-p[i]);if(d<.05*(s+vmin)){memcpy(p,q,24);return 1;}}}
  return 0;}
static double d2(const double*a,const double*b){double s=0;for(int i=0;i<3;i++)s+=(a[i]-b[i])*(a[i]-b[i]);return s;}
/* follow a peak from r0 to r1: 1 reached; 0 died, *re = where, p = last place */
static int follow(int n,const double*M,const double*X,const double*V,double vmin,double*p,double r0,double r1,double*re){
  double r=r0,h=r1-r0,end=0,sg=r1>r0?1:-1;int hit=0,probe=0;
  for(int k=0;k<3000;k++){double rn=r+h;if((r1-rn)*sg<=0)rn=r1;double q[3],b[3];memcpy(q,p,24);int ok=newt(n,M,X,V,vmin,q,rn*rn/3,40);if(ok){memcpy(b,q,24);ok=newt(n,M,X,V,vmin,b,r*r/3,40)&&d2(b,p)<1e-6*(r*r/3+vmin);}
    if(ok){memcpy(p,q,24);r=rn;if(r==r1){*re=r;return 1;}if(probe){probe=0;hit=0;}h=hit?(end-r)/2:h*2;}
    else{if(probe){if(++probe>4)break;h=sg*r*pow(10,-14+probe);continue;}end=rn;hit=1;h=(rn-r)/2;}
    if(fabs(h)<2e-15*r){probe=1;h=sg*r*1e-13;}} /* a failed step may be the solver's fault: try again just ahead before calling the peak dead */
  *re=r;return 0;}
static const double x8[8]={-0.9602898564975363,-0.7966664774136267,-0.5255324099163290,-0.1834346424956498,0.1834346424956498,0.5255324099163290,0.7966664774136267,0.9602898564975363},w8[8]={0.1012285362903763,0.2223810344533745,0.3137066458778873,0.3626837833783620,0.3626837833783620,0.3137066458778873,0.2223810344533745,0.1012285362903763};
static double xg[24],wg[24];static int gok=0;
static void leg(void){int n=24;for(int i=0;i<n;i++){double x=cos(PI*(i+.75)/(n+.5)),dp=1;for(int k=0;k<100;k++){double a=1,b=x;for(int j=2;j<=n;j++){double c=((2*j-1)*x*b-(j-1)*a)/j;a=b;b=c;}dp=n*(x*b-a)/(x*x-1);double dx=b/dp;x-=dx;if(fabs(dx)<1e-16)break;}xg[i]=(x+1)/2;wg[i]=1/((1-x*x)*dp*dp);}gok=1;}
typedef struct {const Tm*T;int N,n,doF,nf;const double*m,*x,*v;const int*kind;const double*M,*X,*V;const int*id;double vmin;double*F;const double*fld;double*phi;double T_;} Ctx;
static double at(Ctx*c,double r,double w,double*p,double*Dout){
  const Tm*T=c->T;double s=r*r/3,rho,g[3],H[6],Hi[6],dt,Vv,vM,vC;if(!newt(c->n,c->M,c->X,c->V,c->vmin,p,s,40)){double q[3];memcpy(q,p,24);}
  sums(c->n,c->M,c->X,c->V,p,s,&rho,g,H);inv6(H,Hi,&dt);double dA=-dt*s*s*s/(rho*rho*rho),mean=T->which==1?T->rb:T->rb+T->rc,f=rho/(rho+T->X*mean);if(!(dA>0)||!negdef(H)){*Dout=0;return 0;}
  double D=pow(dA,T->q)*pow(f,3*T->q),Mb=0,C=0,vol=4*PI/3*r*r*r;int N=c->N;double *Fr=(double*)malloc(sizeof(double)*2*N),*Fd=Fr+N;*Dout=D;
  for(int i=0;i<N;i++){double d=sqrt(d2(c->x+3*i,p));ballf(r,d,c->v[i],Fr+i,Fd+i);if(T->which==1&&c->kind[i])C+=c->m[i]*Fr[i];else Mb+=c->m[i]*Fr[i];}
  if(T->which==1){C-=vol*T->rc;if(T->lessb)Mb-=vol*T->rb;}else Mb-=vol*mean;
  vfun(T,Mb,C,r,&Vv,&vM,&vC);double wd=w*D;c->T_+=wd*Vv;
  if(c->doF||c->nf){double J[3]={0,0,0},th[3]={0,0,0};
    for(int i=0;i<N;i++){double*z=(double[3]){c->x[3*i]-p[0],c->x[3*i+1]-p[1],c->x[3*i+2]-p[2]},d=sqrt(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);if(d>0){double co=wd*(T->which==1&&c->kind[i]?vC:vM)*c->m[i]*Fd[i]/d;for(int a=0;a<3;a++){if(c->doF)c->F[3*i+a]+=co*z[a];J[a]-=co*z[a];}}}
    int ij[3][3]={{0,3,4},{3,1,5},{4,5,2}};
    for(int pass=0;pass<2;pass++){double K[3];if(pass){for(int a=0;a<3;a++)J[a]+=wd*Vv*T->q*th[a];for(int a=0;a<3;a++)K[a]=Hi[ij[a][0]]*J[0]+Hi[ij[a][1]]*J[1]+Hi[ij[a][2]]*J[2];if(T->noshift)K[0]=K[1]=K[2]=0;}
      for(int l=0;l<c->n;l++){double vt=c->V[l]+s,z[3]={p[0]-c->X[3*l],p[1]-c->X[3*l+1],p[2]-c->X[3*l+2]},w_=c->M[l]*pow(2*PI*vt,-1.5)*exp(-(z[0]*z[0]+z[1]*z[1]+z[2]*z[2])/2/vt),a[3]={z[0]/vt,z[1]/vt,z[2]/vt};
        if(!pass){double qa=0,tr=Hi[0]+Hi[1]+Hi[2],Ha[3];for(int i=0;i<3;i++)Ha[i]=Hi[ij[i][0]]*a[0]+Hi[ij[i][1]]*a[1]+Hi[ij[i][2]]*a[2];for(int i=0;i<3;i++)qa+=a[i]*Ha[i];
          for(int k=0;k<3;k++){double t=w_*(-a[k]*qa+(tr*a[k]+2*Ha[k])/vt);th[k]+=t;if(c->doF){int o=c->id[l];c->F[3*N+3*o+k]+=wd*Vv*(-T->q*t-3*T->q*f*a[k]*w_/rho);}}}
        else if(c->doF){int o=c->id[l];double aK=a[0]*K[0]+a[1]*K[1]+a[2]*K[2];for(int k=0;k<3;k++)c->F[6*N+3*o+k]+=w_*(a[k]*aK-K[k]/vt);}}
      if(pass&&c->nf){double Ai[6];for(int i=0;i<6;i++)Ai[i]=-Hi[i]*rho/s;for(int j=0;j<c->nf;j++){double xi[3]={c->fld[3*j]-p[0],c->fld[3*j+1]-p[1],c->fld[3*j+2]-p[2]},q2=xi[0]*xi[0]+xi[1]*xi[1]+xi[2]*xi[2],Gs=pow(2*PI*s,-1.5)*exp(-q2/2/s),Ax[3];for(int i=0;i<3;i++)Ax[i]=Ai[ij[i][0]]*xi[0]+Ai[ij[i][1]]*xi[1]+Ai[ij[i][2]]*xi[2];double xa=xi[0]*Ax[0]+xi[1]*Ax[1]+xi[2]*Ax[2],in=q2<r*r;
          double u=wd*vM*in+wd*Vv*T->q*Gs/rho*(Ai[0]+Ai[1]+Ai[2]-xa/s-3+3*(1-f))+(T->noshift?0:Gs/rho*(Ax[0]*J[0]+Ax[1]*J[1]+Ax[2]*J[2]));c->phi[2*j]-=u;c->phi[2*j+1]-=T->which==1?wd*vC*in:u;}}}}
  free(Fr);return D;}
/* one stretch of a peak between two blur sizes, r0 < r1, places p0, p1; root at the singular end sg (0 none): r = rs + (far - rs) w^4 */
static void piece_(Ctx*c,double r0,double r1,const double*p0,const double*p1,int sg,double rs,const double*ps,double*dm,int dep){
  double Dv,q[3];if(!(r1>r0))return;
  if(dep<16)for(int i=0;i<c->N;i++){double sg_=sqrt(c->v[i]);if(r1-r0<2*sg_)continue;double a=r0-sqrt(d2(c->x+3*i,p0)),b=r1-sqrt(d2(c->x+3*i,p1)),lo=a<b?a:b,hi=a<b?b:a;if(lo<6*sg_&&hi>-6*sg_){ /* the ball's edge sweeps over a small lump here: halve */
      double rm=(r0+r1)/2,pm[3];if(!sg)for(int k=0;k<3;k++)pm[k]=(p0[k]+p1[k])/2;else{const double*pf=sg>0?p0:p1;double far=sg>0?r0:r1,w2=sqrt(fabs((rm-rs)/(far-rs)));for(int k=0;k<3;k++)pm[k]=ps[k]+(pf[k]-ps[k])*w2;}
      if(newt(c->n,c->M,c->X,c->V,c->vmin,pm,rm*rm/3,60)){piece_(c,r0,rm,p0,pm,sg,rs,ps,dm,dep+1);piece_(c,rm,r1,pm,p1,sg,rs,ps,dm,dep+1);return;}break;}}
  if(!sg){for(int i=0;i<8;i++){double h=log(r1/r0)/2,r=exp((log(r0)+log(r1))/2+h*x8[i]),f=(r-r0)/(r1-r0);for(int a=0;a<3;a++)q[a]=p0[a]*(1-f)+p1[a]*f;at(c,r,w8[i]*h*r,q,&Dv);if(Dv>*dm)*dm=Dv;}return;}
  double far=sg>0?r0:r1,near=sg>0?r1:r0,De=far-rs,wa=pow(fabs((near-rs)/De),.25);const double*pf=sg>0?p0:p1;
  for(int i=0;i<24;i++){double w=wa+(1-wa)*xg[i],w2=w*w;for(int a=0;a<3;a++)q[a]=ps[a]+(pf[a]-ps[a])*w2;at(c,rs+De*w2*w2,4*w*w2*fabs(De)*(1-wa)*wg[i],q,&Dv);if(Dv>*dm)*dm=Dv;}}
static void piece(Ctx*c,double r0,double r1,const double*p0,const double*p1,int sg,double rs,const double*ps,double*dm){piece_(c,r0,r1,p0,p1,sg,rs,ps,dm,0);}
typedef struct {double p[3],q[3],pb[3],r0,ra,D,T;int ta,pend;} Lv; /* p at the present edge; pending stretch from r0 (place q) to the present edge; born at ra (place pb) if ta */
/* returns number of branches; T in *Tout; F has 3 blocks (ball, centre factor, move of the peak) of N x 3 */
int value(const Tm*T,int N,const double*m,const double*x,const double*v,const int*kind,int doF,double*F,double*Tout,int nb,const double*brk,Br*br,int nf,const double*fld,double*phi){
  if(!gok)leg();double *M=(double*)malloc(sizeof(double)*5*N),*X=M+N,*V=M+4*N;int*id=(int*)malloc(sizeof(int)*N),n=0;double vmin=1e300;
  for(int i=0;i<N;i++)if(T->which==2||!kind[i]){M[n]=m[i];memcpy(X+3*n,x+3*i,24);V[n]=v[i];id[n]=i;if(v[i]<vmin)vmin=v[i];n++;}
  Ctx c={T,N,n,doF,nf,m,x,v,kind,M,X,V,id,vmin,F,fld,phi,0};if(doF)memset(F,0,sizeof(double)*9*N);if(nf)memset(phi,0,sizeof(double)*2*nf);
  int ne=0,ns=(int)ceil(log(T->rmax/T->L)/T->step);double*e=(double*)malloc(sizeof(double)*(ns+nb+4));for(int i=0;i<=ns;i++)e[ne++]=T->L*exp(log(T->rmax/T->L)*i/ns);for(int i=0;i<nb;i++)if(brk[i]>T->L*(1+1e-9)&&brk[i]<T->rmax*(1-1e-9))e[ne++]=brk[i];
  for(int i=1;i<ne;i++){double t=e[i];int j=i;while(j&&e[j-1]>t){e[j]=e[j-1];j--;}e[j]=t;}int u=1;for(int i=1;i<ne;i++)if(e[i]>e[u-1]*(1+1e-9))e[u++]=e[i];ne=u;
  Lv*L=(Lv*)calloc(4*n+8,sizeof(Lv));int nl=0,nbr=0;
#define REC(b,end,te) {if(nbr<T->cap){Br z={L[b].ra,end,(double)L[b].ta,te,L[b].D,L[b].T};br[nbr]=z;}nbr++;}
#define FLUSH(b,r1) if(L[b].pend){double t0=c.T_;piece(&c,L[b].r0,r1,L[b].q,L[b].p,L[b].ta?-1:0,L[b].ra,L[b].pb,&L[b].D);L[b].T+=c.T_-t0;}
  for(int l=0;l<n;l++){double p[3];memcpy(p,X+3*l,24);if(climb(n,M,X,V,vmin,p,e[0]*e[0]/3)){int dup=0;for(int j=0;j<nl;j++)if(d2(p,L[j].p)<1e-10*(e[0]*e[0]/3+vmin))dup=1;if(!dup){Lv z={{p[0],p[1],p[2]},{0},{0},0,e[0],0,0,0,0};L[nl++]=z;}}}
  for(int k=0;k<ne-1;k++){double r0=e[k],r1=e[k+1];int no=nl,keep=0;
    double*E=(double*)malloc(sizeof(double)*(5*no+1));int nborn=0;Lv born[8]; /* first follow all; two that meet (an exactly balanced pair) both end there and one new peak begins */
    for(int b=0;b<no;b++){memcpy(E+5*b,L[b].p,24);E[5*b+3]=follow(n,M,X,V,vmin,E+5*b,r0,r1,&E[5*b+4]);}
    for(int b=1;b<no;b++)if(E[5*b+3]==1)for(int a=0;a<b;a++)if((E[5*a+3]==1||E[5*a+3]==2)&&d2(E+5*a,E+5*b)<1e-10*(r1*r1/3+vmin)){
      double lo=r0,hi=r1,pa[3],pb[3],xa[3],xb[3],rr;memcpy(pa,L[a].p,24);memcpy(pb,L[b].p,24);
      for(int z=0;z<60;z++){double md=(lo+hi)/2;memcpy(xa,pa,24);memcpy(xb,pb,24);int o1=follow(n,M,X,V,vmin,xa,lo,md,&rr),o2=follow(n,M,X,V,vmin,xb,lo,md,&rr);if(o1&&o2&&d2(xa,xb)>1e-12*(md*md/3+vmin)){lo=md;memcpy(pa,xa,24);memcpy(pb,xb,24);}else hi=md;if(hi-lo<1e-14*hi)break;}
      double mid[3];for(int i=0;i<3;i++)mid[i]=(pa[i]+pb[i])/2;if(E[5*a+3]==1&&nborn<8){Lv z={{E[5*a],E[5*a+1],E[5*a+2]},{mid[0],mid[1],mid[2]},{mid[0],mid[1],mid[2]},hi,hi,0,0,1,1};born[nborn++]=z;}
      E[5*a+3]=2;E[5*b+3]=3;E[5*a+4]=E[5*b+4]=lo;break;}
    for(int b=0;b<no;b++){double p[3],re=E[5*b+4];int ok=E[5*b+3]==1;memcpy(p,E+5*b,24);if(E[5*b+3]>1){memcpy(p,L[b].p,24);double rr;follow(n,M,X,V,vmin,p,r0,re,&rr);}
      if(ok){FLUSH(b,r0);memcpy(L[b].q,L[b].p,24);L[b].r0=r0;memcpy(L[b].p,p,24);L[b].pend=1;L[keep++]=L[b];}
      else{double t0=c.T_,ps[3];memcpy(ps,p,24);double s0=L[b].pend?L[b].r0:r0;const double*q0=L[b].pend?L[b].q:L[b].p;
        if(L[b].ta&&s0<=L[b].ra*(1+1e-14)){double rm=(L[b].ra+re)/2,pm[3],rr;memcpy(pm,L[b].p,24);follow(n,M,X,V,vmin,pm,r0,rm,&rr);piece(&c,L[b].ra,rm,L[b].pb,pm,-1,L[b].ra,L[b].pb,&L[b].D);piece(&c,rm,re,pm,ps,1,re,ps,&L[b].D);}
        else piece(&c,s0,re,q0,ps,1,re,ps,&L[b].D);
        L[b].T+=c.T_-t0;REC(b,re,1)}}
    for(int z=0;z<nborn&&keep<4*n+7;z++)L[keep++]=born[z];free(E);
    nl=keep;
    for(int l=0;l<n;l++){double p[3];memcpy(p,X+3*l,24);if(!climb(n,M,X,V,vmin,p,r1*r1/3))continue;int dup=0;for(int j=0;j<nl;j++)if(d2(p,L[j].p)<1e-8*(r1*r1/3+vmin))dup=1;if(dup||nl>=4*n+7)continue;
      double p1[3],re;memcpy(p1,p,24);int ok=follow(n,M,X,V,vmin,p1,r1,r0,&re);Lv z={{p[0],p[1],p[2]},{p1[0],p1[1],p1[2]},{p1[0],p1[1],p1[2]},re,re,0,0,!ok,1};L[nl++]=z;}}
  for(int b=0;b<nl;b++){FLUSH(b,T->rmax)REC(b,T->rmax,0)}
  *Tout=c.T_;free(M);free(id);free(e);free(L);return nbr;}
