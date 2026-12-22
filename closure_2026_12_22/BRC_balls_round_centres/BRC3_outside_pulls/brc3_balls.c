/* BRC3 engine: extra energy T = Sum over peaks Int dr D V of "balls round the centre" and its slope on every body.
   Bodies are sums of Gaussians, so blurred density, peaks and ball masses are exact. Peaks are followed in r until they merge; the last stretch is integrated with graded steps.
   D = det(-s Hess)^(1/2) / (S + B)^(3/2), B = X mean - list mean (+ mean); term 1: V = Int_0^Mb [H - G C/r^2]_+ dm, peaks of ordinary matter; term 2: V = Int_0^M K dm, peaks of all matter.
   Units kpc, Msun, m/s^2. Information only; kappa = 1/2, 5.41 and L* FITTED. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NB 6
#define NF 2
#define NMV 12
#define NFB (NF*NB*NMV*3)
static int NT; static double LY0, DLY; static const double *TH, *TI, *TK, *TJ;           /* H, Int H, K, Int K on a grid of ln y, y = G m/(r^2 a0) */
static double GK, *LINV; static int NI; static double LH0, DLH;
void setlaw(int n, double ly0, double dly, const double *h, const double *hi, const double *k, const double *ki, double gk){
  double *a=malloc(4*n*sizeof(double)); memcpy(a,h,n*8); memcpy(a+n,hi,n*8); memcpy(a+2*n,k,n*8); memcpy(a+3*n,ki,n*8); TH=a; TI=a+n; TK=a+2*n; TJ=a+3*n; NT=n; LY0=ly0; DLY=dly; GK=gk;
  NI=4000; LINV=malloc(NI*8); LH0=log(h[0]); DLH=(log(h[n-1])-LH0)/(NI-1); int j=0; for(int i=0;i<NI;i++){ double t=exp(LH0+i*DLH); while(j<n-2&&h[j+1]<t) j++; double u=(log(t)-log(h[j]))/(log(h[j+1])-log(h[j])+1e-300); LINV[i]=ly0+dly*(j+(u<0?0:u>1?1:u)); } }
static inline double look(const double *t, double y, int lg){ if(y<=0) return 0; double x=(log(y)-LY0)/DLY; if(x<0) return t[0]*(lg?exp(x*DLY*(t==TH?.5:1.5)):exp(.5*x*DLY)); if(x>NT-1.001) x=NT-1.001; int i=(int)x; x-=i; if(lg&&t[i]>0&&t[i+1]>0) return exp(log(t[i])*(1-x)+log(t[i+1])*x); return t[i]*(1-x)+t[i+1]*x; }
static double yinv(double c){ if(c<=0) return 0; double x=(log(c)-LH0)/DLH; if(x<0) return exp(LY0+2*x*DLH); if(x>=NI-1) return 1e300; int i=(int)x; x-=i; return exp(LINV[i]*(1-x)+LINV[i+1]*x); }
void laws(int term, double Mb, double C, double r, double a0, double *V, double *Vb, double *Vc){
  double q=GK/(r*r)/a0, y=q*Mb, w=a0/q; *V=*Vb=*Vc=0; if(Mb<=0) return;                       /* Int dm a = a0/q Int dy */
  if(term==1){ double c=C>0?q*C:0, y1=yinv(c); if(y1>=y) return; double h=look(TH,y,1); if(h<=c) return; *V=w*(look(TI,y,1)-(y1>0?look(TI,y1,1):0)-c*(y-y1)); *Vb=a0*(h-c); *Vc=C>0?-a0*(y-y1):-a0*y; }
  else { double yt=q*(Mb+(C>0?C:0)); *V=w*look(TJ,yt,0); *Vb=*Vc=a0*look(TK,yt,0); if(yt<exp(LY0)){ *V=w*look(TJ,yt,1);} } }
/* ---- configuration */
static int n, np; static const double *X, *MU, *VA; static const int *TY, *MO; static int *PI_; static double *W_, *A_; static double SS; static int LN; static const int *LS; static double LH[6], LSUM;
static void setr(double r){ SS=r*r/3; for(int i=0;i<np;i++){ int a=PI_[i]; double w=SS+VA[a]; W_[i]=1/w; A_[i]=MU[a]*pow(2*M_PI*w,-1.5); } }
extern long EVALS; static double field(const double *p, double *g, double *h, double *ms){ EVALS++; double S=0,Q=0; g[0]=g[1]=g[2]=0; for(int k=0;k<6;k++) h[k]=0;
  for(int z=0;z<LN;z++){ int i=LS[z]; const double *x=X+3*PI_[i]; double a=p[0]-x[0],b=p[1]-x[1],c=p[2]-x[2],w=W_[i],t=.5*w*(a*a+b*b+c*c); if(t>32) continue; double e=A_[i]*exp(-t),ew=e*w; S+=e; Q+=ew; g[0]-=ew*a; g[1]-=ew*b; g[2]-=ew*c; double eww=ew*w; h[0]+=eww*a*a-ew; h[1]+=eww*b*b-ew; h[2]+=eww*c*c-ew; h[3]+=eww*a*b; h[4]+=eww*a*c; h[5]+=eww*b*c; }
  *ms=Q; return S; }
static int inv3(const double *h, double *q){ double a=h[0],b=h[1],c=h[2],d=h[3],e=h[4],f=h[5], det=a*(b*c-f*f)-d*(d*c-f*e)+e*(d*f-b*e); q[0]=(b*c-f*f)/det; q[1]=(a*c-e*e)/det; q[2]=(a*b-d*d)/det; q[3]=(e*f-d*c)/det; q[4]=(d*f-e*b)/det; q[5]=(d*e-a*f)/det; return a<0 && a*b-d*d>0 && det<0; }
static void symv(const double *q,const double *g,double *o){ o[0]=q[0]*g[0]+q[3]*g[1]+q[4]*g[2]; o[1]=q[3]*g[0]+q[1]*g[1]+q[5]*g[2]; o[2]=q[4]*g[0]+q[5]*g[1]+q[2]*g[2]; }
/* uphill step |h|^-1 g: each curvature by its size, so that a place where a peak has just died is left quickly */
static void uphill(const double *h, const double *g, double *d){ double a[3][3]={{h[0],h[3],h[4]},{h[3],h[1],h[5]},{h[4],h[5],h[2]}}, v[3][3]={{1,0,0},{0,1,0},{0,0,1}}, sc=fabs(h[0])+fabs(h[1])+fabs(h[2]);
  for(int sw=0;sw<12;sw++){ if(fabs(a[0][1])+fabs(a[0][2])+fabs(a[1][2])<1e-13*sc) break; for(int p=0;p<2;p++) for(int q=p+1;q<3;q++){ if(a[p][q]==0) continue; double th=(a[q][q]-a[p][p])/(2*a[p][q]), t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)), c=1/sqrt(t*t+1), s=t*c; for(int k=0;k<3;k++){ double x=a[k][p],y=a[k][q]; a[k][p]=c*x-s*y; a[k][q]=s*x+c*y; } for(int k=0;k<3;k++){ double x=a[p][k],y=a[q][k]; a[p][k]=c*x-s*y; a[q][k]=s*x+c*y; } for(int k=0;k<3;k++){ double x=v[k][p],y=v[k][q]; v[k][p]=c*x-s*y; v[k][q]=s*x+c*y; } } }
  d[0]=d[1]=d[2]=0; for(int e=0;e<3;e++){ double l=fabs(a[e][e])+1e-9*sc, u=(v[0][e]*g[0]+v[1][e]*g[1]+v[2][e]*g[2])/l; for(int k=0;k<3;k++) d[k]+=u*v[k][e]; } }
/* climb from p to the maximum it belongs to; 1 if found */
static double FAR_=1e30;
static int climb(double *p, double tol){ double g[3], p0[3]={p[0],p[1],p[2]},h[6],q[6],d[3],ms,sg=sqrt(SS); for(int it=0;it<400;it++){ double S=field(p,g,h,&ms); if(S<=0||ms<=0) return 0; int nd=inv3(h,q); if(nd){ symv(q,g,d); for(int k=0;k<3;k++) d[k]=-d[k]; } else uphill(h,g,d); double l=sqrt(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]); if(nd&&l<tol*sg){ for(int k=0;k<3;k++) p[k]+=d[k]; LSUM=S; memcpy(LH,h,48); return 1; }
    double f=l>.25*sg?.25*sg/l:1; if(!nd&&l<1e-7*sg) f=1e-7*sg/(l+1e-300); for(int k=0;k<3;k++) p[k]+=f*d[k]; if(fabs(p[0]-p0[0])+fabs(p[1]-p0[1])+fabs(p[2]-p0[2])>FAR_*sg) return 0; } return 0; }
/* smallest curvature of -h */
static double flat(const double *h){ double a=-h[0],b=-h[1],c=-h[2],p1=h[3]*h[3]+h[4]*h[4]+h[5]*h[5],q=(a+b+c)/3,p2=(a-q)*(a-q)+(b-q)*(b-q)+(c-q)*(c-q)+2*p1; if(p2<=0) return q; double p=sqrt(p2/6),d=-h[3]/p,e=-h[4]/p,f=-h[5]/p; a=(a-q)/p; b=(b-q)/p; c=(c-q)/p; double r=.5*(a*(b*c-f*f)-d*(d*c-f*e)+e*(d*f-b*e)); r=r<-1?-1:r>1?1:r; return q+2*p*cos(acos(r)/3+2*M_PI/3); }
long STEPS, EVALS; static int NM, NBK, NFT, TERM; static const double *BK, *AZ; static double MNb, MNc, EPS;
static double ball(double r,double q,double v,double *dq){ double s=sqrt(v); if(q<r-5.5*s){ *dq=0; return 1; } if(q>r+5.5*s){ *dq=0; return 0; } double i=1/(s*M_SQRT2), al=(r+q)*i, be=(r-q)*i, Ea=exp(-al*al), Eb=exp(-be*be);
  if(q<1e-3*s){ double z=r*i; *dq=-q*r*r*r/(3*v*v*s)*sqrt(2/M_PI)*exp(-z*z); return erf(z)-2/sqrt(M_PI)*z*exp(-z*z); }
  double f=.5*(erf(al)+erf(be))-s/sqrt(2*M_PI)/q*(Eb-Ea); *dq=(v*(Eb-Ea)/(q*q)-r/q*(Eb+Ea))/(s*sqrt(2*M_PI)); return f; }
/* integrand at a peak: slopes [f][b][mover][3] and energy [f][b] */
static double integ(const double *p, double r, double *F, double *T){
  double S=0,h[6]={0},t3[10]={0}, mS[NMV][3],mh[NMV][6],m3[NMV][10]; memset(mS,0,sizeof mS); memset(mh,0,sizeof mh); memset(m3,0,sizeof m3); memset(F,0,NFB*8); if(T) memset(T,0,NF*NB*8);
  for(int z=0;z<LN;z++){ int i=LS[z]; int a=PI_[i],m=MO[a]; const double *x=X+3*a; double y0=p[0]-x[0],y1=p[1]-x[1],y2=p[2]-x[2],w=W_[i],t=.5*w*(y0*y0+y1*y1+y2*y2); if(t>32) continue; double e=A_[i]*exp(-t),c1=e*w,c2=c1*w,c3=c2*w; S+=e;
    double H[6]={c2*y0*y0-c1,c2*y1*y1-c1,c2*y2*y2-c1,c2*y0*y1,c2*y0*y2,c2*y1*y2}, Q[10]={-c3*y0*y0*y0+3*c2*y0,-c3*y1*y1*y1+3*c2*y1,-c3*y2*y2*y2+3*c2*y2,-c3*y0*y0*y1+c2*y1,-c3*y0*y0*y2+c2*y2,-c3*y1*y1*y0+c2*y0,-c3*y1*y1*y2+c2*y2,-c3*y2*y2*y0+c2*y0,-c3*y2*y2*y1+c2*y1,-c3*y0*y1*y2};
    for(int k=0;k<6;k++) h[k]+=H[k]; for(int k=0;k<10;k++) t3[k]+=Q[k]; if(m>=0){ mS[m][0]+=c1*y0; mS[m][1]+=c1*y1; mS[m][2]+=c1*y2; for(int k=0;k<6;k++) mh[m][k]+=H[k]; for(int k=0;k<10;k++) m3[m][k]+=Q[k]; } }
  double hi[6]; if(!inv3(h,hi)) return 0; double lam=flat(h)*SS/S; double det=-(h[0]*(h[1]*h[2]-h[5]*h[5])-h[3]*(h[3]*h[2]-h[5]*h[4])+h[4]*(h[3]*h[5]-h[1]*h[4])), sq=sqrt(SS*SS*SS*det);
  double M[2]={0,0},gp[2][3]={{0}},mg[2][NMV][3]; memset(mg,0,sizeof mg); double ev=EPS*EPS*r*r;
  for(int a=0;a<n;a++){ const double *x=X+3*a; double y0=p[0]-x[0],y1=p[1]-x[1],y2=p[2]-x[2],q=sqrt(y0*y0+y1*y1+y2*y2),dq,v=VA[a]+ev; if(q>r+5.5*sqrt(v)) continue; double f=ball(r,q,v,&dq); int t=TY[a]; M[t]+=MU[a]*f; if(dq!=0){ dq*=MU[a]/(q+1e-300); gp[t][0]+=dq*y0; gp[t][1]+=dq*y1; gp[t][2]+=dq*y2; if(MO[a]>=0){ double *u=mg[t][MO[a]]; u[0]+=dq*y0; u[1]+=dq*y1; u[2]+=dq*y2; } } }
  double vol=4*M_PI/3*r*r*r; double Mb=M[0]-MNb*vol, C=M[1]-MNc*vol; if(TERM==1){ if(Mb<=0) return lam; } else if(Mb+C<=0) return lam; if(TERM==2&&C<0){ Mb+=C; C=0; }
  static const int ID[3][3]={{0,3,4},{3,1,5},{4,5,2}}; static const int J3[3][3][3]={{{0,3,4},{3,5,9},{4,9,7}},{{3,5,9},{5,1,6},{9,6,8}},{{4,9,7},{9,6,8},{7,8,2}}};
  double dl[NMV][3], dM[2][NMV][3];
  for(int m=0;m<NM;m++){ double Q[3][3]; for(int i=0;i<3;i++) for(int k=0;k<3;k++){ Q[i][k]=0; for(int j=0;j<3;j++) Q[i][k]+=hi[ID[i][j]]*mh[m][ID[j][k]]; }
    for(int k=0;k<3;k++){ double tr=0; for(int i=0;i<3;i++) for(int j=0;j<3;j++){ double d=-m3[m][J3[i][j][k]]; for(int l=0;l<3;l++) d+=t3[J3[i][j][l]]*Q[l][k]; tr+=hi[ID[i][j]]*d; } dl[m][k]=.5*tr; for(int t=0;t<2;t++){ double d=-mg[t][m][k]; for(int l=0;l<3;l++) d+=gp[t][l]*Q[l][k]; dM[t][m][k]=d; } } }
  for(int f=0;f<NFT;f++){ double V,Vb,Vc; laws(TERM,Mb,C,r,AZ[f],&V,&Vb,&Vc); if(V<=0&&Vb<=0) continue; if(C<=0&&TERM==1) Vc=0;
    for(int b=0;b<NBK;b++){ double Sb=S+BK[b]; if(Sb<=0) continue; double D=sq/(Sb*sqrt(Sb)); if(T) T[f*NB+b]=D*V; for(int m=0;m<NM;m++) for(int k=0;k<3;k++) F[((f*NB+b)*NMV+m)*3+k]=D*(V*(dl[m][k]-1.5*mS[m][k]/Sb)+Vb*dM[0][m][k]+Vc*dM[1][m][k]); } } return lam; }
static const double GX[16]={0.0052995325041750,0.0277124884633837,0.0671843988060841,0.1222977958224985,0.1910618777986781,0.2709916111713863,0.3591982246103705,0.4524937450811813,0.5475062549188187,0.6408017753896295,0.7290083888286137,0.8089381222013219,0.8777022041775015,0.9328156011939159,0.9722875115366163,0.9947004674958250}, GW[16]={0.0135762297058770,0.0311267619693239,0.0475792558412464,0.0623144856277670,0.0747979944082884,0.0845782596975013,0.0913017075224618,0.0947253052275342,0.0947253052275342,0.0913017075224618,0.0845782596975013,0.0747979944082884,0.0623144856277670,0.0475792558412464,0.0311267619693239,0.0135762297058770};
static double dist(const double *a,const double *b){ return sqrt((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2])); }
/* bodies that can matter to a peak near p until the radius has grown by 12 per cent */
static int nearby(const double *p, int *o){ int k=0; for(int i=0;i<np;i++){ const double *x=X+3*PI_[i]; double a=p[0]-x[0],b=p[1]-x[1],c=p[2]-x[2]; if(sqrt(a*a+b*b+c*c)<8.0*sqrt(1.26*SS+VA[PI_[i]])+.5*sqrt(SS)) o[k++]=i; } return k; }
#define NQ (NFB+NF*NB)
/* move p from ln r = lo to hi along its peak; steps are halved until the peak moves by less than 0.12 blur widths. 0: the peak ends inside (p, LC: the last place and ln r at which it is there) */
static double RM, LC; static int BADC;
static int follow(double lo, double hi, double *p){ double q[3]; memcpy(q,p,24); setr(RM*exp(hi)); FAR_=.6; int ok=climb(q,1e-8); FAR_=1e30; double d=dist(q,p)/sqrt(SS); if(ok&&d<.12){ memcpy(p,q,24); return 1; }
  if(hi-lo<1e-12){ if(ok&&d<.03){ memcpy(p,q,24); return 1; } LC=lo; return 0; } double m=.5*(lo+hi); return follow(lo,m,p)&&follow(m,hi,p); }
#define NHALF 5
#ifndef CHG
#define CHG .05
#endif
static double *TOT, *TT; static double HMIN;
static void book(const double *f0, const double *f1, double l0, double l1){ double w0=.5*(l1-l0)*RM*exp(l0), w1=.5*(l1-l0)*RM*exp(l1); for(int k=0;k<NFB;k++) TOT[k]+=w0*f0[k]+w1*f1[k]; if(TT) for(int k=0;k<NF*NB;k++) TT[k]+=w0*f0[NFB+k]+w1*f1[NFB+k]; }
/* one interval of one peak: halved where its flattest curvature changes by more than a tenth */
static void piece(double l0, const double *p0, const double *f0, double c0, double l1, const double *p1, const double *f1, double c1){ if(fabs(c1-c0)/(.5*(c0+c1)+.01)<CHG||l1-l0<HMIN){ book(f0,f1,l0,l1); return; }
  double lm=.5*(l0+l1), pm[3], fm[NQ]; memcpy(pm,p0,24); if(!follow(l0,lm,pm)){ BADC++; book(f0,f1,l0,l1); return; } double r=RM*exp(lm); setr(r); double cm=integ(pm,r,fm,TT?fm+NFB:0); piece(l0,p0,f0,c0,lm,pm,fm,cm); piece(lm,pm,fm,cm,l1,p1,f1,c1); }
/* all: every peak from rmin on, energy returned. Else only what can reach the body at xd (halo out to hx). life[j] = r at which body j's peak is lost (rmax if never).
   A peak's path depends on the density alone, so each is followed by itself on a grid in ln r. It ends at a fold (it jumps, however small the step) or where it falls together with another; then the one that moved more is given up. The last stretch before an end is integrated with ln r = ln rc - L u^4. */
int balls(int n_, const double *X_, const double *MU_, const double *VA_, const int *TY_, const int *MO_, int nm, int term, int nbk, const double *bk, double mnb, double mnc, int nft, const double *az, double hs, double rmin, double rmax, int nbd, const double *xb, const double *xd, double hx, double eps, int all, double *F, double *T, double *life){
  n=n_; X=X_; MU=MU_; VA=VA_; TY=TY_; MO=MO_; NM=nm; TERM=term; NBK=nbk; BK=bk; MNb=mnb; MNc=mnc; NFT=nft; AZ=az; EPS=eps; int bad=0; PI_=malloc(n*sizeof(int)); W_=malloc(n*8); A_=malloc(n*8); np=0; for(int a=0;a<n;a++) if(TERM==2||TY[a]==0) PI_[np++]=a; RM=rmin; TOT=F; TT=T; BADC=0; HMIN=hs/4000;
  double le=log(rmax/rmin); int ng=(int)ceil(le/hs-1e-9)+1; double dl=le/(ng-1), *ps=malloc((size_t)nbd*ng*24), *lx=malloc(nbd*8); int *gs=malloc(nbd*sizeof(int)), *ge=malloc(nbd*sizeof(int)), *al_=malloc(np*sizeof(int)), *mine=malloc(np*sizeof(int)); for(int i=0;i<np;i++) al_[i]=i; memset(F,0,NFB*8); if(T) memset(T,0,NF*NB*8);
#define PS(j,g) (ps+3*((size_t)(j)*ng+(g)))
#define NEAR(p,g) { setr(rmin*exp((g)*dl)); LN=nearby(p,mine); LS=mine; gl=g; }
  for(int j=0;j<nbd;j++){ double q=dist(xb+3*j,xd), p[3]; int g=0, gl; for(;g<ng&&!all;g++){ double r=rmin*exp(g*dl); if(q<4.5*r||q<r+hx) break; } gs[j]=g; ge[j]=g-1; lx[j]=le; if(g>=ng) continue; setr(rmin*exp(g*dl)); LS=al_; LN=np; memcpy(p,xb+3*j,24); if(!climb(p,1e-8)){ bad++; continue; } memcpy(PS(j,g),p,24); ge[j]=g; NEAR(p,g);
    for(;g+1<ng;g++){ if((g+1-gl)*dl>.115) NEAR(p,g); if(!follow(g*dl,(g+1)*dl,p)){ lx[j]=LC; break; } memcpy(PS(j,g+1),p,24); ge[j]=g+1; } }
  for(int g=0;g<ng;g++) for(int j=0;j<nbd;j++) if(gs[j]<=g&&ge[j]>=g) for(int k=0;k<j;k++) if(gs[k]<=g&&ge[k]>=g){ double sg=rmin*exp(g*dl)/sqrt(3.); if(dist(PS(j,g),PS(k,g))>1e-4*sg) continue; int lo_=j, wi=k; if(gs[k]>gs[j]){ lo_=k; wi=j; }
      if(gs[lo_]<g&&gs[wi]<g){ double a=dist(PS(j,g),PS(j,g-1)), b=dist(PS(k,g),PS(k,g-1)); if(b>a){ lo_=k; wi=j; } } ge[lo_]=g-1; if(gs[lo_]>=g){ lx[lo_]=g*dl; continue; }
      double lo=(g-1)*dl, hi=g*dl, pl[3], pw[3]; memcpy(pl,PS(lo_,g-1),24); memcpy(pw,PS(wi,g-1),24); LS=al_; LN=np; for(int it=0;it<36;it++){ double m=.5*(lo+hi), a[3], b[3]; memcpy(a,pl,24); memcpy(b,pw,24); int ok=follow(lo,m,a)&&follow(lo,m,b); setr(rmin*exp(m)); if(!ok||dist(a,b)<1e-5*sqrt(SS)) hi=m; else { lo=m; memcpy(pl,a,24); memcpy(pw,b,24); } } lx[lo_]=lo; if(lo_==j) break; }
  if(life) for(int j=0;j<nbd;j++) life[j]=rmin*exp(lx[j]);
  for(int j=0;j<nbd;j++) if(ge[j]>=gs[j]){ int dies=lx[j]<le-1e-12, gl; double end=lx[j], cut=dies?end-8*dl:le, f0[NQ], f1[NQ], c0=0, c1, l0=0, p0[3]; if(cut<gs[j]*dl) cut=gs[j]*dl; int on=0; memcpy(p0,PS(j,gs[j]),24); NEAR(p0,gs[j]);
#define REACH(p,r) (all||dist(p,xd)<3.6*(r)||dist(p,xd)<(r)+hx)
    for(int g=gs[j];g<=ge[j]&&g*dl<=cut+1e-12;g++){ double *p=PS(j,g), l1=g*dl, r=rmin*exp(l1); if((g-gl)*dl>.1) NEAR(p,g); if(!REACH(p,r)){ on=0; memcpy(p0,p,24); l0=l1; continue; } setr(r); c1=integ(p,r,f1,T?f1+NFB:0); if(on) piece(l0,p0,f0,c0,l1,p,f1,c1); on=1; memcpy(f0,f1,sizeof f0); c0=c1; l0=l1; memcpy(p0,p,24); }
    if(!dies) continue; double r=rmin*exp(cut), p[3]; { int g=(int)floor(cut/dl+1e-9); if(g>ge[j]) g=ge[j]; if(g<gs[j]) g=gs[j]; memcpy(p,PS(j,g),24); NEAR(p,g); if(cut>g*dl+1e-12&&!follow(g*dl,cut,p)){ BADC++; continue; } } setr(r); if(!REACH(p,r*exp(end-cut))) continue; if(on&&cut>l0+1e-12){ c1=integ(p,r,f1,T?f1+NFB:0); piece(l0,p0,f0,c0,cut,p,f1,c1); }
    LS=al_; LN=np; setr(r); c0=integ(p,r,f0,T?f0+NFB:0); memcpy(p0,p,24); l0=cut; for(int k=0;k<NHALF;k++){ double x=end-(end-l0)*.5, rr=rmin*exp(x); if(end-l0<2e-6) break; if(!follow(l0,x,p)){ BADC++; break; } setr(rr); c1=integ(p,rr,f1,T?f1+NFB:0); piece(l0,p0,f0,c0,x,p,f1,c1); memcpy(p0,p,24); memcpy(f0,f1,sizeof f0); c0=c1; l0=x; }
    double L=end-l0, at=l0, fl[NQ]; int have=0; for(int g=15;g>=0;g--){ double u=GX[g], x=end-L*u*u*u*u, w=GW[g]*4*L, rr=rmin*exp(x); int ok=x<=at||follow(at,x,p); if(ok){ at=x; setr(rr); integ(p,rr,f1,T?f1+NFB:0); for(int q=0;q<NQ;q++) fl[q]=(q<NFB||T?f1[q]:0)*u*u*u*rr; have=1; } if(!have) continue; for(int q=0;q<NFB;q++) F[q]+=w*fl[q]; if(T&&ok) for(int q=0;q<NF*NB;q++) T[q]+=w*fl[NFB+q]; } }
  free(ps); free(lx); free(gs); free(ge); free(al_); free(mine); free(PI_); free(W_); free(A_); return bad+BADC; }
/* peaks at one r from given starts; a start in empty space gives no number */
int peaks(int n_, const double *X_, const double *MU_, const double *VA_, const int *TY_, int term, double r, int ns, double *p){ n=n_; X=X_; MU=MU_; VA=VA_; TY=TY_; PI_=malloc(n*sizeof(int)); W_=malloc(n*8); A_=malloc(n*8); np=0; for(int a=0;a<n;a++) if(term==2||TY[a]==0) PI_[np++]=a; setr(r); int *al_=malloc(np*sizeof(int)); for(int i=0;i<np;i++) al_[i]=i; LS=al_; LN=np; int k=0; for(int i=0;i<ns;i++){ if(climb(p+3*i,1e-8)) k++; else p[3*i]=p[3*i+1]=p[3*i+2]=NAN; } free(al_); free(PI_); free(W_); free(A_); return k; }
