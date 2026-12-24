/* HOP1 part B: SDR1's program (sdr1_sim.c) with a push of its own for each halo: marks, purses, going over. Single charges of a satellite in the wind of the host's calm charge. Units kpc, km/s, Msun; time kpc/(km/s).
   Every meeting: a pair in a small cell, odds K 200 rho dt, each changes by q w/2 along w. Field: round, about the middle of the satellite's charge.
   cc -O3 -march=native -o <bin> hop1_sim.c -lm ; input written by hop1_sat.py. Information only; adopts nothing. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define G 4.30091e-6
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static inline double U(void){return (nx()>>11)*0x1.0p-53;}
static int poi(double l){int k=0;if(l>30){double g=sqrt(-2*log(U()+1e-300))*cos(6.283185307*U());k=(int)floor(l+sqrt(l)*g+.5);return k<0?0:k;}double L=exp(-l),p=U();while(p>L){k++;p*=U();}return k;}
typedef struct{double x[3],v[3];double u;int o,n,b;}P;  /* o 1: on the satellite's push, 0: on the host's; b 1: came with the satellite; u: purse; n touches between marks */
static P*c;static int N,NMAX=3000000;static double Kf,q,m;static long touches;static int SAB;
static double books_p,books_e;static double Yh,yt[401],yr0,yr1,CC[3],least,paidall;static long over,taken;static int MEND=1,KEEP; /* KEEP 1, beside: charge inside its own push never goes over */
/* depth of the satellite's own push at the charge */
static double ysat(P*a){double d=0;for(int k=0;k<3;k++){double y=a->x[k]-CC[k];d+=y*y;}d=sqrt(d);if(d>=yr1)return 0;if(d<yr0)return yt[0];double z=log(d/yr0)/log(yr1/yr0)*400;int i=z;if(i>399)i=399;return yt[i]+(z-i)*(yt[i+1]-yt[i]);}
static void touch(P*a,P*b){double w2=0,e=0,e1=0;for(int k=0;k<3;k++){double w=b->v[k]-a->v[k];w2+=w*w;double o=a->v[k]+b->v[k];e+=a->v[k]*a->v[k]+b->v[k]*b->v[k];
  a->v[k]+=.5*q*w;if(!SAB)b->v[k]-=.5*q*w;e1+=a->v[k]*a->v[k]+b->v[k]*b->v[k];double d=fabs(a->v[k]+b->v[k]-o);if(d>books_p)books_p=d;}
  double du=q*(2-q)*w2/8,b0=a->u+b->u+2*du,pay=0;if(a->o==b->o){a->u+=du;b->u+=du;}else{P*S=a->o?a:b,*H=a->o?b:a;double ys=ysat(S),Y=Yh-ys; /* the shallower gets the warmth and may go over */
    if(Y>=0){S->u+=2*du;if(S->u>=Y&&!(KEEP&&ys>0)){S->u-=Y;pay=Y;S->o=0;if(S->b)over++;else taken--;}else if(ys<=0){pay=Y;double lack=Y-S->u;S->u=0;H->u-=lack;S->o=0;if(S->b)over++;else taken--;if(H->u<least)least=H->u;}}
    else{H->u+=2*du;if(H->u>=-Y&&!KEEP){H->u+=Y;pay=-Y;H->o=1;if(H->b)over--;else taken++;}}paidall+=pay;}double d=fabs(.5*e1+2*du-.5*e)/(.5*e+1e-30);if(d>books_e)books_e=d;d=fabs(a->u+b->u+pay-b0)/(b0+pay+1e-30);if(d>books_e)books_e=d;touches++;}
static void cell(int lo,int hi,double*a,double*b,double dt,int dep){int n=hi-lo;if(n<2)return;
  if(n>8&&dep<60){int k=0;for(int j=1;j<3;j++)if(b[j]-a[j]>b[k]-a[k])k=j;double M=.5*(a[k]+b[k]);int i=lo,j=hi-1;while(i<=j){if(c[i].x[k]<M)i++;else{P t=c[i];c[i]=c[j];c[j]=t;j--;}}
    double a2[3]={a[0],a[1],a[2]},b2[3]={b[0],b[1],b[2]};b2[k]=M;cell(lo,i,a,b2,dt,dep+1);a2[k]=M;cell(i,hi,a2,b,dt,dep+1);return;}
  double V=(b[0]-a[0])*(b[1]-a[1])*(b[2]-a[2]);int np=poi(Kf*m/V*dt*.5*n*(n-1));if(np>50*n)np=50*n;for(int z=0;z<np;z++){int i=lo+(int)(U()*n),j=lo+(int)(U()*(n-1));if(j>=i)j++;touch(c+i,c+j);}}
static int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return (x>y)-(x<y);}
static double Eof(double D,double D0,double ep){if(D<=D0)return 0;double e=(D-D0)/ep;if(e/(1+e)<=D0)return e;/* e/(1+e)+ep e=D */double B=1+ep-D;return (-B+sqrt(B*B+4*ep*D))/(2*ep);}
int main(int ac,char**av){ /* args: infile seed [sab] */
  FILE*f=fopen(av[1],"rb");uint64_t z=strtoull(av[2],0,10)*0x9E3779B97F4A7C15ULL+1;for(int i=0;i<4;i++){z^=z>>12;z^=z<<25;z^=z>>27;s[i]=z*2685821657736338717ULL;}
  SAB=ac>3&&av[3][0]==115;int tr=ac>3&&av[3][0]==116;double h[24];int nc,ns,nt;fread(&nc,4,1,f);fread(&ns,4,1,f);fread(&nt,4,1,f);fread(h,8,24,f);
  m=h[0];Kf=h[1];q=h[2];double a0=h[3],D0=h[4],ep=h[5],Ms=h[6],as=h[7],rh=h[8],Rb=h[9],Rout=h[10],dt=h[11],re=h[12],Mx=h[13],Rh=h[14];int push=h[15]>0,mode=h[16];double u0=h[17],uh=h[18];KEEP=h[19]>0;MEND=h[20]<=0;
  double*buf=malloc(8*6*(nc>ns?nc:ns)+8);c=malloc(sizeof(P)*NMAX);P*st=calloc(ns+1,sizeof(P));
  fread(buf,8,6*nc,f);for(int i=0;i<nc;i++){for(int k=0;k<3;k++){c[i].x[k]=buf[6*i+k];c[i].v[k]=buf[6*i+3+k];}c[i].u=u0;c[i].o=c[i].b=1;c[i].n=0;}N=nc;
  fread(buf,8,6*ns,f);for(int i=0;i<ns;i++)for(int k=0;k<3;k++){st[i].x[k]=buf[6*i+k];st[i].v[k]=buf[6*i+3+k];}
  double*T=malloc(8*12*nt);fread(T,8,12*nt,f);fclose(f); /* t rho Vx Vy Vz ax ay az hx hy hz : V of satellite, a of frame, h host push */
  if(mode==1){ /* closed box known answers: Rb = side; meetings, then drag between two groups by sign of o */
    double t=0,Tm=T[12*(nt-1)];for(int i=0;i<N;i++)c[i].o=c[i].v[0]!=0;while(t<Tm){for(int i=0;i<N;i++)for(int k=0;k<3;k++){c[i].x[k]+=c[i].v[k]*dt;c[i].x[k]-=Rb*floor(c[i].x[k]/Rb);}double a[3]={0,0,0},b[3]={Rb,Rb,Rb};cell(0,N,a,b,dt,0);t+=dt;}
    double v=0,V=0;int n=0;for(int i=0;i<N;i++){V+=c[i].v[0]/N;if(c[i].o){v+=c[i].v[0];n++;}}v/=n?n:1;printf("%.6f %.6f %.3e %.3e\n",2.*touches/N,(v-V)/(1-(double)n/N),books_p,books_e);return books_p>1e-9||books_e>1e-9;}
  double cc[3]={0,0,0},vc[3]={0,0,0},sc[3]={0,0,0},sr=rh;double*rs=malloc(8*NMAX),*ro=malloc(8*NMAX);int No=0;double t=0,Tm=T[12*(nt-1)];int it=0;double M0in=-1,tl=-1,thalf=-1;long step=0;int stop=0,gone=0;/* letter runs only: once under 1 per cent of the charge is left, the stars go on alone */double eps2=.0016*fmin(rh,re)*fmin(rh,re);
  double Rs=0,sg=0,Min=0,Mown=0,Mownall=0;int nst=ns;double*pr=malloc(8*3*ns+8);double*ac_=0;(void)ac_;
  while(1){while(it<nt-2&&T[12*(it+1)]<t)it++;double w=(t-T[12*it])/(T[12*(it+1)]-T[12*it]+1e-300);if(w>1)w=1;double L[12];for(int k=0;k<12;k++)L[k]=T[12*it+k]*(1-w)+T[12*(it+1)+k]*w;
    /* middle of the charge */
    for(int p=0;p<3;p++){double S[3]={0,0,0},Q[3]={0,0,0};int n=0;for(int i=0;i<N;i++){if(!c[i].o)continue;double d=0;for(int k=0;k<3;k++){double y=c[i].x[k]-cc[k];d+=y*y;}if(d<re*re){n++;for(int k=0;k<3;k++){S[k]+=c[i].x[k];Q[k]+=c[i].v[k];}}}
      if(n>nc/50)for(int k=0;k<3;k++){cc[k]=S[k]/n;vc[k]=Q[k]/n;}else{for(int k=0;k<3;k++)cc[k]+=p?0:vc[k]*dt;}}
    /* middle of the stars */
    {for(int k=0;k<3;k++){for(int i=0;i<nst;i++)pr[i]=st[i].x[k];qsort(pr,nst,8,cmp);sc[k]=pr[nst/2];}for(int i=0;i<nst;i++){double d=0;for(int k=0;k<3;k++)d+=pow(st[i].x[k]-sc[k],2);pr[i]=sqrt(d);}qsort(pr,nst,8,cmp);sr=pr[nst/2];}
    double asn=sr/1.3048;
    for(int i=0;i<N;i++){double d=0;for(int k=0;k<3;k++){double y=c[i].x[k]-cc[k];d+=y*y;}rs[i]=sqrt(d);}No=0;for(int i=0;i<N;i++)if(c[i].o)ro[No++]=rs[i];qsort(rs,N,8,cmp);qsort(ro,No,8,cmp);
    #define ENC(r) ({int lo=0,hi=N;while(lo<hi){int M=(lo+hi)/2;if(rs[M]<(r))lo=M+1;else hi=M;}double e=m*lo-4.18879*L[1]*pow(fmin(r,Rb),3);e>0?e:0;})
    #define ENO(r) ({int lo=0,hi=No;while(lo<hi){int M=(lo+hi)/2;if(ro[M]<(r))lo=M+1;else hi=M;}m*lo;})
    #define MX(d) (Mx>0&&(d)>re?Mx*((d)<5*re?((d)-re)/(4*re):1.):0.)
    /* a round field on a lumpy body pulls on itself a little: that net self force is taken off, so the body keeps its momentum */
    double FS[3]={0,0,0},FH[3]={0,0,0};int nf=0,nh=0;for(int i=0;i<N;i++){double y[3],d=0;for(int k=0;k<3;k++){y[k]=c[i].x[k]-cc[k];d+=y[k]*y[k];}double r=sqrt(d);if(r<re){double gc=G*ENC(r)/(d+eps2)/(r+1e-12);nf++;for(int k=0;k<3;k++)FS[k]-=gc*y[k];
      if(c[i].o){double hh=a0*Eof(G*ENO(r)/(d+eps2)/a0,D0,ep)/(r+1e-12);nh++;for(int k=0;k<3;k++)FH[k]+=hh*y[k];}}}if(nf)for(int k=0;k<3;k++)FS[k]/=nf;if(nh)for(int k=0;k<3;k++)FH[k]/=nh;
    /* depth of the satellite's own push */
    yr0=.01*re;yr1=6*re;yt[400]=0;{double p=0,rp=yr1;for(int i=400;i>=0;i--){double r=yr0*pow(yr1/yr0,i/400.),e=a0*Eof(G*ENO(r)/(r*r+eps2)/a0,D0,ep);if(i<400)yt[i]=yt[i+1]+.5*(e+p)*(rp-r);p=e;rp=r;}}
    /* DEPARTURES D7: charge pulls stars about its own middle and stars pull charge about theirs, so the two pulls do not cancel and a heavy body would run off by itself: what is left over is taken off charge (inside its edge) and stars alike */
    double RS[3]={0,0,0},SS[3]={0,0,0};if(MEND){double ws=Ms/nst,W=0;for(int i=0;i<N;i++){double z_[3],e=0,d=0;for(int k=0;k<3;k++){z_[k]=c[i].x[k]-sc[k];e+=z_[k]*z_[k];double y=c[i].x[k]-cc[k];d+=y*y;}if(d<re*re){double gs=G*Ms/pow(e+asn*asn,1.5);W+=m;for(int k=0;k<3;k++)RS[k]-=m*gs*z_[k];}}
      for(int i=0;i<nst;i++){double y[3],d=0;for(int k=0;k<3;k++){y[k]=st[i].x[k]-cc[k];d+=y[k]*y[k];}double r=sqrt(d),gg=G*ENC(r)/(d+eps2)/(r+1e-12);W+=ws;for(int k=0;k<3;k++)RS[k]-=ws*gg*y[k];double z_[3],e=0;for(int k=0;k<3;k++){z_[k]=st[i].x[k]-sc[k];e+=z_[k]*z_[k];}double gs=G*Ms/pow(e+asn*asn,1.5);for(int k=0;k<3;k++)SS[k]-=gs*z_[k]/nst;/* and the stars' own pull on themselves, which is taken about their median */}
      for(int k=0;k<3;k++)RS[k]/=W+1e-30;}
    int o=0;for(int i=0;i<N;i++){double y[3],z_[3],d=0,e=0;for(int k=0;k<3;k++){y[k]=c[i].x[k]-cc[k];d+=y[k]*y[k];z_[k]=c[i].x[k]-sc[k];e+=z_[k]*z_[k];}double r=sqrt(d),es=sqrt(e);
      double Mc=ENC(r),gg=G*(Mc+MX(r))/(d+eps2)/(r+1e-12),gc=G*Mc/(d+eps2);double A[3];
      double gs=G*Ms/pow(e+asn*asn,1.5);(void)es;
      double hh=c[i].o?a0*Eof(G*ENO(r)/(d+eps2)/a0,D0,ep)/(r+1e-12):0;(void)gc;
      for(int k=0;k<3;k++)A[k]=(hh-gg)*y[k]-gs*z_[k]-L[5+k]+(c[i].o&&!push?0:L[8+k]); /* push 1, the sabotage: the host's push acts on the satellite's own charge too */
      if(r<re&&c[i].o)for(int k=0;k<3;k++)A[k]-=FH[k];
      if(r<re)for(int k=0;k<3;k++)A[k]-=FS[k]+RS[k];
      for(int k=0;k<3;k++){c[i].v[k]+=A[k]*dt;c[i].x[k]+=c[i].v[k]*dt;}
      if(r<Rout)c[o++]=c[i];}
    N=o;
    for(int i=0;i<nst;i++){double y[3],d=0,e=0,z_[3];for(int k=0;k<3;k++){y[k]=st[i].x[k]-cc[k];d+=y[k]*y[k];z_[k]=st[i].x[k]-sc[k];e+=z_[k]*z_[k];}double r=sqrt(d),gg=G*(ENC(r)+MX(r))/(d+eps2)/(r+1e-12),gs=G*Ms/pow(e+asn*asn,1.5);for(int k=0;k<3;k++){st[i].v[k]+=(-gg*y[k]-gs*z_[k]-L[5+k]-RS[k]-SS[k])*dt;st[i].x[k]+=st[i].v[k]*dt;}}
    /* wind */
    double W[3],W2=0;for(int k=0;k<3;k++){W[k]=-L[2+k]-vc[k];W2+=W[k]*W[k];}W2=sqrt(W2)+1e-9;int nw=gone?0:poi(L[1]*W2*M_PI*Rb*Rb*dt/m);
    double e1[3],e2[3],ax=fabs(W[0])<.7*W2?1:0,ay=1-ax,n0[3]={W[0]/W2,W[1]/W2,W[2]/W2};e1[0]=-ay*n0[2];e1[1]=ax*n0[2];e1[2]=ay*n0[0]-ax*n0[1];double en=sqrt(e1[0]*e1[0]+e1[1]*e1[1]+e1[2]*e1[2]);for(int k=0;k<3;k++)e1[k]/=en;
    e2[0]=n0[1]*e1[2]-n0[2]*e1[1];e2[1]=n0[2]*e1[0]-n0[0]*e1[2];e2[2]=n0[0]*e1[1]-n0[1]*e1[0];
    for(int i=0;i<nw&&N<NMAX;i++){double r=Rb*sqrt(U()),p=6.283185307*U(),b=-1.2*Rb-U()*W2*dt;P*a=c+N++;for(int k=0;k<3;k++){a->x[k]=cc[k]+b*n0[k]+r*cos(p)*e1[k]+r*sin(p)*e2[k];a->v[k]=-L[2+k];}a->u=uh;a->o=a->b=0;a->n=0;}
    Yh=L[11];for(int k=0;k<3;k++)CC[k]=cc[k];if(Kf>0){double R=Rout*1.01+W2*dt,a[3],b[3];for(int k=0;k<3;k++){a[k]=cc[k]-R;b[k]=cc[k]+R;}cell(0,N,a,b,dt,0);}
    t+=dt;step++;
    if(step%20==0||t>=Tm){ /* reading */
      double R=0,S=0;for(int p=0;p<3;p++){int a=(p+1)%3,b=(p+2)%3;double sv=0,sv2=0;int n=0;for(int i=0;i<nst;i++){double d=hypot(st[i].x[a]-sc[a],st[i].x[b]-sc[b]);pr[i]=d;if(d<Rh){n++;sv+=st[i].v[p];sv2+=st[i].v[p]*st[i].v[p];}}qsort(pr,nst,8,cmp);R+=pr[nst/2]/3;if(n>2)S+=(sv2/n-sv*sv/n/n)/3;}
      Rs=R;sg=sqrt(S);Min=Mown=Mownall=0;for(int i=0;i<N;i++){double d=0;for(int k=0;k<3;k++)d+=pow(c[i].x[k]-sc[k],2);d=sqrt(d);if(d<rh){Min+=m;if(c[i].o)Mown+=m;}if(c[i].o&&c[i].b&&d<re)Mownall+=m;}
      if(M0in<0)M0in=Min;if(thalf<0&&Min<.5*M0in)thalf=t;if(tl<0&&Rs>1.5*Rh)tl=t;if(tr)printf("%.4f %.3f %.2f %.3f %.3f %d off %.3f %.3f %.3f v %.1f %.1f %.1f\n",t,Rs/Rh,sg,Min/M0in,Mownall/(m*nc),N,cc[0]-sc[0],cc[1]-sc[1],cc[2]-sc[2],vc[0],vc[1],vc[2]);if(Min<.01*M0in&&Mownall<.01*m*nc){gone=1;N=0;}if(Rs>4*Rh){stop=1;}}
    if(t>=Tm||stop)break;}
  double nn=0;int no=0;for(int i=0;i<N;i++)if(c[i].o){no++;}
  /* end time, size/measured, spread, charge inside half-light now/start, own charge left inside edge, touches with host per own charge left, change of velocity of the middle, offset, time charge halved, time size 1.5 */
  printf("%.5f %.4f %.4f %.4f %.4f %.3f %.3f %.4f %.5f %.5f %.2e %.2e %ld %.4f %.4f %.3e\n",t,Rs/Rh,sg,Min/M0in,Mownall/(m*nc),no?nn/no:0,sqrt(vc[0]*vc[0]+vc[1]*vc[1]+vc[2]*vc[2]),sqrt(pow(cc[0]-sc[0],2)+pow(cc[1]-sc[1],2)+pow(cc[2]-sc[2],2)),thalf,tl,books_p,books_e,step,(double)over/nc,(double)taken/nc,least);return 0;}
