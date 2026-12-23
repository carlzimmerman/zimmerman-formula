// round shells with several clocks. id >= 0: clock; -1: loose (gravity only); shells wait at r until time ts.
// clock c: own charge q_c(<r), x = G q_c/(r^2 a0), push beyond its own pull a0 x^2/(1-x) (x capped at .97); charge of others and ordinary matter pull. Lining-up within a clock only.
// way: 0 no joining, 1 (C) loose joins clock 0 at rate alpha sqrt(4 pi G rho of clock 0), 2 (F) only where w^2/2 >= Xi, 3 as F with the sign turned round (sabotage)
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define G 43007.1
typedef struct{double r,v,l,q,ts;int id;}S;
static const double cap=.97,eps2=4e-4;
static unsigned long long sd; static double rnd(void){sd^=sd<<13;sd^=sd>>7;sd^=sd<<17;return (sd>>11)*(1./9007199254740992.);}
static void sorti(S*s,int n){for(int i=1;i<n;i++){if(s[i-1].r<=s[i].r)continue;S t=s[i];int j=i-1;while(j>=0&&s[j].r>t.r){s[j+1]=s[j];j--;}s[j+1]=t;}}
static inline double xi_piece(double c,double a0,double r1,double r2){double s2=c/a0; if(r1*r1*cap>s2){double s=sqrt(s2);if(s<1e-9)return 0;return .5*c/s*log((r2-s)*(r1+s)/((r2+s)*(r1-s)));} double b=sqrt(s2/cap); if(b>r2)b=r2; double e=c/(r1*b)*(b-r1)+a0*cap*cap/(1-cap)*(b-r1); return e+(b<r2?xi_piece(c,a0,b*1.000001,r2):0);}
static long ncap,ntot; int recoil=0; // 1: the clock's shells in the window take the momentum left over at a joining
static inline double hh(double s){return s<cap?(s<1e-3?s*s*s*(1./3+s/4):-s-log1p(-s)-.5*s*s):-cap-log1p(-cap)-.5*cap*cap+cap*cap/(1-cap)*(s-cap);} // push energy beyond the own pull
static void kick(S*s,int n,int nc,double M,double a,double a0,double h,double t,double*qc){memset(qc,0,8*nc);double Q=0;for(int i=0;i<n;i++){S*p=s+i;double r2=p->r*p->r+eps2,g=-G*M/((p->r+a)*(p->r+a)),o=0;if(p->id>=0){o=qc[p->id]+.5*p->q;double x=G*o/(r2*a0);ntot++;if(x>cap){x=cap;ncap++;}if(p->q>.03*o){double f=G/(r2*a0),s1=f*(o-.5*p->q),s2=f*(o+.5*p->q);g+=a0*(hh(s2)-hh(s1))/(s2-s1);}else g+=a0*x*x/(1-x);qc[p->id]+=p->q;}g-=G*(Q+.5*p->q-o)/r2;Q+=p->q;if(t>=p->ts)p->v+=h*g;}}
/* books: [0] friction loss, [1] kinetic lost at joining (lab), [2] push energy put in at joining sum q Xi, [3] sum q max(w^2/2-Xi,0), [4] sum q max(Xi-w^2/2,0), [5] number joined, [6] spin energy put in at release */
int run(int n,double*r,double*v,double*l,double*q,double*ts,int*id,int nc,double M,double a,double a0,double alpha,double afric,int way,int K,double t0,double h,long steps,long every,int nr,const double*rr,double*out,double*b,double*capf,int seed){
  S*s=malloc(n*sizeof(S));double*qc=malloc(8*nc),*A=malloc(8*(n+1)),*B=malloc(8*(n+1)),*R=malloc(8*n),*xi=malloc(8*(n+1));int*ix=malloc(4*n),*done=malloc(4*n);sd=88172645463325252ull+7919ull*seed;for(int i=0;i<20;i++)rnd();ncap=ntot=0;memset(b,0,56);long m=0;
  for(int i=0;i<n;i++){s[i]=(S){r[i],v[i],l[i],q[i],ts[i],id[i]};}sorti(s,n);
  for(long k=0;k<=steps;k++){double t=t0+k*h;
    if(k%every==0){for(int j=0;j<nr;j++){double x=rr[j],J=0,L=0;for(int i=0;i<n&&s[i].r<x;i++){if(s[i].id>=0)J+=s[i].q;else L+=s[i].q;}out[(m*nr+j)*2]=J;out[(m*nr+j)*2+1]=L;}m++;}
    if(k==steps)break;
    kick(s,n,nc,M,a,a0,.5*h,t,qc);
    for(int i=0;i<n;i++)if(t>=s[i].ts){double x=s[i].r+h*s[i].v,y=h*s[i].l/s[i].r,rn=sqrt(x*x+y*y)+1e-12,vx=s[i].v,vy=s[i].l/s[i].r;s[i].v=(x*vx+y*vy)/rn;s[i].r=rn;}
    sorti(s,n);kick(s,n,nc,M,a,a0,.5*h,t,qc);
    for(int c=0;c<nc;c++){int m1=0;A[0]=B[0]=0;for(int i=0;i<n;i++)if(s[i].id==c&&t>=s[i].ts){ix[m1]=i;R[m1]=s[i].r;A[m1+1]=A[m1]+s[i].q;B[m1+1]=B[m1]+s[i].q*s[i].v;m1++;} if(!m1)continue;
      #define WIN(j) int lo=(j)-K<0?0:(j)-K,hi=(j)+K>=m1?m1-1:(j)+K;double Q=A[hi+1]-A[lo]-.5*(A[hi+1]-A[hi]),a3=R[lo];if(lo==0)a3=0;else Q-=.5*(A[lo+1]-A[lo]);double rho=3*G*fabs(Q)/fmax(R[hi]*R[hi]*R[hi]-a3*a3*a3,1e-9*R[hi]*R[hi]*R[hi]+1e-12),V=(B[hi+1]-B[lo])/(A[hi+1]-A[lo]);
      if(way&&c==0){ // joining before the lining-up, with the clock as it stands
        if(way>=1){ /* Xi of the joined charge, waiting ones too */ double c0=0;int prev=-1;double tot=0;for(int i=0;i<n;i++)xi[i]=0;for(int i=0;i<n;i++)if(s[i].id==0)tot+=s[i].q;double up=tot,X=0,rl=1e6;for(int i=n-1;i>=0;i--){X+=xi_piece(G*up,a0,fmax(s[i].r,1e-3),rl);rl=fmax(s[i].r,1e-3);xi[i]=X;if(s[i].id==0)up-=s[i].q;if(up<0)up=0;}(void)c0;(void)prev;}
        int j=0;for(int i=0;i<n;i++){while(j<m1&&R[j]<s[i].r)j++;if(s[i].id>=0||t<s[i].ts||j>=m1)continue;WIN(j)double p=1-exp(-h*alpha*sqrt(rho));if(rnd()>=p)continue;double vt=s[i].l/s[i].r,w2=(s[i].v-V)*(s[i].v-V)+vt*vt,ex=.5*w2-xi[i];if(way==2&&ex<0)continue;if(way==3&&.5*w2+xi[i]<0)continue;
          double vold=s[i].v;b[1]+=.5*s[i].q*(vold*vold+vt*vt-V*V);b[2]+=s[i].q*xi[i];if(ex>0)b[3]+=s[i].q*ex;else b[4]-=s[i].q*ex;b[5]++;s[i].v=V;s[i].l=0;s[i].id=-2;if(recoil){double A_=A[hi+1]-A[lo],dV=s[i].q*(-0.+vold-V)/(A_+s[i].q);for(int u=lo;u<=hi;u++){double vv=s[ix[u]].v;s[ix[u]].v=vv+dV;b[1]+=.5*s[ix[u]].q*(vv*vv-(vv+dV)*(vv+dV));}s[i].v=V+dV;b[1]+=.5*s[i].q*(V*V-(V+dV)*(V+dV));for(int u=lo;u<m1;u++)B[u+1]+=dV*(A[(u>hi?hi:u)+1]-A[lo]);}}
      }
      if(afric>0)for(int j=0;j<m1;j++){WIN(j)S*p=s+ix[j];double f=exp(-h*afric*sqrt(rho)),w=V+(p->v-V)*f,vt=p->l/p->r;b[0]+=.5*p->q*(p->v*p->v-w*w+vt*vt*(1-f*f));p->v=w;p->l*=f;}
    }
    if(way)for(int i=0;i<n;i++)if(s[i].id==-2)s[i].id=0;
  }
  for(int i=0;i<n;i++){r[i]=s[i].r;v[i]=s[i].v;l[i]=s[i].l;q[i]=s[i].q;ts[i]=s[i].ts;id[i]=s[i].id;}*capf=ntot?(double)ncap/ntot:0;free(s);free(qc);free(A);free(B);free(R);free(xi);free(ix);free(done);return(int)m;}
