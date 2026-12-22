// particle-mesh kernels: cloud-in-cell deposit and gather (PKW2), and balls round peaks (new). Positions in cells, [0,n)
#include <math.h>
#include <stdint.h>
#define L3(i,j,k) (((int64_t)(i)*n+(j))*n+(k))
static inline int wr(int i,int n){return i>=n?i-n:(i<0?i+n:i);}
void deposit(const float*x,int64_t np,int n,float w,float*g){
  for(int64_t p=0;p<np;p++){float a=x[3*p],b=x[3*p+1],c=x[3*p+2];int i=(int)a,j=(int)b,k=(int)c;float u=a-i,v=b-j,t=c-k;i=wr(i,n);j=wr(j,n);k=wr(k,n);int I=wr(i+1,n),J=wr(j+1,n),K=wr(k+1,n);
    g[L3(i,j,k)]+=w*(1-u)*(1-v)*(1-t);g[L3(i,j,K)]+=w*(1-u)*(1-v)*t;g[L3(i,J,k)]+=w*(1-u)*v*(1-t);g[L3(i,J,K)]+=w*(1-u)*v*t;
    g[L3(I,j,k)]+=w*u*(1-v)*(1-t);g[L3(I,j,K)]+=w*u*(1-v)*t;g[L3(I,J,k)]+=w*u*v*(1-t);g[L3(I,J,K)]+=w*u*v*t;}}
void kick(const float*x,int64_t np,int n,const float*g,int d,float f,float*p_){
  for(int64_t p=0;p<np;p++){float a=x[3*p],b=x[3*p+1],c=x[3*p+2];int i=(int)a,j=(int)b,k=(int)c;float u=a-i,v=b-j,t=c-k;i=wr(i,n);j=wr(j,n);k=wr(k,n);int I=wr(i+1,n),J=wr(j+1,n),K=wr(k+1,n);
    p_[3*p+d]+=f*((1-u)*((1-v)*((1-t)*g[L3(i,j,k)]+t*g[L3(i,j,K)])+v*((1-t)*g[L3(i,J,k)]+t*g[L3(i,J,K)]))+u*((1-v)*((1-t)*g[L3(I,j,k)]+t*g[L3(I,j,K)])+v*((1-t)*g[L3(I,J,k)]+t*g[L3(I,J,K)])));}}
void drift(float*x,const float*p,int64_t n3,int n,float f){for(int64_t i=0;i<n3;i++){float y=x[i]+f*p[i];y-=n*floorf(y/n);if(y>=n)y-=n;x[i]=y;}}
// ---- balls round the peaks of one blurred field, one radius.
// d: blurred contrast (peaks of 1 + d); t: contrast inside the ball; tc: the cold part's (term 1). Out: A, Ac = slope of the energy in t, tc; S = slope in d (put on the cells that were read). Returns the energy.
// kap: y = kap * t; P: energy = P * bracket integral / kap; sc: s in cells squared; X: letting go. Exact slope of the discrete energy, the move of the peak included.
typedef struct{const double*e,*I,*inv;double l0,dl;int nt;double le0,de;int ne;}Tb;
static inline double tab(const double*T,double L,const Tb*q,double sl){double f=(L-q->l0)/q->dl;if(f<=0)return T[0]*exp(sl*(L-q->l0));if(f>=q->nt-1)return T[q->nt-1];int i=(int)f;f-=i;return (1-f)*T[i]+f*T[i+1];}
#define AT(g,a,b_,c) g[L3(wr(i+(a),n),wr(j+(b_),n),wr(k+(c),n))]
static void hess(const float*d,int n,int i,int j,int k,double*K){   // minus the second slopes: xx yy zz xy xz yz
  double z=30*(double)AT(d,0,0,0);K[0]=(z-16*((double)AT(d,1,0,0)+AT(d,-1,0,0))+AT(d,2,0,0)+AT(d,-2,0,0))/12;K[1]=(z-16*((double)AT(d,0,1,0)+AT(d,0,-1,0))+AT(d,0,2,0)+AT(d,0,-2,0))/12;K[2]=(z-16*((double)AT(d,0,0,1)+AT(d,0,0,-1))+AT(d,0,0,2)+AT(d,0,0,-2))/12;
  K[3]=-((double)AT(d,1,1,0)+AT(d,-1,-1,0)-AT(d,1,-1,0)-AT(d,-1,1,0))/4;K[4]=-((double)AT(d,1,0,1)+AT(d,-1,0,-1)-AT(d,1,0,-1)-AT(d,-1,0,1))/4;K[5]=-((double)AT(d,0,1,1)+AT(d,0,-1,-1)-AT(d,0,1,-1)-AT(d,0,-1,1))/4;}
static void hessT(float*S,int n,int i,int j,int k,const double*w){  // the transpose
  AT(S,0,0,0)+=30*(w[0]+w[1]+w[2])/12;AT(S,1,0,0)-=16*w[0]/12;AT(S,-1,0,0)-=16*w[0]/12;AT(S,2,0,0)+=w[0]/12;AT(S,-2,0,0)+=w[0]/12;AT(S,0,1,0)-=16*w[1]/12;AT(S,0,-1,0)-=16*w[1]/12;AT(S,0,2,0)+=w[1]/12;AT(S,0,-2,0)+=w[1]/12;AT(S,0,0,1)-=16*w[2]/12;AT(S,0,0,-1)-=16*w[2]/12;AT(S,0,0,2)+=w[2]/12;AT(S,0,0,-2)+=w[2]/12;
  double q=w[3]/4;AT(S,1,1,0)-=q;AT(S,-1,-1,0)-=q;AT(S,1,-1,0)+=q;AT(S,-1,1,0)+=q;q=w[4]/4;AT(S,1,0,1)-=q;AT(S,-1,0,-1)-=q;AT(S,1,0,-1)+=q;AT(S,-1,0,1)+=q;q=w[5]/4;AT(S,0,1,1)-=q;AT(S,0,-1,-1)-=q;AT(S,0,1,-1)+=q;AT(S,0,-1,1)+=q;}
static double inv3(const double*K,double*Q){double a=K[0],b=K[1],c=K[2],d=K[3],e=K[4],f=K[5];Q[0]=b*c-f*f;Q[1]=a*c-e*e;Q[2]=a*b-d*d;Q[3]=e*f-d*c;Q[4]=d*f-e*b;Q[5]=d*e-a*f;double D=a*Q[0]+d*Q[3]+e*Q[4];if(!(a>0&&Q[2]>0&&D>0))return 0;for(int i=0;i<6;i++)Q[i]/=D;return D;}
static double least(const double*K){double q=(K[0]+K[1]+K[2])/3,p1=K[3]*K[3]+K[4]*K[4]+K[5]*K[5],a=K[0]-q,b=K[1]-q,c=K[2]-q,p=sqrt((a*a+b*b+c*c+2*p1)/6);if(p<1e-12*fabs(q))return q;double d=(a*(b*c-K[5]*K[5])-K[3]*(K[3]*c-K[5]*K[4])+K[4]*(K[3]*K[5]-b*K[4]))/(2*p*p*p);d=d<-1?-1:d>1?1:d;return q+2*p*cos(acos(d)/3+2*M_PI/3);}   // smallest eigenvalue
static inline void mul(const double*Q,const double*x,double*y){y[0]=Q[0]*x[0]+Q[3]*x[1]+Q[4]*x[2];y[1]=Q[3]*x[0]+Q[1]*x[1]+Q[5]*x[2];y[2]=Q[4]*x[0]+Q[5]*x[1]+Q[2]*x[2];}
static void grad3(const float*d,int n,int i,int j,int k,double*g){g[0]=.5*((double)AT(d,1,0,0)-AT(d,-1,0,0));g[1]=.5*((double)AT(d,0,1,0)-AT(d,0,-1,0));g[2]=.5*((double)AT(d,0,0,1)-AT(d,0,0,-1));}
static void gradT(float*S,int n,int i,int j,int k,const double*w){AT(S,1,0,0)+=.5*w[0];AT(S,-1,0,0)-=.5*w[0];AT(S,0,1,0)+=.5*w[1];AT(S,0,-1,0)-=.5*w[1];AT(S,0,0,1)+=.5*w[2];AT(S,0,0,-1)-=.5*w[2];}
#define LIM .1
double balls(int n,int term,const float*d,const float*t,const float*tc,const Tb*T,double kap,double P,double sc,double X,double fb,float*A,float*Ac,float*S,int64_t*np){double U=0;int64_t N=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){int64_t o=L3(i,j,k);float c=d[o];if(t[o]<=0)continue;
    if(k>0&&k<n-1){if(d[o-1]>c||d[o+1]>c)continue;}
    int ok=1;for(int a=-1;a<=1&&ok;a++)for(int b=-1;b<=1&&ok;b++)for(int e=-1;e<=1;e++){if(!a&&!b&&!e)continue;float x=AT(d,a,b,e);if(x>c||(x==c&&(a>0||(a==0&&(b>0||(b==0&&e>0)))))){ok=0;break;}}
    if(!ok)continue;
    double K0[6],Q0[6],g[3],u[3],gt[3]={0,0,0},gc[3]={0,0,0},gd[3]={0,0,0},K[6]={0,0,0,0,0,0},Q[6],dK[3][6];for(int a=0;a<3;a++)for(int q=0;q<6;q++)dK[a][q]=0;
    hess(d,n,i,j,k,K0);if(inv3(K0,Q0)<=0)continue;grad3(d,n,i,j,k,g);mul(Q0,g,u);int cl=0;for(int a=0;a<3;a++){if(u[a]>.8){u[a]=.8;cl=1;}if(u[a]<-.8){u[a]=-.8;cl=1;}}
    // everything read at the peak itself: parabola through three cells on each axis, 27 cells
    double w1[3][3],v1[3][3],W[27],b=1,tp=0,tcp=0;int I_[27],J_[27],K_[27];for(int a=0;a<3;a++){double x=u[a];w1[a][0]=x*(x-1)/2;w1[a][1]=1-x*x;w1[a][2]=x*(x+1)/2;v1[a][0]=x-.5;v1[a][1]=-2*x;v1[a][2]=x+.5;}
    for(int m=0;m<27;m++){int a=m/9,e=(m/3)%3,f=m%3;double w=w1[0][a]*w1[1][e]*w1[2][f],V[3]={v1[0][a]*w1[1][e]*w1[2][f],w1[0][a]*v1[1][e]*w1[2][f],w1[0][a]*w1[1][e]*v1[2][f]};W[m]=w;I_[m]=wr(i+a-1,n);J_[m]=wr(j+e-1,n);K_[m]=wr(k+f-1,n);int64_t l=L3(I_[m],J_[m],K_[m]);double h[6];hess(d,n,I_[m],J_[m],K_[m],h);
      b+=w*d[l];tp+=w*t[l];if(term==1)tcp+=w*tc[l];for(int q=0;q<6;q++)K[q]+=w*h[q];for(int z=0;z<3;z++){gd[z]+=V[z]*d[l];gt[z]+=V[z]*t[l];if(term==1)gc[z]+=V[z]*tc[l];for(int q=0;q<6;q++)dK[z][q]+=V[z]*h[q];}}
    double dt=inv3(K,Q);if(dt<=0||b+X<=0||tp<=0)continue;
    double v,vt,vc=0;
    if(term==2){double y=kap*tp,L=log(y);vt=P*tab(T->e,L,T,.5);if(vt<=0&&T->e[0]<=0)continue;v=P*tab(T->I,L,T,1.5)/kap;}
    else{double y=kap*fb*tp,L=log(y),e=tab(T->e,L,T,.5),q=tcp>0?kap*(1-fb)*tcp:0,y1=0,I1=0;if(q>=e)continue;
      if(q>0){double lc=log(q),f=(lc-T->le0)/T->de,L1;if(f<=0)L1=T->inv[0]+2*(lc-T->le0);else{if(f>T->ne-1.001)f=T->ne-1.001;int m=(int)f;f-=m;L1=(1-f)*T->inv[m]+f*T->inv[m+1];}y1=exp(L1);I1=tab(T->I,L1,T,1.5);}
      if(y1>=y)continue;double w=tab(T->I,L,T,1.5)-I1-q*(y-y1);if(w<0)w=0;v=P*w/kap;vt=P*fb*(e-q);vc=tcp>0?-P*(1-fb)*(y-y1):0;}
    double D=sqrt(dt*sc*sc*sc)*pow(b+X,-1.5),a_=v*D,m=vt*D,mc=vc*D,be=-1.5*a_/(b+X);U+=a_;N++;
    // slope in the place of the peak, then the move of the peak: du = K0^-1 (dg - dK0 u)
    double q[3],s[3]={0,0,0};for(int a=0;a<3;a++){double tr=Q[0]*dK[a][0]+Q[1]*dK[a][1]+Q[2]*dK[a][2]+2*(Q[3]*dK[a][3]+Q[4]*dK[a][4]+Q[5]*dK[a][5]);q[a]=m*gt[a]+mc*gc[a]+.5*a_*tr+be*gd[a];}
    if(!cl){double av=(K0[0]+K0[1]+K0[2])/3,l1=least(K0);if(l1<LIM*av){double Kr[6],Qr[6];for(int z=0;z<6;z++)Kr[z]=K0[z]+(z<3?LIM*av-l1:0);inv3(Kr,Qr);mul(Qr,q,s);}else mul(Q0,q,s);}      // a dying peak moves without limit: least slope held at LIM of the mean one
    double h[6];for(int z=0;z<6;z++)h[z]=.5*a_*Q[z]*(z<3?1:2);                 // slope in K(peak); off-diagonal ones count twice
    for(int z=0;z<27;z++){int64_t l=L3(I_[z],J_[z],K_[z]);A[l]+=W[z]*m;if(term==1)Ac[l]+=W[z]*mc;S[l]+=W[z]*be;double x[6];for(int e=0;e<6;e++)x[e]=W[z]*h[e];hessT(S,n,I_[z],J_[z],K_[z],x);}
    gradT(S,n,i,j,k,s);h[0]=-s[0]*u[0];h[1]=-s[1]*u[1];h[2]=-s[2]*u[2];h[3]=-(s[0]*u[1]+s[1]*u[0]);h[4]=-(s[0]*u[2]+s[2]*u[0]);h[5]=-(s[1]*u[2]+s[2]*u[1]);hessT(S,n,i,j,k,h);}
  *np=N;return U;}
