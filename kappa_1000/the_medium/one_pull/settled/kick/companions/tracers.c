/* Companions as bodies without weight in the pull of ../kick.c's runs (LINE_COMPANIONS.md). cc -O2 -o tracers tracers.c -lm
   ./tracers field.txt table.txt Mg(all matter, Msun) zc tilt kind(0 none, 1 full kick, 2 own zone) v_k(km/s) nt spin_lo spin_hi seed      field.txt: ../kick.c's lines "F t r:g_N:X:q ..." (Gyr, kpc, kpc/Gyr^2); table.txt: place over the edge, gain
   a companion starts with the matter of its shell, feels the whole pull on ordinary matter (g_N + X), gets its sideways speed when it turns round, as the cold shells there do. Prints "t r v_r v_t weight t_turn" at 24 times over the last 1.3 Gyr (km/s) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NC 400
#define NF 600
static double tt[NF],R[NF][NC],g[NF][NC],X[NF][NC],q[NF][NC],E[NF],tx[200],tg[200],ts[200];static int nc,nf,ntab;
/* place of x among the clock shells, starting from the last one found */
static int at(double x,const double*a,int n,int l){if(l>n-2)l=n-2;while(l>0&&a[l]>x)l--;while(l<n-2&&a[l+1]<=x)l++;return l;}
static double val(double x,const double*a,const double*b,int n,int l){if(x<=a[0])return b[0]*(x/a[0]);if(x>=a[n-1])return b[n-1]*(a[n-1]/x)*(a[n-1]/x);return b[l]+(b[l+1]-b[l])*(x-a[l])/(a[l+1]-a[l]);}
int main(int c,char**v){if(c<12)return 2;const double G=4.49850e-6,OM=.315,KMS=.977792,PI=acos(-1),H0=.674*.1022712,OL=1-OM,LAM=OL*H0*H0;double Mg=atof(v[3]),zc=atof(v[4]),tilt=atof(v[5]);int kind=atoi(v[6]);double vk=atof(v[7])/KMS;int nt=atoi(v[8]);double s0=atof(v[9]),s1=atof(v[10]);srand48(atoi(v[11]));
 double mark=100*OM*H0*H0,eps=1.5*mark*vk*vk,RHO=3*H0*H0*OM/(8*PI*G);FILE*f=fopen(v[1],"r");static char line[400000];while(nf<NF&&fgets(line,sizeof line,f)){if(line[0]!='F')continue;char*p=line+1;tt[nf]=strtod(p,&p);int k=0;while(k<NC){char*e;double a=strtod(p,&e);if(e==p)break;R[nf][k]=a;g[nf][k]=strtod(e+1,&e);X[nf][k]=strtod(e+1,&e);q[nf][k]=strtod(e+1,&e);p=e;k++;}nc=k;
  double e=0;for(int i=0;i<k-1;i++)if(q[nf][i]>.5&&q[nf][i+1]<=.5)e=(R[nf][i]+R[nf][i+1])/2;E[nf]=e;nf++;}fclose(f);
 f=fopen(v[2],"r");while(fscanf(f,"%lf %lf",&tx[ntab],&tg[ntab])==2)ntab++;fclose(f);for(int i=0;i<ntab;i++){int a=i?i-1:0,b=i<ntab-1?i+1:i;ts[i]=(tg[b]-tg[a])/(tx[b]-tx[a]);}
 double te=2/(3*H0*sqrt(OL))*asinh(sqrt(OL/OM)),t0=2/(3*H0*sqrt(OL))*asinh(sqrt(OL/OM)*pow(31,-1.5)),ai=1/31.,Hi=H0*sqrt(OM/(ai*ai*ai)+OL),g0=1.686*(1+zc)/31.*sqrt(2);
 for(int i=0;i<nt;i++){double u=(i+drand48())/nt,m=u<.7?.01*pow(1000,u/.7):10*pow(15,(u-.7)/.3),w=m*(u<.7?log(1000)/.7:log(15)/.3)/nt,p=g0/sqrt(pow(m,tilt)+m*m),r=cbrt(3*m*Mg/(4*PI*RHO/(ai*ai*ai)*(1+p))),y=Hi*r*(1-p/3),L=0,ta=-1,s=s0+(s1-s0)*drand48(),t=t0;int k=0,l0=0,l1=0;double nx=te-1.3;
  while(t<te){double h=.002;if(t<1.5)h=.0005;if(t+h>te)h=te-t+1e-12;while(k<nf-2&&tt[k+1]<t)k++;double b=fmin(fmax((t-tt[k])/(tt[k+1]-tt[k]),0),1),gn,xx,ed;int n0=t<tt[0];/* before the first field the matter inside is all there is */
   if(n0){gn=G*m*Mg/(r*r);xx=0;ed=0;}else{l0=at(r,R[k],nc,l0);l1=at(r,R[k+1],nc,l1);gn=(1-b)*val(r,R[k],g[k],nc,l0)+b*val(r,R[k+1],g[k+1],nc,l1);xx=(1-b)*val(r,R[k],X[k],nc,l0)+b*val(r,R[k+1],X[k+1],nc,l1);ed=E[k]>0&&E[k+1]>0?(1-b)*E[k]+b*E[k+1]:E[k];}
   double a=-(gn+xx)+LAM*r,T=gn/r/mark;if(kind==1&&T>.9&&T<1.1&&ed>0&&fabs(r/ed-1)<.4)a-=eps/(.2*mark)/r;/* the full kick, at the zone's outer edge */
   if(kind==2&&ed>0){double z=r/ed;if(z>tx[0]&&z<tx[ntab-1]){int l=0,j=ntab-1;while(j-l>1){int q_=(l+j)/2;if(tx[q_]<=z)l=q_;else j=q_;}double d=ts[l]+(ts[j]-ts[l])*(z-tx[l])/(tx[j]-tx[l]);a+=vk*vk/2/ed*d;}}
   y+=h*(a+L*L/(r*r*r));r+=h*y;t+=h;if(r<1){r=2-r;y=fabs(y);}if(y<0&&ta<0){ta=t;L=s*sqrt(gn*r*r*r);}
   if(t>=nx||t>=te){printf("%.4f %.5g %.5g %.5g %.5g %.4g\n",t,r,y*KMS,L/r*KMS,w,ta);nx+=1.3/23.5;}}}
 return 0;}
