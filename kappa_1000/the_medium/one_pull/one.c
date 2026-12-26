/* The run of one.py in C (same equations, same steps, about 50 times less work). cc -O2 -o one one.c -lm
   ./one a0 Mb share lam0 K1/H0 form(swap|off|on) zc nb nd nc hmax stop(1: end where the health line fails) cpu_seconds */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 512
#define ND 8192
static const double G=4.49850e-6,C=3.06601e5,OM=.315,KMS=.977792; static double H0,OL,LAM,RHO,PI,a0,K1,lam0,fb; static int form,nb,nd,nc;
static double tof(double z){return 2/(3*H0*sqrt(OL))*asinh(sqrt(OL/OM)*pow(1+z,-1.5));}
static double aof(double t){return pow(OM/OL,1./3)*pow(sinh(1.5*H0*sqrt(OL)*t),2./3);}
static double Hof(double t){double a=aof(t);return H0*sqrt(OM/(a*a*a)+OL);}
static double XL(double u){return (-u+sqrt(u*u+4*u))/2;}
static void softf(double K,double*f1,double*f2){double k=K/K1,s=sqrt(1+k*k);*f1=2*lam0*K/s;*f2=2*lam0/(s*s*s);}
static void count(double K,double*q,double*q1,double*q2){if(form==0){*q=*q1=*q2=0;return;}if(form==2){*q=1;*q1=*q2=0;return;}double k=fabs(K)/K1;if(k>1e4)k=1e4;double k2=k*k,d=1+k2*k2;*q=1/d;*q1=-4*k2*k/(d*d)/K1*(K>0?1:K<0?-1:0);*q2=(20*k2*k2*k2-12*k2)/(d*d*d)/(K1*K1);}
static double itp(double x,const double*X,const double*Y,int n){if(x<=X[0])return Y[0];if(x>=X[n-1])return Y[n-1];int l=0,h=n-1;while(h-l>1){int m=(l+h)/2;if(X[m]<=x)l=m;else h=m;}return Y[l]+(Y[h]-Y[l])*(x-X[l])/(X[h]-X[l]);}
static double Mm[N],R[N],V[N],mb[N],tta[N],L2[N],Rc[ND],Vc[ND],Lc[ND],dm[ND],mc[ND],spin[ND],cum[ND],cr[ND+1],cm[ND+1];static int back[ND],ord[ND],ncold;
static double r[N],v[N],X[N],A[N],qc[N],Kc[N+1],gb[N],gc[N],he[N+1];
static double Mg,g0,ai,Hi;
static double prof(double M){return g0/sqrt(pow(M/Mg,.3)+(M/Mg)*(M/Mg));}
static double rad(double M){return cbrt(3*M/(4*PI*RHO/(ai*ai*ai)*(1+prof(M))));}
static double vel(double M){return Hi*rad(M)*(1-prof(M)/3);}
static void sortc(void){for(int i=1;i<ncold;i++){int o=ord[i];double x=Rc[o];int j=i-1;while(j>=0&&Rc[ord[j]]>x){ord[j+1]=ord[j];j--;}ord[j+1]=o;}double s=0;cr[0]=cm[0]=0;for(int i=0;i<ncold;i++){int o=ord[i];cum[o]=s+dm[o]/2;s+=dm[o];cr[i+1]=Rc[o];cm[i+1]=s;}}
static double at(double y,const double*f){return itp(y,r,f,nc)*(y<r[0]?y/r[0]:1);}
static double cin(double x){if(x<cr[1]){double c=x/cr[1];return cm[1]*c*c*c;}return itp(x,cr,cm,ncold+1);}
static double rs[N],vs[N],Fs[N],hh,Hb,vol;
static int resid(const double*y,double*out,int full){static double rn[N],K[N+1],gB[N],gC[N],P[N],ax[N],AA[N],Ag[N],qq[N],fe[N+1],mid[N+1],F1[N+1],F2[N+1],Q1[N+1],Q2[N+1],Agh[N+1];double p=0,pf=0;
 for(int i=0;i<nc;i++){rn[i]=rs[i]+hh*y[2*i];if(!(rn[i]>p))return 0;double f=rn[i]*rn[i]*y[2*i];K[i]=3*(f-pf)/(rn[i]*rn[i]*rn[i]-p*p*p);p=rn[i];pf=f;}K[nc]=Hb;
 for(int i=0;i<nc;i++){double x=rn[i],m,c;if(x<R[0]){m=x/R[0];m=mb[0]*m*m*m;}else if(x>R[nb-1])m=mb[nb-1]+fb*vol*(x*x*x-pow(R[nb-1],3));else m=itp(x,R,mb,nb);
  if(x>.95*cr[ncold])c=cm[ncold]+(1-fb)*vol*(x*x*x-pow(cr[ncold],3));else if(x<cr[1]){c=x/cr[1];c=cm[1]*c*c*c;}else c=itp(x,cr,cm,ncold+1);gB[i]=G*m/(x*x);gC[i]=G*c/(x*x);
  double a,b;count((K[i+1]+K[i])/2,&qq[i],&a,&b);P[i]=y[2*i+1]+qq[i]*gC[i];ax[i]=1-fabs(P[i])/a0;if(ax[i]<=0)return 0;AA[i]=P[i]/ax[i];Ag[i]=AA[i]*gC[i];}
 for(int i=0;i<=nc;i++){double q;Agh[i]=i==0?Ag[0]/4:i==nc?Ag[nc-1]:(Ag[i]+Ag[i-1])/2;count(K[i],&q,&Q1[i],&Q2[i]);softf(K[i],&F1[i],&F2[i]);fe[i]=F1[i]+4/(C*C)*Q1[i]*Agh[i];mid[i]=i==0?rn[0]/2:i==nc?1.5*rn[nc-1]-.5*rn[nc-2]:(rn[i]+rn[i-1])/2;}
 for(int i=0;i<nc;i++){out[2*i]=y[2*i]-vs[i]-hh*(AA[i]-y[2*i+1]-gB[i]-gC[i]+LAM*rn[i]);out[2*i+1]=hh*(y[2*i+1]-(Fs[i]/(rn[i]*rn[i])+hh*C*C/4*(fe[i+1]-fe[i])/(mid[i+1]-mid[i])));}
 if(full){for(int i=0;i<=nc;i++){double gh=i==0?gC[0]/2:i==nc?gC[nc-1]:(gC[i]+gC[i-1])/2,ah=i==0?ax[0]:i==nc?ax[nc-1]:fmin(ax[i],ax[i-1]);he[i]=(F2[i]+4/(C*C)*(Q2[i]*Agh[i]+Q1[i]*Q1[i]*gh*gh/(ah*ah)))/F2[i];Kc[i]=K[i];}memcpy(r,rn,sizeof(double)*nc);memcpy(A,AA,sizeof(double)*nc);memcpy(qc,qq,sizeof(double)*nc);memcpy(gb,gB,sizeof(double)*nc);memcpy(gc,gC,sizeof(double)*nc);}
 return 1;}
#define BW 5
static int band(double(*J)[3*BW+1],double*b,int n){/* J[i][j-i+BW], pivoting inside the band */
 for(int k=0;k<n;k++){int p=k;double best=fabs(J[k][BW]);for(int i=k+1;i<n&&i<=k+BW;i++){double z=fabs(J[i][k-i+BW]);if(z>best){best=z;p=i;}}if(best==0||best!=best)return 0;
  if(p!=k){for(int j=k;j<n&&j<=k+2*BW;j++){double z=J[k][j-k+BW],w=j-p+BW<=3*BW?J[p][j-p+BW]:0;J[k][j-k+BW]=w;if(j-p+BW<=3*BW)J[p][j-p+BW]=z;}double z=b[k];b[k]=b[p];b[p]=z;}
  for(int i=k+1;i<n&&i<=k+BW;i++){double l=J[i][k-i+BW]/J[k][BW];if(l==0)continue;J[i][k-i+BW]=0;for(int j=k+1;j<n&&j<=k+2*BW;j++)J[i][j-i+BW]-=l*J[k][j-k+BW];b[i]-=l*b[k];}}
 for(int k=n-1;k>=0;k--){double s=b[k];for(int j=k+1;j<n&&j<=k+2*BW;j++)s-=J[k][j-k+BW]*b[j];b[k]=s/J[k][BW];if(b[k]!=b[k])return 0;}return 1;}
int main(int c,char**g){if(c<14)return 2;a0=atof(g[1]);double Mb=atof(g[2]),share=atof(g[3]);lam0=atof(g[4]);double k1=atof(g[5]);form=!strcmp(g[6],"off")?0:!strcmp(g[6],"on")?2:1;double zc=atof(g[7]);nb=atoi(g[8]);nd=atoi(g[9]);nc=atoi(g[10]);double hmax=atof(g[11]);int stop=atoi(g[12]);double lim=atof(g[13]);
 PI=acos(-1);H0=.674*.1022712;OL=1-OM;LAM=OL*H0*H0;RHO=3*H0*H0*OM/(8*PI*G);K1=k1*H0;fb=1/(1+share);Mg=Mb/fb;double t=tof(30),te=tof(0);ai=aof(t);Hi=Hof(t);g0=1.686*(1+zc)/31.*sqrt(2);
 for(int i=0;i<nb;i++){Mm[i]=1e-3*Mg*pow(3e5,i/(nb-1.));R[i]=rad(Mm[i]);V[i]=vel(Mm[i]);mb[i]=fb*Mm[i];tta[i]=INFINITY;L2[i]=0;}
 {double e0=0;int n=0;for(int i=0;i<nd;i++){double e=2e-4*Mg*pow(4e4,i/(nd-1.));dm[n]=(1-fb)*(e-e0);mc[n++]=(e+e0)/2;e0=e;}int m=nd/4;for(int i=1;i<=m;i++){double e=8*Mg*pow(37.5,i/(double)m);dm[n]=(1-fb)*(e-e0);mc[n++]=(e+e0)/2;e0=e;}ncold=n;for(int i=0;i<n;i++){Rc[i]=rad(mc[i]);Vc[i]=vel(mc[i]);Lc[i]=0;back[i]=0;ord[i]=i;double f=(i+1)*.6180339887498949;spin[i]=.25+.35*(f-floor(f));}}
 for(int i=0;i<nc;i++){double l=1e-4*Mg*pow(2.5e6,i/(nc-1.));r[i]=rad(l);v[i]=vel(l);X[i]=A[i]=qc[i]=0;}
 double zs[7]={5,3,2,1,.5,.2,0},tz[7];for(int i=0;i<7;i++)tz[i]=tof(zs[i]);static double r0[N],v0[N],F0[N],J[2*N][3*BW+1],y[2*N],y2[2*N],R_[2*N],R2[2*N],dy[2*N],sc[2*N],kR[N],kV[N],kt[N],kL[N],cR[ND],cV[ND],cL[ND];static int kb[ND];
 int have=0,steps=0,tries=0;double hold=1,cut=1,w1=9,wt=0,wr=0,wg=0,wk=0,s1[4]={0},s2[4]={0},sn[4]={0};double pp[4]={30,100,300,1000};const char*why=0;char buf[300];double firstbad=-1;
 while(t<te-1e-9){double h=fmin(fmin(.004*t,hmax),te-t)*cut;for(int i=0;i<7;i++)if(tz[i]>t+1e-9){h=fmin(h,tz[i]-t);break;}
  memcpy(kR,R,sizeof R);memcpy(kV,V,sizeof V);memcpy(kt,tta,sizeof tta);memcpy(kL,L2,sizeof L2);memcpy(cR,Rc,sizeof(double)*ncold);memcpy(cV,Vc,sizeof(double)*ncold);memcpy(cL,Lc,sizeof(double)*ncold);memcpy(kb,back,sizeof(int)*ncold);
  sortc();static double qA[N];for(int i=0;i<nc;i++)qA[i]=qc[i]*A[i];static double Rold[N];memcpy(Rold,R,sizeof R);
  for(int i=0;i<nb;i++){double p=G*(mb[i]+cin(R[i]))/(R[i]*R[i])+at(R[i],X);int fa=isfinite(tta[i]);double f=fa?fmin(fmax((t-tta[i])/(.3*tta[i]),0),1):0;V[i]=(V[i]+h*(-p+LAM*R[i]+f*L2[i]/pow(R[i],3)))/(1+h*f*11/(fa?tta[i]:1));double Rn=R[i]+h*V[i];if(V[i]<0&&!fa){tta[i]=t;L2[i]=.5*p*pow(Rn,3);}R[i]=Rn;}
  {double m=0;for(int i=0;i<nb;i++){double x=fmax(R[i],.05)+1e-9*i;if(x>m)m=x;R[i]=m;}}
  double e2=9;for(int i=0;i<ncold;i++){double x=Rc[i],m=cum[i]+(x<R[0]?mb[0]*(x/R[0])*(x/R[0])*(x/R[0]):itp(x,R,mb,nb)),d=x*x+e2;Vc[i]+=h*(-G*m*x/(d*sqrt(d))-at(x,X)+at(x,qA)+LAM*x+Lc[i]*Lc[i]*x/(d*d));Rc[i]+=h*Vc[i];if(Rc[i]<.2){Vc[i]=fabs(Vc[i]);Rc[i]=.4-Rc[i];}if(Vc[i]<0&&!back[i]){back[i]=1;Lc[i]=spin[i]*sqrt(G*(cum[i]+itp(Rc[i],R,mb,nb))*Rc[i]);}}
  sortc();if(!have||h>3*hold){hh=h;for(int i=0;i<nc;i++){rs[i]=r[i];vs[i]=v[i];Fs[i]=X[i]*r[i]*r[i];}}else{double w=h/hold,c1=(1+w)*(1+w)/(1+2*w),c2=w*w/(1+2*w);hh=h*(1+w)/(1+2*w);for(int i=0;i<nc;i++){rs[i]=c1*r[i]-c2*r0[i];vs[i]=c1*v[i]-c2*v0[i];Fs[i]=c1*X[i]*r[i]*r[i]-c2*F0[i];}}
  Hb=3*Hof(t+h);vol=4*PI/3*RHO/pow(aof(t+h),3);int n2=2*nc,ok=0;for(int i=0;i<nc;i++){y[2*i]=v[i];y[2*i+1]=X[i];}int have_=resid(y,R_,0);if(!have_){for(int i=0;i<nc;i++)y[2*i+1]=fmin(fmax(X[i],-.5*a0),.5*a0);have_=resid(y,R_,0);}
  if(have_)for(int it=0;it<40;it++){int bad=0;memset(J,0,sizeof(J[0])*n2);for(int i=0;i<n2;i++)sc[i]=i%2?1e-7*a0+1e-6*fabs(y[i]):1e-4+1e-6*fabs(y[i]);
   for(int k=0;k<11&&!bad;k++){memcpy(y2,y,sizeof(double)*n2);for(int j=k;j<n2;j+=11)y2[j]-=sc[j];if(!resid(y2,R2,0)){bad=1;break;}for(int j=k;j<n2;j+=11)for(int i=j<5?0:j-5;i<n2&&i<=j+5;i++)J[i][j-i+BW]=(R_[i]-R2[i])/sc[j];}
   if(bad)break;double b0=0;for(int i=0;i<n2;i++){dy[i]=-R_[i];b0+=fabs(R_[i]);}if(!band(J,dy,n2))break;double f=1;int got=0;while(f>1e-5){for(int i=0;i<n2;i++)y2[i]=y[i]+f*dy[i];got=resid(y2,R2,0);if(got){double b=0;for(int i=0;i<n2;i++)b+=fabs(R2[i]);if(b<=b0*(1+1e-9)||f<.02)break;}f*=.5;}if(!got)break;
   memcpy(y,y2,sizeof(double)*n2);memcpy(R_,R2,sizeof(double)*n2);double ev=0,ex=0;for(int i=0;i<nc;i++){ev=fmax(ev,fabs(f*dy[2*i]));ex=fmax(ex,fabs(f*dy[2*i+1]));}if(ev<1e-3&&ex<1e-5*a0){ok=1;break;}}
  if(!ok){memcpy(R,kR,sizeof R);memcpy(V,kV,sizeof V);memcpy(tta,kt,sizeof tta);memcpy(L2,kL,sizeof L2);memcpy(Rc,cR,sizeof(double)*ncold);memcpy(Vc,cV,sizeof(double)*ncold);memcpy(Lc,cL,sizeof(double)*ncold);memcpy(back,kb,sizeof(int)*ncold);tries++;cut*=.5;have=0;double cpu=clock()/(double)CLOCKS_PER_SEC;
   if(cut<1e-4||cpu>lim){int k=0;double m=9;for(int i=0;i<nc-1;i++){double d=(r[i+1]-r[i])/r[i+1];if(d<m){m=d;k=i;}}snprintf(buf,300,"%s: closest clock shells %.1e of their radius apart at %.3g kpc",cpu>lim?"out of the time I allow":"the solver finds no next step",m,r[k]);why=buf;break;}continue;}
  if(clock()/(double)CLOCKS_PER_SEC>lim){why="out of the time I allow";break;}
  cut=fmin(1,cut*1.3);memcpy(r0,r,sizeof r);memcpy(v0,v,sizeof v);for(int i=0;i<nc;i++)F0[i]=X[i]*r[i]*r[i];have=1;hold=h;resid(y,R2,1);for(int i=0;i<nc;i++){v[i]=y[2*i];X[i]=y[2*i+1];}t+=h;steps++;
  int k=0;for(int i=0;i<nc;i++)if(he[i]<he[k])k=i;if(he[k]<w1){w1=he[k];wt=t;wr=r[k];wg=gc[k]/a0;wk=Kc[k]/H0;}
  if(form==1&&he[k]<0&&firstbad<0){firstbad=t;printf("BAD %.4f %.4g %.4f %.4f\n",t,r[k],gc[k]/a0,Kc[k]/H0);if(stop){why="the bend turns negative: short waves grow without limit";break;}}
  double tot[N];for(int i=0;i<nc;i++)tot[i]=gb[i]+gc[i]+X[i];double ra[4];for(int j=0;j<4;j++){double p=pp[j],gp=G*itp(p,R,mb,nb)/(p*p),want=gp+a0*XL(gp/a0);ra[j]=p>r[0]?itp(p,r,tot,nc)/want:NAN;if(t>tof(.5)&&ra[j]==ra[j]){s1[j]+=h*ra[j];s2[j]+=h*ra[j]*ra[j];sn[j]+=h;}}
  for(int i=0;i<7;i++)if(fabs(t-tz[i])<1e-9){int e=8;while(e<nc&&fabs(Kc[e])<=K1)e++;printf("Z %g",zs[i]);for(int j=0;j<4;j++)printf(" %.4f",ra[j]);for(int j=0;j<4;j++)printf(" %.3f",itp(pp[j],cr,cm,ncold+1)/itp(pp[j],R,mb,nb));printf(" %.2f %.1f %.1f %.4f\n",itp(100,r,v,nc)*KMS,sqrt(fmax(itp(100,r,tot,nc),0)*100)*KMS,r[e-1<nc?e-1:nc-1],itp(100,r,X,nc)/a0);}
 }
 double tj[3]={.1,.5,1};printf("TA");for(int j=0;j<3;j++){int i=0;while(i<nb-1&&Mm[i]<tj[j]*Mg)i++;printf(" %.3f",tta[i]);}printf("\n");
 if(why)printf("END %.3f %s\n",t,why);else{printf("MEAN");for(int j=0;j<4;j++){double m=s1[j]/sn[j];printf(" %.4f %.4f",m,sqrt(fmax(s2[j]/sn[j]-m*m,0)));}printf("\n");}
 printf("HEALTH %.4f %.3f %.4g %.4f %.4f %.3f\n",w1,wt,wr,wg,wk,firstbad);printf("STEPS %d %d %.1f\n",steps,tries,clock()/(double)CLOCKS_PER_SEC);return 0;}
