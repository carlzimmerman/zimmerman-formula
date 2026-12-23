/* KWH3: KWH1's statistic A for clusters whose pull is measured only out to rm (index im). KWH1's routines are included unedited.
   Edge j (index il..ih, may lie beyond im): S = mu (P[j]-P[i]). k = min(j, im): charge read at k against mu times the integral to k.
   x = ln(M_c(k)/(mu I(k;j))) = 0 fixes the edge; D = ln(M_c(100)/I(100;j)) - ln(M_c(k)/I(k;j)); E = ln(M_c(im)/M_c(j)) for j below im, else 0. */
#include "../KWH1_whole_halo_of_the_soft_clock/kwh1_clusters.c"
double Alight(int n,const double*X,double D,const double*u,const double*b,double cored,double mu,double th,int ic,int im,int il,int ih,int ne,double*Rout,double*cr,double*dee){
 double*P=malloc(n*sizeof(double)),x0=0,D0=0,E0=0,best=1e99,Rb=0,xf=0,Af=0,Rf=0,xl=0,Al=0,Rl=0,r0=0,db=0,eb=0,df=0,ef=0,dl=0,el=0; int i,e,have=0; P[0]=u[0]*X[0]; for(i=1;i<n;i++)P[i]=P[i-1]+.5*D*(u[i]*X[i]+u[i-1]*X[i-1]);
 double Lm=X[im]*X[im]*Jp(u[im])-b[im];
 for(e=0;e<ne;e++){ int j=il+(int)((double)(ih-il)*e/(ne-1)+.5),k=j<im?j:im; double I=0,Ic=0,mc=0,m,H,E,p=0,S,x,DD,EE,y,a;
  for(i=0;i<=k;i++){ S=mu*(P[j]-P[i]); HE(u[i],S,th,&H,&E); y=X[i]*X[i]*X[i]*E; if(i==0)I=y/3; else I+=.5*D*(y+p); p=y; if(i==ic){Ic=I;if(cored!=1)HE(u[i]*cored,S,th,&H,&E);mc=X[i]*X[i]*H-b[i];} }
  if(j<=im){ m=X[k]*X[k]*Jp(u[k])-b[k]; } else { S=mu*(P[j]-P[k]); HE(u[k],S,th,&H,&E); m=X[k]*X[k]*H-b[k]; }
  if(!(m>0)||!(I>0)){have=0;continue;} x=log(m/(mu*I)); DD=mc>0? log(mc/Ic)-log(m/I): -5; EE=j<im? (Lm>0? log(Lm/m): 0): 0; a=fmax(fmax(DD,EE),0);
  if(Rf==0){xf=x;Af=a;Rf=X[j];df=DD;ef=EE;} xl=x;Al=a;Rl=X[j];dl=DD;el=EE;
  if(have&&x*x0<=0){ double t=x0==x?0:x0/(x0-x),d1=D0*(1-t)+DD*t,e1=E0*(1-t)+EE*t,aa=fmax(fmax(d1,e1),0); if(aa<best){best=aa;Rb=exp(log(r0)*(1-t)+log(X[j])*t);db=d1;eb=e1;} }
  x0=x;D0=DD;E0=EE;r0=X[j];have=1; }
 free(P); *cr=best<1e98; if(best>1e98){ if(fabs(xf)<=fabs(xl)){best=Af;Rb=Rf;db=df;eb=ef;}else{best=Al;Rb=Rl;db=dl;eb=el;} } *Rout=Rb; dee[0]=db;dee[1]=eb; return best;}
