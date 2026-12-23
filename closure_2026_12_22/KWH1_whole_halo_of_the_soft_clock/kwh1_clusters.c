/* KWH1, clusters: OFC1's statistic A with CLF3's term, and planted standing halos of the term. Uses HE, U1, invH of kwh1_halo.c (included).
   Lengths kpc, pulls in a0, depth W in kpc (integral of u dr), S = mu W, masses as r^2 pull (kpc^2). Standing inside R: r^2 H_u(u,S) = b(r) + mu integral r^2 eta_S dr, W = 0 at R (OFC1's convention). */
#include "kwh1_halo.c"
/* u(i), b(i) on n log-spaced radii X (step D): A = max(D, E, 0) at the edge where the term stands with this mu; several: the smallest A; none: the end of the range that is nearer.
   ic: index of 100 kpc, i5: of R500, il..ih: edges, ne of them */
double Aterm(int n,const double*X,double D,const double*u,const double*b,double mu,double th,int ic,int i5,int il,int ih,int ne,double*Rout,double*cr){
 double*P=malloc(n*sizeof(double)),x0=0,D0=0,E0=0,best=1e99,Rb=0,xf=0,Af=0,Rf=0,xl=0,Al=0,Rl=0,r0=0; int i,e,have=0; P[0]=u[0]*X[0]; for(i=1;i<n;i++)P[i]=P[i-1]+.5*D*(u[i]*X[i]+u[i-1]*X[i-1]);
 double L5=X[i5]*X[i5]*Jp(u[i5])-b[i5];
 for(e=0;e<ne;e++){ int j=il+(int)((double)(ih-il)*e/(ne-1)+.5); double I=0,Ic=0,mc=0,m,H,E,p=0,S,x,DD,EE,y,a;
  for(i=0;i<=j;i++){ S=mu*(P[j]-P[i]); HE(u[i],S,th,&H,&E); y=X[i]*X[i]*X[i]*E; if(i==0)I=y/3; else I+=.5*D*(y+p); p=y; if(i==ic){Ic=I;mc=X[i]*X[i]*H-b[i];} }
  m=X[j]*X[j]*Jp(u[j])-b[j]; if(!(m>0)){have=0;continue;} x=log(m/(mu*I)); DD=mc>0? log(mc/Ic)-log(m/I): -5; EE=j<i5? (L5>0? log(L5/m): 0): 0; a=fmax(fmax(DD,EE),0);
  if(Rf==0){xf=x;Af=a;Rf=X[j];} xl=x;Al=a;Rl=X[j];
  if(have&&x*x0<=0){ double t=x0==x?0:x0/(x0-x),aa=fmax(fmax(D0*(1-t)+DD*t,E0*(1-t)+EE*t),0); if(aa<best){best=aa;Rb=exp(log(r0)*(1-t)+log(X[j])*t);} }
  x0=x;D0=DD;E0=EE;r0=X[j];have=1; }
 free(P); *cr=best<1e98; if(best>1e98){ if(fabs(xf)<=fabs(xl)){best=Af;Rb=Rf;}else{best=Al;Rb=Rl;} } *Rout=Rb; return best;}
/* planted: from i30 outward (inside: one constant pull); depth W0 at the centre; b(r) given; returns u on X and the edge */
double plantterm(int n,const double*X,double D,const double*b,double mu,double th,int i30,double W0,double*u){
 double r30=X[i30],g=1,c=0,W,q,E,H,edge=-1,gn,r,SS; int i,k,s;
 for(k=0;k<300;k++){ c=0; for(s=0;s<200;s++){ r=r30*(s+.5)/200;SS=mu*fmax(W0-g*r,0); HE(g,SS,th,&H,&E); c+=mu*r*r*E*r30/200; } gn=invH((b[i30]+c)/r30/r30,mu*fmax(W0-g*r30,0),th,&E); if(fabs(gn/g-1)<1e-10){g=gn;break;} g=.5*(g+gn); }
 for(i=0;i<=i30;i++)u[i]=g; W=W0-g*r30; q=c; if(W<=0)edge=r30;
 for(i=i30;i<n-1;i++){ for(s=0;s<2;s++){ double h=D/2,l=log(X[i])+s*h,f=s*.5,b1=b[i]*pow(b[i+1]/b[i],f),b2=b[i]*pow(b[i+1]/b[i],f+.25),r2=exp(l+h/2),a,W2,q2,a2,E2,Wn; r=exp(l); if(W<=0)continue;
   a=invH((b1+q)/r/r,mu*W,th,&E); W2=fmax(W-h/2*r*a,0);q2=q+h/2*mu*r*r*r*E; a2=invH((b2+q2)/r2/r2,mu*W2,th,&E2); Wn=W-h*r2*a2; q+=h*mu*r2*r2*r2*E2*(Wn>0?1:W/(W-Wn)); if(Wn<=0&&edge<0)edge=exp(l+h*W/(W-Wn)); W=Wn; }
  u[i+1]=W>0? invH((b[i+1]+q)/X[i+1]/X[i+1],mu*W,th,&E): invJ((b[i+1]+q)/X[i+1]/X[i+1]); }
 return edge;}
