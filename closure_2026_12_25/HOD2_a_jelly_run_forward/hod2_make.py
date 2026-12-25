"""HOD2: writes hod2.c = HOD1's flat program + the charge that keeps its shape, and builds it. python3 -B hod2_make.py
Every change to HOD1's program stands here, each found exactly once. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.abspath(H + '/../../_external_data'); E = X + '/hod2'; SRC = H + '/../HOD1_what_could_hold_it_off_the_disc/hod1.c'
SHAPE = r'''
/* ==== HOD2: the charge keeps its shape. Energy per volume ALP W S^2; h: metric of the shape at the last setting, carried along (h_RR, h_Rz, h_zz, h_pp); n: direction of the push.
   S^2 = (a-b)^2/(8ab) + c^2/(2(da-c^2)), a = h_11, b = h_22, c = h_n1, d = h_nn. Stress s_jl = ALP W (S^2 delta_jl - 2 h_jk dS^2/dh_kl). Mean flow, strain and stress on a grid of their own. ==== */
static double ALP=0,VS=30,VT=30,HE=.9,NOSET=0,SECO=1,STL=0,ONE=1;static double*h0,*h1,*h2,*h3;static double*l0,*l1,*l2,*l3;static signed char*keeps;static long nset=0,nset2=0;static double Ssum=0,Snum=0;
static int er,ez,ne;static double Re[400],Ze[400];static double*em,*eq,*eu,*ew,*ev,*eaR,*eaz,*eS,*eD;
static int fnd(const double*x,int m,double q){int a=0,b=m-1;while(b-a>1){int k=(a+b)/2;if(x[k]<=q)a=k;else b=k;}return a;}
static void egrid(void){er=axis(Re,HE,9,60,1.12);ez=axis(Ze,HE,9,60,1.12);ne=er*ez;double**q[]={&em,&eq,&eu,&ew,&ev,&eaR,&eaz,&eS,&eD};for(int i=0;i<9;i++)*q[i]=calloc(ne,8);
  for(int j=0;j<ez-1;j++)for(int i=0;i<er-1;i++){double dR=Re[i+1]-Re[i],dz=Ze[j+1]-Ze[j];for(int s=0;s<2;s++)for(int t=0;t<2;t++){double S=gp[s],T=gp[t],w=4*M_PI*(Re[i]+S*dR)*dR*dz*.25;int a=j*er+i;ev[a]+=w*(1-S)*(1-T);ev[a+1]+=w*S*(1-T);ev[a+er]+=w*(1-S)*T;ev[a+er+1]+=w*S*T;}}}
/* S^2 and M = h dS^2/dh in the axes n, 1, 2: M[0]=nn M[1]=n1 M[2]=1n M[3]=11 M[4]=22 */
static double strain(double d,double c,double a,double b,double*M){double D=d*a-c*c,S=(a-b)*(a-b)/(8*a*b)+c*c/(2*D),Pn=-c*c*a/(2*D*D),Pc=.5*c*d*a/(D*D),P1=(1/b-b/(a*a))/8-c*c*d/(2*D*D),P2=(1/a-a/(b*b))/8;if(M){M[0]=d*Pn+c*Pc;M[1]=d*Pc+c*P1;M[2]=c*Pn+a*Pc;M[3]=c*Pc+a*P1;M[4]=b*P2;}return S;}
static void grd(double Rx,double zx,double*gR,double*gz_){int i=cR(Rx),j=cz(zx),k=j*nr+i;double x=(Rx-Rn[i])/(Rn[i+1]-Rn[i]),y=(zx-zn[j])/(zn[j+1]-zn[j]);*gR=((1-y)*(Y[k+1]-Y[k])+y*(Y[k+nr+1]-Y[k+nr]))/(Rn[i+1]-Rn[i]);*gz_=((1-x)*(Y[k+nr]-Y[k])+x*(Y[k+nr+1]-Y[k+1]))/(zn[j+1]-zn[j]);}
static double Wof(double e){double c1,c2,V;law(0,e,&c1,&c2,&V);return A0*A0/(4*M_PI*G)*(e*e*c1-V);}
/* first the shared flow, before anything moves: bits move with it, and it carries their shape */
static void flow(double dt){memset(em,0,ne*8);memset(eu,0,ne*8);memset(ew,0,ne*8);double vs2=VS*KMS*VS*KMS,Ro=Re[er-1],zo=Ze[ez-1];
#define BOX(p) int i=fnd(Re,er,R[p]),j=fnd(Ze,ez,z[p]),k=j*er+i;double x=(R[p]-Re[i])/(Re[i+1]-Re[i]),y=(z[p]-Ze[j])/(Ze[j+1]-Ze[j]),w_[4]={(1-x)*(1-y),x*(1-y),(1-x)*y,x*y};int o_[4]={k,k+1,k+er,k+er+1};
  for(int p=0;p<N;p++){int on=in[p]&&st[p]&&f[p]&&R[p]<Ro&&z[p]<zo;int s=on&&vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p]<vs2;if(!s||!keeps[p]){h0[p]=h2[p]=h3[p]=1;h1[p]=l0[p]=l1[p]=l2[p]=l3[p]=0;}keeps[p]=s;if(!s)continue;BOX(p)for(int q=0;q<4;q++){double m=mc*w_[q];int o=o_[q];{double X_=Re[i+(q&1)]-R[p],Z_=Ze[j+(q>>1)]-z[p];em[o]+=m;eu[o]+=m*(vR[p]+l0[p]*X_+l1[p]*Z_);ew[o]+=m*(vz[p]+l2[p]*X_+l3[p]*Z_);}}}
  for(int o=0;o<ne;o++)if(em[o]>0){eu[o]=o%er?eu[o]/em[o]:0;ew[o]=o/er?ew[o]/em[o]:0;}
  for(int p=0;p<N;p++)if(keeps[p]){BOX(p)double iR=1/(Re[i+1]-Re[i]),iz=1/(Ze[j+1]-Ze[j]);double a=((1-y)*(eu[k+1]-eu[k])+y*(eu[k+er+1]-eu[k+er]))*iR,b=((1-x)*(eu[k+er]-eu[k])+x*(eu[k+er+1]-eu[k+1]))*iz,c=((1-y)*(ew[k+1]-ew[k])+y*(ew[k+er+1]-ew[k+er]))*iR,d=((1-x)*(ew[k+er]-ew[k])+x*(ew[k+er+1]-ew[k+1]))*iz,vr=0;for(int q=0;q<4;q++)vr+=w_[q]*eu[o_[q]];
      /* h -> F^T h F with F = 1 - dt L */double A=1-dt*a,B=-dt*b,C=-dt*c,D=1-dt*d,H0_=h0[p],H1=h1[p],H2=h2[p],u=H0_*A+H1*C,v=H0_*B+H1*D,s=H1*A+H2*C,t=H1*B+H2*D;h0[p]=A*u+C*s;h1[p]=A*v+C*t;h2[p]=B*v+D*t;double e=1-dt*vr/R[p];h3[p]*=e*e;
      /* one flow: what keeps a shape moves together, its own gradient kept */if(ONE>0){double vq=0;for(int q=0;q<4;q++)vq+=w_[q]*ew[o_[q]];vR[p]=vr;vz[p]=vq;l0[p]=a;l1[p]=b;l2[p]=c;l3[p]=d;}}
}
static void force(void){memset(em,0,ne*8);memset(eq,0,ne*8);memset(eaR,0,ne*8);memset(eaz,0,ne*8);double Ro=Re[er-1],zo=Ze[ez-1];
  for(int p=0;p<N;p++){int on=in[p]&&st[p]&&f[p]&&R[p]<Ro&&z[p]<zo;if(!on)keeps[p]=0;if(!on)continue;BOX(p)for(int q=0;q<4;q++){eq[o_[q]]+=mc*w_[q];if(keeps[p])em[o_[q]]+=mc*w_[q];}}
  /* each bit stores ALP W S^2 of its own shape in its own volume, mass over the density of the 3 x 3 neighbourhood; the force is the exact partner of the strain above: it takes from the motion what the stored energy gains */
  memset(eS,0,ne*8);memset(eD,0,ne*8);
  for(int j=0;j<ez;j++)for(int i=0;i<er;i++){int o=j*er+i;double ma=0,v=0;for(int b=-1;b<2;b++)for(int a=-1;a<2;a++)if(i+a>=0&&i+a<er&&j+b>=0&&j+b<ez){int k=o+b*er+a;ma+=eq[k];v+=ev[k];}eD[o]=ma/v;}
  static double*sS=0,*sW=0;if(!sS){sS=calloc(N+1,8);sW=calloc(N+1,8);}
  for(int p=0;p<N;p++)if(keeps[p]){BOX(p)double M[5],iR=1/(Re[i+1]-Re[i]),iz=1/(Ze[j+1]-Ze[j]),r[4]={-(1-y)*iR,(1-y)*iR,-y*iR,y*iR},q[4]={-(1-x)*iz,-x*iz,(1-x)*iz,x*iz},gR,gz_,ro=0;grd(R[p],z[p],&gR,&gz_);double e=sqrt(gR*gR+gz_*gz_);sS[p]=sW[p]=0;if(e<=1e-9*A0)continue;for(int g=0;g<4;g++)ro+=w_[g]*eD[o_[g]];
      double nR=gR/e,nz_=gz_/e,tR_=-nz_,tz_=nR,d=nR*nR*h0[p]+2*nR*nz_*h1[p]+nz_*nz_*h2[p],a=tR_*tR_*h0[p]+2*tR_*tz_*h1[p]+tz_*tz_*h2[p],c=nR*tR_*h0[p]+(nR*tz_+nz_*tR_)*h1[p]+nz_*tz_*h2[p],S2=strain(d,c,a,h3[p],M),q0=ALP*Wof(e/A0)/ro,nn=-2*q0*M[0],n1=-2*q0*M[1],m1=-2*q0*M[2],oo=-2*q0*M[3];
      double t0=nn*nR*nR+n1*nR*tR_+m1*tR_*nR+oo*tR_*tR_,t1=nn*nR*nz_+n1*nR*tz_+m1*tR_*nz_+oo*tR_*tz_,t2=nn*nz_*nR+n1*nz_*tR_+m1*tz_*nR+oo*tz_*tR_,t3=nn*nz_*nz_+n1*nz_*tz_+m1*tz_*nz_+oo*tz_*tz_,t4=-2*q0*M[4];sS[p]=S2;sW[p]=q0;
      for(int g=0;g<4;g++){int o=o_[g];eS[o]+=mc*w_[g]*S2;eaR[o]-=mc*(t0*r[g]+t1*q[g]+t4*w_[g]/R[p]);eaz[o]-=mc*(t2*r[g]+t3*q[g]);}}
  if(SECO>0){for(int o=0;o<ne;o++)if(em[o]>0)eS[o]/=em[o];for(int p=0;p<N;p++)if(keeps[p]){BOX(p)double iR=1/(Re[i+1]-Re[i]),iz=1/(Ze[j+1]-Ze[j]),SR=((1-y)*(eS[k+1]-eS[k])+y*(eS[k+er+1]-eS[k+er]))*iR,Sz=((1-x)*(eS[k+er]-eS[k])+x*(eS[k+er+1]-eS[k+1]))*iz;for(int g=0;g<4;g++){eaR[o_[g]]+=mc*sW[p]*SR*w_[g];eaz[o_[g]]+=mc*sW[p]*Sz*w_[g];}}}
  for(int j=0;j<ez;j++)for(int i=0;i<er;i++){int o=j*er+i;if(em[o]<=0||i==er-1||j==ez-1){eaR[o]=eaz[o]=0;continue;}eaR[o]=i?eaR[o]/em[o]:0;eaz[o]=j?eaz[o]/em[o]:0;}}
static void push2(int p){BOX(p)double a=0,b=0;for(int q=0;q<4;q++){a+=w_[q]*eaR[o_[q]];b+=w_[q]*eaz[o_[q]];}aR[p]+=a;az[p]+=b;}
/* known answer 2: the stress against the slope of the energy, 2000 random shapes and flows */
static int slope(void){double worst=0;for(int k=0;k<2000;k++){double A[9],h[9]={0};for(int i=0;i<9;i++)A[i]=(i%4==0)+.35*(2*rn()-1);A[2]=A[5]=A[6]=A[7]=0;/* n, 1 mix; 2 stands apart */for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int l=0;l<3;l++)h[3*i+j]+=A[3*l+i]*A[3*l+j];double L[9]={0};L[0]=2*rn()-1;L[1]=2*rn()-1;L[3]=2*rn()-1;L[4]=2*rn()-1;L[8]=2*rn()-1;double M[5],S=strain(h[0],h[1],h[4],h[8],M),tr=L[0]+L[4]+L[8];
    double an=S*tr-2*(M[0]*L[0]+M[1]*L[1]+M[2]*L[3]+M[3]*L[4]+M[4]*L[8]),v[2];for(int s=0;s<2;s++){double e=(s?1:-1)*1e-5,F[9],q[9]={0},g[9]={0};for(int i=0;i<9;i++)F[i]=(i%4==0)-e*L[i];for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int l=0;l<3;l++)q[3*i+j]+=h[3*i+l]*F[3*l+j];for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int l=0;l<3;l++)g[3*i+j]+=F[3*l+i]*q[3*l+j];v[s]=(1+e*tr)*strain(g[0],g[1],g[4],g[8],0);}
    double nu=(v[1]-v[0])/2e-5,x=fabs(nu-an)/(fabs(an)+.01);if(x>worst)worst=x;}printf("SLOPE worst %.2e\n",worst);return 0;}
'''
EDITS = [
    ('/* HOD1: a copy with one law added:', '/* HOD2: written by hod2_make.py from HOD1\'s program; do not edit by hand. */\n/* HOD1: a copy with one law added:'),
    ('static void leaf(int lo,int hi,', SHAPE + 'static void leaf(int lo,int hi,'),
    ('if(!f[i]||!f[j])continue;\n', 'if(!f[i]||!f[j])continue;if(ALP>0&&!NOSET&&w2>=VT*KMS*VT*KMS){h0[i]=h2[i]=h3[i]=h0[j]=h2[j]=h3[j]=1;h1[i]=h1[j]=0;nset++;if(keeps[i])nset2++;if(keeps[j])nset2++;}\n'),
    ('P("gas",gas)', 'P("al",ALP)P("vs",VS)P("vt",VT)P("he",HE)P("noset",NOSET)P("slope",slp)P("seco",SECO)P("one",ONE)P("settle",STL)P("grow",grw)P("gas",gas)'),
    ('gas=0,need=-1;', 'gas=0,need=-1,slp=0,grw=2;'),
    ('  if(gas>0){', '  if(slp>0)return slope();\n  if(gas>0){'),
    ('AL(in);AL(kp);\n  if(rest){double*g=malloc(n*8),M=0;field(YT,g,0,1);', '''AL(in);AL(kp);AL(h0);AL(h1);AL(h2);AL(h3);AL(l0);AL(l1);AL(l2);AL(l3);AL(keeps);egrid();for(int i=0;i<cap;i++)h0[i]=h2[i]=h3[i]=1;
  double*rF=rb,*rR;VEC(rR);if(rest==2){/* set round: ordinary matter of the same mass inside every sphere, the disc grown afterwards */for(int s=0;s<NB;s++){double r=.05*exp((s+.5)*lr);if(mr[s]>0)for(int q=0;q<64;q++){double x=(q+.5)/64;drop(rR,r*sqrt(1-x*x),r*x,mr[s]/64);}}VEC(rb);memcpy(rb,rR,n*8);
    double rx=sqrt(2)*Rn[nr-1]*1.3,acc=0;static double yb[4001];int m=4000;yb[m]=0;for(int k=m;k>1;k--){double r[2]={rx*k/m,rx*(k-1)/m},g[2];for(int s=0;s<2;s++){double q=log(r[s]/.05)/lr,M=0;int i=q<0?0:q>=NB?NB-1:q;for(int j=0;j<i;j++)M+=mr[j];M+=mr[i]*fmin(1,fmax(0,q-i));g[s]=lawr(G*M/(r[s]*r[s]));}acc+=.5*(g[0]+g[1])*(r[0]-r[1]);yb[k-1]=acc;}yb[0]=acc+(yb[1]-yb[2]);
    for(int j=0;j<nz;j++)for(int i=0;i<nr;i++){double r=sqrt(Rn[i]*Rn[i]+zn[j]*zn[j]),x=fmin(r/rx*m,m-1);int k=x;YT[j*nr+i]=yb[k]+(x-k)*(yb[k+1]-yb[k]);}solve(YT,rb,2,200,1e-13);}
  if(rest){double*g=malloc(n*8),M=0;field(YT,g,0,1);'''),
    ('vz[p]+=.5*dt*az[p];double x=R[p]+dt*vR[p]', 'vz[p]+=.5*dt*az[p];}if(ALP>0&&t>=T0+STL)flow(dt);for(int p=0;p<N;p++){double x=R[p]+dt*vR[p]'),
    ('R[p]=r;vR[p]=a;vp[p]=b;z[p]+=dt*vz[p];if(z[p]<0){z[p]=-z[p];vz[p]=-vz[p];}', 'if(x<0){h1[p]=-h1[p];l1[p]=-l1[p];l2[p]=-l2[p];}R[p]=r;vR[p]=a;vp[p]=b;z[p]+=dt*vz[p];if(z[p]<0){z[p]=-z[p];vz[p]=-vz[p];h1[p]=-h1[p];l1[p]=-l1[p];l2[p]=-l2[p];}'),
    ('    double a=rest?1:sc(t),', '    if(rest==2){double q=(t-T0-STL-.2)/grw;q=q<0?0:q>1?1:q*q*(3-2*q);for(int i=0;i<n;i++)rb[i]=(1-q)*rR[i]+q*rF[i];}\n    double a=rest?1:sc(t),'),
    ('if(lastdec>wdec)wdec=lastdec;}\n', 'if(lastdec>wdec)wdec=lastdec;}\n    if(ALP>0&&t>=T0+STL)force();\n'),
    ('aR[p]=lam*R[p]-gR;az[p]=lam*z[p]-gz_;}', 'aR[p]=lam*R[p]-gR;az[p]=lam*z[p]-gz_;if(ALP>0&&keeps[p])push2(p);}'),
    ('for(int p=0;p<N;p++){if(!in[p]||!st[p])continue;double r=', 'for(int p=0;p<N;p++)if(keeps[p]){double r=sqrt(R[p]*R[p]+z[p]*z[p]);if(r>4&&r<20){double gR,gz_;grd(R[p],z[p],&gR,&gz_);double e=sqrt(gR*gR+gz_*gz_)+1e-30,a=gR/e,b=gz_/e;Ssum+=strain(a*a*h0[p]+2*a*b*h1[p]+b*b*h2[p],-a*b*h0[p]+(a*a-b*b)*h1[p]+a*b*h2[p],b*b*h0[p]-2*a*b*h1[p]+a*a*h2[p],h3[p],0);Snum++;}}\n        for(int p=0;p<N;p++){if(!in[p]||!st[p])continue;double r='),
    ('  if(!flat){printf(" lm=");', '  printf(" S=%.4f resets=%ld,%ld",sqrt(Ssum/fmax(Snum,1)),nset,nset2);\n  if(!flat){printf(" lm=");'),
]
def make():
    s = open(SRC).read()
    for a, b in EDITS:
        if s.count(a) != 1: sys.exit('found %d times: %s' % (s.count(a), a[:70]))
        s = s.replace(a, b)
    open(H + '/hod2.c', 'w').write(s); os.makedirs(E, exist_ok=True); o = E + '/flat'
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-o', o + '.new', H + '/hod2.c', '-DACCELERATE_NEW_LAPACK', '-framework', 'Accelerate', '-lm']); os.replace(o + '.new', o)
if __name__ == '__main__': make()
