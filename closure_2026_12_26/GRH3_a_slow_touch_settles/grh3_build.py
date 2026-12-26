"""GRH3: puts the law of grh3.h into copies of GWP14B's gal.c and shell.c, each piece of text found exactly once (or as often as said), and builds them in _external_data/grh3."""
import os, subprocess, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'); EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh3'); os.makedirs(EXT, exist_ok=True)
def put(s, a, b, n=1): assert s.count(a) == n, (s.count(a), a); return s.replace(a, b)
g = open(OLD + '/gal.c').read(); INC = '#include "meet.h"\n'
g = put(g, INC, INC + '#include "grh3.h"\n')
g = put(g, 'static double hern(double x)', 'static int HOLD=0,MIX=0;static double hern(double x)')
g = put(g, 'X.bg=BAL?0:', 'KB=KSC?KB0*(Dn/K00)*(Dn/K00):KB0;X.bg=BAL?0:')
g = put(g, 'pl[i]=(G*Mc[i]+(BAL?0:ordm(q->r,Mc[i],wn,mean)))/r2;double e=A0*xEr(&X,zf+.5*q->m*q->f,q->r);zf+=q->m*q->f;ee[i]=e*q->f;',
        'pl[i]=(G*Mc[i]+(BAL?(HOLD?G*hern(q->r):0):ordm(q->r,Mc[i],wn,mean)))/r2;double kf=KIN?q->f!=0:q->f,e=A0*xEr(&X,zf+.5*q->m*kf,q->r);zf+=q->m*kf;ee[i]=e*kf;if(KIN&&q->f==1){ee[i]+=A0*kwall(&X,zk+.5*q->m,q->r);zk+=q->m;}')
g = put(g, 'static void accel(double an,double wn){double z=0,zf=0,', 'static void accel(double an,double wn){double z=0,zf=0,zk=0,')
g = put(g, 'static long meetall(double dt){if(X.k<=0)return 0;xout();long c=', 'static double aR[NM];static long meetall(double dt){if(X.k<=0)return 0;xout();if(KIN)for(int i=0;i<N;i++)aR[i]=pl[i]*ar[i]/36;long c=KIN?kmeet(&X,N,ar,av_,aL,am,af,as,dt,wi,aC,aR):')
g = put(g, 'static void energy(double*o){xout();xdepth(&X,N,ar,am,af,aC,yy);', 'static void energy(double*o){xout();if(KIN){kall(N,af,0);xdepth(&X,N,ar,am,kF,aC,yy);}else xdepth(&X,N,ar,am,af,aC,yy);')
g = put(g, 'o[2]=xfield(&X,N,ar,aC);', 'o[2]=xfield(&X,N,ar,aC)+(KIN?kfield(&X,N,ar,am,af):0);')
g = put(g, 's[i].f=!FREE;', 's[i].f=FREE?0:KIN?-1:1;')
g = put(g, 'P("trials",trial)', 'P("trials",trial)P("kin",KIN)P("b",KB0)P("bsc",KSC)P("conv",KCONV)P("rest",KREST)P("mix",MIX)')
g = put(g, 's[i].m*s[i].f;', 's[i].m*(KIN?s[i].f==1:s[i].f);', 3); g = put(g, 'fs+=s[i].f/N;', 'fs+=(double)(KIN?s[i].f==1:s[i].f)/N;'); g = put(g, 's[i].m*(1-s[i].f)', 's[i].m*(s[i].f==0)')
g = put(g, 'if(o[2]>wm)wm=o[2];', 'if(fabs(o[2])>wm)wm=fabs(o[2]);')
g = put(g, 'double fc=FC/(1+FC),ai=1./41', r'''if(test==9){ /* a law halo of the kind at rest round the galaxy, no expansion, meetings on: does it stay, and how low does the wall lay it */
    BAL=HOLD=1;double D0=lim(1),mt=0,ro=0;{double y=G*hern(RL)/(A0*RL*RL);mt=RL*RL*A0*(lawy(y)-y)/G;}for(int i=0;i<N;i++){double w=mt*(i+.5)/N,a=ro,b=RL;for(int k=0;k<60;k++){double c=.5*(a+b),y=G*hern(c)/(A0*c*c);if(c*c*A0*(lawy(y)-y)/G<w)a=c;else b=c;}ro=a;s[i].r=.5*(a+b);s[i].v=0;s[i].m=mt/N;s[i].L=0;s[i].st=2;s[i].id=i;s[i].f=MIX&&i%3==0?-1:1;}
    setx(1,D0);if(MIX){accel(1,1);printf("FORCES a0 %.15g D0 %.15g b %.15g sl %.15g e2 %.15g\n",A0,X.D0,KB,X.sl,X.e2);for(int i=0;i<N;i++)printf("%.12g %.12g %g %.12g\n",s[i].r,s[i].m,s[i].f,ee[i]);return 0;}xout();kdepth(&X,N,ar,am,af,1,kW1);printf("WALL depth %.5f of -3 (G a0 N)^(1/2), N %.4e\n",kW1[0]/(-3*sqrt(G*A0*mt)),mt);if(tend<=0)return 0;
    double rr[NR],q[NR]={0};for(int k=0;k<NR-1;k++)rr[k]=2*pow(RL/4,k/(double)(NR-2));rr[NR-1]=RL;double t=0,nx=tend-1,cp=cap;int ns=0;accel(1,1);
    while(t<tend){double dt=stepof(cp);for(int i=0;i<N;i++){S*u=s+i;u->v+=.5*dt*u->a;u->r+=dt*u->v;if(u->r<0){u->r=-u->r;u->v=-u->v;}}sortit();accel(1,1);for(int i=0;i<N;i++)s[i].v+=.5*dt*s[i].a;if(meetall(dt))accel(1,1);t+=dt;
      if(t>=nx){nx+=.01;ns++;for(int k=0;k<NR;k++){double y=G*hern(rr[k])/(A0*rr[k]*rr[k]);q[k]+=(G*itp(rr[k])/(rr[k]*rr[k])/A0+y)/lawy(y);}}}
    double w=0,at=0;printf("STAYS");for(int k=0;k<NR;k++){double d=log10(q[k]/ns);printf(" %+.4f",d);if(fabs(d)>fabs(w)){w=d;at=rr[k];}}printf(" | worst %+.4f at %.1f of %.1f kpc\n",w,at,RL);return 0;}
  double fc=FC/(1+FC),ai=1./41''')
g = put(g, 'double rm[NR],sp[NR]={0};', 'double rm[NR],sp[NR]={0},m2=0,m3=0,lo_=0,fr_=0,sr[7]={20,30,45,60,80,100,RL},ss[7]={0},sq[7]={0};int sn=0;double snx=tend-5;')
g = put(g, 'calmR+=ms>0?fs/ms:1;', 'calmR+=ms>0?fs/ms:1;m2+=itp(2*RL);m3+=itp(3*RL);{double a=0,b=0;for(int i=0;i<N&&s[i].r<RL;i++){a+=s[i].m*(s[i].f==-1);b+=s[i].m*(s[i].f==0);}lo_+=ms>0?a/ms:0;fr_+=ms>0?b/ms:0;}')
g = put(g, 'printf(" hist=%s\\n",bs);', 'printf(" m2=%.5g m3=%.5g loose=%.4f broken=%.4f over=%ld sat=%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f satpush=%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f hist=%s\\n",m2/ns,m3/ns,lo_/ns,fr_/ns,KGO,ss[0]/sn,ss[1]/sn,ss[2]/sn,ss[3]/sn,ss[4]/sn,ss[5]/sn,ss[6]/sn,sq[0]/sn,sq[1]/sn,sq[2]/sn,sq[3]/sn,sq[4]/sn,sq[5]/sn,sq[6]/sn,bs);')
g = put(g, 'meetall(dt);accel(an,wn);t+=dt;st++;', '''meetall(dt);accel(an,wn);t+=dt;st++;
    if(t>=snx){snx+=.02;sn++;int k=0;double a=0,b=0;for(int i=0;i<=N&&k<7;i++){while(k<7&&(i==N||s[i].r>=sr[k])){double D0_=X.bg;X.bg=0;double ea=xEr(&X,b,sr[k]),el=xEr(&X,a,sr[k]);X.bg=D0_;ss[k]+=b>0?a/b:0;sq[k]+=ea>0?el/ea:0;k++;}if(i<N){a+=s[i].m*(s[i].f==-1);b+=s[i].m*(s[i].f!=0);}}}''')
# what is loose about each of the seven places, Msun/kpc^3, last 5 Gyr and the 5 before (section 3, part 4)
g = put(g, 'sr[7]={20,30,45,60,80,100,RL},', 'sr[7]={20,30,45,60,80,100,RL},lr[2][7]={{0}},'); g = put(g, 'int sn=0;double snx=tend-5;', 'int sn=0,ln[2]={0};double snx=tend-5,lnx=tend-10;')
g = put(g, 'if(t>=snx){', 'if(t>=lnx){lnx+=.02;int w=t<tend-5;ln[w]++;for(int i=0;i<N;i++)if(s[i].f==-1)for(int j=0;j<7;j++)if(s[i].r>.9*sr[j]&&s[i].r<1.1*sr[j])lr[w][j]+=s[i].m/(4*M_PI/3*(1.331-.729)*sr[j]*sr[j]*sr[j]);}\n    if(t>=snx){')
g = put(g, ' satpush=%', ' rholate=' + ','.join(['%.5g'] * 7) + ' rhoearly=' + ','.join(['%.5g'] * 7) + ' satpush=%'); g = put(g, 'ss[6]/sn,', 'ss[6]/sn,' + ''.join('lr[%d][%d]/ln[%d],' % (w, j, w) for w in (0, 1) for j in range(7)))
open(EXT + '/gal.c', 'w').write(g)
c = open(OLD + '/shell.c').read()
c = put(c, INC, INC + '#include "grh3.h"\nvoid grh_set(double b,int sc,int conv,int rest){KB0=KB=b;KSC=sc;KCONV=conv;KREST=rest;}\n')
c = put(c, 'f1[i]=!p->allfree;', 'f1[i]=p->allfree?0:p->law==3?-1:1;double*vr=malloc(n*8);KGO=KNB=0;')
c = put(c, 'X.bg=p->G*4*M_PI/3*rhom;X.D0=D0;', 'X.bg=p->G*4*M_PI/3*rhom;X.D0=D0;KB=KSC?KB0*(D0/K00)*(D0/K00):KB0;')
c = put(c, 'double Mf=cf+.5*m[i]*f1[i];cf+=m[i]*f1[i];', 'double kf=p->law==3?f1[i]!=0:f1[i],Mf=cf+.5*m[i]*kf;cf+=m[i]*kf;')
c = put(c, 'double E=xEr(&X,Mf,x)*f1[i];', 'double E=xEr(&X,Mf,x)*kf;if(p->law==3&&f1[i]==1){E+=kwall(&X,ck+.5*m[i],x);ck+=m[i];}')
c = put(c, 'double cum=0,cf=0,co=0;int o=0;', 'double cum=0,cf=0,co=0,ck=0;int o=0;')
c = put(c, 'xs[s]=st[i];}\n      if(!(', 'xs[s]=st[i];vr[s]=p->G*pm[s]/k[s].r/36;}\n      if(!(p->law==3?kmeet(&X,n,xr,xv,xL,xm,xf,xs,dt,wi,xC,vr):')
c = put(c, 'xf[s]=f1[i];k0+=', 'xf[s]=p->law==3?f1[i]!=0:f1[i];k0+='); c = put(c, 'fa+=m[i]*f1[i];', 'fa+=m[i]*xf[s];'); c = put(c, 'f5+=m[i]*f1[i];', 'f5+=m[i]*xf[s];'); c = put(c, 'fr+=m[i]*(1-f1[i]);', 'fr+=m[i]*(f1[i]==0);')
c = put(c, 'free(f1);', 'free(f1);free(vr);')
open(EXT + '/shell.c', 'w').write(c); CC = ['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-I', OLD, '-I', HERE]
subprocess.check_call(CC + ['-o', EXT + '/gal', EXT + '/gal.c']); subprocess.check_call(CC + ['-shared', '-o', EXT + '/shell.so', EXT + '/shell.c'])
if __name__ == '__main__': print('built; sha256 of the law', hashlib.sha256(open(HERE + '/grh3.h', 'rb').read()).hexdigest()[:16])
