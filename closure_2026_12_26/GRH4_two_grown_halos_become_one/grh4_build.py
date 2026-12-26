"""GRH4: GRH3's galaxy program with a second kind of settled charge (S.k = 1 or 2) and going over between the two. Copies of grh3.h and of GRH3's built gal.c are patched, each piece of text found exactly once, and built in _external_data/grh4."""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); G3 = os.path.join(HERE, '..', 'GRH3_a_slow_touch_settles'); EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh4'); os.makedirs(EXT, exist_ok=True)
def put(s, a, b, n=1): assert s.count(a) == n, (s.count(a), a[:90]); return s.replace(a, b)
sys.path.insert(0, G3); sys.dont_write_bytecode = True; import grh3_build as B3
h = open(G3 + '/grh3.h').read()
h = put(h, 'static void kall(', open(HERE + '/grh4_two.h').read() + 'static void kall(')
# which two may touch: settled bits of two halos only if both move
h = put(h, 'int both=m[i]==m[j]||xrnd(x)*m[j]<m[i],bri=0', 'int xx=K2&&ci&&cj&&f[i]>0&&f[j]>0&&kd[i]!=kd[j];if(xx&&slow&&!(v[i]*v[i]+ui*ui>vr[i]&&v[j]*v[j]+uj*uj>vr[j]))continue;\n      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i],bri=0')
h = put(h, 'if((ki||kj)&&KB0>0){NEEDW NEEDY double a=ki?kY0[i]+kW0[i]:0,b=kj?kY0[j]+kW0[j]:0;', 'if((ki||kj)&&KB0>0){if(K2)two_need(x,n,r,m,f);else{NEEDW NEEDY}double a=!ki?0:K2?tH[kd[i]][i]:kY0[i]+kW0[i],b=!kj?0:K2?tH[kd[j]][j]:kY0[j]+kW0[j];')
h = put(h, 'if(f[a]!=-1)continue;f[a]=3;bi[nb++]=a;KGO++;}}', 'if(f[a]!=-1)continue;if(K2){two_need(x,n,r,m,f);kd[a]=tH[1][a]<=tH[2][a]?1:2;}f[a]=3;bi[nb++]=a;KGO++;}\n        if(xx&&both&&KX){two_need(x,n,r,m,f);double gi=tH[kd[i]][i]-tH[kd[j]][i],gj=tH[kd[j]][j]-tH[kd[i]][j];if(gi>0||gj>0)two_c[two_n++]=gi>gj?i:j;}}')
h = put(h, 'double h,int*bi,double*C,const double*vr){', 'double h,int*bi,double*C,const double*vr){two_n=0;two_ok=0;double Fb=K2?0:0;')
h = put(h, '  if(nb){if(KB0>0){NEEDW', '  if(K2){two_end(x,n,r,v,L,m,f,vr,nb);return nm;}\n  if(nb){if(KB0>0){NEEDW'); h = h.replace('double Fb=K2?0:0;', '')
open(EXT + '/grh4.h', 'w').write(h)
g = open(B3.EXT + '/gal.c').read(); g = put(g, '#include "grh3.h"', '#include "grh4.h"')
g = put(g, 'int id;char st,got;}S;', 'int id;char st,got;int k;}S;')
g = put(g, 'as[i]=q->st;}}', 'as[i]=q->st;kd[i]=q->k;}}'); g = put(g, 'q->f=af[i];q->st=as[i];}return c;', 'q->f=af[i];q->st=as[i];q->k=kd[i];}return c;')
g = put(g, 'long c=KIN?kmeet(', 'long c=KIN&&K2?(kmeet(&X,N,ar,av_,aL,am,af,as,dt,wi,aC,aR),1):KIN?kmeet(')
g = put(g, 'double kf=KIN?q->f!=0:q->f,e=A0*xEr', 'if(K2){double w0=q->f==-1?q->m:0,w1=q->f==1&&q->k==1?q->m:0,w2=q->f==1&&q->k==2?q->m:0,c1=z1+.5*w1,c2=z2+.5*w2,c0=z0+.5*w0,p=0;if(w0>0)p=xEr(&X,c0+c1,q->r)+xEr(&X,c0+c2,q->r)-xEr(&X,c0,q->r);else if(w1>0)p=xEr(&X,c0+c1,q->r)+kwall(&X,c1,q->r);else if(w2>0)p=xEr(&X,c0+c2,q->r)+kwall(&X,c2,q->r);z0+=w0;z1+=w1;z2+=w2;ee[i]=A0*p;}else{double kf=KIN?q->f!=0:q->f,e=A0*xEr')
g = put(g, 'zk+=q->m;}', 'zk+=q->m;}}'); g = put(g, 'double z=0,zf=0,zk=0,', 'double z=0,zf=0,zk=0,z0=0,z1=0,z2=0,')
g = put(g, 'P("mix",MIX)', 'P("mix",MIX)P("tm",TM)P("sh",SH)P("mark",MARK)P("cross",KX)P("six",K6)P("f4",F4)P("kick",KICK)')
g = put(g, 'static double aR[NM];', r'''static double aR[NM],TM=1e9,SH=.5,KICK=1,Eone;static int MARK=1,F4=0;
/* two halos meet: a random share SH of the settled charge gets the second mark, and all settled charge inside R the energy that two halos from far away bring (HOP3 addendum A) */
static void split(double R){xout();kall(N,af,0);xdepth(&X,N,ar,am,kF,aC,yy);double U1=xfield(&X,N,ar,aC),E=U1,z=0,M=0;for(int i=0;i<N;i++)if(af[i]&&ar[i]<R){double a=ar[i];E+=am[i]*(.5*(av_[i]*av_[i]+aL[i]*aL[i]/(a*a+EPS*EPS))-G*MB/(a+AH)-G*(z+.5*am[i])/sqrt(a*a+EPS*EPS));z+=am[i];}
  for(int i=0;i<N;i++){double u=xrnd(&X);if(s[i].f==1){s[i].k=u<SH?2:1;if(s[i].r<R)M+=s[i].m;}}Eone=E;double e=(1-pow(SH,1.5)-pow(1-SH,1.5))*fabs(E);
  if(MARK){K2=1;xout();e+=U1-two_U(&X,N,ar,am,af);}else for(int i=0;i<N;i++)s[i].k=1;
  double sg=sqrt(fmax(0,KICK*2*e/3/M));for(int i=0;i<N;i++)if(s[i].f==1&&s[i].r<R){double Q=sqrt(s[i].r*s[i].r+EPS*EPS),u=s[i].L/Q+sg*gau(),w=sg*gau();s[i].v+=sg*gau();s[i].L=Q*sqrt(u*u+w*w);}
  printf("SPLIT share %.2f energy of one %.4e given %.4e = %.0f km/s each way, settled inside R %.4e\n",SH,E,e,sg/KMS,M);}
static double small2(double R){double a=0,b=0,c=0;for(int i=0;i<N&&s[i].r<R;i++)if(s[i].f==1){if(s[i].k==2)b+=s[i].m;else a+=s[i].m;}c=a<b?a:b;return a+b>0?c/(a+b):0;}
''')
g = put(g, 'static double gau(void){return sqrt(-2*log(1-xrnd(&X)))*cos(2*M_PI*xrnd(&X));}', ''); g = put(g, 'static double aR[NM],TM', 'static double gau(void){return sqrt(-2*log(1-xrnd(&X)))*cos(2*M_PI*xrnd(&X));}\nstatic double aR[NM],TM')
g = put(g, 'o[2]=xfield(&X,N,ar,aC)+(KIN?kfield(&X,N,ar,am,af):0);', 'o[2]=K2?two_F(&X,N,ar,am,af):xfield(&X,N,ar,aC)+(KIN?kfield(&X,N,ar,am,af):0);')
g = put(g, 'meetall(dt);accel(an,wn);t+=dt;st++;', 'meetall(dt);accel(an,wn);t+=dt;st++;if(t>=TM){split(RL*sqrt((D0now)/lim(1)));TM=1e9;accel(an,wn);nh=t;}if(t>=nh){nh+=.5;hl+=snprintf(hs+hl,sizeof(hs)-hl,"%s%.4f",hl?",":"",small2(RL));}').replace('RL*sqrt((D0now)/lim(1))', 'RL*sqrt(lim(1)/Dn)')
g = put(g, 'int ns=0;double calmR=0,nb=1;', 'static char hs[2000];int hl=0;double nh=1e9;int ns=0;double calmR=0,nb=1;'); g = put(g, 'printf(" m2=%.5g', 'printf(" small=%.5f went=%ld undone=%ld small_by_half_Gyr=%s",small2(RL),KW,KU,hs);printf(" m2=%.5g')
# test 9 with tm=0: a law halo laid into two, the energy books of the whole
g = put(g, 'double rr[NR],q[NR]={0};', 'double o4[5],E40=0,dE=0,Emx=0;if(F4){K2=1;for(int i=0;i<N;i++){s[i].f=i%4==0?-1:1;s[i].k=i%4==1?2:1;}accel(1,1);printf("FORCES a0 %.15g D0 %.15g b %.15g sl %.15g e2 %.15g\\n",A0,X.D0,KB,X.sl,X.e2);for(int i=0;i<N;i++)printf("%.12g %.12g %g %d %.12g\\n",s[i].r,s[i].m,s[i].f,s[i].k,ee[i]);return 0;}if(TM<1e8){accel(1,1);split(RL);xout();}double rr[NR],q[NR]={0};')
g = put(g, 'if(meetall(dt))accel(1,1);t+=dt;\n      if(t>=nx)', 'if(meetall(dt))accel(1,1);t+=dt;if(K2&&(t>=nh9)){nh9+=.05;energy(o4);double e=o4[0]+o4[1]+o4[2]+o4[3];for(int i=0;i<N;i++)e-=s[i].m*ordp(s[i].r);if(E40==0)E40=e;if(fabs(e-E40)>dE)dE=fabs(e-E40);}\n      if(t>=nx)')
g = put(g, 'double o4[5],', 'double nh9=0,o4[5],'); g = put(g, 'printf(" | worst %+.4f at %.1f of %.1f kpc\\n",w,at,RL);', 'printf(" | worst %+.4f at %.1f of %.1f kpc",w,at,RL);if(K2)printf(" | energy strays %.5f of the binding; small share left %.4f; went over %ld, undone %ld",dE/fabs(Eone),small2(RL),KW,KU);printf("\\n");')
# ordinary matter's potential with the program's own softening: minus the integral of the pull
g = put(g, 'static double gau(void)', 'static double ordp(double r){static double T[4001];static int on=0;if(!on){on=1;double a=1e4;T[4000]=G*MB/a;for(int i=3999;i>=0;i--){double p=1e-2*pow(1e6,i/4000.),q=1e-2*pow(1e6,(i+1)/4000.),m_=.5*(p+q);\n#define PG(z) (G*hern(z)/((z)*(z)+EPS*EPS))\n    T[i]=T[i+1]+(q-p)/6*(PG(p)+4*PG(m_)+PG(q));}}double u=log(fmax(r,1e-2)/1e-2)/log(1e6)*4000;int k=u;if(k>3999)return G*MB/r;return T[k]+(u-k)*(T[k+1]-T[k]);}\nstatic double gau(void)')
open(EXT + '/gal.c', 'w').write(g)
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-I', B3.OLD, '-I', EXT, '-o', EXT + '/gal', EXT + '/gal.c'])
if __name__ == '__main__': print('built')
