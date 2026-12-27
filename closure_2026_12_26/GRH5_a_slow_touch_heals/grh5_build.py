"""GRH5: GRH4's galaxy program and GRH3's cluster program with two changes (FROZEN_CRITERIA.md section 2): broken charge breaks nothing, and a touch slower than w_b/2 settles it, in the halo it touched, paid from the motion left after the drag. Built texts of both are read only; each piece found exactly once. Output in _external_data/grh5v."""
import os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, '..', '..', '_external_data'); EXT = X + '/' + os.environ.get('GRH5_OUT', 'grh5v'); os.makedirs(EXT, exist_ok=True); OLD = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking')
def put(s, a, b, n=1): assert s.count(a) == n, (s.count(a), a[:90]); return s.replace(a, b)
h = open(X + '/grh4/grh4.h').read()
h = put(h, 'static int K2=0,', 'static int HEAL=1,CHAIN=0,TOUCHED=1;static double WHS=.5;static long KHE=0,KHN=0;static int K2=0,')
h = put(h, 'if(f[i]==1||f[i]==(after?3:2))c+=m[i];kC[i]=c;', 'if(f[i]==1||f[i]==(after?3:2)||(after&&f[i]==5))c+=m[i];kC[i]=c;')
h = put(h, 'kF[i]=f[i]!=0&&!(after&&(f[i]==2||f[i]==4));', 'kF[i]=f[i]!=0&&!(after&&(f[i]==2||f[i]==4))&&!(!after&&f[i]==5);')
h = put(h, '#define CALM(a) (f[a]==1||f[a]==-1||f[a]==3)', '#define CALM(a) (f[a]==1||f[a]==-1||f[a]==3||f[a]==5)')
h = put(h, 'if(slow&&!(ci&&cj))continue;', 'if(!(ci&&cj)&&(slow?!HEAL:!CHAIN))continue;')
# the slow touch of a calm and a free one: the free one settles, in the halo it touched; what that costs comes from the motion left after the drag; if that is not enough it stays free
h = put(h, '      nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;', '''      int he=-1,hk=1;if(slow&&!(ci&&cj)){he=ci?j:i;if(f[he]!=0)continue;if(w2>=WHS*WHS*x->wb*x->wb)continue;if(he==j&&!both)continue;double H;if(K2){two_need(x,n,r,m,f);hk=tH[1][he]<=tH[2][he]?1:2;if(TOUCHED){int pa=he==i?j:i;if(f[pa]!=-1)hk=kd[pa];}H=tH[hk][he];}else{if(KB0>0){NEEDW}NEEDY H=kY0[he]+(KB0>0?kW0[he]:0);}
        double A=.5*m[i]*m[j]/(m[i]+m[j])*w2,P=H>0?m[he]*H:0,z=(1-q)*(1-q)-(A>0?P/A:P>0?9:0);if(z<0||(P>0&&!both)){KHN++;continue;}q=1-sqrt(z);}
      nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;''')
h = put(h, 'if(slow){x->soft++;x->wsoft+=w2;', 'if(slow){x->soft++;x->wsoft+=w2;if(he>=0){f[he]=5;kd[he]=hk;bi[nb++]=he;KHE++;brk=1;}')
h = put(h, 'if(f[i]>1){if(f[i]!=3)x->broke+=m[i];f[i]=f[i]==3;}', 'if(f[i]>1){if(f[i]==2||f[i]==4)x->broke+=m[i];f[i]=f[i]==3||f[i]==5;}')
h = put(h, 'else if(f[i]==3)x->heat-=o;', 'else if(f[i]==3||f[i]==5)x->heat-=o;')
h = put(h, 'x->heat+=m[i]*.5*(kY0[i]+kY1[i]);x->broke+=m[i];}}}', 'x->heat+=m[i]*.5*(kY0[i]+kY1[i]);x->broke+=m[i];}else if(f[i]==5)x->heat-=m[i]*.5*(kY0[i]+kY1[i]);}}')
h = put(h, 'if(f[i]>1)f[i]=f[i]==3;}', 'if(f[i]>1)f[i]=f[i]==3||f[i]==5;}')
open(EXT + '/grh5.h', 'w').write(h)
g = open(X + '/grh4/gal.c').read(); g = put(g, '#include "grh4.h"', '#include "grh5.h"'); g = put(g, 'P("mix",MIX)', 'P("mix",MIX)P("heal",HEAL)P("chain",CHAIN)P("whs",WHS)P("touched",TOUCHED)'); g = put(g, 'printf(" small=%.5f', 'printf(" healed=%ld notpaid=%ld",KHE,KHN);printf(" small=%.5f'); g = put(g, 'small2(RL),KW,KU);', 'small2(RL),KW,KU);printf(" healed=%ld notpaid=%ld broken bits now %d",KHE,KHN,({int z=0;for(int i=0;i<N;i++)z+=s[i].f==0;z;}));'); open(EXT + '/gal.c', 'w').write(g)
c = open(X + '/grh3/shell.c').read(); c = put(c, '#include "grh3.h"', '#include "grh5.h"\nvoid heal_set(int a,int b,double o){HEAL=a;CHAIN=b;WHS=o;}\nlong heal_n(int k){return k?KHN:KHE;}'); c = put(c, 'KGO=KNB=0;', 'KGO=KNB=KHE=KHN=0;'); open(EXT + '/shell.c', 'w').write(c)
CC = ['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-I', OLD, '-I', EXT]
subprocess.check_call(CC + ['-o', EXT + '/gal', EXT + '/gal.c']); subprocess.check_call(CC + ['-shared', '-o', EXT + '/shell.so', EXT + '/shell.c'])
if __name__ == '__main__': print('built')
