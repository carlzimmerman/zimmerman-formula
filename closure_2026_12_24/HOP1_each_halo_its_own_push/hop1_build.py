"""HOP1: builds hop1_gal.c from GWP14B's gal.c (read-only) by named replacements, each found exactly once"""
import os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(H, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'); E = os.path.join(H, '..', '..', '_external_data', 'hop1'); os.makedirs(E, exist_ok=True)
s = open(S + '/gal.c').read()
def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (s.count(a), a); s = s.replace(a, b)
rep('#include "meet.h"', '#include "meet.h"\n#include "hop1_meet.h"')
rep('typedef struct{double r,v,m,L,a,f;int id;char st,got;}S;', 'typedef struct{double r,v,m,L,a,f,k,u;int id;char st,got;}S;')
rep('static int FREE=0;', 'static int FREE=0;static double LOOSE=1;static HP HX={.purse=3,.strict=1};static double ak[NM],au[NM],aw[NM];')
# the push: only charge on the host's push makes and feels it
rep('double e=A0*xEr(&X,zf+.5*q->m*q->f,q->r);zf+=q->m*q->f;ee[i]=e*q->f;', 'double fk=q->f*q->k,e=A0*xEr(&X,zf+.5*q->m*fk,q->r);zf+=q->m*fk;ee[i]=e*fk;')
rep('af[i]=q->f;as[i]=q->st;}}', 'af[i]=q->f;as[i]=q->st;ak[i]=q->k;au[i]=q->u;aw[i]=q->f*q->k;}}')
rep('long c=X.law==2?xmeet14(&X,N,ar,av_,aL,am,af,as,dt,wi,aC,yy,yo):', 'long c=X.law==2?xmeetH(&X,&HX,N,ar,av_,aL,am,af,ak,au,aw,as,dt,wi,aC,yy,yo):')
rep('q->f=af[i];q->st=as[i];}return c;}', 'q->f=af[i];q->st=as[i];q->k=ak[i];q->u=au[i];}return c;}')
rep('xout();xdepth(&X,N,ar,am,af,aC,yy);double k=0', 'xout();xdepth(&X,N,ar,am,aw,aC,yy);double k=0')
rep('P("tf",TF)', 'P("tf",TF)P("loose",LOOSE)P("purse",HX.purse)P("nopay",HX.nopay)P("strict",HX.strict)')
rep('for(int i=0;i<NM;i++)s[i].f=!FREE;', 'for(int i=0;i<NM;i++){s[i].f=!FREE;s[i].k=xrnd(&X)>=LOOSE;s[i].u=0;}')
# loose charge inside R and R/2 over the ordinary mass, and the purse
rep('int ns=0;double calmR=0', 'double lsR=0,lsH=0,puR=0;int ns=0;double calmR=0')
rep('calmR+=ms>0?fs/ms:1;\n      for(int k=0', 'calmR+=ms>0?fs/ms:1;{double a=0,b=0,p=0,q_=0;for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0){if(s[i].k==0){a+=s[i].m;if(s[i].r<RL/2)b+=s[i].m;}else{p+=s[i].m*s[i].u;q_+=s[i].m;}}lsR+=a/MB;lsH+=b/MB;puR+=q_>0?p/q_:0;}\n      for(int k=0')
rep('warm=%.3e heat=%.3e lm=",RL', 'warm=%.3e heat=%.3e loose=%.4f looseh=%.4f purse=%.4e joins=%ld lm=",RL')
rep('X.warm,X.heat+X.freed);\n  for', 'X.warm,X.heat+X.freed,lsR/ns,lsH/ns,puR/ns/KMS/KMS,HX.joins);\n  for')
rep('printf("BALL stray %.5f of', 'printf("BALL joins %ld paid %.4e least purse over paid %.2e stray %.5f of')
rep('calm at the end %.3f\\n",dr/(wm', 'calm at the end %.3f\\n",HX.joins,HX.paid,HX.least*s[0].m/(HX.paid+1e-30),dr/(wm')
# the lone ball: strangers laid down inside a push never fell into it, so they bring the warmth that falling to their place would have left them (D2)
rep('energy(o);E0=o[0]+o[1]+o[2]+o[3];', 'energy(o);for(int i=0;i<N;i++)if(s[i].k==0)s[i].u=BP*yy[i];E0=o[0]+o[1]+o[2]+o[3];')
rep('static double LOOSE=1;', 'static double LOOSE=.5,BP=1.2;')
rep('P("loose",LOOSE)', 'P("loose",LOOSE)P("bp",BP)')
rep('s[i].st,ee[i]/A0,s[i].f);', 's[i].st,ee[i]/A0,s[i].f+2*(1-s[i].k));')
open(E + '/hop1_gal.c', 'w').write(s)
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-I', S, '-I', H, '-o', E + '/gal', E + '/hop1_gal.c', '-lm'])
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-I', S, '-I', H, '-o', E + '/gal_plain', E + '/hop1_gal.c', '-lm'])
