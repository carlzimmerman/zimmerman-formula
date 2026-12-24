"""HOP2: builds the galaxy program from HOP1's (its built gal.c and its law of meetings, read-only) by named replacements, each found exactly once. rest=x: a touch slower than w_b needs both charges faster than x times the flat speed (G M a0)^(1/4); 0: off. Information only; adopts nothing"""
import os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/../../_external_data'; E = D + '/hop2'; H1 = H + '/../HOP1_each_halo_its_own_push'; S = H + '/../../closure_2026_12_23/GWP14B_blind_drag_and_breaking'; os.makedirs(E, exist_ok=True)
def rep(s, a, b): assert s.count(a) == 1, (s.count(a), a); return s.replace(a, b)
m = open(H1 + '/hop1_meet.h').read()
m = rep(m, 'static long xmeetH(', 'static double REST2=0,NOJOIN=0;static long nrest=0;\nstatic long xmeetH(')
m = rep(m, 'if(slow&&!(ci&&cj))continue;', 'if(slow&&!(ci&&cj))continue;if(slow&&REST2>0&&(v[i]*v[i]+ui*ui<REST2||v[j]*v[j]+uj*uj<REST2)){nrest++;continue;}')
m = rep(m, 'if(kk[o]!=0||', 'if(NOJOIN>0||kk[o]!=0||'); open(E + '/hop2_meet.h', 'w').write(m); g = open(D + '/hop1/hop1_gal.c').read(); g = rep(g, '#include "hop1_meet.h"', '#include "hop2_meet.h"\nstatic double REST=1./6;'); g = rep(g, 'P("loose",LOOSE)', 'P("loose",LOOSE)P("rest",REST)')
g = rep(g, 'X.wb=wbk*KMS;H0', 'X.wb=wbk*KMS;REST2=REST*REST*sqrt(G*MB*A0);H0'); g = rep(g, 'P("rest",REST)', 'P("rest",REST)P("nojoin",NOJOIN)')
g = rep(g, 'looseh=%.4f purse', 'looseh=%.4f loosec=%.4f purse'); g = rep(g, 'purse=%.4e joins', 'purse=%.4e still=%ld joins'); g = rep(g, 'puR/ns/KMS/KMS,', 'puR/ns/KMS/KMS,nrest,'); g = rep(g, 'lsR/ns,lsH/ns,', 'lsR/ns,lsH/ns,lsC/ns,'); g = rep(g, 'double lsR=0,lsH=0,', 'double lsR=0,lsH=0,lsC=0,c_=0;'.replace(';', ',')); g = rep(g, 'if(s[i].r<RL/2)b+=s[i].m;', 'if(s[i].r<RL/2)b+=s[i].m;if(s[i].r<RL/10)c_+=s[i].m;'); g = rep(g, '{double a=0,b=0,p=0,q_=0;', '{double a=0,b=0,p=0,q_=0;c_=0;'); g = rep(g, 'lsH+=b/MB;', 'lsH+=b/MB;lsC+=c_/MB;')
open(E + '/hop2_gal.c', 'w').write(g)
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-I', S, '-I', E, '-o', E + '/gal', E + '/hop2_gal.c', '-lm'])
