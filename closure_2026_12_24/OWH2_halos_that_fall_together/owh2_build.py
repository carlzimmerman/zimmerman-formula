"""OWH2: HOP3's merger program (read only, built source in _external_data/hop3) with one rule added by named replacements, each found exactly once. late=1: charge that has never been inside R when the two halos merge takes, as it first comes in, the mark whose calm charge inside R is the greater. late=0 is HOP3's program to the last digit.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/../../_external_data'; E = D + '/owh2'; os.makedirs(E, exist_ok=True); g = open(D + '/hop3/hop3_gal.c').read()
def rep(a, b):
    global g
    assert g.count(a) == 1, (g.count(a), a); g = g.replace(a, b)
rep('static double SHARE=0,', 'static double LATE=0;static char NW[60001];static long came=0;static double SHARE=0,')
rep('P("share",SHARE)', 'P("share",SHARE)P("late",LATE)')
M = 'if(SHARE>0){NM_=2;for(int i=0;i<N;i++)if(s[i].k==1&&xrnd(&X)<SHARE)s[i].k=2;}\n'
rep(M, 'if(SHARE>0){NM_=2;for(int i=0;i<N;i++){int nw=LATE>0&&s[i].r>=RL&&s[i].st<=1;if(s[i].k==1&&xrnd(&X)<SHARE&&!nw)s[i].k=2;if(nw)NW[s[i].id]=1;}}\n')
rep('    meetall(dt);accel(an,wn);t+=dt;st++;', '    if(LATE>0&&merged){double a[3]={0,0,0};for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0&&!NW[s[i].id])a[(int)s[i].k]+=s[i].m;int gr=a[1]>=a[2]?1:2;for(int i=0;i<N;i++)if(NW[s[i].id]&&s[i].r<RL){NW[s[i].id]=0;if(s[i].k==1){s[i].k=gr;came++;}}}\n    meetall(dt);accel(an,wn);t+=dt;st++;')
rep('minor=%.4f minorh=', 'came=%ld minor=%.4f minorh='); rep('HX.joins,mnR/ns', 'HX.joins,came,mnR/ns')
open(E + '/owh2_gal.c', 'w').write(g)
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-I', H + '/../../closure_2026_12_23/GWP14B_blind_drag_and_breaking', '-I', H + '/../HOP3_two_halos_become_one', '-o', E + '/gal', E + '/owh2_gal.c', '-lm'])
