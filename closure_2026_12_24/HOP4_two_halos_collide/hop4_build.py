"""HOP4: builds the collision program and, from HOP3's galaxy program (read only), one that writes its shells at the end: r v L m f warmth st.
python3 -B hop4_build.py; python3 -B hop4_build.py halo FOOTING MASS HISTORY -> _external_data/hop4/halo_*.txt. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); E = H + '/../../_external_data/hop4'; os.makedirs(E, exist_ok=True)
SET = {'canonical': 'a0=9.3603e-11 k=500 q=.15 wb=900', 'alt': 'a0=1.1312e-10 k=500 q=.15 wb=900'}
HI = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 34, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
def halo(foot, m, hist, extra=()):
    f = E + '/halo_%s_%s_%d.txt' % (foot, m, hist)
    if not os.path.exists(f):
        o = subprocess.run(['nice', '-n', '5', E + '/halo', 'mb=' + m, 'n=6000', 'loose=0', 'own=2', 'prof=' + f + '.part'] + SET[foot].split() + HI[hist].split(), capture_output=True, text=True).stdout.strip(); open(f + '.run', 'w').write(o + '\n'); os.rename(f + '.part', f)
    return f
if __name__ == '__main__':
    if len(sys.argv) > 1: print(halo(sys.argv[2], sys.argv[3], int(sys.argv[4]))); sys.exit()
    g = open(H + '/../../_external_data/hop3/hop3_gal.c').read(); a = g.index('  if(prof){FILE*g'); b = g.index('\n', a)
    g = g[:a] + '  if(prof){FILE*g=fopen(prof,"w");for(int i=0;i<N;i++)fprintf(g,"%.9g %.9g %.9g %.9g %g %.9g %d\\n",s[i].r,s[i].v,s[i].L,s[i].m,s[i].f,s[i].u,s[i].st);fclose(g);}' + g[b:]; open(E + '/halo.c', 'w').write(g)
    cc = ['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w']
    subprocess.check_call(cc + ['-I', H + '/../../closure_2026_12_23/GWP14B_blind_drag_and_breaking', '-I', H + '/../HOP3_two_halos_become_one', '-o', E + '/halo.new', E + '/halo.c', '-lm']); os.replace(E + '/halo.new', E + '/halo')
    subprocess.check_call(cc + ['-DACCELERATE_NEW_LAPACK', '-o', E + '/hop4.new', H + '/hop4.c', '-framework', 'Accelerate', '-lm']); os.replace(E + '/hop4.new', E + '/hop4')   # runs under way keep the old one
    subprocess.check_call(cc + ['-DACCELERATE_NEW_LAPACK', '-o', E + '/hop4a.new', H + '/hop4a.c', '-framework', 'Accelerate', '-lm']); os.replace(E + '/hop4a.new', E + '/hop4a')   # addendum A
