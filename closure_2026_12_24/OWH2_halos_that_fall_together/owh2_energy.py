"""OWH2 addendum C: how much of the merger's energy must arrive, and must it reach the middle.
  python3 -B owh2_energy.py check | run half,outside N | grade      runs go to _external_data/owh2/gal_half.txt and gal_outside.txt
The vote's program with one switch added by named replacements, each found exactly once: wedge=1 gives every bit its energy in proportion to its distance from the middle, the sum unchanged.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys
A = sys.argv[1:]; sys.argv = ['owh2.py', 'none']; exec(open(os.path.dirname(os.path.abspath(__file__)) + '/owh2.py').read())
B2 = E + '/gal2'; T.update(half=dict(kick=.5), outside=dict(wedge=1)); MS = ('1e10', '1e11')


def build():
    g = open(E + '/owh2_gal.c').read()
    for a, b in (
        ('static double LATE=0;', 'static double LATE=0,WEDGE=0;'),
        ('P("late",LATE)', 'P("late",LATE)P("wedge",WEDGE)'),
        ('        for(int i=0;i<N;i++){S*q=s+i;if(q->r>=RL||q->f<=0)continue;',
         '        if(WEDGE>0){double wS=0,wM=0,gA=0,gI=0,mI=0;for(int i=0;i<N;i++)if(s[i].r<RL&&s[i].f>0){wS+=s[i].m*s[i].r;wM+=s[i].m;}\n'
         '          for(int i=0;i<N;i++){S*q=s+i;if(q->r>=RL||q->f<=0)continue;double R2=sqrt(q->r*q->r+EPS*EPS),u=q->L/R2,sq=sg*sqrt(q->r*wM/wS),a=sq*gau(),b=sq*gau(),c=sq*gau(),gg=.5*q->m*(a*a+b*b+c*c);gA+=gg;if(q->r<RL/10){gI+=gg;mI+=q->m;}q->v+=a;u=sqrt((u+b)*(u+b)+c*c);q->L=u*R2;}\n'
         '          if(TR)printf("SHARE of asked %.4f inside a tenth of R, over the even share %.4f\\n",gA/dE,gI/mI/(dE/M));}\n'
         '        else for(int i=0;i<N;i++){S*q=s+i;if(q->r>=RL||q->f<=0)continue;')):
        assert g.count(a) == 1, (g.count(a), a); g = g.replace(a, b)
    open(E + '/owh2_gal2.c', 'w').write(g)
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-I', HE + '/../../closure_2026_12_23/GWP14B_blind_drag_and_breaking', '-I', HE + '/../HOP3_two_halos_become_one', '-o', B2, E + '/owh2_gal2.c', '-lm'])


def share(x):
    s = subprocess.run(['nice', '-n', '2', B2] + x + ['tr=1'], capture_output=True, text=True).stdout
    return [float(v) for v in re.search(r'SHARE of asked (\S+) inside a tenth of R, over the even share (\S+)', s).groups()]


if A[0] == 'check':
    build(); V = runs('vote'); K = [('canonical', '1e10', 4), ('alt', '1e10', 5)]
    with ThreadPool(4) as p:
        back = p.starmap_async(go, [(args('vote', *k), B2) for k in K]); wed = p.map_async(share, [args('outside', 'canonical', '1e10', 4, 1500), args('outside', 'alt', '1e11', 5, 1500)])
        back, wed = back.get(), wed.get()
    L = ['%s (1) switch off: the stored vote run %s %s history %d comes back, every printed digit' % (('PASS' if o == V[f, m, str(i)].split('|', 4)[4].strip() else 'FAULT'), f, m, i) for (f, m, i), o in zip(K, back)]
    L += ['%s (2) outside: given over asked %.3f, a bit inside R/10 gets %.3f of the even share (0.1 to 0.3)' % ('PASS' if abs(a - 1) < .05 and .1 < b < .3 else 'FAULT', a, b) for a, b in wed]
    L.append('OWH2 addendum C; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled')
    print('\n'.join(L)); open(HE + '/owh2_energy_check.out', 'w').write('\n'.join(L) + '\n')
if A[0] == 'run':
    for tag in A[1].split(','):
        have = runs(tag); J = [(f, m, i) for i in HI for m in MS for f in SET if (f, m, str(i)) not in have]
        with ThreadPool(int(A[2])) as p, open(E + '/gal_%s.txt' % tag, 'a') as g:
            for (f, m, i), o in p.imap_unordered(lambda j: (j, go(args(tag, *j), B2)), J): g.write('|'.join([tag, f, m, str(i), o or 'STOP']) + '\n'); g.flush()
if A[0] == 'grade':
    L = ['OWH2 addendum C: worst miss in dex at kpc, history by history; line 0.10; a mass holds with 7 of 8']; good = open(HE + '/owh2_energy_check.out').read(); ok = 'FAULT' not in good and good.count('PASS') == 4
    for f in SET:
        W = {}
        for tag in ('half', 'outside'):
            R = runs(tag); W[tag] = []
            for m in MS:
                S = {i: R[f, m, str(i)] for i in sorted(HI) if (f, m, str(i)) in R}; k = sum('RUN' in s and q('OK', s) == 1 for s in S.values()); W[tag].append((k, len(S)))
                L.append('%-9s %-8s %-4s %d of %d on the law  %s' % (f, tag, m, k, len(S), '  '.join('%d: %+.3f at %.0f%s' % (i, q('worst', s), q('at', s), '' if q('OK', s) else ' OFF') for i, s in S.items())))
        w = lambda t, a, b: 'NO WORD, runs are missing' if any(n < 8 for _, n in W[t]) else 'NO WORD, a known answer fails' if not ok else a if all(k >= 7 for k, _ in W[t]) else b
        L.append('WORD %s: %s; %s; one program' % (f, w('half', 'HALF IS ENOUGH', 'HALF IS NOT ENOUGH'), w('outside', 'IT MAY STAY OUTSIDE', 'IT MUST REACH THE MIDDLE')))
    L.append('OWH2 addendum C; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); print('\n'.join(L)); open(HE + '/owh2_energy.out', 'w').write('\n'.join(L) + '\n')
