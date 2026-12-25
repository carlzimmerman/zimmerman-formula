"""HOD2 against the blind second program (HOD2B), by the lines of its brief: shares within 0.15, strengths within 0.05. Then the second program's own pulls through the Milky Way fit. python3 -B -W ignore hod2_compare.py -> hod2_compare.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, H + '/../HOD1_what_could_hold_it_off_the_disc')
import numpy as np, hod2_run as R, hod1_grade as G
B = {('canonical', 1): (.949, .996, '1284.9 1165.1 1077.6 1017.9 918.1 906.6 805.5 770.5 689.7 650.8 633.5 1757.2 1086.1 507.7'), ('canonical', .5): (.708, 1.016, '1303.0 1105.1 1029.0 940.7 857.5 772.1 730.8 627.9 552.7 494.5 471.3 1796.8 1083.5 494.9'),
     ('alt', 1): (1.015, .977, '1512.1 1378.1 1283.4 1219.2 1148.2 1037.3 953.1 845.0 804.8 786.1 755.2 1953.5 1232.5 550.1'), ('alt', .5): (.665, 1.019, '1439.9 1260.0 1157.5 993.2 914.4 819.8 729.2 673.5 643.9 593.4 555.8 2094.0 1184.9 552.6')}
D = R.done(); ref = G.refs(); L = []
def out(s): print(s, flush=True); L.append(s)
t = open(H + '/../HOD2B_blind_jelly/RESULT_BLIND.md').read(); out('pulls typed here are those of RESULT_BLIND.md: %s' % all(q in t for v in B.values() for q in v[2].split()))
for (f, a), (s, k, p) in B.items():
    c = np.array([float(x) for x in p.split()]); o = G.fitr(c / ref[f]['flat'], f); out('\n%s, supply 20, growth %g: second program share %.3f strength %.3f | %s' % (f, a, s, k, G.short(o)))
    for n, j in (('as voted, grid 0.9', R.disc(f, aa=a)), ('grid 0.6', R.disc(f, 'grid', aa=a, he=.6)), ('grid 0.4', R.disc(f, 'finest', aa=a, he=.4, nc=120000))):
        l = D.get(R.key(j))
        if l: x, y = G.num(l, 'share'), G.num(l, 'strength'); m = G.vec(l, 'cold'); out('  first program, %-19s share %.3f strength %.3f: apart by %.3f and %.3f -> %s; pulls apart by %.0f per cent (middle of the 14) | %s' % (n, x, y, abs(x - s), abs(y - k), 'AGREE' if abs(x - s) <= .15 and abs(y - k) <= .05 else 'DO NOT AGREE', 100 * np.median(np.abs(m / c - 1)), G.short(G.fitr(m / ref[f]['flat'], f))))
open(H + '/hod2_compare.out', 'w').write('\n'.join(L) + '\n')
