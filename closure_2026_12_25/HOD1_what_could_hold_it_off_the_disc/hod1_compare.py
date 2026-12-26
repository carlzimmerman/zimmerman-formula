"""HOD1 against the blind second program (HOD1B), alt, S at C = 2, by the lines of its brief: shares within 0.15, strengths within 0.05; its own pulls through the same Milky Way fit. python3 -B -W ignore hod1_compare.py -> hod1_compare.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import numpy as np, hod1_run as R, hod1_grade as G
U = 1e6 / 3.0856775814913673e19 * 1e11   # (km/s)^2/kpc in 1e-11 m/s^2
B = {(20, 1): (.852, 1.000, '4.803 4.411 4.055 3.721 3.417 3.147 2.882 2.618 2.403 2.189 1.980 6.619 3.888 1.659'), (20, .5): (.767, 1.003, '4.711 4.313 3.939 3.574 3.256 2.974 2.697 2.437 2.206 1.992 1.819 6.666 3.838 1.661'),
     (60, 1): (.722, 1.005, '4.670 4.255 3.881 3.517 3.166 2.869 2.607 2.356 2.123 1.898 1.701 6.715 3.808 1.530'), (60, .5): (.629, .992, '4.444 4.009 3.592 3.229 2.909 2.616 2.354 2.120 1.901 1.713 1.536 6.650 3.688 1.596')}
D = R.done(); ref = G.refs()['alt']['flat']; L = []; same = agree = 0
def out(s): print(s, flush=True); L.append(s)
t = open(H + '/../HOD1B_blind_floor/RESULT_BLIND.md').read(); out('pulls typed here are those of RESULT_BLIND.md: %s' % all(q in t for v in B.values() for q in v[2].split()))
for (r, a), (s, k, p) in B.items():
    j = R.disc('alt', 'S2', r, a); l = D[R.key(j)]; c = np.array([float(x) for x in p.split()]) / U; m = G.vec(l, 'cold'); x, y = G.num(l, 'share'), G.num(l, 'strength')
    o, q = G.fitr(c / ref, 'alt'), G.fitr(m / ref, 'alt'); ok = abs(x - s) <= .15 and abs(y - k) <= .05; agree += ok; same += (o['word'] == 'FAILS') == (q['word'] == 'FAILS')
    out('supply %d growth %g: first %.3f %.3f, second %.3f %.3f, apart %.3f %.3f -> %s; pulls apart by %.1f per cent (middle of the 14), %.1f at most' % (r, a, x, y, s, k, abs(x - s), abs(y - k), 'AGREE' if ok else 'DO NOT AGREE', 100 * np.median(np.abs(m / c - 1)), 100 * np.max(np.abs(m / c - 1))))
    out('    first  | ' + G.short(q)); out('    second | ' + G.short(o))
out('AGREE in %d of 4; same side of the line in %d of 4: the second program %s the word' % (agree, same, 'BEARS OUT' if same >= 3 else 'DOES NOT BEAR OUT'))
open(H + '/hod1_compare.out', 'w').write('\n'.join(L) + '\n')
