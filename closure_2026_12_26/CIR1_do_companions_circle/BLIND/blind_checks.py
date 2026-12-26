# Cheap checks of what could fake or hide each effect
import sys
import numpy as np
sys.path.insert(0, 'closure_2026_12_26/CIR1_do_companions_circle/BLIND')
from blind_lib import *
d = dict(np.load(O + 'pairsA_blind.npz'))
new = d['new']
S = lambda q: 'against %.4f +- %.4f n %d' % share(d['ag'], d['h'], d['pid'], q)
W = lambda q: 'D %+.4f +- %.4f n %d %d' % dee(d['ag'], d['ang'], d['h'], d['pid'], q)
a8 = new & d['A'] & (d['ang'] <= 8)
print('A new', S(a8), 'hosts', len(np.unique(d['h'][a8])))
_, inv, cnt = np.unique(d['h'], return_inverse=True, return_counts=True)
nA = np.bincount(inv, d['A'])[inv]
print('A hosts with two companions only', S(a8 & (nA == 1)))
print('A one weight a host: %.4f' % np.mean([d['ag'][a8 & (d['h'] == h)].mean() for h in np.unique(d['h'][a8])]))
print('A within 15 deg', S(new & d['A'] & (d['ang'] <= 15)), '| within 5', S(a8 & (d['ang'] <= 5)))
print('A wide speeds and distances, z<.05, within 8', S(new & (d['zh'] <= .05) & (d['ang'] <= 8)))
print('A new and old together', S(d['A'] & (d['ang'] <= 8)))
mn = np.minimum(np.abs(d['dv1']), np.abs(d['dv2']))
print('A both speeds above 60', S(a8 & (mn > 60)), '| wide', W(new & (mn > 60)))
print('A host mass below/above 10.6', S(a8 & (d['mh'] < 10.6)), S(a8 & (d['mh'] >= 10.6)))
print('wide by host mass <10.5, 10.5-11, >11', W(new & (d['mh'] < 10.5)), W(new & (d['mh'] >= 10.5) & (d['mh'] < 11)), W(new & (d['mh'] >= 11)))
print('wide two only', W(new & (cnt[inv] == 1)))
print('wide both within 150 kpc', W(new & (np.maximum(d['R1'], d['R2']) < 150)), '| z<.05', W(new & (d['zh'] <= .05)), '| z>.05', W(new & (d['zh'] > .05)))
fp = np.mean(np.r_[d['dv1'][new], d['dv2'][new]] > 0)
print('A wide: part of companions with positive speed %.4f -> share against for unlinked companions %.4f' % (fp, 2 * fp * (1 - fp)))
r = np.random.default_rng(5)
p1, p2 = pos(d['uh'], d['u1'])[1], pos(d['uh'], d['u2'])[1]
for f in (0, .05, .1, .25):
    D, Q = [], []
    for k in range(40):
        disc = (r.random(len(cnt)) < f)[inv]
        ax = (r.random(len(cnt)) * 2 * np.pi)[inv]
        ag = np.where(disc, np.sign(np.cos(p1 - ax)) != np.sign(np.cos(p2 - ax)), d['ag'])
        D.append(ag[new & (d['ang'] <= 15)].mean() - ag[new & (d['ang'] >= 60) & (d['ang'] < 120)].mean())
        Q.append(ag[a8].mean())
    print('planted: signs of a turning disc in %.0f per cent of hosts: D %+.4f, A within 8 %.4f' % (100 * f, np.mean(D), np.mean(Q)))

b = dict(np.load(O + 'pairsB_blind.npz'))
n = b['new'] & (b['ang'] <= 90)
SB = lambda q: 'same way %.4f +- %.4f n %d' % share(b['same'], b['h'], b['pid'], q)
v = np.r_[b['dv1'][n], b['dv2'][n]]
fp = np.mean(v > 0)
print('B new', SB(n), '| part positive %.4f mean speed %.1f -> unlinked companions give %.4f' % (fp, v.mean(), fp**2 + (1 - fp)**2))
mn = np.minimum(np.abs(b['dv1']), np.abs(b['dv2']))
mx = np.maximum(np.abs(b['dv1']), np.abs(b['dv2']))
for lo, hi in ((35, 80), (80, 150), (150, 300), (300, 1000)):
    print('B slower of the two %d-%d km/s' % (lo, hi), SB(n & (mn >= lo) & (mn < hi)))
for lo, hi in ((35, 200), (200, 400), (400, 700), (700, 1000)):
    print('B faster of the two %d-%d km/s' % (lo, hi), SB(n & (mx >= lo) & (mx < hi)))
same_side = np.abs(b['dv1'] - b['dv2']) < 150
print('B both above 100 and within 150 km/s of one another:', (n & same_side & (mn > 100)).sum(), '| leave out same way pairs both above 500:', SB(n & ~(b['same'] & (mn > 500))))
for lo, hi in ((.01, .065), (.065, .09), (.09, .12), (.12, .15)):
    print('B z %.3f-%.3f' % (lo, hi), SB(n & (b['zh'] >= lo) & (b['zh'] < hi)))
# an error in the host's redshift: extra noise added to the host, to see how much it lifts the share
for s in (20, 40, 80):
    q = [((b['dv1'] + e) * (b['dv2'] + e) > 0)[n].mean() for e in (r.normal(0, s, len(n)) for k in range(100))]
    print('B host redshift made worse by %d km/s: %.4f' % (s, np.mean(q)))
print('patches: same hosts used', len(np.unique(b['h'][n])), 'companion pairs shared between hosts', n.sum() - len(np.unique(np.sort(np.c_[b['n1'][n], b['n2'][n]], 1), axis=0)))
