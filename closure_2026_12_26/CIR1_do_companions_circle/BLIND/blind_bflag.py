# Why does leaving out the SDSS redshifts (flag -1) of the group catalogue move claim B?
import sys
sys.argv = ['x', 'none']
exec(open('closure_2026_12_26/CIR1_do_companions_circle/BLIND/blind_b.py').read().split("if __name__")[0])
U, Z, M, had = listB()
t = cKDTree(U)
d = run(U, Z, M, had)
U0, Z0, M0, had0 = listB((0,))
e = run(U0, Z0, M0, had0)
f1 = t.query(U)[1]
isd = cKDTree(U0).query(U)[0] < 1e-9
full = isd[d['h']] & isd[d['n1']] & isd[d['n2']]
q = d['new'] & (d['ang'] <= 90)
print('main, all three DESI redshifts: %.4f +- %.4f n %d' % share(d['same'], d['h'], d['pid'], q & full), '| at least one SDSS: %.4f +- %.4f n %d' % share(d['same'], d['h'], d['pid'], q & ~full))
key = lambda V, x: np.round(V[x] * 1e7).astype(int)
A = set(map(tuple, np.c_[key(U, d['h']), key(U, d['n1']), key(U, d['n2'])]))
B = np.array([tuple(r) in A for r in np.c_[key(U0, e['h']), key(U0, e['n1']), key(U0, e['n2'])]])
w = e['new'] & (e['ang'] <= 90)
print('DESI only: systems also in main %.4f +- %.4f n %d' % share(e['same'], e['h'], e['pid'], w & B), '| not in main (a heavier companion or neighbour was dropped) %.4f +- %.4f n %d' % share(e['same'], e['h'], e['pid'], w & ~B))
