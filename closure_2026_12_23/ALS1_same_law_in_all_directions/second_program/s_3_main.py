"""The main reading. usage: s_3_main.py canonical|alt ; then the rows on the same footing."""
from s_1_tools import *
foot = sys.argv[1]; a0 = FOOT[foot]; rng = np.random.default_rng(81); d, M = load(); names = 'cubes 40 / cubes 80 / patches / dealt again'
old, new = ('oldF', 'oldA'), SETS[:3]
P = prepare(d, a0); R = study(P, rng, nb=300, ns=400); print('==', foot, sum(len(p['e']) for p in P), 'discs')
for k, (p, D0) in CLAIM.items():
    D, s = R[k]; w, e, m = claim_word(D, s.max(), D0)
    print('%-5s claim %.2f: D = %+.3f; errors (%s) %s; e %.3f; below the claim by %.1f joint errors: %s' % (k, D0, D, names, s.round(3), e, m, w))
f, C = R['free']; do, dn = (fit(prepare(d, a0, sets=s), cols('nx', 'ny', 'nz', 'y'))[0][:3] for s in (old, new)); an = angle(do, dn)
w, ch, pr, up, at = free_word(f, C, an)
print('free: parts (RA 0, RA 90, pole) %s dex; errors by source (rows as above):' % f.round(4)); print(np.sqrt(np.array([np.diag(c) for c in C])).round(4))
print('length %.4f dex (D %.3f) towards l %.0f b %.0f; chi2 %.1f for 3, chance %.3f; largest ln10(|d.p| + 2 e_p) = %.3f (at l %.0f b %.0f)' % (np.linalg.norm(f), L10 * np.linalg.norm(f), *to_lb(f), ch, pr, up, *at))
print('old alone: length %.4f towards l %.0f b %.0f; fresh alone: %.4f towards l %.0f b %.0f; %.0f degrees apart' % (np.linalg.norm(do), *to_lb(do), np.linalg.norm(dn), *to_lb(dn), an)); print('WORD, free:', w, flush=True)
Y = ('y',)
rows = [('* old sets only', dict(sets=old), Y), ('* fresh sets only', dict(sets=new), Y), ('  nearer than 60 Mpc', dict(keep=d.Dz < 60), Y), ('* beyond 60 Mpc', dict(keep=d.Dz >= 60), Y),
        ('* outside flow left free', {}, ('y', 'fx', 'fy', 'fz')), ('* crowding not held', {}, ()), ('* line shape and size out', dict(bare=True), Y), ('* 40 deg off the plane', dict(keep=d.b.abs() > 40), Y),
        ('* speed held', {}, ('y', 'x')), ('  plain cz/70', dict(Dcol='Dz'), Y), ('  W50 (no cf4)', dict(width='W50', sets=('one', 'edge') + old), Y)] + [('  without ' + s, dict(sets=tuple(k for k in SETS if k != s)), Y) for s in SETS]
for t, kw, ex in rows:
    P = prepare(d, a0, **kw); R = study(P, rng, ex, 100, 100); z = [claim_word(R[k][0], R[k][1].max(), CLAIM[k][1])[0] for k in CLAIM]; f, C = R['free']; w = free_word(f, C)
    print('%-26s %5d | Zhou %+.3f +- %.3f %s | Chang %+.3f +- %.3f %s | free %.3f dex l %3.0f b %+3.0f, chi2 %.1f, chance %.3f, top %.3f %s' % (
        t, sum(len(p['e']) for p in P), R['Zhou'][0], R['Zhou'][1].max(), z[0], R['Chang'][0], R['Chang'][1].max(), z[1], np.linalg.norm(f), *to_lb(f), w[1], w[2], w[3], w[0][:12]), flush=True)
