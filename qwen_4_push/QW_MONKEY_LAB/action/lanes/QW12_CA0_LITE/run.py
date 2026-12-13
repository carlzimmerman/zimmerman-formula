"""QW12_CA0_LITE: reseal robustness (criteria b8c5c1e83b). Monkey grader; prints everything it decides on."""
import sys, os, random, numpy as np
sys.argv = ['x']; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import action_engine as a
FB = 'z - 2*sqrt(z) + 2*log(1 + sqrt(z))'
OBJ = {'click exp(e^-q)': 'exp(exp(-q))', 'sibA 1+e^-q': '(1 + exp(-q))', 'sibB exp(e^-q/2)': 'exp(exp(-q)/2)',
       'flip exp(-e^-q)': 'exp(-exp(-q))', 'law m=1': '1'}
D = a.load(); FAMS = ['SPARC', 'KiDS-G11a', 'KiDS-ISO']
pred = {}
for k, m in OBJ.items():
    info = a.derive(('sym', f"({FB.replace('z', f'(z*{m})').replace('sqrt((z*', 'sqrt((z*')})/{m}"))[1]
    if 'mu_f' not in info: print(k, 'walled', info.get('wall')); sys.exit(1)
    pred[k] = {f: a.predict(info, D[f]['y'], D[f]['q']) for f in a.FOOTINGS}
wins = {k: 0 for k in OBJ}
for seed in range(1, 201):
    rng = random.Random(seed); ok = {k: True for k in OBJ}
    for f in a.FOOTINGS:
        fam = D[f]['fam']; R = D[f]['R']; e = D[f]['e']; m = np.isin(fam, FAMS); sealed = np.zeros(len(fam), bool)
        for c in FAMS:
            idx = sorted(np.where(fam == c)[0].tolist()); rng.shuffle(idx); sealed[idx[:len(idx) // 3]] = True
        S, T = m & sealed, m & ~sealed; w = 1 / (e ** 2 + a.SINT ** 2)
        mu = {c: np.sum((w * R)[T & (fam == c)]) / np.sum(w[T & (fam == c)]) for c in FAMS}
        bar = a.chi(np.array([mu[c] for c in fam[S]]), R[S], e[S], fam[S]); law = a.chi(np.zeros(S.sum()), R[S], e[S], fam[S])
        for k in OBJ:
            s = a.chi(pred[k][f][S], R[S], e[S], fam[S]); ok[k] &= (s < law and s < bar)
    for k in OBJ: wins[k] += ok[k]
print('fraction of 200 seals won on BOTH footings (sealed < law and < family-mean bar):')
for k in OBJ: print(f'  {k:18s} {wins[k] / 200:.3f}')
print('full-data chi2/n per family (object / law):')
for f in a.FOOTINGS:
    fam = D[f]['fam']; R = D[f]['R']; e = D[f]['e']; w = 1 / (e ** 2 + a.SINT ** 2)
    for c in FAMS:
        s = fam == c; print(f'  {f:9s} {c:9s} n={s.sum():3d} ' + '  '.join(f"{k.split()[0]} {np.mean((R[s]-pred[k][f][s])**2*w[s]):.3f}" for k in OBJ))
c, A, B, fl, lw = (wins[k] / 200 for k in OBJ)
word = 'VOID' if (fl > 0.2 or lw > 0.2) else 'FRAGILE' if c < 0.8 else 'ROBUST' if (c - A >= 0.2 and c - B >= 0.2) else 'ROBUST-NOT-DISTINCTIVE'
print('WORD:', word)
print('kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
