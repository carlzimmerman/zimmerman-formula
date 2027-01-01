"""PSC3, checks made AFTER the reading; none of them votes (RESULT.md). python3 -I check_after.py -> check_after.out
1. Does b3 follow place and speed (Pi), or the galaxy's own pull alone? Fits with the full loss L (every galaxy in a cluster losing the same share) beside P3.
2. The shortfall in bins of Pi at like own pull.
3. Coma against the other clusters.
4. Errors from drawing galaxies again one by one.
5. Round against flat galaxies (Sersic index 2.5)."""
import sys, pathlib, numpy as np, pandas as pd
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); sys.argv = ['psc3.py', 'read']
import psc3 as Q
def say(*a): print(*a, flush=True)
S, F, K = Q.sample(); rng = np.random.default_rng(3)
for f in Q.FOOT:
    mS, mF = Q.miss(S, f), Q.miss(F, f); pf = Q.far_fit(F, mF); eF = Q.far_e(F, mF, pf); y = Q.shortfall(S, mS, pf, F, eF)
    P2 = np.array(__import__('json').load(open(H / 'forecast.json'))[f'{f} | main']); P3 = Q.p3(S, f); L = Q.full_loss(S, f); ly = np.log10(Q.own(S, f))
    say(f'== {f}')
    def fitm(A): p, s = Q.VD.rob(np.c_[np.ones(len(y)), A], y); return p
    def mock_err(A, times=300):
        Lk = Q.likest(S, F, Q.NEAR); i = np.arange(len(S)); tot = eF[Lk].sum(1); o = []
        for _ in range(times): e = eF[Lk[i, rng.integers(0, Q.NEAR, len(S))]]; yy = e - (tot - e) / (Q.NEAR - 1); o.append(Q.VD.rob(np.c_[np.ones(len(y)), A], yy)[0])
        return np.array(o).std(0)
    def boot_err(A, times=300, by='cluster'):
        code = pd.factorize(S.cl)[0] if by == 'cluster' else np.arange(len(S)); grp = [np.flatnonzero(code == k) for k in range(code.max() + 1)]; o = []
        for _ in range(times): idx = np.concatenate([grp[k] for k in rng.integers(0, len(grp), len(grp))]); o.append(Q.VD.rob(np.c_[np.ones(len(idx)), A[idx]], y[idx])[0])
        return np.array(o).std(0)
    for nm, A in (('P3 alone', P3[:, None]), ('L alone (the same share lost everywhere)', L[:, None]), ('L and P3', np.c_[L, P3]), ('L, P2 and P3', np.c_[L, P2, P3]), ('log own pull alone', ly[:, None])):
        p = fitm(A); e = np.maximum(mock_err(A), boot_err(A)); say(f'   {nm:42s}: ' + ', '.join(f'{p[j + 1]:+.3f} +- {e[j + 1]:.3f}' for j in range(A.shape[1])) + f' (offset {p[0]:+.4f})')
    p = fitm(P3[:, None]); eg = boot_err(P3[:, None], by='galaxy'); say(f'   b3 alone, errors from drawing galaxies again one by one: {eg[1]:.3f}; main fit (with P2): see read.json')
    r = y - fitm(L[:, None])[1] * L - fitm(L[:, None])[0]
    for lo, hi in ((0, .1), (.1, .4), (.4, 99)):
        k = (S.Pi >= lo) & (S.Pi < hi); say(f'   Pi {lo} to {hi}: {int(k.sum())} galaxies, own pull middle {np.median(Q.own(S, f)[k]):.2f} a0, middle shortfall {np.median(y[k]):+.4f}, after the line in L {np.median(r[k]):+.4f}')
    yl = Q.own(S, f) < 1
    for lo, hi in ((0, .1), (.1, .4), (.4, 99)):
        k = (S.Pi >= lo) & (S.Pi < hi)
        say(f'   own pull under 1 a0 and Pi {lo} to {hi}: {int((k & yl).sum())} galaxies, middle {np.median(y[k & yl]) if (k & yl).any() else np.nan:+.4f} | over 1 a0: {int((k & ~yl).sum())}, middle {np.median(y[k & ~yl]):+.4f}')
    co = (S.cname == 'Coma').values
    for nm, k in (('Coma', co), ('A2199', (S.cname == 'A2199').values), ('the other 23 clusters', ~co & (S.cname != 'A2199').values)):
        inn = k & (S.x.values < 1); say(f'   {nm}: {int(k.sum())} galaxies, middle shortfall inside 1 r200 {np.median(y[inn]):+.4f}, all {np.median(y[k]):+.4f}; own pull under 1 a0 {np.median(y[k & yl]):+.4f} ({int((k & yl).sum())}), over {np.median(y[k & ~yl]):+.4f}')
    fl = S.nsa_sersic_n.values < 2.5; say(f'   flat (n under 2.5): {int(fl.sum())}, middle {np.median(y[fl]):+.4f}; round: {int((~fl).sum())}, middle {np.median(y[~fl]):+.4f}')
    say(f'   far galaxies with own pull under 1 a0 about the field relation: middle {np.median(eF[Q.own(F, f) < 1]):+.4f} ({int((Q.own(F, f) < 1).sum())}); over 1 a0: {np.median(eF[Q.own(F, f) >= 1]):+.4f}')
# 6. Coma: quality flags, and who the galaxies of low own pull and early infall are
say('== 6. Coma and the early-infall galaxies of low own pull (canonical)')
f = 'canonical'; mS, mF = Q.miss(S, f), Q.miss(F, f); pf = Q.far_fit(F, mF); eF = Q.far_e(F, mF, pf); y = Q.shortfall(S, mS, pf, F, eF); co = (S.cname == 'Coma').values; lo = (Q.own(S, f) < 1) & (S.Pi.values < .1)
say(f'   low own pull and Pi under 0.1: {int(lo.sum())} galaxies, of them in Coma {int((lo & co).sum())}, in A2199 {int((lo & (S.cname == "A2199").values).sum())}')
for nm, k in (('Coma', co), ('the rest', ~co)):
    say(f'   {nm}: quality 3 share {np.mean(S.Qual.values[k] == 3):.2f}, 2 {np.mean(S.Qual.values[k] == 2):.2f}, 1 {np.mean(S.Qual.values[k] == 1):.2f}; log light middle {np.median(S.logL.values[k]):.2f}; middle shortfall by quality: ' + ', '.join(f'{q}: {np.median(y[k & (S.Qual.values == q)]):+.4f} ({int((k & (S.Qual.values == q)).sum())})' for q in (1, 2, 3) if (k & (S.Qual.values == q)).any()))
say(f'   far galaxies: middle miss about the field relation by quality: ' + ', '.join(f'{q}: {np.median(eF[F.Qual.values == q]):+.4f} ({int((F.Qual.values == q).sum())})' for q in (1, 2, 3)))
