"""PSC4: the history reading (reading 3) of PSC1 and PSC2 read again, after the fact, with shares that fit gas discs. (FROZEN_CRITERIA.md)
python3 -I psc4.py scale | count | forecast | power | read | mutate | grade
scale    : the words PSC1 and PSC2 give reading 3 when every share is multiplied by k, from their own read.json (the fit is linear in the forecast, so b3 becomes b3 / k
           and its error error / k; the mean forecast becomes k times itself), checked by fitting their saved galaxies again.
count, forecast: PSC1's discs' hydrogen and star masses only (no width of a disc in a cluster is read). power opens far discs' widths, as PSC1's power did.
read     : PSC1's reading with the forecast of reading 3 set by each disc's own gas: a disc with hydrogen at the field's level has not passed the middle.
Everything else (clusters, places, forecasts of reading 2, far discs, made-up samples, lines) is PSC1's, imported."""
import os, sys, pathlib, json
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[1]; ARG = sys.argv[1:]
D1 = R0 / 'closure_2026_12_31/PSC1_real_galaxies_by_place_in_clusters'; D2 = R0 / 'closure_2026_12_31/PSC2_optical_discs_by_place_in_abell_clusters'
sys.path.insert(0, str(D1)); import psc1 as P; os.chdir(H); sys.argv = ['psc4.py'] + ARG
VD, TC = P.VD, P.TC; FOOT = ('canonical', 'alt'); C = 299792.458
THR = .4          # hydrogen short of the field by this much (dex) or more: the disc may have passed the middle (Yoon and others 2017: discs unstripped or early in stripping 0.02 and 0.13 in the middle, up to about 0.4; those stripped 0.76 to 1.50)
NORMAL = 0.       # share past the middle for a disc with hydrogen at the field's level (Yoon and others 2017: none of 13 unstripped, one of 7 early-stripping discs placed past it)
NREF = 30
KS = [1., .9, .82, .7, .6, .5, .44, .4, .35, .3, .25, .2, .1]
def say(*a): print(*a, flush=True)
# ---------------------------------------------------------------- part A: the share scale k
def scale_words(lane, f, k):
    r = json.load(open(lane / 'read.json'))[f'{f} | MAIN | main']; b3, s3 = r['b3'] / k, r['s3'] / k
    if 'S' in r: return P.word(b3, s3, r['S'], r['sS'], k * r['f3']), b3, s3
    return ('RULED OUT' if b3 + 3 * s3 < 1 else 'HARD PRESSED' if b3 + 2 * s3 < 1 else ('SEEN' if abs(b3 - 1) < 2 * s3 else 'A LOSS, NOT AS FORECAST') if b3 - 3 * s3 > 0 else 'CANNOT TELL'), b3, s3
def refit_check():
    """the saved galaxies of PSC1 and PSC2 fitted again with the forecast of reading 3 multiplied by k: b3 must come out as b3 / k"""
    o = []
    for lane, cols in ((D1, lambda t: [np.ones(len(t)), t.P2.values]), (D2, lambda t: [np.ones(len(t)), t.MI.values + 21, t.P2.values])):
        t = pd.read_csv(lane / ('discs_canonical.csv' if lane == D1 else 'galaxies_canonical.csv')); y = (t.shortfall if lane == D1 else t.miss).values
        b1 = VD.rob(np.c_[tuple(cols(t) + [t.P3.values])], y)[0][-1]
        for k in (.5, .25): bk = VD.rob(np.c_[tuple(cols(t) + [k * t.P3.values])], y)[0][-1]; o.append((lane.name[:4], k, b1, bk, bk * k / b1))
    return o
# ---------------------------------------------------------------- part B: each disc's own gas
def reference():
    """every ALFALFA disc of the table (code 1, star mass, tilt 45 to 85) farther than 4 r200 (within 3 spreads) from every listed cluster, outside Virgo's own region, farther than 5 Mpc, at any distance"""
    d = VD.table(); K = P.clusters(); u = np.array(d.u.tolist()); Pm = np.c_[[[q['ra'], q['dec'], q['z'], q['sig'], q['r200'] / 1e3] for q in K]]; p = TC.place(u, d.Vhel.values, Pm, 3)[0]
    k = (p > 4) & ~((d.sep < 15) & (d.Vhel < 3500)) & (d.Dist > 5) & ~d.own; return d[k].reset_index(drop=True)
def deficiency(T, R, n=NREF, self_out=False):
    """expected log(M_HI / M_star) from the n reference discs nearest in star mass (0.15 dex) and distance (0.05 dex), less the disc's own (the ratio does not depend on distance)"""
    q = lambda X: np.c_[X.ms.values / .15, np.log10(X.D.values) / .05]; fr = (R.mh - R.ms).values
    nn = cKDTree(q(R)).query(q(T), n + (1 if self_out else 0))[1]; nn = nn[:, 1:] if self_out else nn
    return np.median(fr[nn], 1) - (T.mh - T.ms).values
def p3_gas(S, f, dfc, thr=THR, normal=NORMAL, share='PLAIN'):
    """reading 3 for gas discs: PLAIN (or KIND) shares by Pi for a disc whose hydrogen falls short of the field by thr or more; a flat share `normal` for the others"""
    return np.where(dfc >= thr, P.p3(S, f, share=share), normal * P.full_loss(S, f))
NEAR = 25; MOCKS = 300
def word3(b, sb):
    """PSC2's lines, the trend alone (the mean forecast within 1 r200 is 0 for gas discs, and known answer K4b shows the mean of the Virgo discs biased by the way of reading)"""
    return 'RULED OUT' if b + 3 * sb < 1 else 'HARD PRESSED' if b + 2 * sb < 1 else ('SEEN' if abs(b - 1) < 2 * sb else 'A LOSS, NOT AS FORECAST') if b - 3 * sb > 0 else 'CANNOT TELL'
def dfar(T):
    """the field relation's terms, as the Virgo lane's first reading: offset, stars, hydrogen, tilt, the squares of stars and hydrogen and their product"""
    a, b, c = T.ms.values - 9., T.mh.values - 9., T['sin'].values - .9; return np.c_[np.ones(len(T)), a, b, c, a * a, b * b, a * b]
def field(F, mF):
    """far discs' misses less one robust fit of the field relation, and that fit"""
    p = VD.rob(dfar(F), mF)[0]; return mF - dfar(F) @ p, p
def short25(S, mS, p, eF, L):
    """the disc's miss less the field relation, less the mean of the same for its 25 likest far discs (PSC1's likeness: stars, hydrogen, tilt)"""
    return mS - dfar(S) @ p - eF[L[:, :NEAR]].mean(1)
def split(S, f, dS, thr=THR):
    """the second question: PSC1's PLAIN forecast cut in two, for discs at the field's level of hydrogen and for discs short of it"""
    P3p = P.p3(S, f); k = dS >= thr; return np.where(k, 0., P3p), np.where(k, P3p, 0.)
def fit_split(y, P2, Q): return VD.rob(np.c_[np.ones(len(y)), P2, Q[0], Q[1]], y)[0][2:4]
def mocks25(S, mF, L, P2, P3, add=None, times=MOCKS, seed=7, check=False, Q=None):
    """made-up cluster samples: each disc replaced by one of its 25 likest far discs and read against the other 24 (law kept, no cluster); add = a forecast put in.
    check=True: replaced by one of its 26th to 50th likest and read against the 25 likest (known answer K4b)"""
    g = np.random.default_rng(seed); i = np.arange(len(S)); tot = mF[L[:, :NEAR]].sum(1); o = []
    for _ in range(times):
        if check: y = mF[L[i, g.integers(NEAR, 2 * NEAR, len(S))]] - tot / NEAR
        else: e = mF[L[i, g.integers(0, NEAR, len(S))]]; y = e - (tot - e) / (NEAR - 1)
        y = y + (0 if add is None else add); o.append([*P.fit(y, P2, P3), P.stat_S(y, S), *(fit_split(y, P2, Q) if Q is not None else [])])
    return np.array(o)
FORMS3 = [('main', {}), ('threshold 0.3', dict(thr=.3)), ('threshold 0.6', dict(thr=.6)), ('normal discs share 0.05', dict(normal=.05)), ('KIND shares for short discs', dict(share='KIND')), ('every disc PLAIN (PSC1\'s forecast)', dict(thr=-99.))]
ROWS = [('MAIN', {}, ('W50', .5), {}), ('the other width', {}, ('W20', .2), {}), ('Virgo only', dict(which='virgo'), ('W50', .5), {}),
        ('within 2 r200', dict(reach=2.), ('W50', .5), {}), ('reference from the 50 nearest', {}, ('W50', .5), dict(n=50))]
if __name__ == '__main__':
    what = ARG[0]
    if what == 'scale':
        say('Part A: the words of reading 3 if every share past the middle were k times PSC1\'s PLAIN shares (from each lane\'s own read.json; the mean test is PSC1\'s only)')
        for lane in (D1, D2):
            for f in FOOT:
                r = json.load(open(lane / 'read.json'))[f'{f} | MAIN | main']; ws = [(k, *scale_words(lane, f, k)) for k in KS]
                line = f'{lane.name[:4]} {f:9s}: b3 {r["b3"]:+.3f} +- {r["s3"]:.3f}; trend out (b3 + 3 errors < 1) for k over {r["b3"] + 3 * r["s3"]:.3f}'
                if 'S' in r: line += f'; mean out (S over k f3 + 2 errors) for k over {(2 * r["sS"] - r["S"]) / -r["f3"]:.3f} (S {r["S"]:+.4f} +- {r["sS"]:.4f}, f3 {r["f3"]:+.4f}); PSC1\'s lines: RULED OUT needs both, HARD PRESSED either'
                else: line += f'; PSC2\'s lines: HARD PRESSED for k over {r["b3"] + 2 * r["s3"]:.3f} (b3 + 2 errors < 1)'
                say(line); say('      ' + ' | '.join(f'k {k:.2f}: {w}' for k, w, _, _ in ws))
        for nm, k, b1, bk, ratio in refit_check(): say(f'K1 {nm}: b3 fitted again with the forecast times {k}: {bk:+.4f} against b3 / k = {b1 / k:+.4f} (ratio {ratio:.6f}; line: within 1e-6 of 1): ' + ('PASS' if abs(ratio - 1) < 1e-6 else 'FAIL'))
        s3 = {f: json.load(open(R0 / 'closure_2026_12_31/PSC3_manga_star_speeds_by_place_in_clusters/read.json'))[f'{f} | MAIN | main'] for f in FOOT}
        say('beside, the stars (PSC3): b3 ' + '; '.join(f'{f} {s3[f]["b3"]:+.2f} +- {s3[f]["s3"]:.2f}' for f in FOOT) + ' (all galaxies, PLAIN shares)')
    if what == 'count':
        S, F, K = P.sample(); R = reference(); dS = deficiency(S, R); dR = deficiency(R, R, self_out=True)
        say(f'PSC1\'s discs (no widths): {len(S)}; reference discs far from clusters at any distance: {len(R)} (PSC1\'s own far discs, 15 to 100 Mpc: {len(F)})')
        say(f'K3: reference discs against their own 30 nearest (themselves left out): middle deficiency {np.median(dR):+.3f}, robust spread {1.4826 * np.median(np.abs(dR - np.median(dR))):.3f}; share at {THR} or more {np.mean(dR >= THR):.3f} (the rate by chance) (line: middle within 0.05 of 0): ' + ('PASS' if abs(np.median(dR)) < .05 else 'FAIL'))
        for nm, k in (('all', np.ones(len(S), bool)), ('Virgo', (S.cl == -1).values), ('other clusters', (S.cl != -1).values)):
            d = dS[k]; say(f'{nm:15s}: {int(k.sum())} discs; deficiency middle {np.median(d):+.3f}; short by {THR} or more: {int((d >= THR).sum())} ({np.mean(d >= THR):.2f}); by 0.3: {int((d >= .3).sum())}; by 0.6: {int((d >= .6).sum())}')
        for lo, hi in ((0, .1), (.1, .4), (.4, 99)):
            k = (S.Pi >= lo) & (S.Pi < hi); say(f'   Pi {lo} to {hi}: {int(k.sum())} discs, short by {THR} or more {int((dS[k] >= THR).sum())} ({np.mean(dS[k] >= THR):.2f}), deficiency middle {np.median(dS[k]):+.3f}')
        for lo, hi in ((0, 1), (1, 2), (2, 3)):
            k = (S.x >= lo) & (S.x < hi); say(f'   {lo} to {hi} r200: {int(k.sum())} discs, short {np.mean(dS[k] >= THR):.2f}')
        dd = S.D.values; say(f'   distance: under 100 Mpc {int((dd < 100).sum())} discs, short {np.mean(dS[dd < 100] >= THR):.2f}; 100 Mpc or more {int((dd >= 100).sum())}, short {np.mean(dS[dd >= 100] >= THR):.2f}')
        sys.path.insert(0, str(D2)); import psc2 as Q2; os.chdir(H); T, _ = Q2.sample()
        a = VD.rd('alfalfa_sdss_durbala2020_t1.tsv'); h = VD.rd('alfalfa_a100_haynes2018.tsv'); m = h.merge(a[['AGC', 'RAJ2000', 'DEJ2000']], on='AGC')
        for c in ('RAJ2000', 'DEJ2000', 'Vhel', 'logMHI', 'HI'): m[c] = pd.to_numeric(m[c], errors='coerce')
        m = m[np.isfinite(m.RAJ2000) & np.isfinite(m.DEJ2000)]; um = TC.xyz(m.RAJ2000.values, m.DEJ2000.values); ut = TC.xyz(T.ra.values, T.dec.values); sep = np.degrees(np.arccos(np.clip(ut @ um.T, -1, 1)))
        det = ((sep < 20 / 3600) & (np.abs(T.HRV.values[:, None] - m.Vhel.values[None, :]) < 300)).any(1); foot = (sep < 1.).sum(1) >= 20
        say(f'beside, PSC2\'s {len(T)} galaxies: inside ALFALFA\'s sky (20 entries or more within 1 degree) {int(foot.sum())}, of them detected in hydrogen (20 arcsec, 300 km/s) {int((det & foot).sum())}; by cluster: ' + ', '.join(f'{c} {int((foot & (T.cname == c)).sum())}/{int((det & foot & (T.cname == c)).sum())}' for c in T.cname.value_counts().index[:6]))
    if what == 'forecast':
        S, F, K = P.sample(); R = reference(); dS = deficiency(S, R); inn = S.x.values < 1
        for f in FOOT:
            for nm, kw in FORMS3:
                q = p3_gas(S, f, dS, **kw); say(f'{f:9s} | {nm:32s}: middle inside 1 r200 {np.median(q[inn]):+.4f}, mean {q[inn].mean():+.4f}; Pi under 0.1 mean {q[S.Pi < .1].mean():+.4f}; spread {q.std():.4f}; discs with a forecast {int((q < 0).sum())}')
    if what == 'power':
        d = VD.table(widths=True); S, F, K = P.sample(); R = reference(); dS = deficiency(S, R)
        Fw = VD.sets(d, low=8.5)[1]; assert len(Fw) == len(F) and (Fw.AGC.values == F.AGC.values).all(); fc = json.load(open(D1 / 'forecast.json'))
        for f in FOOT:
            mF = P.far_e(Fw, f, 'W50', .5)[1]; mF, _ = field(Fw, mF); P2 = np.array(fc[f'{f} | main']); P3 = p3_gas(S, f, dS); L = VD.like(S, F, 2 * NEAR)
            Q = split(S, f, dS); M0 = mocks25(S, mF, L, P2, P3, Q=Q); s3 = M0[:, 2].std(); sS = np.hypot(M0[:, 3].std(), P.SYS); fS = P.stat_S(P3, S); Ma = mocks25(S, mF, L, P2, P3, P3, seed=11, Q=Q)
            say(f'== {f}: error of b3 {s3:.3f} (PSC1 with PLAIN for every disc: see its read.json); S error {sS:.4f}; forecast of S {fS:+.4f}')
            Mc = mocks25(S, mF, L, P2, P3, seed=17, check=True); say(f'   K4b (the 26th to 50th likest far disc in place of each, read against the 25 likest; mean b3 within 0.5 errors of 0): b3 {Mc[:, 2].mean():+.3f}: ' + ('PASS' if abs(Mc[:, 2].mean()) < .5 * s3 else 'FAIL') + f' | beside, no vote: S {Mc[:, 3].mean():+.4f} against its error {M0[:, 3].std():.4f} (the mean is biased this way; it has no vote here)')
            M1 = mocks25(S, mF, L, P2, P.p3(S, f)); say(f'   the same way with PLAIN for every disc (PSC1\'s forecast): error of b3 {M1[:, 2].std():.3f}, mean with nothing put in {M1[:, 2].mean():+.3f}')
            say(f'   K4: nothing put in, b3 {M0[:, 2].mean():+.3f}; reading 3 for gas discs put in, b3 {Ma[:, 2].mean():+.3f} (line: within 0.3 errors of 0 and of 1): ' + ('PASS' if abs(M0[:, 2].mean()) < .3 * s3 and abs(Ma[:, 2].mean() - 1) < .3 * s3 else 'FAIL'))
            say(f'   power (trend alone): if the law is kept, words {pd.Series([word3(m[2], s3) for m in M0]).value_counts().to_dict()}; if reading 3 for gas discs is true, words {pd.Series([word3(m[2], s3) for m in Ma]).value_counts().to_dict()}')
            d0, da = M0[:, 5] - M0[:, 4], Ma[:, 5] - Ma[:, 4]; sd = d0.std(); Mp = mocks25(S, mF, L, P2, P3, P.p3(S, f), seed=13, Q=Q); dp = Mp[:, 5] - Mp[:, 4]
            say(f'   the split (second question), d = b short - b at the field\'s level: error {sd:.3f}; K4s: nothing put in, d {d0.mean():+.3f}; reading 3 for gas discs put in, d {da.mean():+.3f}; PSC1\'s PLAIN for every disc put in, d {dp.mean():+.3f} (line: within 0.3 errors of 0, 1 and 0): ' + ('PASS' if abs(d0.mean()) < .3 * sd and abs(da.mean() - 1) < .3 * sd and abs(dp.mean()) < .3 * sd else 'FAIL'))
            say(f'   power of the split: if the law is kept, words {pd.Series([word3(x, sd) for x in d0]).value_counts().to_dict()}; if reading 3 for gas discs is true {pd.Series([word3(x, sd) for x in da]).value_counts().to_dict()}; if PSC1\'s PLAIN for every disc is true {pd.Series([word3(x, sd) for x in dp]).value_counts().to_dict()}')
    if what in ('read', 'mutate'):
        js = {}; R = reference()
        for f in FOOT:
            for nm, kw, (col, how), dk in ROWS:
                S, F, K = P.sample(widths=True, **kw); S = S[(S[col] > 0).values].reset_index(drop=True); F = F[(F[col] > 0).values].reset_index(drop=True)
                eF, mF = P.far_e(F, f, col, how); L = VD.like(S, F, 2 * NEAR); eG, pf = field(F, mF); y = short25(S, VD.miss(f, S, col, how), pf, eG, L); P2 = P.p2(S, K, f, how); dS = deficiency(S, R, **dk)
                for fn, fk in (FORMS3 if nm == 'MAIN' else FORMS3[:1]):
                    P3 = p3_gas(S, f, dS, **fk); y_ = y + P3 if what == 'mutate' else y
                    Q = split(S, f, dS, fk.get('thr', THR) if fk.get('thr', THR) > -1 else THR); b = P.fit(y_, P2, P3); M0 = mocks25(S, eG, L, P2, P3, Q=Q); s = M0[:, :3].std(0); bq = fit_split(y_, P2, Q); sd = (M0[:, 5] - M0[:, 4]).std(); dq = bq[1] - bq[0]; Sv = P.stat_S(y_, S); sS = np.hypot(M0[:, 3].std(), P.SYS); f3 = P.stat_S(P3, S)
                    w3 = word3(b[2], s[2]); ws = word3(dq, sd); key = f'{f} | {nm} | {fn}'
                    js[key] = dict(n=len(S), nshort=int((dS >= max(fk.get('thr', THR), -1)).sum()) if fk.get('thr', THR) > -1 else len(S), b2=b[1], s2=s[1], b3=b[2], s3=s[2], S=Sv, sS=sS, f3=f3, w3=w3, bn=bq[0], bs=bq[1], d=dq, sd=sd, ws=ws)
                    say(f'{f:9s} | {nm:30s} | {fn:32s} | {len(S):3d} discs, {js[key]["nshort"]:3d} short of hydrogen | b2 {b[1]:+.2f} +- {s[1]:.2f} | b3 {b[2]:+.2f} +- {s[2]:.2f} | S {Sv:+.4f} +- {sS:.4f} (forecast 3: {f3:+.4f}) | reading 3: {w3} | split: at the field level {bq[0]:+.2f}, short {bq[1]:+.2f}, d {dq:+.2f} +- {sd:.2f}: {ws}')
                if nm == 'MAIN' and what == 'read':
                    sh = dS >= THR
                    for lo, hi in ((0, .1), (.1, .4), (.4, 99)):
                        k = (S.Pi >= lo) & (S.Pi < hi); say(f'      beside: Pi {lo} to {hi}: short of hydrogen {int((k & sh).sum())} discs, middle shortfall {np.median(y[k & sh]) if (k & sh).any() else np.nan:+.4f} | at the field\'s level {int((k & ~sh).sum())}, {np.median(y[k & ~sh]):+.4f}')
                    say(f'      beside: short of hydrogen inside 1 r200 {np.median(y[sh & (S.x.values < 1)]):+.4f}, at the field\'s level inside 1 r200 {np.median(y[~sh & (S.x.values < 1)]):+.4f}')
                    pd.DataFrame(dict(AGC=S.AGC, x=S.x, yv=S.yv, Pi=S.Pi, deficiency=dS, shortfall=y, P2=P2, P3_gas=p3_gas(S, f, dS))).round(4).to_csv(H / f'discs_{f}.csv', index=False)
                    if f == FOOT[0]:
                        y1 = P.shortfall(S, F, mF, f, col, how); b = P.fit(y1, P2, P.p3(S, f)); r1 = json.load(open(D1 / 'read.json'))[f'{f} | MAIN | main']
                        say(f'K2: PSC1\'s reading done again here its own way (150 like, PLAIN for every disc): b3 {b[2]:+.6f} against {r1["b3"]:+.6f}, S {P.stat_S(y1, S):+.6f} against {r1["S"]:+.6f}: ' + ('PASS' if abs(b[2] - r1['b3']) < 1e-6 and abs(P.stat_S(y1, S) - r1['S']) < 1e-6 else 'FAIL'))
        json.dump(js, open(H / f'{what}.json', 'w'), indent=0)
    if what == 'grade':
        r = json.load(open(H / 'read.json'))
        for f in FOOT:
            m = r[f'{f} | MAIN | main']; rows = [k.split(' | ')[1] for k in r if k.startswith(f) and k.endswith('| main') and r[k]['w3'] != m['w3']]
            say(f'== {f}: reading 3 for gas discs {m["w3"]} (b3 {m["b3"]:+.2f} +- {m["s3"]:.2f}, S {m["S"]:+.4f} +- {m["sS"]:.4f}, forecast of S {m["f3"]:+.4f}); ' + ('FRAGILE: ' + '; '.join(f'{x} {r[f"{f} | {x} | main"]["w3"]}' for x in rows) if rows else 'no row of the data changes it'))
            say('   forms of the forecast: ' + '; '.join(f'{k.split(" | ")[2]} {r[k]["w3"]}' for k in r if k.startswith(f + ' | MAIN')))
            rs = [k.split(' | ')[1] for k in r if k.startswith(f) and k.endswith('| main') and r[k]['ws'] != m['ws']]
            say(f'   the split: d {m["d"]:+.2f} +- {m["sd"]:.2f} (at the field\'s level {m["bn"]:+.2f}, short {m["bs"]:+.2f}): {m["ws"]}; ' + ('FRAGILE: ' + '; '.join(f'{x} {r[f"{f} | {x} | main"]["ws"]}' for x in rs) if rs else 'no row of the data changes it') + ' | thresholds: ' + '; '.join(f'{k.split(" | ")[2]} {r[k]["ws"]}' for k in r if k.startswith(f + ' | MAIN') and 'threshold' in k))
        if (H / 'mutate.json').exists():
            u = json.load(open(H / 'mutate.json'))
            for f in FOOT:
                a, b = r[f'{f} | MAIN | main'], u[f'{f} | MAIN | main']; say(f'mutation {f}: reading 3 for gas discs put into the real shortfalls moves b3 by {b["b3"] - a["b3"]:+.2f} and d by {b["d"] - a["d"]:+.2f} (line: +0.70 or more, each): ' + ('BITES' if b['b3'] - a['b3'] >= .7 and b['d'] - a['d'] >= .7 else 'DOES NOT BITE'))
