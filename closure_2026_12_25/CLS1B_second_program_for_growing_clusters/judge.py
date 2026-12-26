"""CLS1B grade by sections 5 and 4 of the page. python3 judge.py -> judge.out (needs all voting runs of a footing, else says so and prints nothing of them)
python3 judge.py test -> judge_test.out: the control read as a run, and clusters laid by hand. Written and committed before any voting number was read."""
import zlib, json; from grow import *
sys.path.insert(0, os.path.join(RP, 'closure_2026_12_22', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T; from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
src = open(os.path.join(RP, 'closure_2026_12_22', 'TCL3B_blind_lumpy_cluster', 'score.py')).read(); exec(src[src.index('trim ='):src.index('def stat(')])   # one, real: word for word TCL3B's
TEST = len(sys.argv) > 1 and sys.argv[1] == 'test'; OUT = open(os.path.join(ME, 'judge_test.out' if TEST else 'judge.out'), 'w')
def say(x=''): print(x); OUT.write(x + '\n')
def Cof(foot, kx, kc, r=100., **kw):
    """C of a pair, each kind against its like run, and each kind alone; plus is too light"""
    q = real(foot, r, **kw); a, b = q['X'], q['C']; w = np.array([a['e'] ** -2, b['e'] ** -2]); w /= w.sum(); dx, dc = a['k'] - kx, b['k'] - kc
    return (w[0] * dx + w[1] * dc) / np.sqrt((w[0] * a['e']) ** 2 + (w[1] * b['e']) ** 2), dx / a['e'], dc / b['e']
START = {k: [r['seed'] for r in json.load(open(os.path.join(ME, f'starts_{k}.json'))) if r['taken']] for k in 'XC' if os.path.exists(os.path.join(ME, f'starts_{k}.json'))}
NV = int(open(os.path.join(ME, 'votes_per_kind.txt')).read()) if os.path.exists(os.path.join(ME, 'votes_per_kind.txt')) else 2      # set by amendment A1, before the vote
def load(kind, i, foot, rd='N'): s = START[kind][i]; p = os.path.join(DATA, f'ctrl_{kind}_{s}.npz' if foot is None else f'{kind}_{s}_{foot}_{rd}.npz'); return np.load(p) if os.path.exists(p) else None
def heaviest(o):
    n = int(o['nc']); x, m = o['x'][:n].astype(float), o['m'][:n]; q = m < 1.5 * m[0]; t = KD(x[q]); c = x[q]; w = t.query_ball_point(c, 100., return_length=True, workers=2) * m[0]; u = KD(x[~q]); j = u.query_ball_point(c, 100.); return float((w + np.array([m[~q][k].sum() for k in j])).max())
READ = dict(main=dict(), centre=dict(at='body'), light=dict(mtot=.8), last=dict(win=21))
NAME = dict(centre='the body as centre at 100 kpc', light='measured masses 20 per cent lower', last='the last 1 billion years')
def ks(L, foot, r, at='dens', win=41, **_): return [kval(o, foot, r, at if r == 100. else 'body', win) for o in L]
def grade(k, kc, foot, hv, clean=True, mtot=1., **_):
    """k, kc: {kind: [[k100, k300] of each start]}, runs and controls. The word and what it stands on"""
    kw = {} if mtot == 1. else dict(mtot=mtot); av = lambda z, j: [np.mean([s[j] for s in z[g]]) for g in 'XC']; C1, C3 = Cof(foot, *av(k, 0), **kw), Cof(foot, *av(k, 1), 300., **kw); D1, D3 = Cof(foot, *av(kc, 0), **kw), Cof(foot, *av(kc, 1), 300., **kw)
    ok = [abs(c[0]) <= 3 or abs(c[0]) <= abs(d[0]) + .5 for c, d in ((C1, D1), (C3, D3))]; best = min((Cof(foot, a[0], b[0], **kw) for a in k['X'] for b in k['C']), key=lambda c: abs(c[0]))
    if not clean: w = 'NOT EVALUABLE'
    elif all(ok): w = 'LUMPY CLUSTERS COME OUT'
    elif best[0] >= 5 and min(best[1:]) >= 3 and hv < 4.: w = 'THEY DO NOT'
    else: w = 'IN DOUBT'
    side = '' if w != 'IN DOUBT' else ', ' + ' and '.join(f"{'too light' if c[0] > 0 else 'too heavy'} at {r} kpc" for c, g, r in ((C1, ok[0], 100), (C3, ok[1], 300)) if not g)
    return w, side, C1, C3, D1, D3, best
fm = lambda c: f'{c[0]:+.2f} (X-COP {c[1]:+.2f}, CLASH {c[2]:+.2f})'
def tell(tag, g): say(f'  {tag}: {g[0]}{g[1]} | C at 100 kpc {fm(g[2])}, control {fm(g[4])} | C at 300 kpc {fm(g[3])}, control {fm(g[5])} | kindest pair {fm(g[6])}')
def pack(R, foot, rw): return {g: [list(z) for z in zip(ks(R[g], foot, 100., **rw), ks(R[g], foot, 300., **rw))] for g in 'XC'}
if TEST:
    for foot in A0:
        q1, q3 = real(foot), real(foot, 300.); say(f"{foot}: real clusters, k at 100 kpc X-COP {q1['X']['k']:.3f} +- {q1['X']['e']:.3f}, CLASH {q1['C']['k']:.3f} +- {q1['C']['e']:.3f}; at 300 kpc {q3['X']['k']:.3f} +- {q3['X']['e']:.3f}, {q3['C']['k']:.3f} +- {q3['C']['e']:.3f}")
        t = lambda d1, d3: {g: [[q1[g]['k'] + d1, q3[g]['k'] + d3]] for g in 'XC'}; z = {g: [[0., 0.]] for g in 'XC'}; good = t(0, 0); L = []
        for nm, k, hv, want in (('laid by hand, as the real ones', good, 9., 'LUMPY CLUSTERS COME OUT'), ('calm charge at rest everywhere', z, 3., 'THEY DO NOT'), ('the same, but one place holds 5e12', z, 5., 'IN DOUBT'), ('1.2 too much in ln at 100 kpc', t(1.2, 0), 9., 'IN DOUBT'), ('0.75 too little in ln at 100 kpc', t(-.75, 0), 9., 'IN DOUBT')): g = grade(k, good, foot, hv); tell(nm, g); L.append(g[0] == want)
        say(f"  {'PASS' if all(L) else 'MISS'}: five words as laid; calm charge at rest reads {grade(z, good, foot, 3.)[2][0]:+.2f} (LCL1's page: +9.4 canonical, +8.7 alt)")
        ks_ = [g for g in 'XC' if START.get(g) and load(g, 0, None) is not None]
        for g in ks_: o = load(g, 0, None); say(f"  my control {g} {START[g][0]} alone: k at 100 kpc {kval(o, foot):+.3f}, at 300 kpc round the body {kval(o, foot, 300., 'body'):+.3f}; heaviest place {heaviest(o):.1f}e12")
        if all(len(START.get(g, [])) >= NV and all(load(g, i, None) is not None for i in range(NV)) for g in 'XC'): c = pack({g: [load(g, i, None) for i in range(NV)] for g in 'XC'}, foot, {}); tell('my control read as a run', grade(c, c, foot, 9.))
    say(END); sys.exit()
for foot in A0:
    say(f'==== {foot} ====' + (' no speed limit in these runs' if foot == 'alt' else '')); CT = {g: [load(g, i, None) for i in range(NV)] for g in 'XC'}; R = {g: [load(g, i, foot) for i in range(NV)] for g in 'XC'}
    if any(o is None for g in 'XC' for o in CT[g] + R[g]): say('  the vote is not complete; nothing is read'); continue
    clean = all(bool(o['clean']) for g in 'XC' for o in R[g]); hv = max(heaviest(o) for g in 'XC' for o in R[g]); W = {n: grade(pack(R, foot, rw), pack(CT, foot, rw), foot, hv, clean, **rw) for n, rw in READ.items()}; g = W['main']; word, turn = g[0] + g[1], [NAME[n] for n in NAME if W[n][0] != g[0]]
    ctl = abs(g[4][0]) <= 3
    J = {k: [load(k, 0, foot, 'J')] for k in 'XC'}
    if all(J[k][0] is not None for k in 'XC'):
        f1 = lambda L: {k: L[k][:1] for k in 'XC'}; gj, gn = grade(pack(J, foot, {}), pack(f1(CT), foot, {}), foot, max(heaviest(J[k][0]) for k in 'XC'), all(bool(J[k][0]['clean']) for k in 'XC')), grade(pack(f1(R), foot, {}), pack(f1(CT), foot, {}), foot, hv, clean)
        if gj[0] != gn[0]: turn.append('reading J')
    else: gj = None
    say(f"WORD {foot}: {word if ctl else 'NOT EVALUABLE, my control is itself too far off at 100 kpc'}{' | FRAGILE: ' + '; '.join(turn) if turn else ' | no row turns it'}{'' if gj else ' (reading J not run)'}{'' if abs(g[5][0]) <= 3 else ' | the control is too far off at 300 kpc: that radius cannot judge'}")
    tell('the vote', g); [tell(NAME[n], W[n]) for n in NAME]; say(f'  most cold mass within 100 kpc anywhere at the end: {hv:.1f}e12 Msun')
    if gj: tell('reading J, first starts', gj); tell('reading N, the same starts', gn)
    for rd in 'NJ':
        for k in 'XC':
            for i in range(NV if rd == 'N' else 1):
                o = load(k, i, foot, rd)
                if o is None: continue
                c = CT[k][i]; a = o['dens'][-41:]; fr = (a[:, 1] / a[:, :2].sum(1)).mean(0); j = list(RD).index(100.); m = (o['body'][-1][:3].sum(0))[len(RD):]; d = m / (4 * np.pi / 3 * RF ** 3) / (RC * (H(TAB[k][0]) / H0) ** 2); w = np.where(d > 200)[0]; ex = o['ex']; b = o['brk']
                say(f"  {k} {START[k][i]} {rd}: k round the densest place at 50 to 1000 kpc {' '.join('%+.2f' % kval(o, foot, r) for r in RD)}; round the body {' '.join('%+.2f' % kval(o, foot, r, 'body') for r in RD)}; control {' '.join('%+.2f' % kval(c, foot, r) for r in RD)}\n      free share at 100, 300, 1000 kpc {fr[1]:.2f} {fr[4]:.2f} {fr[6]:.2f}; of the calm charge inside 100 kpc {(o['small'][-41:] / np.maximum(a[:, 0, j], 1e-30)).mean():.2f} is of small halos; body {float(o['share']):.2f}, control {float(c['share']):.2f}; M200 {m[w[-1]] if len(w) else 0:.0f}e12; off the body {o['off'][-41:].mean():.0f} kpc; tries {int(o['tries'])}, heavy points in 100 kpc {heavy(o):.3f}\n      touches {o['led'][0]:.0f}, of them between halos {ex[2]:.0f}, barred {ex[3]:.0f}; broken {ex[0]:.0f}, of them settled before and moving {b[:, 2].sum():.0f}; settled spared {ex[1]:.0f}; net push {o['net'][-41:].mean():.4f}")
say(END)
