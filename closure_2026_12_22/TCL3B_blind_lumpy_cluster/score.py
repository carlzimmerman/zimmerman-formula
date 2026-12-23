"""TCL3 blind: words. python3 -B score.py -> score.out. Statistic and rows written before any run with a push was read. Added after
that: the control line's own verdict, the k_run at which SHUT ends, the coarse runs, and 50 kpc moved from the rows to 'printed only' as the page asks.
Real clusters and the statistic: functions one, real, stat copied from the earlier blind program TCL2B score.py (its loaders: tcl1b.py).
Only an X-COP like run exists here, so CLASH is compared with it too. Kindest seed = mildest word, then lowest C.
k_run = ln(mean over the last 2 Gyr of K/K_law(b)). SHUT: C >= 5, each method alone >= 3, 9 of 12 and 12 of 16 clusters above by 2 own errors."""
import zlib; from nb import *
sys.path.insert(0, os.path.join(HERE, '..', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T; from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
OUT = open(os.path.join(HERE, 'score.out'), 'w')
def say(s=''): print(s); OUT.write(s + '\n')
trim = lambda K: np.where(np.asarray(K) > 0, K, FLOOR)
def one(meth, n, r, a0, mstar=1., mtot=1.):
    z = np.random.default_rng(zlib.crc32(n.encode()) + 12).standard_normal((3, NDRAW))
    if meth == 'X':
        m, em, gas, eg, st = T.xcop_parts(n, r); st = st * mstar; g0, gb0 = acc(m * mtot, r), acc(gas + st, r)
        g = np.maximum(acc((m + em * z[0]) * mtot, r), 1e-14); gb = np.maximum(acc(np.maximum(gas + eg * z[1], 0) + st * np.maximum(1 + .3 * z[2], 0), r), 1e-16)
    else:
        t = CL[n]; v = [np.interp(np.log(r), np.log(t[:, 0]), t[:, j], left=np.nan, right=np.nan) for j in range(1, 5)]
        g0, gb0 = 10 ** v[1] * mtot, 10 ** v[0] * mstar; g, gb = g0 * 10 ** (v[3] * z[0]), gb0 * 10 ** (v[2] * z[1])
    if not np.isfinite(g0 + gb0): return None
    K, Kd = (g0 - gb0) / a0, (g - gb) / a0; K1 = float(trim(K)); return np.log(K1 / Klaw(gb0 / a0)), np.log(trim(Kd) / Klaw(gb / a0)).std(), (K + gb0 / a0) / K1
CACHE = {}
def real(foot, r=100., common=.2, **kw):
    key = (foot, r, common, tuple(kw.items()))
    if key not in CACHE:
        q = {}
        for meth, names in (('X', XC), ('C', list(CL))):
            t = np.array([x for x in (one(meth, n, r, FOOT[foot], **kw) for n in names) if x is not None]); own, com = np.sqrt((t[:, 1] ** 2).sum()) / len(t), common * t[:, 2].mean(); q[meth] = dict(N=len(t), k=t[:, 0].mean(), own=own, com=com, e=np.hypot(own, com), t=t)
        CACHE[key] = q
    return CACHE[key]
def stat(foot, k, r=100., shared=False, **kw):
    q = real(foot, r, **kw); a, b = q['X'], q['C']; w = np.array([a['e'] ** -2, b['e'] ** -2]); w /= w.sum(); ca, cb = w[0] * a['com'], w[1] * b['com']
    e = np.sqrt((w[0] * a['own']) ** 2 + (w[1] * b['own']) ** 2 + ((ca + cb) ** 2 if shared else ca ** 2 + cb ** 2)); dx, dc = a['k'] - k, b['k'] - k; C = (w[0] * dx + w[1] * dc) / e
    nx, nc = [int((s['t'][:, 0] - k > 2 * s['t'][:, 1]).sum()) for s in (a, b)]; ok = min(dx / a['e'], dc / b['e']) >= 3 and nx >= .75 * a['N'] and nc >= .75 * b['N']
    return 'SHUT' if C >= 5 and ok else 'WINDOW' if C < 3 else 'CANNOT TELL', C, dx / a['e'], dc / b['e'], nx, a['N'], nc, b['N']
ORDER = {'WINDOW': 0, 'CANNOT TELL': 1, 'SHUT': 2}; nR = len(RAD); t1 = age(ZOBS)
class Case:
    def __init__(s, tag, foot):
        d = np.load(os.path.join(EXT, tag + '.npz')); o = d['o']; a0 = A0[foot]; s.t = o[:, 0]; n = nR + 60; s.R = np.r_[RAD, d['fine']]; c, b = o[:, 1:1 + n], o[:, 1 + n:1 + 2 * n]; s.c, s.b = c, b
        f = G / (a0 * s.R ** 2); s.q = c * f / Klaw(b * f); s.K = c * f; s.q2 = o[:, 1 + 2 * n:1 + 2 * n + nR] * f[:nR] / Klaw(b[:, :nR] * f[:nR]); s.mb, s.off, s.sp, s.hv = o[:, 1 + 2 * n + nR:5 + 2 * n + nR].T; s.last = s.t >= t1 - 2 - 1e-6; s.tag = tag
    def k(s, r=100., peak=False, win=2.):
        i = list(RAD).index(r); return float(np.log(max((s.q2 if peak else s.q)[s.t >= t1 - win - 1e-6, i].mean(), 1e-3)))
    def m200(s):
        m = (s.c + s.b)[-1, nR:]; r = s.R[nR:]; d = m / (4 * np.pi / 3 * r ** 3) / (RC * (H(ZOBS) / H0) ** 2); i = np.where(d > 200)[0]; return m[i[-1]] if len(i) else 0.
have = lambda t: os.path.exists(os.path.join(EXT, t + '.npz')); SEEDS = [s for s in (101, 202) if have(f's{s}_ctrl')]
ROWS = [(f'{r:.0f} kpc', dict(r=r), {}) for r in (150., 200., 300.)] + [('masses 20% lower', dict(mtot=.8), {}), ('stars x2', dict(mstar=2.), {}), ('common 0.3', dict(common=.3), {}), ('one shared error', dict(shared=True), {}), ('densest cold place as centre', {}, dict(peak=True)), ('last 1 Gyr', {}, dict(win=1.))]
fmt = lambda v: ' '.join(f'{x:6.2f}' for x in v)
say('TCL3 blind. k_run at ' + ' '.join(f'{r:.0f}' for r in RAD) + ' kpc, X-COP like clusters only')
for foot in A0:
    q = real(foot); say(f"\n==== {foot} ====\nreal at 100 kpc: X-COP {q['X']['k']:.3f} +- {q['X']['e']:.3f}, CLASH {q['C']['k']:.3f} +- {q['C']['e']:.3f}; C at k_run 0: {stat(foot, 0.)[1]:.2f}"); lane = []
    for tau in ('ctrl', '0', '2'):
        cs = [Case(f's{s}_' + ('ctrl' if tau == 'ctrl' else f'{foot}_{tau}'), foot) for s in SEEDS if have(f's{s}_' + ('ctrl' if tau == 'ctrl' else f'{foot}_{tau}'))]; nm = {'ctrl': 'CONTROL', '0': 'tau none', '2': 'tau 2 Gyr'}[tau]
        for c in cs:
            v = stat(foot, c.k()); i = list(RAD).index(100.); L = c.last
            say(f"{nm} {c.tag}: k_run {fmt([c.k(r) for r in RAD])} | C {v[1]:.2f} {v[0]} (alone {v[2]:.2f} / {v[3]:.2f}, clusters {v[4]}/{v[5]}, {v[6]}/{v[7]}) | K/K_law at 100 kpc in the last 2 Gyr {c.q[L, i].min():.2f} to {c.q[L, i].max():.2f}, since z 2 up to {c.q[:, i].max():.2f}; largest at 100 to 1000 kpc {c.q[L][:, 1:nR].max():.2f} | about the densest cold place {c.k(peak=True):.2f} ({np.median(c.off[L]):.0f} kpc off) | M200 {c.m200():.0f}e12, body {c.mb[-1] / MT:.2f} M_t, cold in 100 kpc {c.c[-1, i]:.2f}, in 1 Mpc {c.c[L][0, nR - 1]:.0f} -> {c.c[-1, nR - 1]:.0f}, cold speed inside 200 kpc {c.sp[-1]:.0f} km/s, heavy {c.hv.max():.0f}")
        if tau == 'ctrl':
            a = [abs(stat(foot, c.k())[1]) < 3 for c in cs]; b = [c.k() >= 1 for c in cs]; a2 = [abs(stat(foot, c.k(peak=True))[1]) < 3 for c in cs]; b2 = [c.k(peak=True) >= 1 for c in cs]
            say(f"CONTROL LINE {foot}, round the body as the page asks: C within 3 for {sum(a)} of {len(a)} starts (needs 1), 1 or more in ln above the law for {sum(b)} of {len(b)} (needs all): {'PASS' if any(a) and all(b) else 'NOT MET: NOT EVALUABLE by the letter of the page'}. Round the densest cold place (a row): {sum(a2)} and {sum(b2)}: {'PASS' if any(a2) and all(b2) else 'NOT MET'}; C {', '.join(f'{stat(foot, c.k(peak=True))[1]:.2f}' for c in cs)}")
            u = np.linspace(-1, 3, 4001); say(f"k_run at 100 kpc at which SHUT ends: {u[np.argmax([stat(foot, y)[0] != 'SHUT' for y in u])]:.2f}; WINDOW begins: {u[np.argmax([stat(foot, y)[0] == 'WINDOW' for y in u])]:.2f}")
        if tau == 'ctrl' or not cs: continue
        w = min(((stat(foot, c.k()), c) for c in cs), key=lambda x: (ORDER[x[0][0]], x[0][1])); turn = []; txt = []
        for n_, kw, ck in ROWS:
            u = min((stat(foot, c.k(kw.get('r', 100.), **ck), **kw) for c in cs), key=lambda x: (ORDER[x[0]], x[1])); txt.append(f'{n_} {u[1]:.2f}')
            if u[0] != w[0][0]: turn.append(f'{n_} -> {u[0]}')
        v = min((stat(foot, c.k(50.), 50.) for c in cs), key=lambda x: (ORDER[x[0]], x[1])); txt.append(f'50 kpc, printed only: {v[1]:.2f} {v[0]}'); i = list(RAD).index(100.); pk = max(np.log(c.q[c.last, i].max()) for c in cs); txt.append(f'kindest single time {stat(foot, pk)[1]:.2f} ({stat(foot, pk)[0]}, one kind only, not a row)')
        lane.append(w[0][0]); say(f"WORD {foot} {nm}: {w[0][0]}, C {w[0][1]:.2f} ({w[1].tag}){'; turned by ' + '; '.join(turn) if turn else '; no row turns it'}\n    rows: " + ', '.join(txt))
    if lane: say(f"LANE WORD {foot}: {'SHUT FOR LUMPY CLUSTERS TOO' if all(x == 'SHUT' for x in lane) else 'LEFT OPEN'} {lane}")
say('\nCoarser points (80^3 places of 4.1e10, softening 28 kpc, same waves), no vote, canonical: k_run')
for t in ('ctrl', 'canonical_0', 'canonical_2'):
    for x in ('', '_N80_e28_dt0.01', '_N80_e28_dt0.005'):
        if have(f's101_{t}{x}'): c = Case(f's101_{t}{x}', 'canonical'); say(f"  {c.tag:36s} {fmt([c.k(r) for r in RAD])} | round the densest cold place, 100 kpc {c.k(peak=True):.2f} ({np.median(c.off[c.last]):.0f} kpc off)")
say('\nTCL3 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); OUT.close()
