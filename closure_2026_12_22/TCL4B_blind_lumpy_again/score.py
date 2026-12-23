"""TCL4 blind: words. python3 -B score.py -> score.out. Written before any full run was read.
The statistic (functions one, real, stat) is taken word for word out of TCL3B's score.py, between its lines 'trim =' and 'ORDER ='. Both methods are compared with the X-COP like run.
k_run = ln(mean over the last 2 Gyr of K/K_law(b)) round the densest cold place, b from the ordinary mass there with the body where it stands."""
import zlib; from lib import *
sys.path.insert(0, os.path.join(ME, '..', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T; from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
Klaw = nb.Klaw; src = open(os.path.join(ME, '..', 'TCL3B_blind_lumpy_cluster', 'score.py')).read(); exec(src[src.index('trim ='):src.index('ORDER =')])
OUT = open(os.path.join(ME, 'score.out'), 'w')
def say(s=''): print(s); OUT.write(s + '\n')
nA = len(RALL); nR = len(RAD); t1 = nb.age(nb.ZOBS); fmt = lambda v: ' '.join(f'{x:6.2f}' for x in v)
class Case:
    def __init__(s, tag, foot):
        o = np.load(os.path.join(DATA, tag + '.npz'))['o']; f = G / (A0[foot] * RALL ** 2); s.t = o[:, 0]; s.tag = tag
        c, b, cb, bb = [o[:, 1 + i * nA:1 + (i + 1) * nA] for i in range(4)]; s.c, s.b = c, b; s.q = c * f / Klaw(b * f); s.qb = cb * f / Klaw(bb * f)
        s.mb, s.off, s.n, s.hv = o[:, 1 + 4 * nA:5 + 4 * nA].T; s.last = s.t >= t1 - 2 - 1e-6
    def k(s, r=100., body=False, win=2.): return float(np.log(max((s.qb if body else s.q)[s.t >= t1 - win - 1e-6, list(RAD).index(r)].mean(), 1e-3)))
    def m200(s): m = (s.c + s.b)[-1, nR:]; d = m / (4 * np.pi / 3 * FINE ** 3) / (RC * (nb.H(nb.ZOBS) / H0) ** 2); i = np.where(d > 200)[0]; return m[i[-1]] if len(i) else 0.
have = lambda t: os.path.exists(os.path.join(DATA, t + '.npz')); import glob, re
def tag_of(sd, c): w = [t for t in (f's{sd}_{c}_full_w2', f's{sd}_{c}_full_w1', f's{sd}_{c}_full') if have(t)]; return w[0] if w else None
SEEDS = sorted({int(re.search(r's(\d+)_', os.path.basename(p))[1]) for p in glob.glob(os.path.join(DATA, 's*_ctrl_full*.npz'))})
ROWS = [(f'body as centre, {r:.0f} kpc', dict(r=r), dict(body=True)) for r in (100., 150., 200., 300.)] + [('masses 20% lower', dict(mtot=.8), {}), ('stars twice', dict(mstar=2.), {}), ('common error 0.3', dict(common=.3), {}), ('one shared error', dict(shared=True), {}), ('last 1 Gyr', {}, dict(win=1.))]
def line(nm, c, foot):
    v = stat(foot, c.k()); i = 1; L = c.last
    say(f"{nm} [{c.tag}]\n    k_run {fmt([c.k(r) for r in RAD])} | C {v[1]:.2f} {v[0]} (X-COP alone {v[2]:.2f}, CLASH alone {v[3]:.2f}; clusters above {v[4]}/{v[5]}, {v[6]}/{v[7]})\n    round the body {fmt([c.k(r, body=True) for r in RAD])}; body {np.median(c.off[L]):.0f} kpc off (up to {c.off[L].max():.0f}); body {c.mb[-1] / MT:.2f} M_t; M200 {c.m200():.0f}e12"
        f"\n    K/K_law at 100 kpc, last 2 Gyr {c.q[L, i].min():.2f} to {c.q[L, i].max():.2f}, since z 2 up to {c.q[:, i].max():.2f}; largest at 100 to 1000 kpc {c.q[L][:, 1:nR].max():.2f}; cold points in 100 kpc {c.n[L].min():.0f} to {c.n[L].max():.0f}, at the end {c.n[-1]:.0f}; share in heavy points at the end {c.hv[-1]:.4f}, last 2 Gyr up to {c.hv[L].max():.4f}{'' if c.hv[-1] < .02 else ' MISSES THE 2 PER CENT LINE'}")
    return v
say('TCL4 blind. X-COP like. k_run at ' + ' '.join(f'{r:.0f}' for r in RAD) + ' kpc round the densest cold place')
for foot in A0:
    q = real(foot); u = np.linspace(-1, 3, 4001); w = [stat(foot, y)[0] for y in u]
    say(f"\n==== {foot} ====\nreal clusters at 100 kpc: X-COP {q['X']['k']:.3f} +- {q['X']['e']:.3f}, CLASH {q['C']['k']:.3f} +- {q['C']['e']:.3f}; SHUT ends at k_run {u[np.argmax([x != 'SHUT' for x in w])]:.2f}, WINDOW begins at {u[np.argmax([x == 'WINDOW' for x in w])]:.2f}; check with TCL3B: C at k_run 0.06 = {stat(foot, .06)[1]:.2f}")
    for sd in SEEDS:
        c = Case(tag_of(sd, 'ctrl'), foot); v = line(f'CONTROL seed {sd}', c, foot); m = c.mb[-1] / MT; both = [Case(c.tag, f).k() for f in A0]
        say(f"    the seed {'COUNTS' if min(both) >= 1 and .6 <= m <= 1.6 else 'DOES NOT COUNT'}: k_run {both[0]:.2f} / {both[1]:.2f} (needs 1 on both), body {m:.2f} (needs 0.6 to 1.6); C within 3: {'yes' if abs(v[1]) < 3 else 'NO'}; sabotage, a control read as a run: {v[0]}, {'as it must not be SHUT, PASS' if v[0] != 'SHUT' else 'FAIL'}")
        for tau, nm in (('0', 'no loss'), ('2', 'loss time 2 Gyr')):
            t = tag_of(sd, f'{foot}_{tau}')
            if not t: continue
            c = Case(t, foot); v = line(f'{foot}, {nm}, seed {sd}', c, foot); tx, turn = [], []
            for n_, kw, ck in ROWS:
                z = stat(foot, c.k(kw.get('r', 100.), **ck), **kw); tx.append(f'{n_} {z[1]:.2f} {z[0]}'); turn += [f'{n_} -> {z[0]}'] if z[0] != v[0] else []
            pk = np.log(c.q[c.last, 1].max()); z = stat(foot, pk); pr = [f'{r:.0f} kpc {stat(foot, c.k(r), r)[1]:.2f} {stat(foot, c.k(r), r)[0]}' for r in (50., 150., 200., 300.)]
            say(f"  WORD {foot}, {nm}: {v[0]}, C {v[1]:.2f}; {'FRAGILE, turned by ' + '; '.join(turn) if turn else 'no row turns it'}\n    rows: " + '; '.join(tx) + f"\n    kindest single time (this kind only, so not a full row) {z[1]:.2f} {z[0]}; printed only, round the densest cold place: " + '; '.join(pr))
say('\nTCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); OUT.close()
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
