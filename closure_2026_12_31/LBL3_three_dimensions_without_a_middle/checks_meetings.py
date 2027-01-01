# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3, known answers for the meetings. The rules are written here a second time, straight from LAW.md and RULES.md, one bit after the other,
   and fed with the same bits as the program. Then drawn partners: shares and outcomes against numbers drawn here.   python3 -B checks_meetings.py"""
import numpy as np, subprocess, os
import bodies as B
DATA = os.path.join('..', '..', '_external_data', 'lbl3'); D0, Y0 = B.D0, 0.005686
G_, C_, X_ = 1, 2, 3
rng = np.random.default_rng(5)
def cases(n, mode, ic):
    q = np.zeros((n, 64)); q[:, 0] = mode
    scale = rng.choice([60, 200, 450, 800], n)
    base = rng.normal(0, 1, (n, 3)) * rng.choice([50, 400, 900], n)[:, None]
    for a in range(2):
        z = q[:, 4 + 24 * a: 4 + 24 * a + 24]
        z[:, 0] = rng.choice([G_, C_, X_], n, p=[.5, .25, .25])
        z[:, 1:4] = base + rng.normal(0, 1, (n, 3)) * scale[:, None] / 1.5
        z[:, 4] = rng.uniform(0, 1.5e5, n); z[:, 5] = rng.uniform(0, .12, n); z[:, 6] = rng.uniform(0, 1.8e5, n)
        z[:, 7] = rng.choice([0, 1], n) * rng.uniform(0, 4e5, n); z[:, 8] = rng.uniform(5e4, 5e5, n); z[:, 9] = rng.uniform(0, .12, n)
        z[:, 10] = rng.uniform(0, 4e5, n); z[:, 11] = rng.choice([0, .2, 1], n) * rng.uniform(0, 1.8e6, n)
        z[:, 12:15] = base * rng.choice([1, 1, .05], n)[:, None] + rng.normal(0, 20, (n, 3)); z[:, 15] = rng.uniform(0, 3 * Y0, n)
        z[:, 16] = rng.uniform(50, 400, n); z[:, 17] = rng.uniform(100, 900, n); z[:, 18] = rng.uniform(150, 1200, n); z[:, 19] = rng.random(n) < .7
    return q
class Bit:
    def __init__(s, z):
        s.k = int(z[0]); s.v = z[1:4].copy(); s.P = {1: z[4], 2: z[8]}; s.D = {1: z[5], 2: z[9]}; s.Y = {1: z[6], 2: z[10]}; s.W = {1: z[7], 2: z[11]}
        s.u = {1: z[12:15], 2: np.zeros(3)}; s.s = z[15]; s.vr = {1: z[16], 2: z[17]}; s.way = z[19] > 0; s.R = z[18]
    def H(s, k): return s.Y[k] - s.W[k]
class Law:
    def __init__(s, reach, way): s.reach, s.way = reach, way
    def out(s, b): return (s.reach and b.s < Y0) or (s.way and not b.way)          # rules 7 and 8
    def holds(s, k, b):                                                          # rule 1
        if k == 1 and s.out(b): return False
        w = np.linalg.norm(b.v - b.u[k]); c = 1 if b.k == k else 0
        return w * w / 2 + c * b.H(k) < b.P[k]
    def home(s, b):                                                              # rule 2
        if b.k != X_:
            o = 3 - b.k
            return b.k if s.holds(b.k, b) else o if s.holds(o, b) else None
        h = [k for k in (1, 2) if s.holds(k, b)]
        return min(h, key=lambda k: np.linalg.norm(b.v - b.u[k])) if h else None
    def open(s, b): return np.linalg.norm(b.u[1] - b.u[2]) <= min(b.vr[1], b.vr[2]) / 6   # rule 3
    def may(s, b, k): return s.home(b) == k or (b.k != X_ and s.open(b) and s.holds(k, b))  # rule 4
    def rests(s, b): return np.linalg.norm(b.v - b.u[b.k]) <= b.vr[b.k] / 6      # rule 5
    def leaves(s, b): return b.k != X_ and ((b.k == 1 and s.out(b)) or (not s.holds(b.k, b) and b.D[b.k] < D0 / 2))  # rule 6, 7, 8
    def pair(s, a, b):
        w2 = ((a.v - b.v) ** 2).sum(); w = np.sqrt(w2); new = w2; was = (a.k, b.k); la, lb = s.leaves(a), s.leaves(b); dH = 0.
        if a.k == X_ and b.k == X_: pass
        elif X_ in was:
            x, c = (a, b) if a.k == X_ else (b, a); k = c.k
            if w < 375 and s.home(x) == k:
                r = (.85 * w) ** 2 - 4 * max(x.H(k), 0)
                if r >= 0: new = r; dH += x.H(k); x.k = k
        elif w < 750:
            other = a.k != b.k
            if other and (s.rests(a) or s.rests(b)) and not s.open(a): pass
            elif w2 < .2 * (a.Y[a.k] + b.Y[b.k]) / 2: pass
            else:
                new = (.85 * w) ** 2
                if other:
                    fa, fb = a.H(b.k) - a.H(a.k), b.H(a.k) - b.H(b.k)
                    g, f, k = (a, fa, b.k) if fa <= fb else (b, fb, a.k)
                    if f < 0 and s.may(g, k): g.k = k; dH += f
        else:
            mv = [q for q in (a, b) if not s.rests(q)]; cost = sum(max(-q.H(q.k), 0) for q in mv)
            if mv and w2 / 4 >= cost:
                new = w2 - 4 * cost
                for q in mv: dH -= q.H(q.k); q.k = X_
        for q, k0, l in ((a, was[0], la), (b, was[1], lb)):
            if l and q.k == k0:
                r = new - 4 * max(-q.H(k0), 0)
                if r >= 0: new = r; dH -= q.H(k0); q.k = X_
        m, d = (a.v + b.v) / 2, (a.v - b.v) / w * np.sqrt(new); a.v, b.v = m + d / 2, m - d / 2
        return w2, new, dH
    def cluster(s, a, kind, vp, moves):      # kind 0 loose, 1 C, 2 in another galaxy, 3 broken
        d = a.v - vp; w = np.linalg.norm(d); w2 = w * w; new = w2; k0 = a.k; l = s.leaves(a); dH = 0.
        if a.k == X_:
            if kind in (0, 1) and w < 375:
                h = s.home(a); k = h if kind == 0 else (2 if h == 2 else None)
                if k:
                    r = (.85 * w) ** 2 - 4 * max(a.H(k), 0)
                    if r >= 0: new = r; a.k = k; dH += a.H(k)
        elif kind == 3:
            if w < 375: new = (.85 * w) ** 2
        elif w < 750:
            if kind == 0 or (kind == 1 and a.k == C_) or (not s.rests(a) and moves):
                yp = a.Y[2] if kind < 2 else a.Y[a.k]
                if w2 >= .2 * (a.Y[a.k] + yp) / 2:
                    new = (.85 * w) ** 2
                    if a.k == G_ and kind == 1 and a.H(2) < a.H(1) and s.may(a, 2): dH += a.H(2) - a.H(1); a.k = C_
        elif not s.rests(a):
            c = max(-a.H(a.k), 0)
            if kind == 1 and moves: tot = np.inf
            elif kind == 2 and moves: tot = 2 * c
            else: tot = c
            if w2 / 4 >= tot: new = w2 - 4 * tot; dH -= a.H(a.k); a.k = X_
        if l and a.k == k0:
            r = new - 4 * max(-a.H(k0), 0)
            if r >= 0: new = r; dH -= a.H(k0); a.k = X_
        a.v = a.v + d / w * (np.sqrt(new) - w) / 2
        return w2, new, dH
def run(q, reach, way, cs, ms, ic):
    f = os.path.join(DATA, 'meet'); np.concatenate([[len(q), reach + 2 * way, cs, ms], q.ravel()]).tofile(f + '.in')
    subprocess.run([os.path.join(DATA, 'lbl3'), 'ic=' + ic, 'cl=' + os.path.join(DATA, 'cluster.tab'), 'test=meet', 'out=' + f], check=True, capture_output=True)
    return np.fromfile(f + '.out').reshape(-1, 16)
if __name__ == '__main__':
    ic = os.path.join(DATA, 'ic_3e10_10000_1.bin'); bad = 0; tot = 0; worst = 0; books = 0; mom = 0; cool = 0; kinds = {}
    for reach, way in ((0, 0), (1, 0), (0, 1)):
        L = Law(reach, way)
        for mode in (0, 1):
            n = 40000; q = cases(n, mode, ic)
            if mode == 1: q[:, 60] = rng.integers(0, 4, n); q[:, 1:4] = q[:, 5:8] + rng.normal(0, 1, (n, 3)) * rng.choice([60, 200, 450, 800], n)[:, None] / 1.5
            r = run(q, reach, way, .8, .5, ic)
            for i in range(n):
                a, b = Bit(q[i, 4:28]), Bit(q[i, 28:52]); v0, w0, k0, k1 = a.v.copy(), b.v.copy(), a.k, b.k
                if mode == 0: w2, new, dH = L.pair(a, b)
                else: w2, new, dH = L.cluster(a, int(q[i, 60]), q[i, 1:4], r[i, 12] > 0)
                same = r[i, 0] == a.k and (mode == 1 or r[i, 4] == b.k) and np.abs(r[i, 1:4] - a.v).max() < 1e-6 * 1e3 and (mode == 1 or np.abs(r[i, 5:8] - b.v).max() < 1e-3)
                tot += 1; bad += not same; key = (mode, k0, k1 if mode == 0 else int(q[i, 60]), a.k, b.k if mode == 0 else 0); kinds[key] = kinds.get(key, 0) + 1
                # motion + height + lost warmth = 0, from the program's own speeds and labels
                va, vb = r[i, 1:4], r[i, 5:8]
                if mode == 0:
                    dK = .5 * ((va ** 2).sum() + (vb ** 2).sum() - (v0 ** 2).sum() - (w0 ** 2).sum()); mom = max(mom, np.abs(va + vb - v0 - w0).max())
                else:
                    vp = q[i, 1:4]; vp2 = vp - (va - v0); dK = .5 * ((va ** 2).sum() + (vp2 ** 2).sum() - (v0 ** 2).sum() - (vp ** 2).sum())
                books = max(books, abs(dK - r[i, 8]), abs(r[i, 9] - dH), abs(r[i, 8] + r[i, 9] + r[i, 10])); cool = min(cool, r[i, 10])
    print('MEET %d meetings, %d kinds of outcome, %d not the same as by the second hand; motion, height and warmth: worst sum %.1e (km/s)^2, least warmth %.1e; momentum of pairs kept to %.1e km/s' % (tot, len(kinds), bad, books, cool, mom))
    # drawn partners at 500 and 200 kpc: a broken bit, a moving and a resting calm one
    c = B.cluster(); out = []
    for R in (200., 500.):
        fl, fc = np.interp(R, B.LR, B.LP), np.interp(R, B.CR, B.CP); sg = np.interp(R, c['R'], c['sig']); vr = np.sqrt(np.interp(R, c['R'], c['g']) * R); cs, ms = .9, .6
        for name, st, sp in (('broken', X_, 250.), ('calm, moving', G_, 900.), ('calm, slow in the cluster', G_, 250.)):
            n = 60000; q = np.zeros((n, 64)); q[:, 0] = 2; z = q[:, 4:28]; z[:] = 0; z[:, 0] = st; z[:, 1] = sp
            z[:, 4:12] = [6e4, .1, 8e4, 2e5, 2.2e5, .11, 3e5, 1.5e6]; z[:, 12] = sp - 100; z[:, 15] = .1; z[:, 16] = 200; z[:, 17] = 700; z[:, 18] = R; z[:, 19] = 1; q[:, 28:52] = z
            r = run(q, 0, 0, cs, ms, ic); L = Law(0, 0); n2 = 60000; u = rng.random(n2); kd = np.where(u < fl, 0, np.where(u < fl + fc, 1, np.where(u < fl + fc + .18 * cs, 2, 3))); vp = rng.normal(0, 1, (n2, 3)) * sg * np.where(kd == 0, 1.25, 1)[:, None]
            mv = np.where(kd == 0, True, np.where(kd == 1, np.linalg.norm(vp, axis=1) > vr / 6, np.where(kd == 2, rng.random(n2) < ms, True))); e = np.zeros((n2, 2))
            for i in range(n2):
                a = Bit(z[0]); w2, new, dH = L.cluster(a, kd[i], vp[i], mv[i]); e[i] = a.k, abs(np.sqrt(new) - np.sqrt(w2)) > 1e-9
            w_ = np.abs(r[:, 1:4] - [sp, 0, 0]).max(1) > 1e-9
            for k, nm in ((1, 'G'), (2, 'C'), (3, 'X')):
                p, t = (r[:, 0] == k).mean(), (e[:, 0] == k).mean()
                if t > .002: out.append((R, name, 'ends as ' + nm, p, t))
            out.append((R, name, 'speed changed', w_.mean(), e[:, 1].mean()))
            for k in range(4): out.append((R, name, 'partner %d' % k, (r[:, 11] == k).mean(), [fl, fc, .18 * cs, 1 - fl - fc - .18 * cs][k])) if name == 'broken' else None
    w = 0
    for o in out:
        s = np.sqrt(o[4] * (1 - o[4]) * (2 / 60000)) / max(o[4], 1e-9); print('  R %.0f, %s, %s: %.4f, drawn here %.4f (%+.1f per cent; noise of the draw %.1f)' % (*o, 100 * (o[3] / o[4] - 1), 100 * s)); w = max(w, abs(o[3] / o[4] - 1) if s < .015 else 0)
    print('DRAWN worst %.2f per cent where the draw itself is good to 1.5' % (100 * w))
