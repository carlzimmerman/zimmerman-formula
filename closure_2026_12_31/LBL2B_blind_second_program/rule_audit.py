"""rule_audit.py : one round of touches by the C core on states taken from the falls; every touch is found again from
the change of speeds and every decision is made once more in plain Python from the written rules, with frames summed by numpy.
information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
import sys
from lbl2b import *

def H_of(S, x, k): return -S.at(x, 3 + k)[0]
def audit(S, X, V, m, lab, h, title, seed):
    L = S.L
    L.set_rules(0, 1); L.set_readings(0, 0, 0, 0); L.seed_rng(seed); S.load(X, V, m, lab); L.reset_counts(); L.forces()
    L.read_fields(); mids = S.mids()
    x, v, _, l = S.state()
    off = L.box_offset()
    f = {}
    calm = [l == 1, l == 2]
    for k in (0, 1):
        phi, a, b = S.at(x, k)
        f["P", k] = -phi + off * m[calm[k]].sum(); f["H", k] = H_of(S, x, k); f["D", k] = np.hypot(a, b) / A0; f["Y", k] = np.maximum(-S.at(x, 5 + k)[0], 0)
        f["r", k] = np.linalg.norm(x - [0, 0, mids[k]], axis=1)
    E = lambda D: 0.0 if D <= D0 else min((D - D0) / EPS, (np.sqrt((1 + EPS - D) ** 2 + 4 * EPS * D) - (1 + EPS - D)) / (2 * EPS))
    def frame(i, k):
        j = np.where(calm[k])[0]; j = j[j != i]
        w = m[j] * f["Y", k][j] / np.sqrt(((x[j] - x[i]) ** 2).sum(1) + 0.3 ** 2)
        return (w[:, None] * v[j]).sum(0) / w.sum()
    def at(i):
        u = [frame(i, 0), frame(i, 1)]; vc = [np.sqrt(f["r", k][i] * A0 * E(f["D", k][i])) for k in (0, 1)]
        return u, vc
    L.touches(h)
    _, v1, _, l1 = S.state(); c = S.counts()
    dv = v1 - v; mv = np.where(np.abs(dv).sum(1) > 0)[0]
    key = {}
    for i in mv: key.setdefault(tuple(np.round(np.abs(dv[i]), 7)), []).append(i)
    pairs = [q for q in key.values() if len(q) == 2]
    bad = []; n = dict(same=0, cross=0, over=0, letgo=0, fast=0, broken=0)
    norm = np.linalg.norm
    for i, j in pairs:
        w0 = norm(v[i] - v[j]); w1 = norm(v1[i] - v1[j]); keep = norm(v[i] + v[j] - v1[i] - v1[j]) < 1e-9
        want = [l[i], l[j]]; fac = 0.85
        if 3 in (l[i], l[j]):
            n["broken"] += 1; good = w0 < 375
        elif w0 >= 750:
            n["fast"] += 1
            cost = max(-f["H", l[i] - 1][i], 0) + max(-f["H", l[j] - 1][j], 0)
            good = w0 ** 2 / 4 >= cost; fac = np.sqrt(w0 ** 2 - 4 * cost) / w0; want = [3, 3]
        elif l[i] == l[j]:
            n["same"] += 1; good = True
        else:
            n["cross"] += 1
            T = {q: at(q) for q in (i, j)}
            rest = {q: norm(v[q] - T[q][0][l[q] - 1]) <= T[q][1][l[q] - 1] / 6 for q in (i, j)}
            opn = {q: norm(T[q][0][0] - T[q][0][1]) <= min(T[q][1]) / 6 for q in (i, j)}
            good = not ((rest[i] or rest[j]) and not (opn[i] and opn[j]))
            own = {}; may = {}; fall = {}; dP = {}
            for q in (i, j):
                o = l[q] - 1; t = 1 - o
                own[q] = norm(v1[q] - T[q][0][o]) ** 2 / 2 + f["H", o][q] < f["P", o][q]
                may[q] = norm(v1[q] - T[q][0][t]) ** 2 / 2 < f["P", t][q] and (not own[q] or opn[q])
                fall[q] = f["H", o][q] - f["H", t][q]; dP[q] = f["P", t][q] - f["P", o][q]
            go = None
            real = [q for q in (i, j) if may[q] and fall[q] >= 1]
            if real: go = max(real, key=lambda q: fall[q])
            else:
                tie = [q for q in (i, j) if may[q] and abs(fall[q]) < 1 and dP[q] > 0]
                if tie: go = max(tie, key=lambda q: dP[q])
            want = []
            for q in (i, j):
                if q == go: want.append(3 - l[q]); n["over"] += 1
                elif not own[q] and f["D", l[q] - 1][q] < D0 / 2: want.append(3); n["letgo"] += 1
                else: want.append(l[q])
        if not (good and keep and abs(w1 / w0 - fac) < 1e-6 and list(l1[[i, j]]) == list(want)): bad.append((i, j))
    lost = len(mv) - 2 * len(pairs)
    print("%-44s touches seen %4d (same %d, different %d, fast %d, with broken %d; over %d, let go %d); decisions that differ: %d; bits without a partner %d; blocked by the core %d" % (title, len(pairs), n["same"], n["cross"], n["fast"], n["broken"], n["over"], n["letgo"], len(bad), lost, c[5]))
    return len(bad) + lost

S = Core(0.4, 8.0, 1.5 * edge(1e10) + 3, 45.0, 90.0)
tot = 0
q = np.load(os.path.join(DATA, "fall_1e10_half_d1.npz"))
for t in (0.3, 0.4, 0.5, 0.6, 0.8):
    k = np.argmin(abs(q["t"] - t))
    tot += audit(S, q["x"][k].astype(float), q["v"][k].astype(float), q["m"], q["lab"][k].astype(np.int32), 0.004 * GYR, "1e10 equal halves at %.1f billion years" % q["t"][k], 5 + k)
k = np.argmin(abs(q["t"] - 0.5)); rng = np.random.default_rng(1); l = q["lab"][k].astype(np.int32).copy(); cold = np.where(l > 0)[0]
v = q["v"][k].astype(float) + rng.normal(scale=330, size=q["v"][k].shape) * (l > 0)[:, None]; x = q["x"][k].astype(float); l[rng.choice(cold, 300, replace=False)] = 3
far = rng.choice(cold, 500, replace=False); x[far] *= 1.6
tot += audit(S, x, v, q["m"], l, 0.02 * GYR, "the same at 0.5, stirred hot, some broken", 77)
print("RULE AUDIT:", "ALL DECISIONS AGREE" if tot == 0 else "%d DIFFER" % tot)
