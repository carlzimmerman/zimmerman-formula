"""BRC3 question 4: what does a neighbour do to a body's own pull? nice -n 10 python3 -W ignore -B brc3_own.py table | real <part> <parts> | join <parts>. Rules: CANDIDATES.md section 4.
Own pull = inward pull on a speck of ordinary matter, averaged over 12 even directions on a sphere round the body: Newton of all matter, T1 (X = 100) and T2 (X = 1); beside a neighbour over alone. An outside mass gives Newton no average. R_e = 1.678 R_d.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
import brc3_lib as B, numpy as np
from scipy.special import erf
MODE = sys.argv[1]; HERE = B.HERE; OUT = []; g_ = (1 + 5 ** .5) / 2; ICO = np.array([[0, a, b * g_] for a in (1, -1) for b in (1, -1)]); ICO = np.concatenate([np.roll(ICO, k, 1) for k in range(3)]) / math.sqrt(1 + g_ ** 2); EPS_ = 1e-6
def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
def save(nm): open(os.path.join(HERE, nm), "w").write("\n".join(OUT) + "\n")
def body(M, x=(0, 0, 0), cold=None):
    """one galaxy: ordinary lump and counted cold layers; cold = largest cold mass kept (inner layers first)"""
    L, S = B.gauss(M); x = np.asarray(x, float)
    if cold is not None: c = np.cumsum(L); keep = np.clip(cold - (c - L), 0, L); L = keep
    return np.repeat(x[None], 8, 0), np.concatenate([[M], L]), np.concatenate([[2 * B.rd(M) ** 2], S]), np.array([0] + [1] * 7), x
def join(bs): return [np.concatenate([b[k] for b in bs]) for k in range(4)] + [np.array([b[4] for b in bs])]
def newton(x, X, M, V): y = x[:, None] - X[None]; d = np.sqrt((y ** 2).sum(2)); s = np.sqrt(V); f = erf(d / s / 2 ** .5) - (2 / math.pi) ** .5 * d / s * np.exp(-d ** 2 / 2 / V); return -(B.GK * M * f / d ** 3)[:, :, None] * y
def own(bs, r, c=None, means=(0., 0.), h=.02):
    """[foot, part]: Newton, T1, T2 inward pull at r round body 0, averaged over the sphere; m/s^2"""
    X, M, V, T, xb = join(bs); c = xb[0] if c is None else c; s = c + r * ICO; keep = M > 0; X, M, V, T = X[keep], M[keep], V[keep], T[keep]; m0 = EPS_ * bs[0][1][0]; Xa, Ma, Va, Ta = np.concatenate([X, s]), np.r_[M, [m0] * 12], np.r_[V, [(.02 * r) ** 2] * 12], np.r_[T, [0] * 12]; W = np.r_[[-1] * len(M), np.arange(12)]; o = np.zeros((2, 3)); o[:, 0] = -(newton(s, X, M, V).sum(1) * ICO).sum(1).mean() - 4 * math.pi / 3 * B.GK * sum(means) * r
    for t, X_ in ((1, 100.), (2, 1.)): F = B.balls(Xa, Ma, Va, Ta, W, xb, t, X_=(X_,), offs=(-(means[0] if t == 1 else sum(means)),), means=means, xd=c, hx=1.5 * r, h=h, eps=h, rmin=max(.02 * r, .1), rmax=max(6000., 30 * r))[0][:, 0] / m0; o[:, t] = -(F * ICO[None]).sum(2).mean(1)
    return o
def lives(bs, j=0):
    X, M, V, T, xb = join(bs); k = M > 0; X, M, V, T = X[k], M[k], V[k], T[k]; return [float(B.balls(X, M, V, T, np.full(len(M), -1), xb, t, X_=(1.,), feet=("canonical",), h=.03, eps=.03, rmin=.05, rmax=3e4, every=True, life=True)[1][j]) for t in (1, 2)]
def centre(bs, r, t, X_, rho):
    """D and mass in the ball at body 0's own peak at radius r"""
    X, M, V, T, xb = join(bs); k = (T == 0) | (t == 2); p = xb[:1].copy()
    for q in np.exp(np.linspace(math.log(.5), math.log(r), 120)): p = B.peaks(X, M, V, T, t, q, p)
    w = r * r / 3 + V[k]; y = p[0] - X[k]; e = M[k] * (2 * np.pi * w) ** -1.5 * np.exp(-(y ** 2).sum(1) / w / 2); H = np.einsum("a,ai,aj->ij", e / w ** 2, y, y) - np.eye(3) * (e / w).sum(); D = math.sqrt(max(np.linalg.det(-(r * r / 3) * H), 0)) / (e.sum() + X_ * rho) ** 1.5; d = np.sqrt(((p[0] - X) ** 2).sum(1)); return D, M[k][d[k] < r].sum()
if MODE == "table":
    M0 = 5e10; Re = 1.678 * float(B.rd(M0)); R = {}; P(f"BRC3 own pull of a 5e10 Msun galaxy (R_e {Re:.1f} kpc) beside a neighbour, over alone. Information only; footings never pooled"); alone = {k: own([body(M0)], k * Re) for k in (10, 30, 100)}
    for f, ft in enumerate(B.FEET):
        P(f"\n== [{ft}] alone: Newton, T1, T2 in units of a0 at 10, 30, 100 R_e: " + "; ".join(" ".join("%.1e" % v for v in alone[k][f] / B.A0[ft]) for k in alone))
        P("   change of the whole own pull, per cent, at 10 / 30 / 100 R_e. Neighbour at d (in R_e; kpc)")
        for nm, q in (("twin", 1.), ("ten times heavier", 10.), ("ten times lighter", .1)):
            row = []
            for d in (20, 40, 80, 150, 300, 1000):
                o = [own([body(M0), body(q * M0 * 1.0003, (d * Re, 0, 0))], k * Re)[f] for k in (10, 30, 100)]; v = [100 * (a.sum() / alone[k][f].sum() - 1) for a, k in zip(o, (10, 30, 100))]; ex = [100 * (a[1:].sum() - alone[k][f][1:].sum()) / alone[k][f].sum() for a, k in zip(o, (10, 30, 100))]; row.append((d, v, ex)); R[f"{ft}|{nm}|{d}"] = v
            P(f"   {nm:18s} " + "   ".join(f"{d} ({d*Re:.0f}): " + " / ".join("%+.1f" % x for x in v) + " [T1 and T2 only " + " / ".join("%+.1f" % x for x in ex) + "]" for d, v, ex in row))
    P("\n== split: the centre factor D and the mass in the ball at the galaxy's own peak, beside the neighbour over alone (T1 at X = 100 | T2 at X = 1)")
    for nm, q in (("twin", 1.), ("ten times heavier", 10.), ("ten times lighter", .1)):
        for d in (40, 150, 1000):
            o = []
            for k in (10, 30, 100):
                for t, X_, rho in ((1, 100., B.RHOB), (2, 1., B.RHOM)): a, b = centre([body(M0)], k * Re, t, X_, rho), centre([body(M0), body(q * M0 * 1.0003, (d * Re, 0, 0))], k * Re, t, X_, rho); o.append(f"D {b[0]/a[0]:.2f} mass {b[1]/a[1]:.2f}")
            P(f"   {nm:18s} at {d:4d} R_e; r = 10 R_e: {o[0]} | {o[1]};  30: {o[2]} | {o[3]};  100: {o[4]} | {o[5]}")
    P("\n== dwarfs beside a 6e10 Msun galaxy: largest r (kpc) at which the dwarf has a peak of its own, T1 / T2; own pull beside over alone at 10 R_e and at 3 R_e"); Mh = 6e10
    for md in (1e7, 1e8, 1e9):
        for d in (30, 50, 100, 200, 300):
            rt = np.geomspace(.002, 1, 400) * B.halo(md)[2]; c = B.cold(rt, md); ti = c + md - 2 * rt ** 3 / d ** 3 * (Mh + B.cold(d, Mh)); k = int(np.argmax(ti < 0)) if (ti < 0).any() else 399; dw = body(md, cold=float(c[k])); hs = body(Mh, (d, 0, 0)); l = lives([dw, hs]); re = 1.678 * float(B.rd(md)); a1, a2 = own([dw], 10 * re), own([dw, hs], 10 * re); b1, b2 = own([dw], 3 * re), own([dw, hs], 3 * re)
            P(f"   {md:.0e} at {d:3d} kpc (cold inside its tidal radius {rt[k]:.1f} kpc: {c[k]/md:.1f} m_b): {l[0]:6.1f} / {l[1]:6.1f} kpc = {l[0]/re:5.1f} / {l[1]/re:5.1f} R_e = {l[0]/d:.2f} / {l[1]/d:.2f} d | own pull at 10 R_e ({10*re:.1f} kpc): " + " / ".join("%.3f" % (a2[f].sum() / a1[f].sum()) for f in (0, 1)) + ", its T1 and T2 part of the whole, alone " + " / ".join("%.3f" % (a1[f][1:].sum() / a1[f].sum()) for f in (0, 1)) + ", beside " + " / ".join("%.3f" % (a2[f][1:].sum() / a2[f].sum()) for f in (0, 1)) + " | at 3 R_e: own pull " + " / ".join("%.3f" % (b2[f].sum() / b1[f].sum()) for f in (0, 1)) + ", T1 and T2 part alone " + " / ".join("%.3f" % (b1[f][1:].sum() / b1[f].sum()) for f in (0, 1)) + ", beside " + " / ".join("%.3f" % (b2[f][1:].sum() / b2[f].sum()) for f in (0, 1)))
            R[f"dwarf|{md:.0e}|{d}"] = dict(life=l, ratio=[float(a2[f].sum() / a1[f].sum()) for f in (0, 1)], ratio3=[float(b2[f].sum() / b1[f].sum()) for f in (0, 1)])
    P("\n== a 5e10 Msun galaxy inside a group (M200 3e13) and a cluster (1e15): stars at the centre, gas spread as the halo (0.06 and 0.12 of M200)")
    for nm, M2, st, fg, c_ in (("group", 10 ** 13.5, 3e11, .06, 5.), ("cluster", 1e15, 1e12, .12, 4.)):
        R2 = (3 * M2 / (800 * math.pi * B.RHOCR)) ** (1 / 3); w = np.array([np.interp(c_, B._cg, B._WG[:, k]) for k in range(7)]); w /= w.sum(); Sg = (B.SGK * R2) ** 2; X = lambda x: np.repeat(np.array(x, float)[None], 15, 0); host = lambda x: (X(x), np.concatenate([[st], fg * M2 * w, B.X5 / (1 + B.X5) * M2 * w]), np.concatenate([[2 * 8. ** 2], Sg, Sg]), np.array([0] * 8 + [1] * 7), np.array(x, float))
        for d in (100, 300, 1000):
            Mi = st + (fg + B.X5 / (1 + B.X5)) * M2 * float(np.interp(d / R2, B._xx, B._GM @ w)); rt = np.geomspace(.01, 1, 400) * B.halo(M0)[2]; c = B.cold(rt, M0); ti = c + M0 - 2 * rt ** 3 / d ** 3 * Mi; k = int(np.argmax(ti < 0)) if (ti < 0).any() else 399; me = body(M0, cold=float(c[k])); hs = host((d, 0, 0)); l = lives([me, hs]); a1, a2 = own([me], 10 * Re), own([me, hs], 10 * Re); q1, q2 = own([me], 3 * Re), own([me, hs], 3 * Re)
            P(f"   {nm:7s} at {d:4d} kpc (cold kept {c[k]/M0:.1f} m_b, inside {rt[k]:.0f} kpc): own peak to {l[0]:6.1f} / {l[1]:6.1f} kpc = {l[0]/Re:4.1f} / {l[1]/Re:4.1f} R_e | T1 and T2 part of its own pull, alone and there, at 3 R_e: " + " / ".join("%.3f, %.3f" % (q1[f][1:].sum() / q1[f].sum(), q2[f][1:].sum() / q1[f].sum()) for f in (0, 1)) + "; at 10 R_e: " + " / ".join("%.3f, %.3f" % (a1[f][1:].sum() / a1[f].sum(), a2[f][1:].sum() / a1[f].sum()) for f in (0, 1))); R[f"{nm}|{d}"] = dict(life=l)
    P("\n== a 1e9 dwarf carried through a 6e10 galaxy (passing 5 kpc from its centre), canonical: is the force finite, does the energy jump?"); md = 1e9; xs = np.concatenate([np.linspace(300, 60, 25), np.linspace(58, -58, 117), np.linspace(-60, -120, 7)])
    for t, X_ in ((1, 100.), (2, 1.)):
        E, Fx = [], []
        for x in xs:
            dw = body(md, (x, 5., 0), cold=10 * md); hs = body(Mh); Xa, Ma, Va, Ta, xb = join([hs, dw]); k = Ma > 0; W = np.r_[[-1] * 8, [0] * 8][k]; F, T, b = B.balls(Xa[k], Ma[k], Va[k], Ta[k], W, xb, t, X_=(X_,), feet=("canonical",), h=.01, eps=.03, rmin=.3, every=True, energy=True); E.append(T[0, 0]); Fx.append(F[0, 0, 0, 0])
        E, Fx = np.array(E) * 1., np.array(Fx); dx = np.diff(xs); w = np.diff(E); f_ = .5 * (Fx[1:] + Fx[:-1]) * dx; mt = md * 11; k = np.argmax(np.abs(w - f_)); P(f"   T{t}: largest force per mass {np.abs(Fx).max()/mt/B.A0['canonical']:.4f} a0 at x = {xs[np.argmax(np.abs(Fx))]:.0f} kpc; energy against the summed force over the whole path: {w.sum():.3e} and {f_.sum():.3e}; largest step difference {abs(w-f_)[k]/np.abs(np.cumsum(w)).max():.1e} of the largest energy change, at x = {xs[k]:.0f} kpc; Newton's pull there for scale {newton(np.array([[xs[np.argmax(np.abs(Fx))],5.,0]]),*body(Mh)[:3]).sum(1)[0,0]/B.A0['canonical']:.3f} a0")
    json.dump(R, open(os.path.join(HERE, "brc3_own.json"), "w"), indent=1); save("brc3_own_table.out"); sys.exit()
from brc3_pull import neighbours, bodies, lmean, Mb, own as OW, RD, RMAX, dD
if MODE == "real":
    k, K = int(sys.argv[2]), int(sys.argv[3]); pick = np.random.default_rng(44).permutation(3968)[:600][k::K]; o = np.full((len(pick), 3, 2, 2, 3), np.nan); t0 = time.time()
    for a, i in enumerate(pick):
        X, J = neighbours(i); w = np.linalg.norm(X[:, 0], axis=1) < RMAX if len(J) else np.zeros(0, bool); x, mu, va, ty, mo, xb = bodies(i, X[w, 0] * 1e3 if len(J) else X[:, 0], J[w] if len(J) else J); me = (x[:8], mu[:8], va[:8], ty[:8], xb[0]); ot = (x[8:], mu[8:], va[8:], ty[8:]); mn_ = lmean(dD[i]); Re = 1.678 * RD[i]
        for b, m in enumerate((10, 30, 100)):
            o[a, b, 0] = own([me], m * Re, means=mn_); al = [np.concatenate([me[q], ot[q]]) for q in range(4)]; X_, M_, V_, T_ = al; o[a, b, 1] = own([(X_, M_, V_, T_, xb[0])] + [(np.zeros((0, 3)), np.zeros(0), np.zeros(0), np.zeros(0, int), y) for y in xb[1:]], m * Re, c=xb[0], means=mn_) if len(xb) > 1 else o[a, b, 0]
        if a % 50 == 49: print(a + 1, "of", len(pick), f"{time.time()-t0:.0f} s", flush=True)
    np.savez(os.path.join(B.SC, f"own_{k}.npz"), pick=pick, o=o); sys.exit()
if MODE == "join":
    Z = [np.load(os.path.join(B.SC, f"own_{k}.npz")) for k in range(int(sys.argv[2]))]; o = np.concatenate([z["o"] for z in Z]); P(f"BRC3 own pull in the real surroundings of {len(o)} discs drawn at random (draw 0 of SYN14's depths), all neighbours within 6 Mpc. Line: change at 10 R_e below 5 per cent for 95 per cent of discs. Information only; footings never pooled"); R = {}
    for f, ft in enumerate(B.FEET):
        for b, m in enumerate((10, 30, 100)):
            al, wi = o[:, b, 0, f], o[:, b, 1, f]; c = np.abs(wi.sum(1) / al.sum(1) - 1); ex = np.abs((wi[:, 1:].sum(1) - al[:, 1:].sum(1)) / al.sum(1)); q = float((c < .05).mean()); R[f"{ft}|{m}"] = q; P(f"   [{ft}] at {m:3d} R_e: change (50, 84, 95, 99 per cent) " + " ".join("%.3f" % v for v in np.percentile(c, [50, 84, 95, 99])) + f"; below 5 per cent for {100*q:.1f} per cent of discs | T1 and T2 alone " + " ".join("%.3f" % v for v in np.percentile(ex, [50, 84, 95, 99])) + f", below 5 per cent for {100*(ex<.05).mean():.1f}" + (f" -> LINE {'HOLDS' if q >= .95 else 'MISSED'}" if m == 10 else ""))
    json.dump(R, open(os.path.join(HERE, "brc3_own_real.json"), "w"), indent=1); save("brc3_own_real.out")
