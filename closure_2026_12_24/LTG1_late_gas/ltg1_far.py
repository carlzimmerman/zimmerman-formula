"""LTG1 beside the main test, no vote: what late gas asks of two witnesses read before by CAR1 (line widths of 8,516 discs; speeds of small companions round 6,783 galaxies), read exactly as CAR1 read them.
Made-up skies as in CAR1 (car1_after.py): true masses and colours spread by their errors, a cause, then the same fit. Slopes: gas share per factor ten, colour per mag, in dex of speed.
python3 -W ignore -B ltg1_far.py widths N | comp N        Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "CAR1_what_carries_the_trend"))
from car1_lib import *; import car1 as R1, car1_plant_lib as PL, dsc1 as D1; import ltg1 as T
HERE = os.path.dirname(os.path.abspath(T.__file__)); c, N = sys.argv[1], int(sys.argv[2]); LG = []; IX = {k: CAND.index(k) for k in CAND}; FT = "canonical"
def P(s=""): print(s, flush=True); LG.append(s)
def ring(ms, mg): r = 1.10 * 10 ** (.506 * (mg - HE) - 3.293) / 2; return r, 1.12 * G * 10 ** ms / r, 1.28 * G * 10 ** mg / r
def halo(ms, mg, model): r, st, gs = ring(ms, mg); return D1.fore(dict(r=r, Ms=10 ** ms, Mg=10 ** mg, st=st, gs=gs), model, None)
def late(ms, mg, gr, t, rg, r=None, i=None):
    """change of log speed when the charge does not yet know of late gas; r, i: places of the companions and their galaxies"""
    Tb, f = T.LATE[t]; so, go = T.Q.step(T.RU[0] + T.RU[1] * (gr - .5) + T.RU[2] * (ms - 10) + f + T.SC * rg.normal(size=len(ms)), Tb, 1., 10 ** (mg - ms)); go = np.full(len(ms), .12) if t == "GASLATE" else go
    if r is None: r, st, gs = ring(ms, mg); return T.Z.dv(st, gs, r, A0[FT], so, go)
    return T.Z.dv(G * 10 ** ms[i] / r, G * 10 ** mg[i] / r, r, A0[FT], so[i], go[i])
TRUTH = ("law", "law + gas share", "law, red stars heavier", "moster", "GASLATE", "STEP1", "STEP2", "STEP3", "STEP4")
rg = np.random.default_rng(9); s = R1.Widths(FT) if c == "widths" else R1.Speeds(FT); gs_, cs_ = s.sd["gas"], s.sd["colour"]; ex = [] if c == "widths" else [IX["crowd"]]; n0 = "" if c == "widths" else ", crowd in the fit"
b0, _, f0_ = s.err([0] + ex, 40); b1, ch, f1 = s.err([0, IX["colour"]] + ex, 40)
P("%s%s. SEEN (%s): gas alone %+.3f +- %.3f; beside colour %+.3f +- %.3f; colour beside gas %+.3f +- %.3f (chance %.3f)" % (c, n0, FT, b0[0] / gs_, f0_[0] / gs_, b1[0] / gs_, f1[0] / gs_, b1[1] / cs_, f1[1] / cs_, ch[1] / cs_))
P("made-up skies, %d for each cause: gas alone | beside colour | colour beside gas, scatter" % N); U0 = s.V; S_ = shrink(R1._d()["U"] if c == "widths" else s.c.U)[1]; rt = PL.root(S_); base = law(U0[:, 0], U0[:, 1]) if c == "widths" else None
for lab in TRUTH:
    o = []
    for _ in range(N):
        U = U0 + rg.normal(size=U0.shape) @ rt.T; mt, zt, _ = cands(U, sd=s.sd); ms = U[:, 0] + (.3 * cs_ * zt["colour"] if "red" in lab else 0); add = -.02 / .3 * gs_ * zt["gas"] if "gas share" in lab else 0. * mt; step = lab in T.LATE
        if c == "widths":
            y = (halo(ms, U[:, 1], lab) if lab == "moster" else law(ms, U[:, 1])) + add + (late(ms, U[:, 1], U[:, 3], lab, rg) if step else 0) + .062 * rg.standard_t(4, len(ms)) - base; g = lambda j: s.co(j, y=y)
        else:
            v0 = s.c.s0(ms, U[:, 1], model="moster" if lab == "moster" else "law")[s.c.R >= 30.] * 10 ** ((add + .10 * rg.normal(size=len(ms)))[s.i] + (late(ms, U[:, 1], U[:, 3], lab, rg, s.c.R[s.c.R >= 30.], s.i) if step else 0)); n = len(s.i); W = s.c.W; bg = rg.random(n) < .17
            v = np.where(bg, rg.uniform(-W, W, n), rg.normal(size=n) * np.sqrt(v0 ** 2 + EV ** 2)); v = np.where(abs(v) < W, v, rg.uniform(-W, W, n)); p0 = fit_c(v, s.s0, s.X, s.ce, W, it=25); g = lambda j: fit_c(v, s.s0, np.c_[s.X, s.Z[:, j]], s.ce, W, th=np.r_[p0[0], np.zeros(len(j))], f=p0[1], it=25)[0][-len(j):]
        q = g([0, IX["colour"]] + ex); o.append((g([0] + ex)[0] / gs_, q[0] / gs_, q[1] / cs_))
    m, d = np.mean(o, 0), np.std(o, 0); e = np.hypot(d[2] if N > 3 else 0, f1[1] / cs_); P("%-24s %+.3f | %+.3f | %+.3f (scatter %.3f): seen colour slope %+.1f errors away" % (lab, m[0], m[1], m[2], d[2], (b1[1] / cs_ - m[2]) / e))
P(T.END); open(os.path.join(HERE, "ltg1_far_%s.out" % c), "w").write("\n".join(LG) + "\n")
