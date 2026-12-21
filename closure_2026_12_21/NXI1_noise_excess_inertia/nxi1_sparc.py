"""NXI1 second prediction: the rotation-curve shape on SPARC (FROZEN_CRITERIA.md section 5, ba51c0130e). kappa = 1/2 FITTED; footings never pooled.
Likelihood, cuts and data reading are SHO7's (sho7_core.py, read only, checksum pinned); the D1 statistic is CFG4's (CFG4_common.py, read only).
Run: python3 nxi1_sparc.py > nxi1_sparc.out     Mutation: NXI1_MUTATE=1 (curve replaced by no boost, g = g_N) > nxi1_sparc_MUTATE.out, must say FAILS and exit 1
"""
import os, sys, json, math, hashlib, warnings
warnings.filterwarnings("ignore", message=".*encountered in matmul")
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
from multiprocessing import Pool
from scipy.special import erf
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
S7 = os.path.join(HERE, "..", "SHO_shutoff_swing", "SHO7_shape_test"); C4P = os.path.join(ROOT, "campaign_fresh_gravity")
PIN = {os.path.join(S7, "sho7_core.py"): "2393cbdea19384ae08f7760707187664e23b5513c11629ce2a99f5c46cb9bc5b", os.path.join(C4P, "CFG4_common.py"): "c2b5d5111be6c5b12d9eff19a395ebe380e656e2608b949fca7e09fc43085d55"}
for f, h in PIN.items():
    if hashlib.sha256(open(f, "rb").read()).hexdigest() != h: sys.exit("pinned file changed: " + os.path.basename(f))
sys.path[:0] = [S7, C4P]
import sho7_core as c7
MUT = os.environ.get("NXI1_MUTATE") == "1"; TAG = "_MUTATE" if MUT else ""
A0S = 3*math.sqrt(math.pi/2); R2 = math.sqrt(2/math.pi)
_x = np.exp(np.linspace(-12, 12, 40001)); _t = _x*A0S
_y = np.where(_t < 0.05, _x**2*(1 - _t**2/20 + _t**4/280), (R2*np.exp(-_t**2/2) + (_t + 1/_t)*erf(_t/math.sqrt(2)) - 2*R2)/A0S)
def nu_noise(s, _=0):
    if MUT: return np.ones_like(s)
    s = np.asarray(s, float); ls = np.log(s); out = np.exp(np.interp(ls, np.log(_y), np.log(_x)) - ls)
    lev = 4/(3*math.pi)
    return np.where(s > 1e4, 1 + lev/s, np.where(s < 1e-9, 1/np.sqrt(s), out))
c7.LAW["NX"] = nu_noise
LAWS = {"noise": ("NX", 0.0), "adopted": ("F3", 1.0), "usual": ("F1", 1.0)}
FG = np.array([.02, .03, .035, .04, .045, .05, .055, .06, .065, .07, .08, .09, .11, .14])
FOOT = {k: 0.5*v for k, v in c7.UNIT.items()}                 # a0 at kappa = 1/2
LA = np.round(np.arange(-10.45, -9.549, 0.03), 3); NB = 2000
def lik(j):
    """per-galaxy -2 lnL: law, mode, mass-to-light centre, list of log10 a0 -> array (galaxy, a0, f)"""
    law, mode, Yc, las = j; gal, _ = c7.load(); P = c7.Pack(gal, Yc); tab = c7.table(*LAWS[law]); ff = FG if mode == "f" else [0.0]
    L = np.empty((P.N, len(las), len(ff)))
    for k, f in enumerate(ff):
        s = P.sig(mode, f); P.t[:] = 0
        for i, la in enumerate(las): L[:, i, k] = P.m2lnL(tab, la, s)
    return j[:3], L
def vmin(x, S):
    """minimum along the last axis by a parabola through the lowest three points; returns value and place"""
    i = np.clip(S.argmin(-1), 1, len(x)-2); I = np.arange(S.shape[0]); a, b, c = S[I, i-1], S[I, i], S[I, i+1]; x0, x1, x2 = x[i-1], x[i], x[i+1]
    d = (x0-x1)*(x0-x2)*(x1-x2); A = (x2*(b-a) + x1*(a-c) + x0*(c-b))/d; B = (x2*x2*(a-b) + x1*x1*(c-a) + x0*x0*(b-c))/d
    p = np.where(A > 0, -B/(2*np.where(A > 0, A, 1)), x1); p = np.clip(p, x0, x2); v = b + (p-x1)*(A*(p+x1) + B)
    return v, p
def prof(L, W):
    """L (galaxy, a0, f), weights W: minimum over f for every a0"""
    S = np.tensordot(W, L, (1, 0))                             # (nW, a0, f)
    if L.shape[2] == 1: return S[..., 0]
    return np.stack([vmin(FG, S[:, i])[0] for i in range(S.shape[1])], 1)
def mock(j):
    truth, seed, ft, Yc = j; gal, _ = c7.load(); P = c7.Pack(gal, Yc); a0 = FOOT[ft]; fam, p = LAWS[truth]
    Q = c7.make_mock(P, p, a0, 0.05, np.random.default_rng(seed), ar=0.7, fam=fam); out = {}
    for l in ("noise", "adopted"):
        Q.t[:] = 0; tab = c7.table(*LAWS[l]); v = [Q.m2lnL(tab, math.log10(a0), Q.sig("f", f)).sum() for f in FG]; out[l] = vmin(FG, np.array(v)[None])[0][0]
    return (truth, ft, Yc), out["noise"] - out["adopted"]
def main():
    print(__doc__.split("\n")[0]); R = {}
    y = np.geomspace(1e-3, 1e2, 200); chk = nu_noise(y)*y
    # ---------- D1
    import CFG4_common as C4
    G4 = C4.load_sparc(); UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2); Rm = np.concatenate([q["R"] for q in G4])*3.0857e19
    Vo, eV, Vg, Vd, Vb = (np.concatenate([q[k] for q in G4]) for k in ("Vobs", "eV", "Vgas", "Vdisk", "Vbul"))
    GB = (np.sign(Vg)[:, None]*Vg[:, None]**2 + UPS*Vd[:, None]**2 + 1.4*UPS*Vb[:, None]**2)*1e6/Rm[:, None]; GO = ((Vo*1e3)**2/Rm)[:, None]*np.ones_like(GB)
    OK = (GB > 0) & (GO > 0) & (Vo > 0)[:, None]; WW = np.where(OK, (1/(np.clip(eV, 1, None)/np.clip(Vo, 1, None))**2)[:, None], 0.0)
    def fit(nu, a0):
        gb = np.where(OK, GB, 1.0); r = np.log10(np.where(OK, GO, 1.0)) - np.log10(np.where(OK, nu(gb/a0)*gb, 1.0))
        m = (WW*r*r).sum(0)/WW.sum(0); i = int(m.argmin()); return math.sqrt(m[i]), float(UPS[i])
    n1 = lambda s: (1 + np.sqrt(1 + 4/s))/2; n2 = lambda s: np.sqrt(1 + 1/s)
    print("\nD1. The record's line: rms <= 0.110 dex with mass-to-light 0.50 to 0.80, a0 at kappa = 1/2")
    ref = {"canonical": ((0.100908, 0.60), (0.108272, 0.70)), "alt": ((0.099434, 0.55), (0.103549, 0.65))}; R["D1"] = {}; ctrl = True
    for ft in ("canonical", "alt"):
        a = C4.A0[ft]; k1, k3, v, u = fit(n1, a), fit(n2, a), fit(nu_noise, a), fit(lambda s: 1/(1-np.exp(-np.sqrt(s))), a)
        good = abs(k1[0]-ref[ft][0][0]) < 2e-6 and k1[1] == ref[ft][0][1] and abs(k3[0]-ref[ft][1][0]) < 5e-5 and k3[1] == ref[ft][1][1]; ctrl &= good
        ps = v[0] <= 0.110 and 0.50 <= v[1] <= 0.80; R["D1"][ft] = dict(rms=v[0], ml=v[1], passes=bool(ps))
        print(f"  {ft:9s} this curve {v[0]:.4f} at {v[1]:.2f} -> {'PASS' if ps else 'FAIL'};  adopted {k1[0]:.4f} at {k1[1]:.2f}, usual {u[0]:.4f} at {u[1]:.2f}, quadrature {k3[0]:.4f} at {k3[1]:.2f};  controls K1, K3 {'reproduced' if good else 'NOT reproduced'}")
    # ---------- likelihoods
    las = [math.log10(FOOT[f]) for f in ("canonical", "alt")]
    J2 = [(l, "f", Y, las) for l in LAWS for Y in (0.4, 0.5, 0.6, 0.7, 0.8)]
    J3 = [(l, m, Y, list(LA)) for l in LAWS for m, Y in (("f", .5), ("f", .6), ("f", .7), ("abs5", .5), ("none", .5))]
    JM = [(t, 100+i, ft, Y) for t in ("noise", "adopted") for i in range(20) for ft in ("canonical", "alt") for Y in (0.5, 0.6)]
    with Pool(6) as pool:
        r3 = pool.map_async(lik, J3, chunksize=1); r2 = pool.map_async(lik, J2, chunksize=1); rm = pool.map_async(mock, JM, chunksize=2)
        T3 = {k: v for k, v in r3.get()}; T2 = {k: v for k, v in r2.get()}; M = rm.get()
    N = next(iter(T2.values())).shape[0]; rng = np.random.default_rng(2112)
    W = np.vstack([np.ones(N), np.array([np.bincount(rng.integers(0, N, N), minlength=N) for _ in range(NB)], float)]); sd = lambda x: 0.5*(np.percentile(x[1:], 84.135)-np.percentile(x[1:], 15.865))
    MK = {}
    for q, d in M: MK.setdefault(q, []).append(d)
    mk = {t: np.array(MK[(t, "canonical", 0.5)]) for t in ("noise", "adopted")}
    print(f"\n   Mock control (20 each, kappa = 1/2 canonical, noise correlated along radius): truth this curve D = {mk['noise'].mean():.1f} +- {mk['noise'].std(ddof=1):.1f}; truth adopted law D = {mk['adopted'].mean():.1f} +- {mk['adopted'].std(ddof=1):.1f}")
    okm = mk["noise"].mean() < 0 < mk["adopted"].mean(); R["mocks"] = {k: [float(v.mean()), float(v.std(ddof=1))] for k, v in mk.items()}
    print(f"\nD2. {N} galaxies. D = -2 lnL(this curve) + 2 lnL(adopted law), both at kappa = 1/2; positive = against this curve"); R["D2"] = {}
    B2 = {k: prof(v, W) for k, v in T2.items()}
    for i, ft in enumerate(("canonical", "alt")):
        rat = {}
        for Y in (0.4, 0.5, 0.6, 0.7, 0.8):
            d = B2[("noise", "f", Y)][:, i] - B2[("adopted", "f", Y)][:, i]; du = B2[("noise", "f", Y)][:, i] - B2[("usual", "f", Y)][:, i]; e, eu = sd(d), sd(du); rat[Y] = d[0]/e
            R["D2"][f"{ft}|{Y}"] = dict(D=float(d[0]), sd=float(e), D_usual=float(du[0]), sd_usual=float(eu))
            print(f"  {ft:9s} mass-to-light centre {Y:.1f}: D = {d[0]:7.1f} +- {e:5.1f} ({d[0]/e:+.1f} sigma);  against the usual relation {du[0]:7.1f} +- {eu:5.1f} ({du[0]/eu:+.1f})" + ("" if Y in (.5, .6) else "   [beside]"))
        q = min(rat[.5], rat[.6]); w = "FAILS" if q >= 3 else "LEANS AGAINST" if q >= 2 else "NOT DISTINGUISHED" if q > -2 else "LEANS FOR" if q > -3 else "PREFERRED"
        if not okm: w = "NOT EVALUABLE"
        R["D2"][ft] = w; print(f"  {ft:9s} D2 word (kinder centre, {q:+.1f} sigma): {w}")
    print("\n   Beside, after the audit: where the data lie if each law is true (own mocks per footing and centre; error = the resampling error above)"); R["against"] = {}
    for ft in ("canonical", "alt"):
        for Y in (0.5, 0.6):
            q = R["D2"][f"{ft}|{Y}"]; zz = [(q["D"] - float(np.mean(MK[(t, ft, Y)])))/q["sd"] for t in ("noise", "adopted")]; R["against"][f"{ft}|{Y}"] = zz
            print(f"  {ft:9s} centre {Y:.1f}: {zz[0]:+.1f} sigma from 'this curve is true' (mocks {np.mean(MK[('noise', ft, Y)]):.0f}), {zz[1]:+.1f} from 'the adopted law is true' (mocks {np.mean(MK[('adopted', ft, Y)]):.0f})")
    print("\nD3. a0 fitted for each curve (no word)"); R["D3"] = {}; best = {}
    for l in LAWS:
        s = {}
        for m, Y in (("f", .5), ("f", .6), ("f", .7), ("abs5", .5), ("none", .5)):
            v, p = vmin(LA, prof(T3[(l, m, Y)], W)); s[(m, Y)] = (v, p)
        v, p = s[("f", .5)]; st = sd(p); sy = math.hypot(s[("f", .6)][1][0]-p[0], max(abs(s[("abs5", .5)][1][0]-p[0]), abs(s[("none", .5)][1][0]-p[0]))); best[l] = s
        kc, ka = (10**p[0]/c7.UNIT[f] for f in ("canonical", "alt")); tot = math.hypot(st, sy)*math.log(10)
        R["D3"][l] = dict(log10a0=float(p[0]), stat=float(st), sys=float(sy), kappa_canonical=float(kc), kappa_alt=float(ka), total_frac=float(tot), m2lnL=float(v[0]))
        print(f"  {l:8s} log10 a0 = {p[0]:.3f} +- {st:.3f} (stat) +- {sy:.3f} (sys);  kappa = {kc:.3f} canonical, {ka:.3f} alt, +- {tot:.0%};  fitted value less 1/2: {math.log(kc/.5)/tot:+.1f} / {math.log(ka/.5)/tot:+.1f} sigma with this error, {math.log(kc/.5)/0.164:+.1f} / {math.log(ka/.5)/0.164:+.1f} with 16.4 %")
    for Y in (.5, .6, .7):
        for r_ in ("adopted", "usual"):
            d = best["noise"][("f", Y)][0] - best[r_][("f", Y)][0]; print(f"  shape alone, centre {Y:.1f}: D against {r_:8s} = {d[0]:7.1f} +- {sd(d):5.1f} ({d[0]/sd(d):+.1f} sigma)"); R["D3"][f"shape|{Y}|{r_}"] = [float(d[0]), float(sd(d))]
    print("\nDATA WORD (section 5)"); fails = 0; R["word"] = {}
    for ft in ("canonical", "alt"):
        d1, d2 = R["D1"][ft]["passes"], R["D2"][ft]
        w = "NOT EVALUABLE" if d2 == "NOT EVALUABLE" or not ctrl else "FAILS" if (not d1 or d2 == "FAILS") else "PASSES" if d2 in ("NOT DISTINGUISHED", "LEANS FOR", "PREFERRED") else "LEANS AGAINST"
        R["word"][ft] = w; fails += w == "FAILS"; print(f"  {ft:9s} {w}   (D1 {'passes' if d1 else 'fails'}, D2 {d2})")
    print("  The premises (P3, P5) hold for a universe of vacuum energy alone, so only the canonical footing is covered. AG6B's own rule asks for D1 on both footings; by it the curve "
          + ("passes" if all(R["D1"][f]["passes"] for f in ("canonical", "alt")) else "FAILS") + ".")
    json.dump(R, open(os.path.join(HERE, f"nxi1_sparc{TAG}.json"), "w"), indent=1); ok = ctrl and okm
    print(f"\ncontrols {'pass' if ok else 'FAIL'}; exit {1 if (MUT and fails) or not ok else 0}"); sys.exit(1 if (MUT and fails) or not ok else 0)
if __name__ == "__main__": main()
