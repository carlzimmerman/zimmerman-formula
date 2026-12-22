"""HBI1 on SPARC: size and shape with nothing free (FROZEN_CRITERIA.md section 6, 194c675fe2). kappa = 1/2 stays FITTED; footings never pooled.
Likelihood, cuts and data reading are SHO7's (sho7_core.py), the D1 statistic is CFG4's (CFG4_common.py); both read only, checksum pinned. Adapted from nxi1_sparc.py.
Run: python3 hbi1_sparc.py > hbi1_sparc.out     Control: HBI1_MUTATE=1 (a0 three times too large) > hbi1_sparc_MUTATE.out, must say FAILS and exit 1
"""
import os, sys, json, math, hashlib, warnings
warnings.filterwarnings("ignore", message=".*encountered in matmul")
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
S7 = os.path.join(HERE, "..", "SHO_shutoff_swing", "SHO7_shape_test"); C4P = os.path.join(ROOT, "campaign_fresh_gravity")
PIN = {os.path.join(S7, "sho7_core.py"): "2393cbdea19384ae08f7760707187664e23b5513c11629ce2a99f5c46cb9bc5b", os.path.join(C4P, "CFG4_common.py"): "c2b5d5111be6c5b12d9eff19a395ebe380e656e2608b949fca7e09fc43085d55"}
for f, h in PIN.items():
    if hashlib.sha256(open(f, "rb").read()).hexdigest() != h: sys.exit("pinned file changed: " + os.path.basename(f))
sys.path[:0] = [S7, C4P]
import sho7_core as c7
MUT = os.environ.get("HBI1_MUTATE") == "1"; TAG = "_MUTATE" if MUT else ""
# ---------- the law: mu(y) = int S y^2/(t^2+y^2) / int S, on a logarithmic frequency grid
_t = np.exp(np.linspace(math.log(1e-9), math.log(12), 24001)); _b = 1/np.expm1(2*math.pi*_t); _f = 1/(np.exp(2*math.pi*_t) + 1)
SP = {"scalar": _t*_b, "spinor": (_t**2 + .25)*_f, "light": _t*(_t**2 + 1)*_b, "waves": _t*(_t**2 + 1)*(_t**2 + 4)*_b}
S0 = {"scalar": 1/(2*math.pi), "spinor": 1/8, "light": 1/(2*math.pi), "waves": 2/math.pi}
_w = np.gradient(np.log(_t))*_t; _w[[0, -1]] *= .5
FR = math.sqrt(8*math.pi/3); FIELD = list(SP); TOT = {n: float((SP[n]*_w).sum()) for n in SP}; A = {n: TOT[n]/(math.pi/2*S0[n]) for n in SP}; KAP = {n: A[n]*FR for n in SP}
M2 = {n: float((SP[n]*_t**2*_w).sum())/TOT[n] for n in SP}; _x = np.exp(np.linspace(-14, 14, 6001)); NUT = {}
for n in SP:
    y = A[n]*_x; mu = np.array([float((SP[n]*_w/(1 + (_t/v)**2)).sum()) for v in y])/TOT[n]; NUT[n] = (np.log(_x*mu), -np.log(mu))
def nu(n):
    ls, ln = NUT[n]; c2 = M2[n]/A[n]**2
    def f(s, _=0):
        s = np.asarray(s, float); return np.where(s > 1e3, 1 + c2/np.maximum(s, 1)**2, np.where(s < 2e-10, 1/np.sqrt(s), np.exp(np.interp(np.log(s), ls, ln))))
    return f
for n in FIELD: c7.LAW["HB" + n] = nu(n)
LAWS = {**{n: ("HB" + n, 0.0) for n in FIELD}, "adopted": ("F3", 1.0), "usual": ("F1", 1.0)}
FG = np.array([.02, .03, .035, .04, .045, .05, .055, .06, .065, .07, .08, .09, .11, .14]); FT = ("canonical", "alt")
BOOST = 3.0 if MUT else 1.0
def a0of(l, ft): return (KAP[l]*BOOST if l in KAP else 0.5)*c7.UNIT[ft]
LA = np.round(np.arange(-10.45, -9.549, 0.03), 3); NB = 2000
def lik(j):
    law, mode, Yc, las = j; gal, _ = c7.load(); P = c7.Pack(gal, Yc); tab = c7.table(*LAWS[law]); ff = FG if mode == "f" else [0.0]
    L = np.empty((P.N, len(las), len(ff)))
    for k, f in enumerate(ff):
        s = P.sig(mode, f); P.t[:] = 0
        for i, la in enumerate(las): L[:, i, k] = P.m2lnL(tab, la, s)
    return j[:3], L
def vmin(x, S):
    i = np.clip(S.argmin(-1), 1, len(x)-2); I = np.arange(S.shape[0]); a, b, c = S[I, i-1], S[I, i], S[I, i+1]; x0, x1, x2 = x[i-1], x[i], x[i+1]
    d = (x0-x1)*(x0-x2)*(x1-x2); aa = (x2*(b-a) + x1*(a-c) + x0*(c-b))/d; B = (x2*x2*(a-b) + x1*x1*(c-a) + x0*x0*(b-c))/d
    p = np.where(aa > 0, -B/(2*np.where(aa > 0, aa, 1)), x1); p = np.clip(p, x0, x2); return b + (p-x1)*(aa*(p+x1) + B), p
def prof(L, W):
    S = np.tensordot(W, L, (1, 0))
    return S[..., 0] if L.shape[2] == 1 else np.stack([vmin(FG, S[:, i])[0] for i in range(S.shape[1])], 1)
def mock(j):
    truth, seed, Yc = j; gal, _ = c7.load(); P = c7.Pack(gal, Yc); fam, p = LAWS[truth]
    Q = c7.make_mock(P, p, a0of(truth, "canonical"), 0.05, np.random.default_rng(seed), ar=0.7, fam=fam); out = {}
    for l in ("scalar", "waves", "adopted"):
        Q.t[:] = 0; tab = c7.table(*LAWS[l]); la = math.log10(a0of(l, "canonical")); v = [Q.m2lnL(tab, la, Q.sig("f", f)).sum() for f in FG]; out[l] = vmin(FG, np.array(v)[None])[0][0]
    return (truth, Yc), {l: out[l] - out["adopted"] for l in ("scalar", "waves")}
def main():
    print(__doc__.split("\n")[0]); R = {"kappa": KAP}
    print("  kappa: " + ", ".join(f"{n} {KAP[n]:.4f}" for n in FIELD) + "; pull g/a0 for g_N/a0 = 0.01, 0.1, 1, 10 against the usual relation (dex):")
    us = lambda s: 1/(1 - np.exp(-np.sqrt(s)))
    for n in FIELD: print(f"    {n:7s} " + "  ".join(f"{float(nu(n)(np.array(s)))*s:8.4f} ({math.log10(float(nu(n)(np.array(s)))/float(us(s))):+.3f})" for s in (.01, .1, 1., 10.)))
    # ---------- D1
    import CFG4_common as C4
    G4 = C4.load_sparc(); UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2); Rm = np.concatenate([q["R"] for q in G4])*3.0857e19
    Vo, eV, Vg, Vd, Vb = (np.concatenate([q[k] for q in G4]) for k in ("Vobs", "eV", "Vgas", "Vdisk", "Vbul"))
    GB = (np.sign(Vg)[:, None]*Vg[:, None]**2 + UPS*Vd[:, None]**2 + 1.4*UPS*Vb[:, None]**2)*1e6/Rm[:, None]; GO = ((Vo*1e3)**2/Rm)[:, None]*np.ones_like(GB)
    OK = (GB > 0) & (GO > 0) & (Vo > 0)[:, None]; WW = np.where(OK, (1/(np.clip(eV, 1, None)/np.clip(Vo, 1, None))**2)[:, None], 0.0)
    def fit(nu_, a0):
        gb = np.where(OK, GB, 1.0); r = np.log10(np.where(OK, GO, 1.0)) - np.log10(np.where(OK, nu_(gb/a0)*gb, 1.0))
        m = (WW*r*r).sum(0)/WW.sum(0); i = int(m.argmin()); return math.sqrt(m[i]), float(UPS[i])
    n1 = lambda s: (1 + np.sqrt(1 + 4/s))/2; print("\nD1. rms <= 0.110 dex with one mass-to-light value in 0.50 to 0.80; a0 fixed by the field"); R["D1"] = {}; ctrl = True
    ref = {"canonical": (0.100908, 0.60), "alt": (0.099434, 0.55)}
    for ft in FT:
        k1 = fit(n1, C4.A0[ft]); good = abs(k1[0]-ref[ft][0]) < 2e-6 and k1[1] == ref[ft][1]; ctrl &= good; row = []
        for n in FIELD:
            v = fit(nu(n), C4.A0[ft]*KAP[n]*BOOST/0.5); ps = v[0] <= 0.110 and 0.50 <= v[1] <= 0.80; R["D1"][f"{ft}|{n}"] = dict(rms=v[0], ml=v[1], passes=bool(ps)); row.append(f"{n} {v[0]:.4f} at {v[1]:.2f} {'PASS' if ps else 'FAIL'}")
        u = fit(us, C4.A0[ft]); print(f"  {ft:9s} " + ", ".join(row) + f";  beside, at kappa = 1/2: adopted {k1[0]:.4f} at {k1[1]:.2f} ({'control reproduced' if good else 'control NOT reproduced'}), usual {u[0]:.4f} at {u[1]:.2f}")
    print("  AG6B's rule asks for both footings: " + ", ".join(f"{n} {'passes' if all(R['D1'][f'{ft}|{n}']['passes'] for ft in FT) else 'FAILS'}" for n in FIELD))
    # ---------- likelihoods
    J2 = [(l, "f", Y, [math.log10(a0of(l, ft)) for ft in FT]) for l in LAWS for Y in (0.4, 0.5, 0.6, 0.7, 0.8)]
    J3 = [] if MUT else [(l, m, Y, list(LA)) for l in LAWS for m, Y in (("f", .5), ("f", .6), ("f", .7), ("abs5", .5), ("none", .5))]
    JM = [] if MUT else [(t, 100+i, Y) for t in ("scalar", "waves", "adopted") for i in range(20) for Y in (0.5, 0.6)]
    with Pool(6) as pool:
        r3 = pool.map_async(lik, J3, chunksize=1); r2 = pool.map_async(lik, J2, chunksize=1); rm = pool.map_async(mock, JM, chunksize=2)
        T3 = dict(r3.get()); T2 = dict(r2.get()); M = rm.get()
    N = next(iter(T2.values())).shape[0]; rng = np.random.default_rng(2112)
    W = np.vstack([np.ones(N), np.array([np.bincount(rng.integers(0, N, N), minlength=N) for _ in range(NB)], float)]); sd = lambda x: 0.5*(np.percentile(x[1:], 84.135)-np.percentile(x[1:], 15.865))
    B2 = {k: prof(v, W) for k, v in T2.items()}; R["D2"] = {}
    print(f"\nD2. {N} galaxies. D = -2 lnL(this law, a0 fixed by the field) + 2 lnL(adopted law, kappa = 1/2); positive = against this law. Centres 0.5 and 0.6 decide")
    for i, ft in enumerate(FT):
        for n in FIELD:
            z = {}; row = []
            for Y in (0.4, 0.5, 0.6, 0.7, 0.8):
                d = B2[(n, "f", Y)][:, i] - B2[("adopted", "f", Y)][:, i]; e = sd(d); z[Y] = d[0]/e; R["D2"][f"{ft}|{n}|{Y}"] = [float(d[0]), float(e)]; row.append(f"{Y:.1f}: {d[0]:6.1f} +- {e:4.1f} ({z[Y]:+.1f})")
            lo, hi = min(z[.5], z[.6]), max(z[.5], z[.6]); w = "DISFAVOURED" if lo > 2 else "PREFERRED" if hi < -2 else "NOT DISTINGUISHED"; R["D2"][f"{ft}|{n}"] = w; print(f"  {ft:9s} {n:7s} " + "  ".join(row) + f"   {w}")
    if not MUT:
        MK = {}
        for k, d in M: MK.setdefault(k, []).append([d["scalar"], d["waves"]])
        print("\n   Mocks (20 each, canonical, 5 % floor correlated along radius): where the data lie if each law is true; error = the resampling error above"); okm = True; R["against"] = {}
        for c, n in enumerate(("scalar", "waves")):
            for Y in (0.5, 0.6):
                D, e = R["D2"][f"canonical|{n}|{Y}"]; a, b = (float(np.mean(np.array(MK[(t, Y)])[:, c])) for t in (n, "adopted")); okm &= a < 0 < b; R["against"][f"{n}|{Y}"] = [(D-a)/e, (D-b)/e]
                print(f"  {n:7s} centre {Y:.1f}: {(D-a)/e:+.1f} sigma from 'this law is true' (mocks {a:.0f}), {(D-b)/e:+.1f} from 'the adopted law is true' (mocks {b:.0f})")
        print("\nD3. a0 fitted for each shape, against the predicted value"); R["D3"] = {}; best = {}
        for l in LAWS:
            s = {(m, Y): vmin(LA, prof(T3[(l, m, Y)], W)) for m, Y in (("f", .5), ("f", .6), ("f", .7), ("abs5", .5), ("none", .5))}; best[l] = s; p = s[("f", .5)][1]
            st = sd(p); sy = math.hypot(s[("f", .6)][1][0]-p[0], max(abs(s[("abs5", .5)][1][0]-p[0]), abs(s[("none", .5)][1][0]-p[0]))); tot = math.hypot(st, sy)*math.log(10); big = max(tot, .164); k = {ft: 10**p[0]/c7.UNIT[ft] for ft in FT}
            pr = KAP.get(l, 0.5); z = {ft: (math.log(k[ft]/pr)/tot, math.log(k[ft]/pr)/big) for ft in FT}; R["D3"][l] = dict(log10a0=float(p[0]), stat=float(st), sys=float(sy), kappa=k, predicted=pr, z=z, miss=bool(abs(z["canonical"][1]) > 2))
            print(f"  {l:7s} log10 a0 = {p[0]:.3f} +- {st:.3f} (stat) +- {sy:.3f} (sys); kappa = {k['canonical']:.3f} canonical, {k['alt']:.3f} alt, +- {tot:.0%}; {'predicted' if l in KAP else 'reference'} {pr:.4f}: fitted less this {z['canonical'][0]:+.1f} / {z['alt'][0]:+.1f} sigma (this error), {z['canonical'][1]:+.1f} / {z['alt'][1]:+.1f} (16.4 %)")
        for Y in (.5, .6, .7):
            print(f"  shape alone (a0 free for every law), centre {Y:.1f}: " + "; ".join(f"{n} against {r_} {best[n][('f', Y)][0][0]-best[r_][('f', Y)][0][0]:.1f} +- {sd(best[n][('f', Y)][0]-best[r_][('f', Y)][0]):.1f}" for n in ("scalar", "waves") for r_ in ("adopted", "usual")))
    d4 = any(l.startswith("  PASS  D4") for l in open(os.path.join(HERE, "hbi1.out"))); print(f"\nD4 (planets, from hbi1.out): {'PASS' if d4 else 'FAIL'}")
    ok = {n: R["D1"][f"canonical|{n}"]["passes"] and R["D2"][f"canonical|{n}"] != "DISFAVOURED" and d4 and (MUT or not R["D3"][n]["miss"]) for n in FIELD}
    word = "PASSES" if all(ok.values()) else "SPLIT" if any(ok.values()) else "FAILS"; R["word"] = word; print(f"\nDATA WORD (canonical, frozen rule): {word}   " + ", ".join(f"{n} {'passes' if v else 'fails'}" for n, v in ok.items()))
    json.dump(R, open(os.path.join(HERE, f"hbi1_sparc{TAG}.json"), "w"), indent=1); good = ctrl and (MUT or okm)
    code = 1 if not good or (MUT and word == "FAILS" and all(R["D2"][f"canonical|{n}"] == "DISFAVOURED" for n in FIELD)) else 0; print(f"controls {'pass' if good else 'FAIL'}; exit {code}"); sys.exit(code)
if __name__ == "__main__": main()
