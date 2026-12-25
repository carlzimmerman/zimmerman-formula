"""LTG1, after the word, no measured speed: why do the two programs differ on paper? The pieces are swapped one at a time.
part "why":   slope on gas share at the edge that late gas makes in the 288 discs; histories, star masses for the ages, birth rule and kind of fit in turn.
part "skies": smooth histories were left out of the made-up skies. With star masses of the rates' own catalogue they can make the trend after all, so: what is the number A if one of them is true?
python3 -W ignore -B ltg1_compare.py why | skies footing N seed | sum      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); import numpy as np, ltg1 as M; Z, S, Q, L10 = M.Z, M.S, M.Q, M.L10; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
t_ = np.linspace(0, 12.5, 501)[1:]; K = np.linspace(-3, 8, 1101)                                      # birth rate as exp(k t), or t exp(k t); k wide enough for very young discs
TAB = {}
for kind in ("exp", "t exp"): E = np.exp(K[:, None] * (t_ - 12.5)) * (t_ if kind == "t exp" else 1.); C = np.cumsum(E, 1) * .025; TAB[kind] = (E, C, L10(E[:, -1] / C[:, -1]))
def smooth(ss, T, kind, gs):
    """old share of stars and gas; gas in step with the birth rate; where gas was plentier before than now, what is missing now sits in the stars (nothing thrown out)"""
    E, C, s = TAB[kind]; a = np.clip(np.round(np.interp(ss + 9 + L10(1 - Z.BACK), s, np.arange(len(K)))).astype(int), 0, len(K) - 1); j = np.searchsorted(t_, 12.5 - T); so, go = C[a, j] / C[a, -1], E[a, j] / E[a, -1]
    return so, np.minimum(go, 1 + (1 - so) / gs)
def plain(X, y): p = np.linalg.lstsq(X, y, rcond=None)[0]; return p
def setup(): D = M.get(); m, x = M.mx(D); c = np.searchsorted(D["id"], np.arange(len(m) + 1)); return D, m, x, c[1:] - 1
if sys.argv[1] == "why":
    D, m, x, e = setup(); X = S.design(m, x, x, D["src"], False); gs = 10 ** (D["mg"] - D["ms"]); st, g_, r = D["st"][e], D["gs"][e], D["r"][e]; mine = M.rate(D); other = -9.49 - 2.10 * (D["gr"] - .5) - .3; rng = np.random.default_rng(3); nz = rng.normal(size=(60, len(m)))
    fits = {"far discs count less": lambda y: S.robust(X, y)[0][-1], "plain fit": lambda y: plain(X, y)[-1], "far discs count less, speeds 0.06 dex noisy": lambda y: np.mean([S.robust(X, y + .06 * q)[0][-1] for q in nz])}
    for ft, a0 in M.A0.items():
        P(f"\n{ft}: slope on gas share at the edge, wanted -0.055 | " + " | ".join(fits))
        for lab, f in (("one jump, T = 2", lambda s: Q.step(s, 2., 1., gs)),) + tuple((f"smooth {k}, T = {T}", lambda s, T=T, k=k: smooth(s, T, k, gs)) for k in ("exp", "t exp") for T in (2, 4, 5, 7, 9)):
            for mass, d in (("listed", 0.), ("0.3 lighter", .3)):
                for rl, s in (("my birth rule", mine), ("second program's", other)) if "jump" in lab or "= 4" in lab else (("my birth rule", mine),):
                    y = Z.dv(st, g_, r, a0, *f(s + d)); P("  %-20s star masses for the ages %-12s %-18s %s" % (lab, mass + ",", rl, " | ".join("%+.3f" % q(y) for q in fits.values())))
    P("\n" + M.END); open(os.path.join(HERE, "ltg1_compare_why.out"), "w").write("\n".join(OUT) + "\n")
if sys.argv[1] == "skies":
    ft, N, seed = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); D, m, x, e = setup(); gs = 10 ** (D["mg"] - D["ms"]); rng = np.random.default_rng(seed); a0 = M.A0[ft]; R = {}; keep = M.Q.step
    for T in (4, 5, 7):
        M.LATE["SMOOTH"] = (T, .3); M.Q.step = lambda s, T, N=1., gs=None: smooth(s, T, "exp", gs); R[str(T)] = [M.read(M.fake(D, "SMOOTH", rng, a0, ft), a0, ft) for _ in range(N)]
    M.Q.step = keep; json.dump(R, open(os.path.join(M.EXT, f"ltg1_smooth_{ft}_{seed}.json"), "w"))
if sys.argv[1] == "sum":
    W = M.skies(); J = json.load(open(os.path.join(HERE, "ltg1.json")))
    for ft in M.A0:
        h, g, B = M.weights(W, ft, "ALL"); q = J[ft]["ALL"]; P(f"{ft}: seen A = {q['A']:+.2f} +- {q['eA']:.2f}. If a smooth history is true (gas in step with star birth, star masses for the ages 0.3 dex lighter):")
        for T in ("4", "5", "7"):
            o = sum((json.load(open(f))[T] for f in sorted(glob.glob(os.path.join(M.EXT, f"ltg1_smooth_{ft}_*.json")))), []); A = np.array([M.number(z, h, g) for z in o]); f = lambda l, j: np.mean([z[l][j] for z in o]); s = max(A.std(), q["eA"])
            P(f"  T = {T}: {len(o)} skies, A = {A.mean():+.2f} +- {A.std():.2f}, so what is seen lies {(A.mean() - q['A']) / s:.1f} errors below; edge: gas alone {f('edge', 0):+.3f}, beside colour {f('edge', 1):+.3f}, colour {f('edge', 2):+.3f}; inside: gas {f('inside', 1):+.3f}, colour {f('inside', 2):+.3f}")
    P(M.END); open(os.path.join(HERE, "ltg1_compare_skies.out"), "w").write("\n".join(OUT) + "\n")
