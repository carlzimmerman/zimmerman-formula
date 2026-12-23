"""OPR8B step 5: the companions of lone galaxies. Own Jeans integral and own sums for the light, on the corrected data of CLF4 part B (MSS1, 60 random points); speeds from the source lane's own first step, stored in scratch.
python3 -B fall_companions.py field | known | grade [sabotage] -> fall_companions[_known|_sabotage].out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, os, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np
SC = os.environ["OPR8B_SCRATCH"]; REPO = os.path.dirname(os.path.dirname(HERE)); TREE = REPO + "/_external_data/mss1/light60_new/_external_data/lvm1/"; TH = (.5, .8, .95); MU = (2., 3.5, 6.3, 10., 16.); FT = ("canonical", "alt"); A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); G, MS, KPC = 6.6743e-11, 1.98841e30, 3.0857e19; GM = G * MS / KPC ** 2       # m/s^2 for Msun and kpc
LMs = np.array([10.92, 11.02, 11.12, 11.25]); XN = np.exp(np.linspace(math.log(.8), math.log(60), 16)); SAB = "sabotage" in sys.argv; SG = -1. if SAB else 1.; NP = 20; KN = sys.argv[1] == "known"
if sys.argv[1] == "field":                                                                      # x^2 F over Q round a halo of charge Q, on a grid
    from fall_core import Family; lQ, lx = np.linspace(math.log(3e-5), math.log(3.), 45), np.linspace(math.log(.02), math.log(60.), 220); Y = np.zeros((3, 45, 220)); xc = np.zeros((3, 45))
    for i, th in enumerate(TH):
        f = Family(th, store=SC)
        for j, l in enumerate(lQ): Q = math.exp(l); x = np.exp(lx); k = x > 1.02 * math.sqrt(Q); u = f.field(Q, x[k])[0]; Y[i, j, k] = u / (1 + u) * x[k] ** 2 / Q; Y[i, j, ~k] = 1.; xc[i, j] = float(f.xc(Q))
    np.savez(SC + "/field.npz", lQ=lQ, lx=lx, lY=np.log(np.maximum(Y, 1e-300)), lxc=np.log(xc)); print("field", np.exp(np.log(Y[:, 20, ::40])).round(3).tolist()); sys.exit()
from fall_replay import Table; F_ = np.load(SC + "/field.npz")
def hostfield(i, Q, x):
    """u at x round a host with charge Q (arrays of one shape)"""
    a = np.clip(np.interp(np.log(Q), F_["lQ"], np.arange(45)), 0, 43.999); b = np.clip(np.interp(np.log(x), F_["lx"], np.arange(220)), 0, 218.999); j, k = a.astype(int), b.astype(int); a, b = a - j, b - k; L = F_["lY"][i]; y = np.exp((1 - a) * ((1 - b) * L[j, k] + b * L[j, k + 1]) + a * ((1 - b) * L[j + 1, k] + b * L[j + 1, k + 1])); v = np.minimum(y * Q / x ** 2, .999); return v / (1 - v)
lawp = lambda gN, a0: gN / 2 + np.sqrt(gN * gN / 4 + gN * a0)
CASES = [("none", 0, 0.)] + ([] if SAB else [("const", 0, m) for m in (0.,) + MU]) + [(r, t, m) for r in (() if KN else ("key",) if SAB else ("key", "law", "edge", "one", "can")) for t in TH for m in MU]
def pulls(foot, r, qm):
    """pull on a companion [r, case, N, mass bin] and the share of host masses with a halo"""
    a0 = A0[foot]; Mb = XN[:, None] * 10 ** LMs; r_ = r[:, None, None]; gN = GM * Mb / r_ ** 2; g = lawp(gN, a0); R3 = 52.7 * (Mb / 1e10) ** (1 / 3); n3 = GM * Mb / R3 ** 2; m6 = lawp(n3, a0) / n3 - 1; o = []; has = {}
    for nm, th, mu in CASES:
        if nm == "none": o.append(g); continue
        k = mu / 1e3
        if nm == "const": h = np.where(r_ <= R3, 1., m6 / (1 + m6) * (1 + k * r_) * np.exp(-k * r_)); o.append(g * (1 - SG * h / 2)); continue
        T = TB[th]; c = GM * k * k / a0; mt = T.mterm(c * Mb); held = np.minimum(m6, mt); has[f"{th}|{mu}"] = float((mt > .05).mean()); Rh = np.sqrt(GM * Mb * held * (1 + held) / a0); Q = c * held * Mb; u = hostfield(TH.index(th), np.broadcast_to(Q, g.shape), np.broadcast_to(k * r_, g.shape)); xc = np.exp(np.interp(np.log(Q), F_["lQ"], F_["lxc"][TH.index(th)])) / k; inn = r_ <= Rh; h = np.where(inn, 1., a0 * u / g if nm == "law" else a0 * u * r_ ** 2 / (GM * Mb * (1 + held)))
        m = (np.sqrt(1 + 4 / np.maximum(h * g / a0, 1e-12)) - 1) / 2 if nm == "can" else 1.; A = 1. if nm == "one" else np.where(r_ <= (Rh if nm == "edge" else xc), 1., T.amp(c * m * qm * Mb * np.ones_like(g))); o.append(g * (1 - SG * h * A * m / (1 + m)))
    return np.stack(o, 1), has
# ---------------------------------------------------------------- speeds: sigma^2 on the sky = integral of n g r^(2 beta) R^(1 - 2 beta) K(t) over n projected, r = R cosh t, K(t) = int (1 - beta/cosh^2) cosh^(1 - 2 beta)
SX = np.exp(np.linspace(math.log(28.), math.log(470.), 16)); tt = np.linspace(0, 6.5, 131); dt = tt[1] - tt[0]; wt = np.full(131, dt); wt[0] = wt[-1] = dt / 2; ch = np.cosh(tt); RT = SX[:, None] * ch
VAR = {"main": ("main", 0., False), "one number slope": ("single", 0., False), "beta -0.25": ("main", -.25, False), "beta +0.25": ("main", .25, False), "two-body force": ("main", 0., True), "pairs weighted": ("pairs", 0., False)}
def need(Z, PG, beta, tb):
    """star masses N' that the speeds need [draw, case]; PG = pull at RT [ring point, t, case, N, bin]"""
    q = float(Z["qm"]); s = Z["s"][:, None] if Z["s"].ndim == 1 else Z["s"][:, :1]; s = s[:, 0] / (math.sqrt(2 / 3 * (1 + q) / q * ((1 + q) ** 1.5 - 1 - q ** 1.5)) if tb else 1.); f = (1 - beta / ch ** 2) * ch ** (1 - 2 * beta); K = np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * dt)]; a1, a2, b = (Z["npf"][:, i][:, None, None] for i in range(3)); n = (RT / b) ** -a1 * (1 + RT / b) ** (a1 - a2); den = (n * RT * wt).sum(2); c = n * RT ** (2 * beta) * SX[:, None] ** (1 - 2 * beta) * K * SX[:, None] * np.sinh(tt) * wt * KPC / 1e6 / den[:, :, None]
    il = np.abs(Z["lm"][:, None] - LMs).argmin(1); il = np.searchsorted(.5 * (LMs[1:] + LMs[:-1]), Z["lm"]); x = np.clip(np.interp(np.log(Z["R"]), np.log(SX), np.arange(len(SX))), 0, len(SX) - 1.000001); j = x.astype(int); u = x - j; W = np.zeros((len(SX), 4)); np.add.at(W, (j, il), Z["w"] * (1 - u)); np.add.at(W, (j + 1, il), Z["w"] * u); V2 = np.sqrt(GM * KPC ** 2 * 10 ** LMs * A0["canonical"]) / 1e6; W = W / Z["w"].sum() / V2; nc, nn = PG.shape[2:4]; S2 = np.zeros((len(s), nc * nn)); np.seterr(all="ignore")                                    # the Accelerate library raises false flags in matrix products; the sums are checked finite below
    for k in range(len(SX)): S2 += c[:, k] @ np.einsum("tcnb,b->tcn", PG[k], W[k]).reshape(len(tt), -1)
    S2 = S2.reshape(len(s), nc, nn); assert np.isfinite(S2).all() and (S2 > 0).all(); return np.array([[math.exp(np.interp(2 * math.log(s[d]), np.log(S2[d, c_]), np.log(XN))) for c_ in range(nc)] for d in range(len(s))])
# ---------------------------------------------------------------- light
def dsig(M, R, a0, rc=1000.):
    """the law's lensing signal, Msun/pc^2: the mass and its phantom halo out to 1000 kpc; density in closed form"""
    o = np.zeros((len(M), len(R)))
    for i, Ri in enumerate(R): t = np.linspace(0, math.acosh(rc / Ri), 400); r = Ri * np.cosh(t); x2 = a0 * r ** 2 / (GM * M[:, None]); q = np.sqrt(1 + 4 * x2); dM = M[:, None] * 2 * x2 / (r * q); y = dM / (2 * np.pi * r); w = np.gradient(t); w[0] = w[-1] = (t[1] - t[0]) / 2; Sg = (y * w).sum(1); Mc = M * (np.sqrt(1 + 4 * a0 * Ri ** 2 / (GM * M)) - 1) / 2 + (dM * (1 - np.tanh(t)) * Ri * np.sinh(t) * w).sum(1); o[:, i] = (M + Mc) / (np.pi * Ri ** 2) - Sg
    return o / 1e6
class Light:
    def __init__(s): L = np.load(TREE + "light.npz"); s.L = {k: L[k] for k in L.files}; s.M = dict(np.load(TREE + "motion.npz")); s.O, s.Or = s.L["O"].copy(), s.L["Or"].copy(); c = np.interp(s.L["z"], s.L["GR"], s.L["cal"])[:, None]; s.O[:, 0] *= c; s.Or[:, 0] *= c; s.R = 1e3 * s.O[:, 4].sum(0)[:9] / s.O[:, 2].sum(0)[:9]; s.g3 = lambda a: a[:, :9].reshape(len(a), 3, 3).sum(2); s.lM = np.arange(9.5, 14.6, .05); s.T = {f: dsig(10 ** s.lM, s.R, A0[f]) for f in FT}
    def row(s, foot, red, keep):
        """L as a function of the star masses N (draws): value, shear error, error of the draws"""
        L = s.L; k = L["lone"] & (L["red"] == red) & keep; b = lambda m: np.clip(np.floor((m - 10.9) / .05 + 1e-9).astype(int), 0, 7); mk = s.M["lone|red"] == red; hm = np.bincount(b(s.M["lone|lm"][mk]), s.M["lone|w"][mk], 8); hl = np.bincount(b(L["lm"][k]), minlength=8); w = np.divide(hm, hl, out=np.zeros(8), where=hl > 0)[b(L["lm"][k])]; p = L["patch"][k]; NR = float(L["NR"]); loo = lambda a: (lambda q: q.sum(0) - np.r_[np.zeros((1, 3)), q])(np.array([np.bincount(p, a[:, i] * w, NP) for i in range(3)]).T); WR = loo(s.g3(s.Or[k][:, 2])); d = (NR * loo(s.g3(s.O[k][:, 0])) - loo(s.g3(s.Or[k][:, 0]))) / WR; j = d[1:] - d[1:].mean(0); Ci = np.linalg.inv((NP - 1) / NP * j.T @ j); O2 = s.O[k][:, 2, :9]; W0 = (s.g3(O2) * w[:, None]).sum(0); lN = np.linspace(math.log(.3), math.log(400), 60); mm = np.stack([np.interp(L["lm"][k] + x / math.log(10), s.lM, np.arange(len(s.lM))) for x in lN]); T = s.T[foot]; mod = []
        for x in mm: i = np.clip(x.astype(int), 0, len(s.lM) - 2); f = (x - i)[:, None]; mod.append((s.g3(O2 * ((1 - f) * T[i] + f * T[i + 1])) * w[:, None]).sum(0) / W0)
        mod = np.log(np.array(mod))
        def f(N): D = np.exp(np.stack([np.interp(np.log(N), lN, mod[:, i]) for i in range(3)], -1)); q = D @ Ci; v = (q[0] @ d.T) / (q[0] @ D[0]); z = (q @ d[0]) / (q * D).sum(1); return v[0], math.sqrt((NP - 1) / NP * ((v[1:] - v[1:].mean()) ** 2).sum()), z[1:].std()
        return f
word = lambda x: "RULED OUT" if x >= 5 else "STRAINED" if x >= 3 else "ALLOWED"
if __name__ == "__main__":
    TB = {t: Table(t) for t in TH}; Li = Light(); OUT = []; R = {}; P = lambda s: (print(s, flush=True), OUT.append(s)); Z = {(q, k): np.load(f"{SC}/speeds_{q}_{k}.npz") for q in ("red", "blue") for k in ("main", "single", "pairs")}; ones = np.ones(len(Li.L["z"]), bool); P("OPR8B companions" + (" SABOTAGE: the push turned round" if SAB else "") + ". L = measured light over the light the speeds call for; score = errors below 1")
    for foot in FT:
        N = {}; H = {}
        for q in ("red", "blue"):
            PG, H[q] = pulls(foot, RT.ravel(), float(Z[q, "main"]["qm"])); PG = PG.reshape(len(SX), len(tt), *PG.shape[1:])
            for v, (kd, be, tb) in VAR.items(): N[q, v] = need(Z[q, kd], PG, be, tb)
        dv = max(abs(N[q, v][0, 0] / Li.M[f"lone|{v}|{q}"][0, FT.index(foot)] - 1) for q in ("red", "blue") for v in VAR); P(f"\n[{foot}] no push against LVM1's star masses: largest difference {dv:.4f}; mean mass ratio of companions {float(Z['red','main']['qm']):.3f} / {float(Z['blue','main']['qm']):.3f}; share of host masses with a halo {min(H['red'].values()) if H['red'] else 1:.2f} or more"); T = {}
        for row, v, keep in [(v, v, ones) for v in VAR] + [("hosts below z 0.16", "main", Li.L["z"] < .16), ("hosts with a companion", "main", Li.L["comp"])]:
            fs = [Li.row(foot, c, keep) for c in (True, False)]
            for i, c in enumerate(CASES): a = [f(N[q, v][:, i]) for f, q in zip(fs, ("red", "blue"))]; w = [1 / (x[1] ** 2 + x[2] ** 2) for x in a]; L = sum(y * x[0] for x, y in zip(a, w)) / sum(w); T[row, c] = (L, math.hypot(sum(w) ** -.5, .1 * L))
        rows = list(dict.fromkeys(k[0] for k in T)); sc = lambda r, c: (1 - T[r, c][0]) / T[r, c][1]
        for c in CASES: wk = min(rows, key=lambda r: sc(r, c)); R[f"{foot}|{c[0]}|{c[1]:g}|{c[2]:g}"] = dict(main=[*T["main", c], sc("main", c)], weak=[*T[wk, c], sc(wk, c)], row=wk, word=word(sc(wk, c))); P(f"   {c[0]:5s} theta {c[1]:4g} mu {c[2]:4g}: L main {T['main', c][0]:.3f} +- {T['main', c][1]:.3f} ({sc('main', c):.2f}); weakest {wk} {T[wk, c][0]:.3f} +- {T[wk, c][1]:.3f} ({sc(wk, c):.2f}) -> {word(sc(wk, c))}; N' red {N['red', 'main'][0, CASES.index(c)]:.1f} blue {N['blue', 'main'][0, CASES.index(c)]:.1f}")
    if KN:                                                                                      # CLF4 part B on the corrected data (MSS1, 60 random points): L and errors below 1, main and weakest
        ST = {"canonical": {"none|0": (.88, 1.0, 1.07, -.4), "const|0": (.46, 8.8, .55, 4.4), "const|2": (.54, 6.4, .65, 2.9), "const|3.5": (.59, 5.1, .71, 2.1), "const|6.3": (.66, 3.7, .80, 1.3), "const|10": (.71, 3.0, .86, .8), "const|16": (.74, 2.5, .90, .6)}, "alt": {"const|2": (.55, 6.2, .66, 2.7), "const|3.5": (.60, 4.9, .73, 1.9), "const|6.3": (.68, 3.5, .82, 1.1), "const|10": (.73, 2.7, .88, .7), "const|16": (.76, 2.3, .93, .4)}}; ok = True; P("")
        for f in ST:
            for k, v in ST[f].items(): q = R[f"{f}|{k.split('|')[0]}|0|{k.split('|')[1]}"]; a = (q["main"][0], q["main"][2], q["weak"][0], q["weak"][2]); d = [abs(x - y) for x, y in zip(a, v)]; g = max(d[0], d[2]) <= .02 and max(d[1], d[3]) <= .15; ok &= g; P(f"{'PASS' if g else 'FAIL'} {f} {k}: mine {' '.join(f'{x:.2f}' for x in a)}; stored {v} (lines 0.02 in L, 0.15 in score)")
        P("ALL PASS" if ok else "SOME FAIL")
    sfx = "_known" if KN else "_sabotage" if SAB else ""; json.dump(R, open(f"{HERE}/fall_companions{sfx}.json", "w"), indent=0); open(f"{HERE}/fall_companions{sfx}.out", "w").write("\n".join(OUT) + "\n")
