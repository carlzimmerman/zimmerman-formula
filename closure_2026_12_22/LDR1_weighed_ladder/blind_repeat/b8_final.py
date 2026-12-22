"""Step 7: tables and words. Reads the stored fits (b5, b6, b7) and writes blind.out"""
from b_fit import *
from b_words import *
from b5_weigh import manga, Wbins, scalecorr, companions
import glob
out = []
def P(s=""): print(s, flush=True); out.append(s)
def L(f, r): p = os.path.join(CACHE, f"real_{f}_{r}.npz"); return dict(np.load(p)) if os.path.exists(p) else None
J = lambda x, f="{:.2f}": " ".join(f.format(v) for v in x); b5 = np.load(os.path.join(CACHE, "b5.npz")); d = dict(np.load(os.path.join(CACHE, "b1.npz")))
P("LDR1 blind second program. Lone red hosts, six bins of log star mass " + " ".join(f"{x}" for x in EDGES) + ". Footings never pooled. kappa = 1/2, 5.41 and L* are FITTED. Cold always means cold dark energy.")
P("\nplanted mocks, real hosts and pair places"); [P("  " + l) for l in open(os.path.join(CACHE, "b4_mocks.txt")).read().splitlines()]
nman = np.array([102, 163, 116, 112, 94, 17]); esc = 1.25 * .13 / np.sqrt(nman)
def held(f, W=None, D=None, C=None): W = b5[f] if W is None else W; D = b5[f + "_d"] if D is None else D; C = b5["C"] if C is None else C; return W, D, C[:, 0], np.hypot(C[:, 1], .25 * C[:, 0])
def judge(f, o, W, D, C, eC, lnNh=None, sNh=0., sh=None, show=False, G0=.9):
    rng = np.random.default_rng(21); N = np.exp(o["lnN"]); sN = o["dN"].std(0); w, c, dH = heldraws(D, C, eC, 4000, rng, esc=esc, G0=G0); H = W + C + G0; sW = np.hypot(D.std(0), W * esc * np.log(10)); lnM = o["lm"] * np.log(10)
    n = len(o["dN"]); idx = rng.integers(0, n, 4000); dN = np.stack([o["dN"][idx[:], b] if b == 0 else o["dN"][rng.integers(0, n, 4000), b] for b in range(NB)], 1); w1 = word1(N, N * sN, W, sW, C, eC); w2 = word2(o["lnN"], dN, H, dH, lnM, f); own = np.sqrt(sW ** 2 + eC ** 2 + .3 ** 2)
    w3 = word3(o["lnN"], sN, H, own, lnNh, sNh) if lnNh is not None else None; return N, sN, sW, H, own, w1, w2, w3
UM = {f: dict(np.load(os.path.join(CACHE, f"um_{f}_A.npz"))) for f in FEET}; UMB = {f: dict(np.load(os.path.join(CACHE, f"um_{f}_B.npz"))) for f in FEET}     # A: 3100 sq deg (own measurement), B: 3833 (older lanes)
for f in FEET:
    o = L(f, "main"); W, D, C, eC = held(f); u = UM[f]; Nh = u["lnN"] if u else None; sNh = u["dN"].std(0) if u else 0.; N, sN, sW, H, own, w1, w2, w3 = judge(f, o, W, D, C, eC, Nh, sNh)
    P(f"\n=== {f} (a0 {A0[f]:.4e}) ==="); P("  bin          hosts pairs  speed km/s   slopes      N              W            C            H (own; common 0.3)  R = N-W-C      word"); q = np.percentile(np.exp(o["dN"]), [2.5, 97.5], axis=0)
    for b in range(NB): P(f"  {EDGES[b]}-{EDGES[b+1]}  {o['nh'][b]:5.0f} {o['np'][b]:5.0f}  {o['sig'][b]:4.0f} +- {o['dsig'].std(0)[b]:2.0f}  {o['g'][b][0]:.2f} {o['g'][b][1]:.2f}  {N[b]:5.2f} +- {N[b]*sN[b]:.2f} [{q[0][b]:.2f},{q[1][b]:.2f}]  {W[b]:.2f} +- {sW[b]:.2f}  {C[b]:.2f} +- {eC[b]:.2f}  {H[b]:.2f} +- {own[b]:.2f}  {w1[2][b]:+.2f} +- {w1[3][b]:.2f}  {w1[1][b]}")
    P("  floor share per ring: " + " | ".join(J(x) for x in o["f"])); P(f"  WORD 1: {w1[0]}"); P(f"  WORD 2: {w2[0]}   slope b = {w2[3]:.3f} +- {w2[4]:.3f}, level a = {w2[1]:+.3f} +- {w2[2]:.3f} (ln N/H at the middle, 0.10 for orbits inside)")
    if u:
        uh = u["lm"] * np.log(10); a, bb = line(Nh, np.log(H), uh, np.hypot(.15, sNh), own / H); P("  simulated lone red hosts, the N the law would seem to need: " + J(np.exp(Nh)) + " +- " + J(np.exp(Nh) * sNh) + f"  slope against the same H {bb:.2f}; hosts " + J(u["n"][:, 0], "{:.0f}") + "; speeds " + J(u["sig"], "{:.0f}")); P(f"  WORD 3: {w3[0]}   chi2 law {w3[1]:.1f} (p {w3[2]:.3g}), halos {w3[3]:.1f} (p {w3[4]:.3g}), D = {w3[5]:+.1f}")
    ub = UMB[f]; P("  same with a catalogue area of 3833 sq deg: " + J(np.exp(ub["lnN"]))); x = L(f, "lone_starmass")
    for nm, oo, uu in (("magnitude rule, area 3833", o, ub), ("star-mass rule on both sides, area 3100", x, u), ("star-mass rule on both sides, area 3833", x, ub)): j = judge(f, oo, W, D, C, eC, uu["lnN"], uu["dN"].std(0))[7]; P(f"  word 3, {nm}: {j[0]}, chi2 law {j[1]:.1f} (p {j[2]:.2g}), halos {j[3]:.1f} (p {j[4]:.2g}), D {j[5]:+.1f}")
    P("  rows (errors from the row's own draws): N | b, word 2 | word 1 | word 3")
    for r in [os.path.basename(p)[len(f"real_{f}_"):-4] for p in sorted(glob.glob(os.path.join(CACHE, f"real_{f}_*.npz")))]:
        if r == "main": continue
        x = L(f, r); W_, D_, C_, eC_ = W, D, C, eC
        if r in ("wisconsin_masses", "flag0"):
            dd = dict(d); key = "wm" if r == "wisconsin_masses" else "lm"; dd["lm"] = d["wm"] if key == "wm" else np.where(d["f0"], d["lm"], np.nan); B = sample(dd); m = manga(lmkey=key)
            if r == "flag0": m = {k: v[m["f0"].astype(bool)] for k, v in m.items()}
            hh = [(np.log10(d["wv"][np.unique(t["h"])]), dd["lm"][np.unique(t["h"])]) for t in B]; W_ = Wbins(m, A0[f], hh)[0]; rg = np.random.default_rng(4); D_ = np.array([Wbins(m, A0[f], hh, rg)[0] for _ in range(100)])
            if r == "flag0": s = 10 ** scalecorr(m, dd, B)[:, 0]; W_, D_ = W_ * s, D_ * s
        j = judge(f, x, W_, D_, C_, eC_, Nh, sNh); P(f"  {r:21s} {J(j[0])} +- {J(j[0]*j[1])} | {j[6][3]:.2f} +- {j[6][4]:.2f} a {j[6][1]:+.2f} {j[6][0]} | {j[5][0]}" + (f" | {j[7][0]} D {j[7][5]:+.1f}" if j[7] else "") + (f" | W {J(W_)}" if W_ is not W else ""))
    # orbits: closed form for a flat speed and tracers r^-2.2, sig_los^2 = V^2 (1 - beta (g-1)/g)/(g - 2 beta), N ~ sig^4: factors 0.80 and 1.17
    for nm, W_, G_ in (("W without scale step", W / 10 ** b5["sc"][:, 0], .9), ("gas 0.5 to 1.5", W + np.linspace(-.4, .6, NB), .9), ("orbits beta +0.25", W, .9), ("orbits beta -0.25", W, .9), ("C of all lone hosts", W + b5["Call"][:, 0] - C, .9)):
        x = dict(o); k = {"orbits beta +0.25": np.log(.80), "orbits beta -0.25": np.log(1.17)}.get(nm, 0.); x["lnN"] = o["lnN"] + k; x["dN"] = o["dN"] + k; j = judge(f, x, W_, D, C, eC, Nh, sNh)
        P(f"  {nm:21s} {j[6][3]:.2f} +- {j[6][4]:.2f} a {j[6][1]:+.2f} {j[6][0]} | {j[5][0] if 'gas' not in nm else '-'}" + (f" | {j[7][0]} D {j[7][5]:+.1f}" if j[7] else ""))
P("\nBoth lone rules side by side (canonical; speeds do not depend on the footing)")
for r in ("main", "lone_starmass"): x = L("canonical", r); P(f"  {r:14s} hosts " + J(x["nh"], "{:.0f}") + " | pairs " + J(x["np"], "{:.0f}") + " | speed km/s " + J(x["sig"], "{:.0f}") + " +- " + J(x["dsig"].std(0), "{:.0f}") + " | slopes " + J(x["g"].ravel()) + " | floor " + J(x["f"].ravel()))
P("  simulated      speed km/s " + J(UM["canonical"]["sig"], "{:.0f}"))
for f in FEET: P(f"\nW {f} without scale step " + J(b5[f] / 10 ** b5["sc"][:, 0]) + "; scale step (dex) " + J(b5["sc"][:, 0], "{:+.3f}"))
for t, n in (("Jeans tables against exact answers", "b3_test"), ("preparation (counts only)", "b1_prep"), ("completeness and floor (counts only)", "b2_counts"), ("weighing", "b5_weigh"), ("simulated universe, both areas", "b7_sim"), ("area of the catalogue", "b9_area"), ("the two lone rules in detail, canonical", "b9_look"), ("twins with real error sizes", "b10_twins"), ("star-mass rule with W and C of its own hosts", "b11_ownmix")): P(f"\n--- {t} ---"); P(open(os.path.join(CACHE, n + ".txt")).read().rstrip())
open(os.path.join(HERE, "blind.out"), "w").write("\n".join(out) + "\n")
