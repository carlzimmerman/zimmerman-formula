#!/usr/bin/env python3
"""BLW4 step 3: grades. KRR (73.68), Li et al. (30.58), raw KiDS (68.71) for P and T(D), without and with the neighbours in the balls; crowding against RGX1.
nice -n 10 python3 -B blw4_grade.py -> blw4_grade.out / .json. MUTATE=1 stops at C1 and must exit 1. BLWD="1.1,1.3,1.6": P and those D (post hoc), tag _X."""
from blw4_lib import *
from functools import lru_cache
TG = "_MUTATE" if MUT else XT; S = Say(f"blw4_grade{TG}.out"); LK, LL, LR = 73.68, 30.58, 68.71; J = {}
MK = [dict(np.load(p)) for p in (os.path.join(CA, f"mock_{i}{XT}.npz") for i in range(3)) if os.path.exists(p)]; K, I = Lens(), Li(); RG = K.RG; NK = range(len(MK))
S(f"BLW4 grades. Mock axes: {len(MK)}. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled." + ("  MUTATE: deep constant 1/2" if MUT else ""))
@lru_cache(None)
def lo(M, f, D, z): return np.r_[lone(M, RG[::6], f, D, z), lone(M, RG[-1:], f, D, z)]
_x = np.log(np.r_[RG[::6], RG[-1]]); LX = np.log(RG)
def F(f, D, z=.3): return lambda M, r: np.interp(LX, _x, lo(float(f"{M:.10g}"), f, D, z) / M) * M if r is RG or len(r) == len(RG) else lone(M, r, f, D, z)
mean = lambda key, ax=NK: np.mean([MK[i][key] for i in ax], 0)
@lru_cache(None)
def corr(g, f, D, arm, ax=None, Rmax=15., lens="U", part="both"):
    """correction to the enclosed mass on RP: (lens bracket, neighbour bracket)"""
    ax = NK if ax is None else ax; k = f"{g}|{f}|{name(D)}|"; a = pull(mean(k + (lens if lens == "U-" else arm) + "|b1", ax), None, Rmax=Rmax)
    if D == "P" and Rmax > 14: ml = np.concatenate([MK[i][f"{g}|ml"] for i in ax]); a = a - np.mean([far(m, RP, f) for m in 10 ** np.quantile(np.log10(ml), np.linspace(.02, .98, 25))], 0)          # balls above 15 Mpc are ruled by everything else: the lens's lone pull from them is gone
    return a if part == "own" else a + pull(None, mean(k + arm + "|b2", ax), Rmax=Rmax)
@lru_cache(None)
def nbsum(g, f, D): return pull(None, mean(f"{g}|{f}|{name(D)}|U|su")) + np.interp(np.log(RP), LRB, mean(f"{g}|newt"), left=0.)
def mk(f, D, arm, Rmax=15.):
    """KRR with the mock's own neighbours in place of the counted ones; arm None: their sum over galaxies"""
    return base[f, D]["none"] + np.concatenate([K.Z["L15"] @ toRG(nbsum(f"K{q + 1}", f, D) + (corr(f"K{q + 1}", f, D, arm, Rmax=Rmax) if arm else 0.), RG) for q in range(4)])
def kc(f, D, arm, end="flat", **k): return np.concatenate([K.Z["L15"] @ toRG(corr(f"K{b + 1}", f, D, arm, **k), RG, end) for b in range(4)])
BF = os.path.join(CA, f"base{TG}.npz"); base = {}                                       # lone sums, kept for speed; delete the file to recompute
if os.path.exists(BF): _b = np.load(BF); [base.setdefault((k.split("|")[0], next(D for D in MEM if name(D) == k.split("|")[1])), {}).__setitem__(k.split("|")[2], _b[k]) for k in _b.files]
else:
    for f in FEET:
        for D in MEM:
            fn = F(f, D); base[f, D] = dict(stored=K.krr(f, fn), full=K.krr(f, fn, nb="full"), s2=K.krr(f, fn, "NWT32R"), f2=K.krr(f, fn, "NWT32R", "full"), none=K.krr(f, fn, nb="none"), li=I.model(F(f, D, .19)))
    np.savez(BF, **{f"{f}|{name(D)}|{k}": v for (f, D), d in base.items() for k, v in d.items()})
S("\nC1 controls: the law alone, stored numbers")
for f, a, b, c in (("canonical", 127.03, 84.61, 73.996), ("alt", 95.08, 85.09, 58.731)):
    v = K.chi(base[f, "P"]["stored"]), K.raw(base[f, "P"]["stored"])[0], I.chi(base[f, "P"]["li"]); S.check(f"C1 {f}", max(abs(v[0] - a), abs(v[1] - b), abs(v[2] - c)) < .05, f"KRR {v[0]:.2f} ({a}), raw {v[1]:.2f} ({b}), Li {v[2]:.2f} ({c})")
if MUT: S("\nMUTATE: the wrong deep constant no longer returns the stored law: controls NOT PASSED"); S.save(); sys.exit(0 if S.ok else 1)
S("lens list of NWT32R's setting A through this matrix: " + ", ".join(f"{f} {K.chi(base[f, 'P']['s2']):.1f}" for f in FEET) + " (his 187.2 / 137.8, with neighbour counts redrawn for the new masses; here the stored counts)")
W = {}
for f in FEET:
    S(f"\n=== {f}: chi-square. KRR line {LK}, Li line {LL}, raw line {LR}")
    S("            | KRR without | KRR, sum  | KRR neighbours in balls  | U, lens part only | mock's neighbours: sum, U | NWT32R list: without, U | raw: without, U, mock U | Li without | Li with neighbours: sum, G, U | U, own part only")
    for D in MEM:
        b = base[f, D]; uk = b["full"] + kc(f, D, "U"); gk = b["full"] + kc(f, D, "G"); u2 = b["f2"] + kc(f, D, "U", lens="U-" if D in ("P", 5.55, "Dc", 200.) else "U"); T = I.L["TL"]; ls = T @ toRG(nbsum("L", f, D), I.RG); lg, lu, lw = (T @ toRG(corr("L", f, D, a, part=p), I.RG) for a, p in (("G", "both"), ("U", "both"), ("U", "own")))
        r = dict(k0=K.chi(b["stored"]), ks=K.chi(b["full"]), kG=K.chi(gk), kU=K.chi(uk), k20=K.chi(b["s2"]), k2U=K.chi(u2), r0=K.raw(b["stored"])[0], rU=K.raw(uk)[0], l0=I.chi(b["li"]), ls=I.chi(b["li"] + ls), lG=I.chi(b["li"] + ls + lg), lU=I.chi(b["li"] + ls + lu), lw=I.chi(b["li"] + lw), lev=I.level(b["li"] + ls + lu), lev0=I.level(b["li"]), rl=K.raw(uk)[1], kw=K.chi(b['full'] + kc(f, D, 'U', part='own')), km=K.chi(mk(f, D, None)), kmU=K.chi(mk(f, D, 'U')), rm=K.raw(mk(f, D, 'U'))[0], lvm=K.raw(mk(f, D, 'U'))[1]); W[f, D] = r; J[f"{f}|{name(D)}"] = r
        S(f"  {name(D):9s} | {r['k0']:11.1f} | {r['ks']:9.1f} | G {r['kG']:7.1f}  U {r['kU']:7.1f}   | {r['kw']:17.1f} | {r['km']:7.1f} {r['kmU']:7.1f}           | {r['k20']:8.1f} {r['k2U']:8.1f}       | {r['r0']:6.1f} {r['rU']:6.1f} {r['rm']:6.1f}   | {r['l0']:8.1f}   | {r['ls']:6.1f} {r['lG']:6.1f} {r['lU']:6.1f}          | {r['lw']:6.1f}   data/model at 0.5-1.1 Mpc: {r['lev0'][0]:.2f} -> {r['lev'][0]:.2f} +- {r['lev'][1]:.2f}")
def word(k, l, f): n = ("P", 5.55, "Dc"); P = [(D, W[f, D][k] <= LK, W[f, D][l] <= LL) for D in MEM]; g = lambda t: [D for D in P if t(D)]; w = "LENSES FIT" if g(lambda q: q[1] and q[2]) else "G11a ONLY" if g(lambda q: q[1]) else "LI ONLY" if g(lambda q: q[2]) else "LENSES FAIL"; p = g(lambda q: q[1] or q[2]); return w + (" (FITTED D: " + ", ".join(name(q[0]) for q in p) + ")" if p and not any(q[0] in n for q in p) else " (" + ", ".join(name(q[0]) for q in p) + ")" if p else "")
S("\nraw KiDS: one free level per bin (data/model) under U, with the counted | the mock's neighbours")
for f in FEET:
    for D in ("P", *DS[:3], "Dc"):
        if D in MEM: S(f"  {f:9s} {name(D):8s} " + " ".join(f"{x:5.2f}" for x in W[f, D]["rl"]) + " | " + " ".join(f"{x:5.2f}" for x in W[f, D]["lvm"]))
S("\n=== WORDS (arm U, stored harness)")
WD = {f: word("kU", "lU", f) for f in FEET}
for f in FEET:
    o = {n: word(a, b, f) for n, a, b in (("without neighbours", "k0", "l0"), ("arm G", "kG", "lG"), ("NWT32R list, U", "k2U", "lU"), ("mock neighbours, U", "kmU", "lU"), ("lens part only", "kw", "lw"))}; fr = any(v.split(" (")[0] != WD[f].split(" (")[0] for v in o.values()); S(f"  {f}: {WD[f]}{' [FRAGILE]' if fr else ''}   | " + "; ".join(f"{k}: {v}" for k, v in o.items())); J["word|" + f] = [WD[f], fr, o]
    b = min(MEM, key=lambda D: max(W[f, D]["kU"] / LK, W[f, D]["lU"] / LL)); S(f"      closest member {name(b)}: KRR {W[f, b]['kU']:.1f}, Li {W[f, b]['lU']:.1f}; P: {W[f, 'P']['kU']:.1f}, {W[f, 'P']['lU']:.1f}")
if XD: json.dump(J, open(os.path.join(HERE, f"blw4_grade{TG}.json"), "w"), indent=1, default=float); S.save(); sys.exit(0 if S.ok else 1)
S("\n=== What the neighbours do: data / model per lens bin on the inner points, and the change of the KRR model at 0.1, 0.3, 1, 2.6 Mpc in per cent of the law's sum (bin 1..4), arm U")
for f in FEET:
    for D in ("P", 5.55, "Dc", 200.):
        b = base[f, D]["full"].reshape(4, 15); c = kc(f, D, "U").reshape(4, 15); ref = base[f, "P"]["full"].reshape(4, 15); S(f"  {f:9s} {name(D):8s} " + " | ".join(" ".join(f"{100 * np.interp(math.log(x), np.log(K.RR), c[q] / ref[q]):+5.0f}" for x in (.1, .3, 1., 2.6)) for q in range(4)))
S("  the lens's own pull with neighbours and sea in the balls, over its lone pull (P), at 0.05, 0.1, 0.2, 0.5, 1, 2 Mpc, bin 4")
own = lambda g, f, D, arm="U": 1 + corr(g, f, D, arm, part="own") / np.mean([lone(m, RP, f, D, .3) for m in 10 ** np.quantile(np.log10(np.concatenate([MK[i][f"{g}|ml"] for i in NK])), np.linspace(.02, .98, 25))], 0)
for f in FEET:
    for D in ("P", 5.55, "Dc", 200.): S(f"  {f:9s} {name(D):8s} " + " | ".join(f"{a}: " + " ".join(f"{np.interp(math.log(x), np.log(RP), own('K4', f, D, a)):.3f}" for x in (.05, .1, .2, .5, 1., 2.)) for a in "GU"))
S("\n=== Lens masses moved (information; all masses, correction as stored): KRR without | with neighbours (U)")
for f in FEET:
    for D in ("P", 5.55, "Dc"):
        S(f"  {f:9s} {name(D):8s} " + "; ".join(f"{x:+.2f} dex: {K.chi(K.krr(f, F(f, D), dlg=x)):6.1f} | {K.chi(K.krr(f, F(f, D), nb='full', dlg=x) + kc(f, D, 'U')):6.1f}" for x in (-.09, -.08, 0., .1, .2)))
S("\n=== Controls on the correction (KRR with U; Li with U)")
for f in FEET:
    for D in ("P", 5.55, 200.):
        b = base[f, D]; T = I.L["TL"]; ls = T @ toRG(nbsum("L", f, D), I.RG); S(f"  {f:9s} {name(D):8s} C6 by axis " + ", ".join(f"{K.chi(b['full'] + kc(f, D, 'U', ax=(i,))):.1f}" for i in NK) + " | Li " + ", ".join(f"{I.chi(b['li'] + ls + T @ toRG(corr('L', f, D, 'U', ax=(i,)), I.RG)):.1f}" for i in NK) + f" | C7 balls to 8 Mpc {K.chi(b['full'] + kc(f, D, 'U', Rmax=8.)):.1f} | tail beyond 10 Mpc grown {K.chi(b['full'] + kc(f, D, 'U', end='grow')):.1f} | mock's neighbours, balls to 8 Mpc {K.chi(mk(f, D, 'U', 8.)):.1f}")
if not MUT and os.path.exists(os.path.join(CA, "gas.npz")):
    G = np.load(os.path.join(CA, "gas.npz")); S("\n=== Lens and host baryons times g, the extra as r^-2 out to 300 kpc (neighbours as counted, not in the balls): KRR, raw, Li")
    for f in FEET:
        for D in ("P", 5.55, "Dc"):
            o = []
            for g in (1.9, 4.):
                T = np.log(G[f"{g}|{f}|{name(D)}"] / 10 ** G["LG"][:, None]); x = np.log(G["rg"]); LG = G["LG"]
                def fg(M, r):
                    l = np.clip(math.log10(M), LG[0], LG[-1] - 1e-9); i = int((l - LG[0]) / (LG[1] - LG[0])); u = (l - LG[i]) / (LG[1] - LG[0]); m = M * np.exp(np.interp(np.log(r), x, (1 - u) * T[i] + u * T[i + 1])); L_ = lone(M, r[-1:], f, D)[0]
                    return np.where(r < G["rg"][0], F(f, D)(M, r), np.where(r > G["rg"][-1], (m / 1.) * (np.where(D == "P", r / G["rg"][-1], 1.)), m))
                m = K.krr(f, fg, funn=F(f, D)); o.append(f"x {g}: {K.chi(m):7.1f} {K.raw(m)[0]:6.1f} {I.chi(I.model(fg)):7.1f}")
            S(f"  {f:9s} {name(D):8s} " + " | ".join(o))
# ---- crowding
S("\n=== Crowding (mock lenses, log M* 10.9 to 11.3, same mass mix in every quarter)"); RS = np.sqrt(np.geomspace(60, 250, 10)[1:] * np.geomspace(60, 250, 10)[:-1]) / 1e3; LN = np.arange(-.6, 1.6, .02)
ring = lambda m: np.interp(np.log(RS), np.log(K.RR), K.Z["L15"] @ np.diff(m, prepend=0.)); R1 = {"canonical": ("1.64 1.86 2.24 3.20", "2.40 3.31 4.27 7.94"), "alt": ("-", "2.04 2.82 3.72 6.92")}
for f in FEET:
    S(f"  {f}   RGX1, red lenses, quarters: A {R1[f][0]}; N {R1[f][1]}")
    for D in MEM:
        A, N, As, OW = [], [], [], []
        for q in range(4):
            g = f"C{q + 1}"; Ms = 10 ** np.quantile(np.concatenate([MK[i][f"{g}|lm"] for i in NK]), np.linspace(.02, .98, 25)); Mb = 10 ** np.quantile(np.log10(np.concatenate([MK[i][f"{g}|ml"] for i in NK])), np.linspace(.02, .98, 25)); l0 = np.mean([F(f, D)(m, RG) for m in Mb], 0); st = lambda M: np.cumsum(toRG(M, RG)); tot = l0 + st(nbsum(g, f, D)) + st(corr(g, f, D, "U")); su = l0 + st(nbsum(g, f, D))
            ref = lambda n: np.mean([law(n * m, RG, f) for m in Ms], 0); d, s_, w = ring(tot), ring(su), RS ** 2; TT = np.array([ring(ref(10 ** x)) for x in LN]); i0 = int(np.argmin(abs(LN))); fit = lambda y: float((w * y * TT[i0]).sum() / (w * TT[i0] ** 2).sum()); A.append(fit(d)); As.append(fit(s_)); a_ = (w * (d - TT) ** 2 / 1).sum(1); N.append(10 ** LN[int(np.argmin(a_))]); OW.append((l0, corr(g, f, D, "U", part="own")))
        rr = np.array([.05, .1, .2, .5]); at = lambda y: np.interp(np.log(rr), np.log(RP), y); own_ = [np.interp(np.log(rr), LX, l) + at(c) for l, c in OW]; ra = own_[3] / own_[0]; ll = [np.interp(np.log(rr), LX, l) for l, _ in OW]; rn = ra / (ll[3] / ll[0]); sg = "SOFTER IN CROWDS" if rn[2] < .97 else "HARDER IN CROWDS" if rn[2] > 1.03 else "NO CHANGE"
        J[f"crowd|{f}|{name(D)}"] = dict(A=A, N=N, Asum=As, own=rn.tolist(), sign=sg); S(f"    {name(D):8s} own pull, crowded/lonely, at 50, 100, 200, 500 kpc: " + " ".join(f"{v:.3f}" for v in rn) + f"  {sg:17s} | A " + " ".join(f"{v:.2f}" for v in A) + " (sum over galaxies " + " ".join(f"{v:.2f}" for v in As) + ") | N " + " ".join(f"{v:.2f}" for v in N))
json.dump(J, open(os.path.join(HERE, f"blw4_grade{TG}.json"), "w"), indent=1, default=float)
bad = not S.ok or any(WD[f] == "x" for f in FEET); S("\ncontrols " + ("PASS" if S.ok else "NOT PASSED")); S.save(); sys.exit(1 if bad else 0)
