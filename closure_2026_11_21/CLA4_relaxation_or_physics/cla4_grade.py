#!/usr/bin/env python3
"""CLA4 grader (FROZEN_CRITERIA.md sections 3-5): D_k / f_k per run at its own mass (CLA3's analyse, copied); r_conv and
r_P03; the N test at fixed softening and field; the words; reported cells and steps; isolated diagnostics; the continuum
value at 9.4 (and 9.0 with 9.4's correction) with its bound; known answers KA1-KA3, KA-K, KA-S; MUTATE MU-R / MU-P.
  nice -n 19 python3 -B cla4_grade.py -> cla4_grade.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs"); CLA3 = os.path.join(HERE, "..", "CLA3_clumpy_dwarf_delivery"); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
S = json.load(open(os.path.join(HERE, "cla4_setup.json"))); C = S["cosmo"]
FB, XS = S["FB_ref"], S["XS"]; rho_m0 = C["Om"] * C["rhoc0"]; G, H0, Om, OL, rhoc0 = C["G"], C["H0"], C["Om"], C["OL"], C["rhoc0"]
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
C3G = json.load(open(os.path.join(CLA3, "cla3_grade.json")))
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3); LO = 0.794; Z95 = 1.645
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5)
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
RES = dict(lane="CLA4", criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
P(f"CLA4 grader; criteria sha256 {SHA}")
CFG = {"R0": (44, "1", 44, "c3"), "R1": (50, "0.666667", 50, "c3"), "R2c3": (58, "0.444444", 58, "c3"), "R2": (58, "0.444444", 58, "fix"),
       "N2a": (73, "0.444444", 58, "fix"), "N2b": (92, "0.444444", 58, "fix"), "N1b": (80, "0.666667", 50, "c3"),
       "E3": (66, "0.296296", 58, "fix"), "E4": (76, "0.197531", 58, "fix"), "M": (58, "0.444444", 44, "fix"), "F0": (44, "0.444444", 44, "c3")}
SEEDS_A = (0, 8, 16); SEEDS_B = (19, 21, 23)

def loadf(f):
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()
def load(kind, T, s, cid, heat=0.0):
    Ng, e, modes, mp = CFG[cid]
    return loadf(os.path.join(RUNS, f"cla4_{kind}_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}" + (f"_h{heat:g}" if heat > 0 else "") + ("_fix" if mp == "fix" else "") + ".npz"))
def rowval(ft, z, k, lMb):
    rr = [RRG[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    Rk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["R_k_kpc"]) for r in rr]))
    return Rk, float(np.interp(lMb, GRID, [r["demand"] for r in rr]))
def t_of_a(a): return 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / Om) * a ** 1.5)

def analyse(run, z):
    """CLA3's analyse (D_k, f_k at the run's own mass) plus r_conv (t_relax = age) and r_P03 (kappa 0.6)."""
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]
    Mp = np.cumsum(m[o]); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max(); rta = rs[i]; Cta = Mp[i]; Mta = M[i]
    lMb = math.log10((1 - FB) * Mta / XS); a = s["a"]
    Nn = np.arange(1, len(rs) + 1, dtype=float); Vc = np.sqrt(G * M / np.maximum(rs, 1e-6))
    trel = Nn / (8 * np.log(np.maximum(Nn, 2.0))) * 2 * math.pi * rs / Vc; age = t_of_a(a)
    rhoc = rhoc0 * (Om / a ** 3 + OL); kap = math.sqrt(200) / 8 * Nn / np.log(np.maximum(Nn, 2.0)) * (dens / rhoc) ** -0.5
    inn = np.arange(len(rs)) <= i; inn[:20] = False
    bad = np.where(inn & (trel < age))[0]; r_conv = float(rs[bad.max()]) if bad.size else float(rs[20])
    bad = np.where(inn & (kap < 0.6))[0]; r_p03 = float(rs[bad.max()]) if bad.size else float(rs[20])
    A = dict(lMb=lMb, rta=float(rta), Nta=int(i + 1), eps=float(s["eps"]), r_conv=r_conv, r_p03=r_p03, mp=float(m[0]), cells={})
    for ft in FOOTS:
        for k in KS:
            Rk, dem = rowval(ft, z, k, lMb); ins = r < Rk
            F = float(m[ins].sum() / Cta); fk = float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum()) if ins.any() else float("nan")
            A["cells"][(ft, k)] = dict(Rk=Rk, F=F, D=XS * F / dem, f=fk, nin=int(ins.sum()))
    return A

# ---------------- known answers KA1-KA3
ka = dict(S["known_answers"]); P(f"KA1 {ka['KA1']}, KA2 {ka['KA2']}, KA3 {ka['KA3']} (sigma8 {C['sigma8']:.4f})")

# ---------------- load and analyse every run
AN = {}
for s in SEEDS_A + SEEDS_B:
    for cid in CFG:
        r = load("H", 9.4, s, cid)
        if r is not None:
            for z in ZS: AN[("H", 9.4, s, cid, 0.0, z)] = analyse(r, z)
for s in (1, 2, 5):
    for cid in ("R0", "R2", "N2b"):
        r = load("H", 9.0, s, cid)
        if r is not None:
            for z in ZS: AN[("H", 9.0, s, cid, 0.0, z)] = analyse(r, z)
for h in (0.0, 1.0):
    for cid in ("R0", "R2", "N2b"):
        r = load("S", 9.4, 0, cid, h)
        if r is not None:
            for z in ZS: AN[("S", 9.4, 0, cid, h, z)] = analyse(r, z)
C3R0 = {}
for s in SEEDS_A + SEEDS_B:
    r = loadf(os.path.join(CLA3, "runs", f"cla3_H_T9.4_s{s}_N44_e1.npz"))
    if r is not None:
        for z in ZS: C3R0[(s, z)] = analyse(r, z)
def l(key, ft, k): return math.log10(AN[key]["cells"][(ft, k)]["D"])
def lbar(key, ft): return float(np.mean([l(key, ft, k) for k in KS]))
def H(s, cid, z=0.0, T=9.4): return ("H", T, s, cid, 0.0, z)

P("\nruns at their own mass (z 0 | z 0.3): logMb, N(<r_ta), eps, r_conv / r_P03 kpc; canonical D_2 / D_3, f_2 / f_3; alt D_2 / D_3:")
for key in sorted(AN, key=lambda t: (t[0], t[1], t[2], list(CFG).index(t[3]), t[4], t[5])):
    A = AN[key]; c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]; a2, a3 = A["cells"][("alt", 2)], A["cells"][("alt", 3)]
    P(f"  {key[0]} T{key[1]} s{key[2]:<2} {key[3]:<4}{' heat ' + str(key[4]) if key[4] else ''} z {key[5]}: logMb {A['lMb']:.3f} N {A['Nta']} eps {A['eps']:.3f} "
      f"r_conv {A['r_conv']:.1f} r_P03 {A['r_p03']:.1f} (R_3 {c3['Rk']:.1f}, R_2 {c2['Rk']:.1f}) | can D {c2['D']:.3f} / {c3['D']:.3f} f {c2['f']:.3f} / {c3['f']:.3f} "
      f"| alt D {a2['D']:.3f} / {a3['D']:.3f}")
RES["runs"] = {"|".join(map(str, k)): dict(lMb=v["lMb"], Nta=v["Nta"], eps=v["eps"], r_conv=v["r_conv"], r_p03=v["r_p03"], mp=v["mp"],
                                            cells={f"{c[0]}|k{c[1]}": w for c, w in v["cells"].items()}) for k, v in AN.items()}

# ---------------- statistics and words
def stats(vals):
    v = np.array(vals, float); n = len(v)
    return (float(v.mean()), float(v.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan"), n)
def decide(de, se, dn, sn, checks_ok=True, twin=False):
    if not (np.isfinite(de) and np.isfinite(dn)): return "NOT DECIDED (TOO FEW SEEDS)"
    if -de < max(0.02, Z95 * se): return "NOT DECIDED (FALL NOT REPRODUCED)"
    phi = dn / (-de)
    if dn - Z95 * sn > 0: return "RELAXATION ARTEFACT" if phi >= 0.5 else "MIXED"
    if dn + Z95 * sn < 0.375 * (-de):
        return "PHYSICAL" if (twin or checks_ok) else "NOT DECIDED (CHECKS DISAGREE)"
    return "NOT DECIDED"
def seeds_with(cids, T=9.4, pool=SEEDS_A + SEEDS_B):
    return [s for s in pool if all(H(s, c, 0.0, T) in AN and H(s, c, 0.3, T) in AN for c in cids)]
SP = seeds_with(("R0", "R2", "N2b")); P(f"\nprimary seeds (R0, R2, N2b complete): {SP}")
RES["primary_seeds"] = SP
# r_conv check and isolated check
rc_ok = all(AN[H(s, c)]["r_conv"] < AN[H(s, c)]["cells"][("canonical", 3)]["Rk"] for s in SP for c in ("R2", "N2b"))
rc_ok2 = all(AN[H(s, c)]["r_conv"] < AN[H(s, c)]["cells"][("canonical", 2)]["Rk"] for s in SP for c in ("R2", "N2b"))
P(f"r_conv (t_relax = age) below R_3 in every R2 / N2b run at z 0: {rc_ok} (below R_2: {rc_ok2}); max r_conv "
  f"{max(AN[H(s, c)]['r_conv'] for s in SP for c in ('R2', 'N2b')):.2f} kpc, max r_P03 {max(AN[H(s, c)]['r_p03'] for s in SP for c in ('R2', 'N2b')):.2f} kpc" if SP else "no primary seeds")
ISO = {}
for cfg in ("I0", "I2", "I2x4", "C2", "C2x4"):
    f = os.path.join(RUNS, f"cla4_iso_{cfg}.npz")
    if not os.path.exists(f): continue
    z = np.load(f, allow_pickle=True); meta = z["meta"].item(); rec = z["rec"].item(); E, Lm, R = z["E"], z["L"], z["R"]
    t = np.array(rec["t"]); i1 = int(np.argmin(abs(t - 1000))); ie = len(t) - 1
    Rsel = 33.2 if cfg[0] == "I" else float(np.median(R[i1]))
    sel = R[i1] < Rsel; dE = E[ie][sel] - E[i1][sel]; dL = Lm[ie][sel] - Lm[i1][sel]
    ISO[cfg] = dict(N=meta["N"], mp=meta["mp"], eps=meta["eps"], steps=meta["steps"], wall=meta["wall_s"], R_sel=Rsel, n_sel=int(sel.sum()),
                    dM3=float(rec["M_R3"][ie] / rec["M_R3"][i1] - 1), dM3_from0=float(rec["M_R3"][ie] / rec["M_R3"][0] - 1),
                    dM10=float(rec["M_10"][ie] / rec["M_10"][i1] - 1), dM2eps=float(rec["M_2eps"][ie] / max(rec["M_2eps"][i1], 1e-30) - 1),
                    rhalf_change=float(rec["rhalf"][ie] / rec["rhalf"][i1] - 1),
                    dE_rel=float(np.sqrt(np.mean(dE ** 2)) / abs(np.mean(E[i1][sel]))), dE2=float(np.mean(dE ** 2)),
                    dE_mean_rel=float(np.mean(dE) / abs(np.mean(E[i1][sel]))),
                    dL_rel=float(np.sqrt(np.mean(dL ** 2)) / np.mean(Lm[i1][sel])))
    v = ISO[cfg]
    P(f"isolated {cfg}: N {v['N']} m_p {v['mp']:.3g} eps {v['eps']:.3f} ({v['steps']} steps); inside {v['R_sel']:.1f} kpc at 1 Gyr: n {v['n_sel']}; "
      f"dM(<R_3) 1->13.8 Gyr {100 * v['dM3']:+.2f} % (from 0: {100 * v['dM3_from0']:+.2f} %), dM(<10 kpc) {100 * v['dM10']:+.2f} %, dM(<2 eps) {100 * v['dM2eps']:+.1f} %, "
      f"r_half {100 * v['rhalf_change']:+.2f} %; energy diffusion rms dE/|E| {v['dE_rel']:.4f} (mean {v['dE_mean_rel']:+.4f}); L diffusion rms dL/L {v['dL_rel']:.4f}")
if "I2" in ISO and "I2x4" in ISO:
    ISO["ratio_dE2_I2_over_I2x4"] = ISO["I2"]["dE2"] / ISO["I2x4"]["dE2"]; P(f"isolated: <dE^2> ratio I2 / I2x4 = {ISO['ratio_dE2_I2_over_I2x4']:.2f} (relaxation ~4)")
if "C2" in ISO and "C2x4" in ISO:
    ISO["ratio_dE2_C2_over_C2x4"] = ISO["C2"]["dE2"] / ISO["C2x4"]["dE2"]; P(f"isolated clump: <dE^2> ratio C2 / C2x4 = {ISO['ratio_dE2_C2_over_C2x4']:.2f}")
iso_ok = "I2" in ISO and abs(ISO["I2"]["dM3"]) <= 0.03
P(f"isolated check |dM3(I2)| <= 0.03: {iso_ok}"); RES["isolated"] = ISO; RES["r_conv_check"] = dict(R3=rc_ok, R2=rc_ok2); RES["iso_check"] = iso_ok
CHECKS = rc_ok and iso_ok

def primary(ft, z=0.0, ks=KS, seeds=None, b="R2", n="N2b", a="R0", override_N=None):
    seeds = SP if seeds is None else seeds
    f = lambda key: float(np.mean([l(key, ft, k) for k in ks]))
    de = stats([f(H(s, b, z)) - f(H(s, a, z)) for s in seeds])
    dnv = [f(H(s, n, z)) - f(H(s, b, z)) for s in seeds] if override_N is None else [0.0 for s in seeds]
    dn = stats(dnv)
    if override_N is not None: dn = (0.0, override_N, len(seeds))
    return de, dn
RES["words"] = {}; RES["primary"] = {}; RES["reported_cells"] = {}; RES["mutate"] = {}
for ft in FOOTS:
    if len(SP) < 3: RES["words"][ft] = "NOT DECIDED (TOO FEW SEEDS)"; continue
    de, dn = primary(ft); w = decide(de[0], de[1], dn[0], dn[1], CHECKS)
    RES["primary"][ft] = dict(Delta_eps=de[0], sigma_eps=de[1], Delta_N=dn[0], sigma_N=dn[1], n=de[2], phi=dn[0] / (-de[0]) if de[0] else float("nan"),
                              per_seed=[dict(seed=s, R2_R0=float(np.mean([l(H(s, 'R2'), ft, k) - l(H(s, 'R0'), ft, k) for k in KS])),
                                             N2b_R2=float(np.mean([l(H(s, 'N2b'), ft, k) - l(H(s, 'R2'), ft, k) for k in KS]))) for s in SP], word=w)
    v = RES["primary"][ft]
    P(f"\n=== [{ft}] PRIMARY (z 0, mean of k 2, 3; n {v['n']} seeds): fall R0 -> R2 {v['Delta_eps']:+.4f} dex ({100 * (10 ** v['Delta_eps'] - 1):+.1f} %, sigma {v['sigma_eps']:.4f}); "
      f"N x 4 at eps_c / 2.25 R2 -> N2b {v['Delta_N']:+.4f} dex ({100 * (10 ** v['Delta_N'] - 1):+.1f} %, sigma {v['sigma_N']:.4f}); phi {v['phi']:+.2f}; "
      f"thresholds: relax needs Delta_N - 1.645 sigma > 0 ({v['Delta_N'] - Z95 * v['sigma_N']:+.4f}) and phi >= 0.5; physical needs Delta_N + 1.645 sigma "
      f"({v['Delta_N'] + Z95 * v['sigma_N']:+.4f}) < 0.375 x fall ({0.375 * -v['Delta_eps']:.4f}); checks r_conv {rc_ok}, isolated {iso_ok}")
    for x in v["per_seed"]: P(f"    seed {x['seed']}: R2 - R0 {x['R2_R0']:+.4f} dex, N2b - R2 {x['N2b_R2']:+.4f} dex")
    P(f"[{ft}] WORD (before MUTATE / known answers): {w}")
    RES["words"][ft] = w
    for z in ZS:
        for k in KS:
            de2, dn2 = primary(ft, z, (k,)); w2 = decide(de2[0], de2[1], dn2[0], dn2[1], CHECKS)
            RES["reported_cells"][f"{ft}|z{z}|k{k}"] = dict(Delta_eps=de2[0], sigma_eps=de2[1], Delta_N=dn2[0], sigma_N=dn2[1], word=w2)
            P(f"  [reported] [{ft}] z {z} k {k}: fall {100 * (10 ** de2[0] - 1):+.1f} % (sigma {de2[1]:.3f} dex), N x 4 {100 * (10 ** dn2[0] - 1):+.1f} % (sigma {dn2[1]:.3f}) -> {w2}")

# ---------------- reported steps
P("\nreported steps (seed means, z 0, mean of k 2, 3, canonical; log10 and %):")
def step(a, b, ft="canonical", z=0.0, seeds=SEEDS_A):
    ss = [s for s in seeds if H(s, a, z) in AN and H(s, b, z) in AN]
    if len(ss) < 1: return None
    v = [lbar(H(s, b, z), ft) - lbar(H(s, a, z), ft) for s in ss]
    return dict(seeds=ss, mean=float(np.mean(v)), sd=float(np.std(v, ddof=1)) if len(v) > 1 else float("nan"), per_seed=[float(x) for x in v])
STEPS = {}
for nm, (a, b) in {"rung-0 -> rung-1 (R0 -> R1)": ("R0", "R1"), "rung-1 N x 4.1 (R1 -> N1b)": ("R1", "N1b"),
                   "softening / 2.25 at fixed particle mass (R0 -> F0)": ("R0", "F0"), "CLA3 map replay vs fixed (R2 -> R2c3)": ("R2", "R2c3"),
                   "CLA3 rung 2 replay vs rung 0 (R0 -> R2c3)": ("R0", "R2c3"), "modes 44 -> 58 at fixed eps, N (M -> R2)": ("M", "R2"),
                   "N x 2 (R2 -> N2a)": ("R2", "N2a"), "N x 4 (R2 -> N2b)": ("R2", "N2b"), "eps / 1.5 (R2 -> E3)": ("R2", "E3"),
                   "eps / 2.25 (R2 -> E4)": ("R2", "E4"), "R0 -> R2 (fixed map)": ("R0", "R2")}.items():
    for z in ZS:
        v = step(a, b, z=z)
        if v is None: continue
        STEPS[f"{nm}|z{z}"] = v
        P(f"  {nm} z {z}: {v['mean']:+.4f} dex ({100 * (10 ** v['mean'] - 1):+.1f} %), sd {v['sd']:.4f}; per seed " +
          ", ".join(f"s{s} {100 * (10 ** x - 1):+.1f} %" for s, x in zip(v["seeds"], v["per_seed"])))
RES["steps"] = STEPS
# rung-1 N test with the same rules (reported)
for ft in FOOTS:
    ss = seeds_with(("R0", "R1", "N1b"), pool=SEEDS_A)
    if len(ss) >= 2:
        de, dn = primary(ft, seeds=ss, b="R1", n="N1b"); w = decide(de[0], de[1], dn[0], dn[1], CHECKS)
        RES.setdefault("rung1_test", {})[ft] = dict(Delta_eps=de[0], sigma_eps=de[1], Delta_N=dn[0], sigma_N=dn[1], n=len(ss), word=w)
        P(f"  [reported] [{ft}] rung-1 N test (R0 -> R1 fall {de[0]:+.4f}, R1 -> N1b {dn[0]:+.4f} +- {dn[1]:.4f}, n {len(ss)}): {w}")
# KA-K
kk = [lbar(H(s, "R0"), "canonical") - float(np.mean([math.log10(C3R0[(s, 0.0)]["cells"][("canonical", k)]["D"]) for k in KS])) for s in SP if (s, 0.0) in C3R0]
KAK = float(np.mean(kk)) if kk else float("nan"); kak_ok = bool(np.isfinite(KAK) and abs(KAK) <= 0.04)
P(f"\nKA-K: new-kernel R0 minus CLA3 file R0, z 0 lbar: mean {KAK:+.4f} dex over {len(kk)} seeds (per seed " + ", ".join(f"{x:+.3f}" for x in kk) + f") -> {'PASS' if kak_ok else 'FAIL'}")
# KA-S
kas = None
if ("S", 9.4, 0, "R0", 0.0, 0.0) in AN and ("S", 9.4, 0, "R2", 0.0, 0.0) in AN:
    kas = lbar(("S", 9.4, 0, "R2", 0.0, 0.0), "canonical") - lbar(("S", 9.4, 0, "R0", 0.0, 0.0), "canonical")
kas_ok = kas is not None and abs(kas) <= 0.03
P(f"KA-S: S (58, eps_c / 2.25) - S (44, eps_c), z 0 lbar: {kas if kas is not None else float('nan'):+.4f} dex -> {'PASS' if kas_ok else 'FAIL'}")
if ("S", 9.4, 0, "N2b", 0.0, 0.0) in AN:
    P(f"  [reported] S N x 4: S2N - S2 = {lbar(('S', 9.4, 0, 'N2b', 0.0, 0.0), 'canonical') - lbar(('S', 9.4, 0, 'R2', 0.0, 0.0), 'canonical'):+.4f} dex")
ka.update(KA_K=kak_ok, KA_S=kas_ok); RES["known_answers"] = ka; RES["KA_K_offset"] = KAK; RES["KA_S"] = kas
KA_OK = ka["KA1"] and ka["KA2"] and ka["KA3"] and kas_ok

# ---------------- MUTATE
LW = {}
for ft in FOOTS:
    w = RES["words"][ft]; pr = RES["primary"].get(ft)
    sk = [("S", 9.4, 0, c, 1.0, 0.0) for c in ("R0", "R2", "N2b")]
    if pr and all(k in AN for k in sk):
        de = lbar(sk[1], ft) - lbar(sk[0], ft); dn = lbar(sk[2], ft) - lbar(sk[1], ft)
        mur = decide(de, pr["sigma_eps"], dn, pr["sigma_N"], twin=True)
        P(f"\n[MUTATE] [{ft}] MU-R (heated S, A = 1): fall SH0 -> SH2 {de:+.4f} dex ({100 * (10 ** de - 1):+.1f} %), N x 4 SH2 -> SH2N {dn:+.4f} dex "
          f"({100 * (10 ** dn - 1):+.1f} %) with the H sigmas -> {mur}")
        su = [("S", 9.4, 0, c, 0.0, 0.0) for c in ("R0", "R2", "N2b")]
        if all(k in AN for k in su):
            de0 = lbar(su[1], ft) - lbar(su[0], ft); dn0 = lbar(su[2], ft) - lbar(su[1], ft)
            P(f"[MUTATE] [{ft}] unheated S with the same rules: fall {de0:+.4f}, N x 4 {dn0:+.4f} -> {decide(de0, pr['sigma_eps'], dn0, pr['sigma_N'], twin=True)}")
    else: mur = "NOT EVALUABLE"
    mup = decide(pr["Delta_eps"], pr["sigma_eps"], 0.0, pr["sigma_N"], CHECKS) if pr else "NOT EVALUABLE"
    P(f"[MUTATE] [{ft}] MU-P (N2b := R2): {mup}")
    appl = "MU-P" if w in ("RELAXATION ARTEFACT", "MIXED") else "MU-R"; mw = mup if appl == "MU-P" else mur
    bites = mw != w and mw != "NOT EVALUABLE"
    RES["mutate"][ft] = dict(MU_R=mur, MU_P=mup, applicable=appl, bites=bool(bites), MU_R_reads_relaxation=mur == "RELAXATION ARTEFACT")
    P(f"[MUTATE] [{ft}] applicable {appl}: {mw} vs lane {w} -> {'BITES' if bites else 'DOES NOT BITE'}")
    LW[ft] = w if (KA_OK and bites) else "NO VERDICT"

# ---------------- continuum value
P("\ncontinuum value at 9.4 (modes-58 configs R2, N2a, N2b, E3, E4; model A linear in eps and particle mass):")
XC = {"R2": (0.444444, 1.0), "N2a": (0.444444, (58 / 73) ** 3), "N2b": (0.444444, (58 / 92) ** 3), "E3": (0.296296, (58 / 66) ** 3), "E4": (0.197531, (58 / 76) ** 3)}
SC = seeds_with(("R0", "R2", "N2a", "N2b", "E3", "E4"))
P(f"continuum seeds (all five modes-58 configs + R0): {SC}")
def cfit(dm, model="A"):
    ids = list(XC); x = np.array([XC[i][0] for i in ids]); y = np.array([XC[i][1] for i in ids]); d = np.array([dm[i] for i in ids])
    if model == "A": X = np.c_[x - 0.444444, y - 1]; a, b = np.linalg.lstsq(X, d, rcond=None)[0]; return -0.444444 * a - b
    if model == "B": X = np.c_[np.sqrt(x) - math.sqrt(0.444444), y - 1]; a, b = np.linalg.lstsq(X, d, rcond=None)[0]; return -math.sqrt(0.444444) * a - b
    yb = np.array([XC[i][1] for i in ("R2", "N2a", "N2b")]); db = np.array([dm[i] for i in ("R2", "N2a", "N2b")])
    b = float(np.linalg.lstsq((yb - 1)[:, None], db, rcond=None)[0][0])
    xe = np.array([XC["E3"][0], XC["E4"][0]]); de = np.array([dm["E3"] - b * (XC["E3"][1] - 1), dm["E4"] - b * (XC["E4"][1] - 1)])
    a = float(np.polyfit(xe, de, 1)[0]); c0 = float(np.polyfit(xe, de, 1)[1]); return c0 - b      # value at x = 0, y = 0
CONT = {}; MW = {}
if len(SC) >= 3:
    sig_modes_src = seeds_with(("M", "R2"), pool=SEEDS_A)
    for ft in FOOTS:
        for z in ZS:
            for k in KS:
                def cval(seeds):
                    dm = {i: float(np.mean([l(H(s, i, z), ft, k) - l(H(s, "R2", z), ft, k) for s in seeds])) for i in XC}
                    LR2 = float(np.mean([l(H(s, "R2", z), ft, k) - l(H(s, "R0", z), ft, k) for s in seeds]))
                    return dm, LR2
                dm, LR2 = cval(SC); CA, CB, CC = cfit(dm, "A"), cfit(dm, "B"), cfit(dm, "C"); Ctot = LR2 + CA
                rng = np.random.default_rng(20261122); bs = []
                for _ in range(2000):
                    ss = list(rng.choice(SC, len(SC), replace=True)); d2, L2 = cval(ss); bs.append(L2 + cfit(d2, "A"))
                sstat = float((np.percentile(bs, 84) - np.percentile(bs, 16)) / 2); ssys = max(abs(CB - CA), abs(CC - CA))
                smod = 0.5 * abs(float(np.mean([l(H(s, "R2", z), ft, k) - l(H(s, "M", z), ft, k) for s in sig_modes_src]))) if sig_modes_src else 0.0
                sK = abs(KAK) if np.isfinite(KAK) else 0.0
                conv = abs(dm["E4"] - dm["E3"]) <= max(0.02, 0.6 * abs(dm["E3"] - dm["R2"]))
                for T in (9.4, 9.0):
                    fv = C3G["fits"][f"{ft}|{T}|{z}|{k}"]; Dc = fv["D_fit"] * 10 ** Ctot
                    st = math.sqrt(fv["sig_fit"] ** 2 + sstat ** 2 + ssys ** 2 + smod ** 2 + sK ** 2)
                    CONT[f"{ft}|{T}|z{z}|k{k}"] = dict(D_fit_cla3=fv["D_fit"], sig_fit=fv["sig_fit"], L_R2=LR2, C58_A=CA, C58_B=CB, C58_C=CC, C=Ctot,
                                                      sig_stat=sstat, sig_sys=ssys, sig_modes=smod, sig_K=sK, sig_tot=st, D_cont=Dc,
                                                      D_lo=Dc * 10 ** (-Z95 * st), D_up=Dc * 10 ** (Z95 * st), converging=bool(conv), dmeans=dm)
                    v = CONT[f"{ft}|{T}|z{z}|k{k}"]
                    P(f"  [{ft}] T {T} z {z} k {k}: L_R2 {LR2:+.4f}, C58 A/B/C {CA:+.4f}/{CB:+.4f}/{CC:+.4f} -> C {Ctot:+.4f} ({100 * (10 ** Ctot - 1):+.1f} %); "
                      f"D_fit(CLA3) {fv['D_fit']:.3f} -> D_cont {Dc:.3f} [{v['D_lo']:.3f}, {v['D_up']:.3f}] (sigma fit/stat/sys/modes/K {fv['sig_fit']:.3f}/{sstat:.3f}/"
                      f"{ssys:.3f}/{smod:.3f}/{sK:.3f}); seed-mean deltas vs R2: " + ", ".join(f"{i} {dm[i]:+.3f}" for i in XC) + f"; converging {conv}")
        for T in (9.4, 9.0):
            cells = {c: v for c, v in CONT.items() if c.startswith(f"{ft}|{T}|")}
            if not kak_ok: MW[f"{ft}|{T}"] = "NOT DECIDED (KERNEL-DEPENDENT)"
            elif not all(v["converging"] for v in cells.values()): MW[f"{ft}|{T}"] = "NOT CONVERGED"
            elif all(v["D_lo"] >= LO for v in cells.values()): MW[f"{ft}|{T}"] = "CLEARS 0.794"
            elif any(v["D_up"] < LO for v in cells.values()):
                MW[f"{ft}|{T}"] = "SHORT (" + ", ".join(c.split("|", 2)[2] for c, v in cells.items() if v["D_up"] < LO) + ")"
            else: MW[f"{ft}|{T}"] = "BORDERLINE"
            P(f"[{ft}] continuum mass word at {T}: {MW[f'{ft}|{T}']}")
else:
    P("continuum value NOT AVAILABLE (fewer than three complete seeds)")
RES["continuum"] = CONT; RES["mass_words"] = MW

# reported: 9.0 primary-style steps
s90 = [s for s in (1, 2, 5) if all(H(s, c, 0.0, 9.0) in AN for c in ("R0", "R2", "N2b"))]
if s90:
    for ft in FOOTS:
        de = stats([lbar(H(s, "R2", 0.0, 9.0), ft) - lbar(H(s, "R0", 0.0, 9.0), ft) for s in s90]); dn = stats([lbar(H(s, "N2b", 0.0, 9.0), ft) - lbar(H(s, "R2", 0.0, 9.0), ft) for s in s90])
        P(f"[reported] [{ft}] 9.0 (seeds {s90}): fall R0 -> R2 {de[0]:+.4f} (sigma {de[1]:.4f}), N x 4 {dn[0]:+.4f} (sigma {dn[1]:.4f})")
        RES.setdefault("T9_reported", {})[ft] = dict(seeds=s90, Delta_eps=de, Delta_N=dn)

RES["lane_word"] = LW
P(f"\nLANE WORDS: {LW} (words {RES['words']}; known answers {ka}; MUTATE {[RES['mutate'][f]['bites'] for f in FOOTS]}); continuum mass words {MW}")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "cla4_grade.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "cla4_grade.out"), "w").write("\n".join(OUT) + "\n")
