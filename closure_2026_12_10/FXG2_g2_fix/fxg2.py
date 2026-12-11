"""FXG2: a route for G2 (wide binaries) that keeps G1/G3, G6, G16 and the dwarfs.
Criteria: FROZEN_CRITERIA.md (committed alone first). Graders reused read-only from MUT1's mut1_core.py (registered
reading R: DR4 seven bins + pooled S4 / EXT in Arm A's band). Patches (RE key, din shape, ge stash) live in this
process only, as KMS1 did.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 -B fxg2.py [--mutate]
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, time, csv, copy, resource
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search"))
import mut1_core as M
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
G, MSUN, AU, PC, KPC = M.G, M.MSUN, M.AU, M.PC, M.KPC
FOOT = M.FOOT; A0 = M.A0; ROWS = M.ROWS
SIGB = {"canonical": 0.0629, "alt": 0.0572}
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
CHECKS = {}
def check(name, ok, msg):
    CHECKS[name] = dict(ok=bool(ok), msg=msg); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9   # macOS: bytes

# ======================================================================== patches (this process only)
_S0, _key0, _h0, _health0 = M.S_member, M.key_x, M.h_shape, M.health
def S_member(scr, ctx, a0, ge):
    ctx = dict(ctx); ctx["ge"] = ge
    return _S0(scr, ctx, a0, ge)
def key_x(f, ctx, a0):
    if f["key"] != "RE": return _key0(f, ctx, a0)
    ge = ctx.get("ge", None)
    if ge is None or ge <= 0: ge = a0                 # switch_ok / class checks: the lowest hi-branch field
    re_ = np.sqrt(G * np.asarray(ctx["M"], float) * MSUN / ge) * f.get("scale", 1.0)
    with np.errstate(all="ignore"): return np.asarray(ctx["r"], float) / re_
def h_shape(shape, x, f):
    if shape == "din":
        x = np.asarray(x, float)
        with np.errstate(all="ignore"):
            q = np.where(np.isinf(x), 0.0, 1.0 / np.maximum(x, 1e-300) ** 2)
            return 1.0 / (1.0 + q)
    return _h0(shape, x, f)
def health(g, foot, a0x):
    ok, prov, why = _health0(g, foot, a0x)
    if not ok: return ok, prov, why
    for f in M.all_factors(g["scr"]):
        if f["key"] == "RE":
            ok2, msg = M.bkey_kinetic_ok([f], a0x)
            if not ok2: return False, False, "RE key: " + msg
    return ok, prov, why
M.S_member, M.key_x, M.h_shape, M.health = S_member, key_x, h_shape, health

# ======================================================================== members
STEP25 = M.factor("B", "step", L=25 * PC)
def rm_L(foot): return math.sqrt(G * MSUN / A0[foot])           # r_M(1 Msun) in m
def hi_factor(kind, shape, foot, scale=1.0):
    if kind == "RM": return dict(key="B", shape=shape, L=rm_L(foot) * scale, gamma=0.5)
    return dict(key="RE", shape=shape, scale=scale)
def natural(kind, shape, foot, scale=1.0, gstar=None):
    gs = A0[foot] if gstar is None else gstar
    return M.member(scr=M.switch(gs, [hi_factor(kind, shape, foot, scale)], [dict(STEP25)]))
K1_MEMBER = M.member(scr=M.switch(1e-10, [dict(key="B", shape="gk", L=1799540000000000.0, gamma=0.0)],
                                  [dict(key="B", shape="step", L=7.71419e+17, gamma=0.0)]))
NAT = [(k, s) for k in ("RM", "RE") for s in ("step", "gk", "din")]

# ======================================================================== beside numbers (also for stopped members)
def beside(g, foot):
    scr = g["scr"]; a0 = A0[foot]
    su = M.sun_grade(scr, foot)
    g2 = M.g2_grade(scr, foot, a0, full=True)
    if g2["S4"] is None or g2["EXT"] is None:       # g2_grade skips pooled fits far from the band: force them here
        A = M.harness("arm")
        def pool(pops, tag):
            vals = []
            for k_, pop in enumerate(pops):
                Sp = M.pair_S(scr, pop, foot, a0)
                gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / A.A0[foot]) ** -0.5) - 1.0)
                v = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
                vals.append(A.fit(foot, v, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, tag])))
            return float(np.mean(vals))
        if g2["S4"] is None: g2["S4"] = pool(A.SAVED[foot], 0); g2["S4_d"] = M.band_dist(g2["S4"], foot)
        if g2["EXT"] is None: g2["EXT"] = pool(A.EXT, 1); g2["EXT_d"] = M.band_dist(g2["EXT"], foot)
    p4 = M.pal4(scr, foot, a0)
    lens = {"Sun": M.r99(scr, 1.0, M.GE_SUN, a0), "WB": M.r99(scr, 1.5, M.GE_WB, a0),
            "P4": max(M.r99(scr, 3e4, ge, a0) for ge in M.GE[foot]["P4"]),
            "SP": max(M.r99(scr, Mg, ge, a0) for Mg in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in M.GE[foot]["SP"]),
            "MW": M.r99(scr, 6e10, 0.0, a0)}
    lmax = max(lens.values())
    w = {}
    w["G1"] = "PASSES" if su["park"] <= 1 else "FAILS"
    w["G3"] = "PASSES" if (su["worst_planet"] <= 1 and su["ppn"] <= 2.3e-5) else "FAILS"
    w["G2_B"] = "PASSES" if (g2["chi2"] <= 14.067 and g2["S4_d"] <= 1 and g2["EXT_d"] <= 1) else "FAILS"
    w["G2_N"] = "PASSES" if (abs(g2["S4"] - 1) <= 2 * SIGB[foot] and abs(g2["EXT"] - 1) <= 2 * SIGB[foot]) else "FAILS"
    w["G6"] = "PASSES" if p4 <= 0.02 else "FAILS"
    w["G10a"] = M.CW[foot][M.label_down(lens["SP"])]["G10a"] if lens["SP"] <= M.LMAX * (1 + 1e-9) else "NOT GRADED"
    w["G12"] = "PASSES" if lmax <= M.LMAX * (1 + 1e-9) else "NOT GRADED"
    w["G16"] = "NOT DECIDED" if w["G12"] == "PASSES" else "NOT GRADED"
    num = dict(park=su["park"], planets=su["planets"], worst_planet=su["worst_planet"], ppn=su["ppn"],
               chi2=float(g2["chi2"]), S4=float(g2["S4"]), EXT=float(g2["EXT"]), pal4_maxS=p4,
               lengths_pc={k: v / PC for k, v in lens.items()})
    return w, num

def grade(g, foot, label):
    t = time.time()
    ev = M.evaluate(g, foot, full=True)
    w, num = beside(g, foot)
    rec = dict(label=label, foot=foot, stage=ev["stage"], why=ev.get("why", ""), beside_words=w, beside=num)
    if ev["stage"] == "card":
        rec["row"] = ev["row"]; rec["tally"] = list(ev["tally"]); rec["G2_eval"] = ev["num"]["G2"]
        rec["G2_eval"].pop("template", None)
        ten = ["G1", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G12", "G14"]
        broken = [k for k in ten if ev["row"][k] != "PASSES"]
        if ev["row"]["G2"] == "PASSES" and not broken: word = "KEEPS THE TEN AND PASSES G2"
        elif broken: word = "BREAKS " + ", ".join(broken) + ("" if ev["row"]["G2"] == "PASSES" else "; FAILS G2")
        else: word = "FAILS G2"
    else:
        word = f"STOPPED AT ({ev['stage']}): {ev['why']}"
        if ev["stage"] == "ii": word = "BREAKS G8 (" + ev["why"] + ")" + ("" if w["G2_B"] == "PASSES" else "; FAILS G2")
    rec["word"] = word; rec["sec"] = round(time.time() - t, 1)
    P(f"  {label:14s} {foot:9s} stage {ev['stage']:4s} | G2(B) {w['G2_B']:6s} chi2 {num['chi2']:8.3f} S4 {num['S4']:.4f} "
      f"EXT {num['EXT']:.4f} | G2(N) {w['G2_N']:6s} | G1 {num['park']:.3g}xPark G3 {num['worst_planet']:.3g} "
      f"ppn {num['ppn']:.2e} | P4 S {num['pal4_maxS']:.3g} | SP {num['lengths_pc']['SP']:.3g} pc G10a {w['G10a']} | "
      f"{word} [{rec['sec']} s]")
    if ev["stage"] == "card": P(f"      row {ev['row']}  tally {ev['tally']}")
    return rec

RES = dict(mutate=MUT, criteria="FROZEN_CRITERIA.md", members={}, checks=CHECKS)

# ======================================================================== dwarfs: external fields (ALT1's loader and D10's field)
A_H = 3.0 * KPC; GE2_8KPC = 2.0592e-10
def g_mw(R_kpc, Mb, a0):
    gN = G * Mb * MSUN / (R_kpc * KPC + A_H) ** 2
    return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))
def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0); return gN * (8 * KPC + A_H) ** 2 / G / MSUN
DWR = []
for d in csv.DictReader(open(os.path.join(REPO, "real_research/data/dsph/mcconnachie2012_dsph.csv"))):
    if not d["e_sigma*"] or float(d["VMag"]) > -8 or d["Name"].startswith(("M32", "NGC", "Sagittarius")): continue
    DWR.append(dict(name=d["Name"], D=float(d["D"]), mw=d["SubG"] == "MW"))
P(f"FXG2{TAG}  dwarfs loaded: {len(DWR)} ({sum(x['mw'] for x in DWR)} MW)")
check("dwarf_count", len(DWR) == 24, f"{len(DWR)} dwarfs (ALT1 / CQ1 selection)")
DWG = {}
for foot in FOOT:
    a0 = A0[foot]; vals = []
    for x in DWR:
        ge = max(g_mw(x["D"], mb, a0) for mb in (4.0e10, 6.0e10, Mb_hi(a0)))
        vals.append((ge, x["name"], x["mw"]))
    vals.sort(reverse=True); DWG[foot] = vals
    gmax = vals[0][0]
    P(f"  {foot}: max dwarf g_e {gmax:.4e} ({vals[0][1]}, D read as R; MW field at the MW-subgroup value even for M31 ones) "
      f"vs g* = a0 {a0:.4e}: ratio {gmax / a0:.3f}")
    gsp = max(M.GE[foot]["SP"]); gp4 = max(M.GE[foot]["P4"])
    check(f"branches_{foot}", (M.GE_SUN >= a0) and (M.GE_WB >= a0) and gp4 < a0 and gsp < a0 and gmax < a0,
          f"Sun {M.GE_SUN:.3g}, WB {M.GE_WB:.3g} >= a0; Pal 4 {gp4:.4g}, SPARC {gsp:.4g}, dwarfs {gmax:.4g} < a0 {a0:.4g}")
RES["dwarf_ge_max"] = {f: dict(ge=DWG[f][0][0], name=DWG[f][0][1]) for f in FOOT}

# ======================================================================== K2: SI hand check of r_M
P("\nK2 (SI): r_M(1 Msun) = sqrt(G Msun / a0)")
for foot in FOOT:
    hand = math.sqrt(6.674e-11 * 1.989e30 / A0[foot]) / 1.495978707e11 / 1e3
    code = rm_L(foot) / AU / 1e3
    check(f"K2_{foot}", abs(hand / code - 1) < 1e-3, f"hand {hand:.4f} kAU, code {code:.4f} kAU")
    RES[f"rM_kAU_{foot}"] = code

# ======================================================================== K3: RE with ge := a0 equals RM on the DR4 bins
P("\nK3: RE key with g_e set to a0 reproduces RM's per-pair S on the DR4 bins")
B = M.harness("bins")
for foot in FOOT:
    a0 = A0[foot]; r = B.pop["r3d"]; Mt = B.pop["Mt"]
    ctx = dict(r=r, M=Mt, T=B.TAU0, g=np.sqrt((G * Mt * MSUN / r ** 2) ** 2 + a0 ** 2), rho=0.0 * r)
    for sh in ("step", "gk", "din"):
        s_rm = _S0(M.single(hi_factor("RM", sh, foot)), dict(ctx, ge=a0), a0, a0)
        s_re = _S0(M.single(hi_factor("RE", sh, foot)), dict(ctx, ge=a0), a0, a0)
        check(f"K3_{foot}_{sh}", float(np.max(np.abs(s_rm - s_re))) < 1e-12, f"max |dS| {float(np.max(np.abs(s_rm - s_re))):.2e} over {r.size} pairs")

if not MUT:
    # ==================================================================== K0, K1
    P("\nK0: form B")
    for foot in FOOT:
        rec = grade(M.FORM_B, foot, "formB"); RES["members"][f"formB_{foot}"] = rec
        ref = {"canonical": 0.9925, "alt": 1.0131}[foot]
        check(f"K0_{foot}", rec.get("tally") == [10, 5, 2, 0] and abs(rec["beside"]["S4"] - ref) <= 5e-4 and rec["row"]["G2"] == "FAILS",
              f"tally {rec.get('tally')}, S4 {rec['beside']['S4']:.4f} (record {ref})")
    P("\nK1: MUT1 best canonical member")
    rec = grade(K1_MEMBER, "canonical", "MUT1best"); RES["members"]["MUT1best_canonical"] = rec
    b = rec["beside"]
    ok = rec.get("tally") == [11, 4, 2, 0] and abs(b["chi2"] - 10.111) <= 2e-3 and abs(b["S4"] - 1.1719) <= 2e-3 \
        and abs(b["EXT"] - 1.1739) <= 2e-3 and abs(b["park"] - 0.4248) <= 2e-3
    check("K1", ok, f"tally {rec.get('tally')}, chi2 {b['chi2']:.3f}, S4 {b['S4']:.4f}, EXT {b['EXT']:.4f}, G1 {b['park']:.4f}")

    # ==================================================================== C1: P18H (derivation summary; numbers beside)
    P("\nC1: P18H on a binary moving through the Milky Way's clock")
    P("  HCK1 D2 (sympy, Lean holder_cancels): sigma = -2 m_K2 A_h00 cancels the held clock's charge for every source")
    P("  velocity, j = 0; G_N = G, gamma = 1, alpha1 = alpha2 = 0. The law's phantom lives in the QUMOND sector (not in")
    P("  the quadratic khronon action) and its screen S is untouched, so the binary's field is form B's: card = K0's.")
    MPC = 3.0857e22; KAU = 1e3 * AU
    for mu_mpc, lab in ((1.417e5, "Mars ceiling"), (8.889e6, "BBN floor (excluded by Mars)"), (1.00, "CTS1 upper end")):
        mu = mu_mpc / MPC
        for rk in (2, 10, 30):
            x = mu * rk * KAU; f = math.cos(x) + x * math.sin(x) - 1
            P(f"  literal static held-clock excess at {rk:2d} kAU, mu_K {mu_mpc:.4g}/Mpc ({lab}): x {x:.3e}, f {f:.3e}")
    RES["C1"] = dict(word="NOT A SCREEN (NEUTRAL)", card="= form B (K0)",
                     cap_30kAU=dict(x=1.417e5 / MPC * 30 * KAU, f=math.cos(1.417e5 / MPC * 30 * KAU) + (1.417e5 / MPC * 30 * KAU) * math.sin(1.417e5 / MPC * 30 * KAU) - 1))

# ======================================================================== C2: natural members (MUTATE: g* = 0)
P("\nC2: zero-new-constant field-switch members" + (" -- MUTATE g* = 0" if MUT else ""))
for foot in FOOT:
    for kind, sh in NAT:
        lab = f"N-{kind}-{sh}"
        g = natural(kind, sh, foot, gstar=(0.0 if MUT else None))
        rec = grade(g, foot, lab); RES["members"][f"{lab}_{foot}"] = rec
        passes = (rec["word"] == "KEEPS THE TEN AND PASSES G2")
        if passes and not MUT:
            rob = {}
            for sc in (0.9, 1.1):
                r2 = grade(natural(kind, sh, foot, scale=sc), foot, f"{lab}x{sc}")
                rob[f"x{sc}"] = dict(G2_B=r2["beside_words"]["G2_B"], word=r2["word"], S4=r2["beside"]["S4"],
                                    EXT=r2["beside"]["EXT"], chi2=r2["beside"]["chi2"])
            rec["robust"] = rob; rec["ROBUST"] = all(v["G2_B"] == "PASSES" for v in rob.values())
if MUT:
    rec = grade(M.member(scr=M.switch(0.0, K1_MEMBER["scr"]["hi"], K1_MEMBER["scr"]["lo"])), "canonical", "MUT1best g*=0")
    RES["members"]["MUT1best_gstar0_canonical"] = rec
    bites = all(RES["members"][k]["beside_words"]["G6"] == "FAILS" for k in RES["members"])
    check("MUTATE_bites", bites, "every member reads G6 FAILS with every body on the hi branch" if bites else
          "some member keeps G6 with g* = 0: " + ", ".join(k for k in RES["members"] if RES["members"][k]["beside_words"]["G6"] != "FAILS"))
else:
    P("\nC2 lane words")
    RES["C2_words"] = {}
    for foot in FOOT:
        ks = [k for k in RES["members"] if k.startswith("N-") and k.endswith(foot)]
        keep = [k for k in ks if RES["members"][k]["word"] == "KEEPS THE TEN AND PASSES G2"]
        rob = [k for k in keep if RES["members"][k].get("ROBUST")]
        w = "NATURAL ROUTE FOUND" if rob else ("NATURAL ROUTE FOUND, TUNED" if keep else "NO NATURAL ROUTE")
        RES["C2_words"][foot] = dict(word=w, keep=keep, robust=rob)
        P(f"  {foot}: {w}  (keep-the-ten-and-pass: {keep or 'none'}; robust: {rob or 'none'})")

# ======================================================================== C3 / C4 (record)
v4 = os.path.join(REPO, "closure_2026_12_10/V4K2_kdbi_tidal_gate_a0/RESULT.md")
RES["C3"] = dict(word="COVERED BY ALT1 (G2 and G6-central exclusive for any screen antitone in T)",
                 v4k2_result_on_disk=os.path.exists(v4))
P(f"\nC3: V4K2 W(T) COVERED BY ALT1; V4K2 RESULT.md on disk: {os.path.exists(v4)}")
P("C4: KMS1 (outcome B: no motion member gives the boost) and BFG1 (lock proxy locks binaries and Pal 4 alike) cited.")

RES["peak_rss_gb"] = peak_gb(); RES["wall_s"] = round(time.time() - T0, 1)
P(f"\npeak RSS {RES['peak_rss_gb']:.2f} GB, wall {RES['wall_s']} s; checks failed: {[k for k, v in CHECKS.items() if not v['ok']] or 'none'}")
json.dump(RES, open(os.path.join(HERE, f"fxg2{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"fxg2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
