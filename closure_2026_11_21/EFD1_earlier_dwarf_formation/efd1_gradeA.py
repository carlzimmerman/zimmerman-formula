#!/usr/bin/env python3
"""EFD1 part-A grader (FROZEN_CRITERIA.md sections 2, 5, 6): CLA4's analyse (copied unchanged, r_conv omitted) per run at its
own mass; paired ratios rho_A against the A = 0 controls (mass-corrected with DRQ1's beta_0), the resolution step rho_E3 at
9.4 seed 0, D_ext = DRQ1's spec x rho_A x rho_E3 with its one-sided 95 % bound; cell, dwarf and giants words per footing
and amplitude; KA-0, KA-A0, KA-A1, KA-A2; MUTATE MU-A0 / MU-A1 / MU-G.
  python3 -s -E -B efd1_gradeA.py              -> efd1_gradeA.json / .out, efd1_gradeA_MUTATE.json / .out
  python3 -s -E -B efd1_gradeA.py --decide A3  -> one line ending "DELIVERS" or "DOES NOT DELIVER" (the driver's stop rule)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, filecmp, difflib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs"); CLA4 = os.path.join(HERE, "..", "CLA4_relaxation_or_physics"); ESW1 = os.path.join(HERE, "..", "ESW1_early_switch_k1")
DECIDE = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--decide" else None
OUT, OUTM = [], []
def P(*a, m=False):
    s = " ".join(str(x) for x in a)
    if not DECIDE: print(s, flush=True)
    (OUTM if m else OUT).append(s)
S = json.load(open(os.path.join(HERE, "cla4_setup.json"))); FB, XS = S["FB_ref"], S["XS"]
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
DRQ = json.load(open(os.path.join(HERE, "..", "DRQ1_dwarf_requirement", "drq1_spec.json")))
DES = json.load(open(os.path.join(HERE, "efd1_design.json"))); KB = DES["k_b"]; S45 = DES["draw_10p45"]
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3); LO = 0.794; HI = 1.26; Z95 = 1.645
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5)
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
CFG = {"R2": (58, "0.444444", 58), "E3": (66, "0.296296", 58)}
def fname(T, s, cid, A, kb):
    Ng, e, modes = CFG[cid]
    return f"cla4_H_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}_fix" + (f"_bA{A:g}_kb{kb:g}" if A > 0 else "") + ".npz"
def path(T, s, cid, A, kb, own_only=False):
    f = fname(T, s, cid, A, kb)
    dirs = [RUNS] if (own_only or A > 0) else [os.path.join(CLA4, "runs"), os.path.join(ESW1, "runs"), RUNS]
    for d in dirs:
        if os.path.exists(os.path.join(d, f)): return os.path.join(d, f)
    return None
def rowval(ft, z, k, lMb):
    rr = [RRG[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    Rk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["R_k_kpc"]) for r in rr]))
    xk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["x_k"]) for r in rr]))
    return Rk, float(np.interp(lMb, GRID, [r["demand"] for r in rr])), xk
def Xlaw(x): return (-1 + math.sqrt(1 + 4 * x * x)) / 2          # X^2 + X = x^2 (DRQ1 Q1)
_C = {}
def analyse(f, z):
    """CLA4's analyse (D_k, f_k at the run's own mass), plus D at R_k / 2 (reported)."""
    if (f, z) in _C: return _C[(f, z)]
    zz = np.load(f, allow_pickle=True); meta, sn = zz["meta"].item(), zz["snaps"].item(); s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]
    Mp = np.cumsum(m[o]); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max(); Cta = Mp[i]; Mta = M[i]
    lMb = math.log10((1 - FB) * Mta / XS)
    A = dict(lMb=lMb, Nta=int(i + 1), cells={})
    for ft in FOOTS:
        for k in KS:
            Rk, dem, xk = rowval(ft, z, k, lMb); ins = r < Rk; inh = r < Rk / 2
            F = float(m[ins].sum() / Cta); fk = float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum()) if ins.any() else float("nan")
            A["cells"][(ft, k)] = dict(Rk=Rk, F=F, D=XS * F / dem, f=fk, D_half=XS * float(m[inh].sum() / Cta) / Xlaw(xk / 2))
    _C[(f, z)] = A; return A
def D_of(f, z, ft, k): return analyse(f, z)["cells"][(ft, k)]["D"]
def lM_of(f, z): return analyse(f, z)["lMb"]

RES = dict(lane="EFD1", part="A", criteria_sha256=SHA, k_b=KB, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.", amps={}, known_answers={})
MUT = dict(lane="EFD1", part="A MUTATE", note=RES["note"])
AMPS = [nm for nm in ("A3", "A2", "A1") if path(9.4, 0, "R2", DES["A"][nm], KB)]
def grade_amp(nm, zero=False, supply=1.0):
    """per footing: cells, dwarf word, giants word, delivers. zero: rho_A = rho_E3 = 1 (MU-A0); supply: D x supply (MU-A1)."""
    A = DES["A"][nm]; d90 = DES["prescreen"][nm]["draws_9p0"]; out = {}
    pairs = {9.4: [(s, path(9.4, s, "R2", A, KB), path(9.4, s, "R2", 0.0, KB)) for s in (0, 8, 19)],
             9.0: [(s, path(9.0, s, "R2", A, KB), path(9.0, s, "R2", 0.0, KB)) for s in d90],
             10.45: [(S45, path(10.45, S45, "R2", A, KB), path(10.45, S45, "R2", 0.0, KB))]}
    pairs = {T: [p for p in v if p[1] and p[2]] for T, v in pairs.items()}
    e3 = (path(9.4, 0, "E3", A, KB), path(9.4, 0, "R2", A, KB), path(9.4, 0, "E3", 0.0, KB), path(9.4, 0, "R2", 0.0, KB))
    complete = len(pairs[9.4]) == 3 and len(pairs[9.0]) == 3 and len(pairs[10.45]) == 1 and all(e3)
    for ft in FOOTS:
        cells = {}; giants = {}
        for z in ZS:
            for k in KS:
                b0 = DRQ["scaling"][f"{ft}|z{z}|k{k}"]["beta0"]
                if all(e3):
                    rE3 = (D_of(e3[0], z, ft, k) / D_of(e3[1], z, ft, k)) / (D_of(e3[2], z, ft, k) / D_of(e3[3], z, ft, k))
                else: rE3 = float("nan")
                for T in (9.4, 9.0, 10.45):
                    ls = [math.log(D_of(fa, z, ft, k) / D_of(f0, z, ft, k)) - b0 * math.log(10) * (lM_of(fa, z) - lM_of(f0, z)) for s, fa, f0 in pairs[T]]
                    if not ls: continue
                    rho = math.exp(float(np.mean(ls))); se = float(np.std(ls, ddof=1) / math.sqrt(len(ls))) if len(ls) > 1 else 0.0
                    raw = dict(D_A=[D_of(fa, z, ft, k) for s, fa, f0 in pairs[T]], D_0=[D_of(f0, z, ft, k) for s, fa, f0 in pairs[T]],
                               lM_A=[lM_of(fa, z) for s, fa, f0 in pairs[T]], lM_0=[lM_of(f0, z) for s, fa, f0 in pairs[T]],
                               f_A=[analyse(fa, z)["cells"][(ft, k)]["f"] for s, fa, f0 in pairs[T]],
                               Dhalf_ratio=[analyse(fa, z)["cells"][(ft, k)]["D_half"] / analyse(f0, z)["cells"][(ft, k)]["D_half"] for s, fa, f0 in pairs[T]],
                               seeds=[s for s, fa, f0 in pairs[T]])
                    key = f"{ft}|z{z}|k{k}|{T}"
                    if T == 10.45:
                        Dg = DRQ["deficit"][key]["D"]["gen"]; r_ = 1.0 if zero else rho
                        giants[f"z{z}|k{k}"] = dict(D_gen=Dg, rho=rho, D=Dg * r_ * supply, raw=raw)
                    else:
                        Ds = DRQ["deficit"][key]["D"]["ext"]; r_, e_ = (1.0, 1.0) if zero else (rho, rE3)
                        Dx = Ds * r_ * e_ * supply; st = math.sqrt(se ** 2 + (0.0 if zero else math.log(rE3)) ** 2) if np.isfinite(rE3) else float("nan")
                        Du, Dl = Dx * math.exp(Z95 * st), Dx * math.exp(-Z95 * st)
                        w = "DELIVERED" if Dx >= LO else "SHORT" if Du < LO else "BORDERLINE"
                        cells[f"{T}|z{z}|k{k}"] = dict(D_spec_ext=Ds, rho_A=rho, SE=se, rho_E3=rE3, D_ext=Dx, D_up=Du, D_lo=Dl, sigma_tot=st, word=w, raw=raw)
        sh = [c for c, v in cells.items() if v["word"] == "SHORT"]
        dw = ("NOT COMPLETE" if not complete else "DWARFS DELIVERED" if all(v["word"] == "DELIVERED" for v in cells.values())
              else f"DWARFS SHORT ({', '.join(sh)})" if sh else "DWARFS BORDERLINE")
        over = [c for c, v in giants.items() if v["D"] > HI]
        gw = "NOT COMPLETE" if not giants else f"GIANTS OVERSUPPLIED ({', '.join(over)})" if over else "GIANTS IN BAND"
        out[ft] = dict(complete=complete, cells=cells, giants=giants, dwarf_word=dw, giants_word=gw,
                       delivers=bool(complete and dw == "DWARFS DELIVERED" and gw == "GIANTS IN BAND"))
    return out

if DECIDE:
    g = grade_amp(DECIDE)
    d = any(g[ft]["delivers"] for ft in FOOTS)
    print(f"{DECIDE}: " + "; ".join(f"{ft} {g[ft]['dwarf_word']} / {g[ft]['giants_word']}" for ft in FOOTS) + (" -> DELIVERS" if d else " -> DOES NOT DELIVER"))
    sys.exit(0)

P(f"EFD1 part-A grader; criteria sha256 {SHA}; k_b {KB:.5f} / Mpc; amplitudes run: {AMPS}")
# ---------------- known answers
KA = {}
KA["KA_A1"] = dict(pass_=bool(filecmp.cmp(os.path.join(HERE, "cla4_kernel.py"), os.path.join(CLA4, "cla4_kernel.py"), shallow=False)
                              and filecmp.cmp(os.path.join(HERE, "cla4_setup.json"), os.path.join(CLA4, "cla4_setup.json"), shallow=False)))
dl = [l for l in difflib.unified_diff(open(os.path.join(CLA4, "cla4_nbody.py")).read().splitlines(), open(os.path.join(HERE, "efd1_nbody.py")).read().splitlines(), lineterm="", n=0)
      if (l.startswith("+") or l.startswith("-")) and not l.startswith(("+++", "---"))]
def _undo(t):
    """efd1_nbody.py with this lane's boost edits undone, string for string (they are the only edits)."""
    t = t.replace(t[t.index('"""EFD1 copy') + 3:t.index('CLA4 copy of CLA3')], "", 1)
    t = t.replace('BA = float(sys.argv[10]) if len(sys.argv) > 10 else 0.0     # EFD1: boost amplitude A\nBKB = float(sys.argv[11]) if len(sys.argv) > 11 else 0.0    # EFD1: break k_b (1/Mpc); 0 -> f = 1 everywhere\nBP = float(sys.argv[12]) if len(sys.argv) > 12 else 4.0     # EFD1: f exponent p\n', "", 1)
    t = t.replace(' + (f"_bA{BA:g}_kb{BKB:g}" if BA > 0 else "")', "", 1)
    t = t.replace('    out[m] = np.exp(v)\n    if BA > 0:                                                  # EFD1: the boost (k here in 1/kpc -> 1/Mpc)\n        km = k[m] * 1000.0\n        fb = np.ones_like(km) if BKB <= 0 else (km / BKB) ** BP / (1.0 + (km / BKB) ** BP)\n        out[m] = out[m] * (1.0 + BA * fb)\n    return out\n', '    out[m] = np.exp(v); return out\n', 1)
    t = t.replace('info = dict(boost_A=BA, boost_kb=BKB, boost_p=BP, T=lMg,', 'info = dict(T=lMg,', 1)
    return t
KA["KA_A2"] = dict(changed_lines=dl, pass_=bool(_undo(open(os.path.join(HERE, "efd1_nbody.py")).read()) == open(os.path.join(CLA4, "cla4_nbody.py")).read()))
P("KA-A1 (kernel, setup byte-identical): " + ("PASS" if KA["KA_A1"]["pass_"] else "FAIL"))
P(f"KA-A2 (efd1_nbody.py with the boost edits undone equals cla4_nbody.py byte for byte; {len(dl)} changed lines): " + ("PASS" if KA["KA_A2"]["pass_"] else "FAIL"))
for l in dl: P("    " + l[:160])
fk0 = path(9.4, 0, "R2", 0.0, KB, own_only=True); fc4 = os.path.join(CLA4, "runs", fname(9.4, 0, "R2", 0.0, KB))
if fk0:
    dev = max(abs(D_of(fk0, z, ft, k) / D_of(fc4, z, ft, k) - 1) for z in ZS for ft in FOOTS for k in KS)
    KA["KA_0"] = dict(max_rel=dev, pass_=bool(dev <= 1e-12))
else: KA["KA_0"] = dict(max_rel=None, pass_=False)
P(f"KA-0 (A = 0 re-run of CLA4 9.4 seed 0 R2 equals CLA4's file, D_2 / D_3, z 0 / 0.3, both footings): max rel {KA['KA_0']['max_rel']} -> {'PASS' if KA['KA_0']['pass_'] else 'FAIL'}")
# KA-A0: at A = 0 the formula returns DRQ1's numbers exactly (rho = rho_E3 = 1)
g0 = grade_amp("A3", zero=True) if AMPS else None
ka0 = bool(g0 and all(abs(c["D_ext"] - DRQ["deficit"][f"{ft}|{k_.split('|')[1]}|{k_.split('|')[2]}|{k_.split('|')[0]}"]["D"]["ext"]) == 0 for ft in FOOTS for k_, c in g0[ft]["cells"].items())
          and all(abs(c["D"] - c["D_gen"]) == 0 for ft in FOOTS for c in g0[ft]["giants"].values()))
KA["KA_A0"] = dict(pass_=ka0); P(f"KA-A0 (rho = 1 returns DRQ1's D_ext and D_gen exactly): {'PASS' if ka0 else 'FAIL'}")
KA["KA_D"] = dict(pass_=bool(DES["KA_D"])); KA["KA_PRE"] = dict(pass_=bool(DES["KA_PRE"]))
P(f"KA-D (design) {'PASS' if DES['KA_D'] else 'FAIL'}; KA-PRE (pre-screen copy) {'PASS' if DES['KA_PRE'] else 'FAIL'}")
RES["known_answers"] = KA; kaok = all(v["pass_"] for v in KA.values())

# ---------------- per amplitude
for nm in AMPS:
    g = grade_amp(nm); RES["amps"][nm] = dict(A=DES["A"][nm], sigma_ratio=DES["amps"][nm]["ratio"], footings=g)
    P(f"\n=== {nm}: A = {DES['A'][nm]:.4f}, k_b {KB:.4f} / Mpc; sigma ratio 9.0 {DES['amps'][nm]['ratio']['9.0']:.4f}, 9.4 {DES['amps'][nm]['ratio']['9.4']:.4f}, "
      f"10.45 {DES['amps'][nm]['ratio']['10.45']:.4f}; 9.0 draws {DES['prescreen'][nm]['draws_9p0']}; 10.45 draw {S45}")
    for ft in FOOTS:
        G = g[ft]
        P(f"[{ft}] dwarf word: {G['dwarf_word']}; giants word: {G['giants_word']}; delivers: {G['delivers']}")
        for c, v in G["cells"].items():
            r = v["raw"]
            P(f"  {c:12s} spec D_ext {v['D_spec_ext']:.3f} x rho_A {v['rho_A']:.4f} (SE {v['SE']:.4f}) x rho_E3 {v['rho_E3']:.4f} = D_ext {v['D_ext']:.3f} "
              f"[{v['D_lo']:.3f}, {v['D_up']:.3f}] -> {v['word']} | per seed {r['seeds']}: D(A) {', '.join(f'{x:.3f}' for x in r['D_A'])}; "
              f"D(0) {', '.join(f'{x:.3f}' for x in r['D_0'])}; logMb(A) {', '.join(f'{x:.2f}' for x in r['lM_A'])} vs {', '.join(f'{x:.2f}' for x in r['lM_0'])}; "
              f"f_k(A) {', '.join(f'{x:.2f}' for x in r['f_A'])}; D(R_k/2) ratio {', '.join(f'{x:.3f}' for x in r['Dhalf_ratio'])}")
        for c, v in G["giants"].items():
            r = v["raw"]
            P(f"  10.45 {c}: D_gen {v['D_gen']:.3f} x rho {v['rho']:.4f} = {v['D']:.3f} | raw R2 D(A) {r['D_A'][0]:.3f} vs D(0) {r['D_0'][0]:.3f}; logMb {r['lM_A'][0]:.3f} vs {r['lM_0'][0]:.3f}")
    # reported: direct geometric means at R2 (unpaired)
    for T in (9.4, 9.0):
        for ft in FOOTS:
            v = [g[ft]["cells"][f"{T}|z{z}|k{k}"]["raw"]["D_A"] for z in ZS for k in KS]
            P(f"  reported, direct geometric mean D at R2 (own masses), {ft} {T}: " + ", ".join(f"z{z} k{k} {math.exp(np.mean(np.log(x))):.3f}"
              for (z, k), x in zip([(z, k) for z in ZS for k in KS], v)))

# ---------------- MUTATE
deliv = [nm for nm in AMPS if any(RES["amps"][nm]["footings"][ft]["dwarf_word"] == "DWARFS DELIVERED" for ft in FOOTS)]
allshort = AMPS and all(RES["amps"][nm]["footings"][ft]["dwarf_word"].startswith("DWARFS SHORT") for nm in AMPS for ft in FOOTS)
MU = {}
for ft in FOOTS:
    m = {}
    for nm in AMPS:                                       # per footing and amplitude where the dwarf word is DELIVERED (A3 frozen; A2 POST HOC, A2 amendment)
        base = RES["amps"][nm]["footings"][ft]["dwarf_word"]
        if base != "DWARFS DELIVERED": continue
        w = grade_amp(nm, zero=True)[ft]["dwarf_word"]
        m[f"MU_A0_{nm}"] = dict(applicable=True, amp=nm, base=base, twin=w, bites=bool(w.startswith("DWARFS SHORT")))
    m["MU_A0"] = m.get("MU_A0_A3", dict(applicable=False))
    if "A3" in AMPS:
        w = grade_amp("A3", supply=2.5)[ft]["dwarf_word"]; base = RES["amps"]["A3"]["footings"][ft]["dwarf_word"]
        m["MU_A1"] = dict(applicable=bool(allshort), base=base, twin=w, bites=bool(not w.startswith("DWARFS SHORT")))
    fmg = path(10.45, S45, "R2", DES["A"]["A3"], 0.0); f0 = path(10.45, S45, "R2", 0.0, KB)
    if fmg and f0 and "A3" in AMPS:
        gm = {}
        for z in ZS:
            for k in KS:
                b0 = DRQ["scaling"][f"{ft}|z{z}|k{k}"]["beta0"]
                rho = math.exp(math.log(D_of(fmg, z, ft, k) / D_of(f0, z, ft, k)) - b0 * math.log(10) * (lM_of(fmg, z) - lM_of(f0, z)))
                gm[f"z{z}|k{k}"] = DRQ["deficit"][f"{ft}|z{z}|k{k}|10.45"]["D"]["gen"] * rho
        over = [c for c, v in gm.items() if v > HI]; w = f"GIANTS OVERSUPPLIED ({', '.join(over)})" if over else "GIANTS IN BAND"
        base = RES["amps"]["A3"]["footings"][ft]["giants_word"]
        m["MU_G"] = dict(D=gm, word=w, base=base, applicable=bool(base == "GIANTS IN BAND"), sees_oversupply=bool(w.startswith("GIANTS OVERSUPPLIED")),
                         bites=(bool(w.startswith("GIANTS OVERSUPPLIED")) if base == "GIANTS IN BAND" else None),
                         raw=dict(D_mug=[D_of(fmg, z, ft, k) for z in ZS for k in KS], lM=[lM_of(fmg, z) for z in ZS]))
    else: m["MU_G"] = dict(word="NOT RUN", bites=None)
    MU[ft] = m
    for k_, v in m.items():
        P(f"[{ft}] MUTATE {k_}: " + json.dumps({kk: vv for kk, vv in v.items() if kk != "raw"}), m=True)
MUT["footings"] = MU; RES["MUTATE"] = MU
for l in OUTM: P(l)
P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "efd1_gradeA.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "efd1_gradeA.out"), "w").write("\n".join(OUT) + "\n")
json.dump(MUT, open(os.path.join(HERE, "efd1_gradeA_MUTATE.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "efd1_gradeA_MUTATE.out"), "w").write("\n".join(OUTM) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
