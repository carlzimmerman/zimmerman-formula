#!/usr/bin/env python3
"""RGE1 light run (FROZEN_CRITERIA.md dad9ec1087): known answers KA1-KA5, KA7; gates G1, G2, G4, G5, G6 in modes law
(the known answer KA6), adopted (primary), Mm, Mp (layout mass -/+0.3 dex) and allslow (reported); bounds G7, G8.
EUC17's euc17.py --A2 and EUC20's euc20_bins.py are executed unmodified under their own paths with EUC1's engine
wrapped (rge1_layout.install); every file they write into their own folder is redirected to runs/<mode>/.
  nice -n 19 python3 -I -B rge1_run.py            -> rge1_run.json / .out
  nice -n 19 python3 -I -B rge1_run.py --mutate   -> rge1_run_MUTATE.json / .out (wrong twin: sign of D flipped)
G3 (EUC18 through EUC13) is rge1_euc13.py. Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, io, csv, json, math, time, builtins, runpy, contextlib, importlib.util
import numpy as np
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import rge1_layout as RL
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
if MUT: RL.SIGN[0] = -1.0
DATA = os.path.join(REPO, "_external_data", "euclid_dr1_eclipse")
D12, D13, D14 = (os.path.join(REPO, d) for d in ("closure_2026_11_12", "closure_2026_11_13", "closure_2026_11_14"))
EUC17D = os.path.join(D13, "EUC17_mask_aperture_mass_reread"); EUC20D = os.path.join(D14, "EUC20_mask_mass_grade_b_reread")
EUC16D = os.path.join(D13, "EUC16_better_arc_finder_source_redshifts"); RSC1D = os.path.join(REPO, "closure_2026_11_29", "RSC1_rule_six_row_census")
FOOTS = RL.FOOTS
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
RES = dict(lane="RGE1", criteria="dad9ec1087", twin=MUT, note="Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
def finish(code):
    RES["wall_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0
    P(f"Compute: wall {RES['wall_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, one process.")
    P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
    json.dump(RES, open(os.path.join(HERE, f"rge1_run{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    open(os.path.join(HERE, f"rge1_run{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(code)

P(f"RGE1 light run{' (WRONG TWIN: sign of D flipped)' if MUT else ''}. Criteria dad9ec1087.")
E = RL.import_euc1(); RL.install(E)
NS = RL.xj1(); KPCx = 3.0857e19
P(f"XJ1 prefix executed [{time.time() - T0:.0f} s]; layout a0 {NS['S']['A0']}; lanes' a0 {E.FOOT}")
FAST = RL.membership(); RL.CFG["fast_ids"] = FAST
P(f"membership (EUC20's LNJ1 rerun at the in-mask mass): above v* {len(FAST['canonical'])} / {len(FAST['alt'])}")

# ================================================================== known answers
KA = {}
def ka(name, ok, what):
    KA[name] = dict(ok=bool(ok), what=what); P(f"{'PASS' if ok else 'FAIL'} {name}: {what}")
# KA1, KA2, KA3 (RSC1's): layout through this lane's D (M3 = Mph + D)
LMW = math.log10(6.681e10); MW = {ft: RL.layout(ft, LMW, 0.0) for ft in FOOTS}
def mratio(L, r):
    x = r * KPCx / L["rM"]; return float((1.0 + float(L["Mph"](x) + L["D"](x))) / (1.0 + float(L["law_cap"](x))))
KA2T = {"canonical": {150: 10.7 / 10.4, 200: 13.8 / 13.7, 273: 17.5 / 18.6}, "alt": {150: 11.3 / 11.4, 200: 14.3 / 15.1, 273: 18.0 / 20.4}}
R3MW = {ft: MW[ft]["xset"] * MW[ft]["rM"] / KPCx for ft in FOOTS}
ka("KA1", all(abs(R3MW[ft] - 99.0) <= 1.0 for ft in FOOTS), "Milky Way R_3 " + " / ".join(f"{R3MW[ft]:.2f}" for ft in FOOTS) + " kpc (99 +- 1)")
d2 = max(abs(mratio(MW[ft], r) - v) for ft in FOOTS for r, v in KA2T[ft].items())
ka("KA2", d2 <= 0.01, f"mass ratios against xj1_mw.out's lines, max dev {d2:.4f} (0.01)")
sis = lambda x: np.minimum(np.asarray(x, float), 1.0)
d3 = max(abs(RL.projector(sis, u, 5.0) / (u * math.acos(u) + 1.0 - math.sqrt(1.0 - u * u)) - 1.0) for u in (0.05, 0.2, 0.5))
ka("KA3", d3 <= 1e-3, f"projector on a cut isothermal sphere, max rel dev {d3:.1e} (1e-3)")
# KA4: RSC1's lens numbers in RSC1's convention, through this lane's D
from scipy.integrate import quad
H0s = 67.74e3 / 3.0856775814913673e22; OM = 0.3089; CL = 299792458.0
def DA_kpc(z): return CL / H0s * quad(lambda t: 1.0 / math.sqrt(OM * (1 + t) ** 3 + 1 - OM), 0, z, epsabs=0, epsrel=1e-10)[0] / (1 + z) / KPCx
LENS = []
for r in csv.DictReader(open(os.path.join(D13, "LNJ1_joint_switch_on_euclid_lenses", "lnj1_per_lens.csv"), newline="")):
    try: z, th, lm = float(r["z_l"]), float(r["theta_E_arcsec"]), float(r["log_Mstar_common"])
    except ValueError: continue
    if not (z > 0 and th > 0 and math.isfinite(lm)): continue
    LENS.append((r["unique_identifier"], z, th, lm, th / 206264.806 * DA_kpc(z)))
def rsc1_dex(ft, l):
    L = RL.layout(ft, l[3], l[1]); x0 = l[4] * KPCx / L["rM"]
    C3 = lambda x: L["Mph"](x) + L["D"](x)
    return math.log10((1.0 + RL.projector(C3, x0, L["xta"])) / (1.0 + RL.projector(L["law_cap"], x0, L["xta"])))
rs = json.load(open(os.path.join(RSC1D, "rsc1_census.json")))["rows"]
import re
ka4 = True; K4 = {}
for ft in FOOTS:
    d = np.array([rsc1_dex(ft, l) for l in LENS]); th = np.array([l[2] for l in LENS])
    for row, m in (("39", np.ones(len(d), bool)), ("40", th >= 1.7)):
        txt = rs[row]["detail"][ft]; nums = re.search(r"largest change ([\d.]+) dex, median ([\d.]+), signed range ([-+\d.]+) to ([-+\d.]+); above the line (\d+)", txt)
        ref = [float(nums.group(i)) for i in range(1, 5)] + [int(nums.group(5))]
        got = [float(np.max(np.abs(d[m]))), float(np.median(np.abs(d[m]))), float(np.min(d[m])), float(np.max(d[m])), int((np.abs(d[m]) > 0.02).sum())]
        ok = all(abs(a - b) <= 2e-4 for a, b in zip(got[:4], ref[:4])) and got[4] == ref[4]; ka4 &= ok
        K4[f"{ft}|row{row}"] = dict(got=got, rsc1=ref, ok=ok)
        P(f"  KA4 [{ft}] row {row}: largest {got[0]:.4f}, median |.| {got[1]:.4f}, signed {got[2]:+.4f} to {got[3]:+.4f}, above 0.02: {got[4]}  (RSC1: {ref[0]:.4f}, {ref[1]:.4f}, {ref[2]:+.4f} to {ref[3]:+.4f}, {ref[4]}) -> {'ok' if ok else 'DIFFERS'}")
ka("KA4", ka4, "RSC1's printed lens numbers (rows 39 and 40, both footings) reproduced through this lane's D within 2e-4 dex")
RES["KA4_detail"] = K4
RES["KA"] = KA
if not all(v["ok"] for v in KA.values()):
    P("A known answer fails: no label is printed."); finish(1)

# KA5: tables against direct projections; KA7: SI hand check
TB = RL.tables(log=P, cache=os.path.join(HERE, f"rge1_tables{TAG}.npz")); RL.CFG["tables"] = TB
P(f"tables ready: grid {len(RL.LG)} x {len(RL.ZT)} x {len(RL.LU)} per footing [{time.time() - T0:.0f} s]")
rows_all, _ = E.load(DATA); E.OUT.clear(); BYID = {r["id"]: r for r in rows_all}
Sm, _ = E.select(rows_all, ("A", "B")); Pm, _ = E.select(rows_all, ("A",))
rng = np.random.default_rng(20261129); G_l, Msun_l, A0_l = NS["S"]["G"], NS["S"]["Msun"], NS["S"]["A0"]
k5 = {}
for ft in FOOTS:
    pick = rng.choice(len(Sm), 400, replace=False); bb = rng.uniform(-0.5, 1.0, 400)
    smp = [Sm[i] for i in pick]; z = E.arr(smp, "z"); RE = E.arr(smp, "tE") * E.ARCSEC * E.EUCLID.DA(z)
    eng = E._rge1_base_engine(RE, E.arr(smp, "te") * E.ARCSEC * E.EUCLID.DA(z), E.arr(smp, "n"), 10.0 ** E.arr(smp, "lm") * E.MSUN)
    base = eng.M2D(10.0 ** bb, E.FOOT[ft], "S")
    es, ef = [], []
    for i in range(400):
        lM = float(E.arr([smp[i]], "lm")[0] + bb[i]); Mb = 10.0 ** lM * Msun_l; L = RL.layout(ft, lM, float(z[i])); u = RE[i] / L["rM"]
        dt = Mb * RL.interp3(TB[ft]["Q"], lM, z[i], math.log10(u)) * u * u * RL.SIGN[0]
        dd = Mb * RL.projector(L["D"], u, RL.RMAX_KPC * KPCx / L["rM"], n=6000); es.append(abs(dt - dd) / base[i])
        if i < 100:
            Rf = RL.reference(ft, lM, float(z[i])); rt = 10.0 ** RL.interp3(TB[ft]["R"], lM, z[i], math.log10(u)); rd = RL.projector(Rf["C"], u, Rf["xta"], n=6000)
            ef.append(abs(rt / rd - 1.0))
    k5[ft] = dict(slow_max=float(max(es)), fast_max_rel=float(max(ef)))
ka("KA5", all(k5[ft]["slow_max"] <= 1e-4 and k5[ft]["fast_max_rel"] <= 1e-3 for ft in FOOTS),
   "tables against direct projections: slow max |diff| / law mass " + " / ".join(f"{k5[ft]['slow_max']:.1e}" for ft in FOOTS) + " (1e-4); fast max rel " + " / ".join(f"{k5[ft]['fast_max_rel']:.1e}" for ft in FOOTS) + " (1e-3)")

def hand_si(lens, ft, b, fast):
    """independent route: enclosed total mass M(r) in SI, projected by the density route with scipy quad."""
    z = lens["z"]; DA = float(E.EUCLID.DA(z)); RE = lens["tE"] * E.ARCSEC * DA; Re = lens["te"] * E.ARCSEC * DA; n = lens["n"]
    Mst = 10.0 ** (lens["lm"] + b) * E.MSUN; lM = lens["lm"] + b; L = RL.layout(ft, lM, z); Rf = RL.reference(ft, lM, z); Mb = 10.0 ** lM * Msun_l
    a0 = E.FOOT[ft]
    def Mtot(r):
        if fast: return Mst * float(E.M3D_frac(r, Re, n)) + Mb * float(Rf["C"](np.array([r / Rf["rM"]]))[0])
        gN = E.G * Mst * float(E.M3D_frac(r, Re, n)) / r ** 2; gl = float(E.g_law(gN, a0, "S"))
        return r * r * gl / E.G + Mb * float(L["D"](np.array([r / L["rM"]]))[0])
    h = 1e-5
    def integ(x):
        r = math.exp(x); return (Mtot(r * math.exp(h)) - Mtot(r * math.exp(-h))) / (2 * h) * (1.0 - math.sqrt(max(1.0 - (RE / r) ** 2, 0.0)))
    knots = sorted(set([math.log(RE), math.log(1.0e6 * E.KPC)] + [math.log(v) for v in (L["xset"] * L["rM"], L["xt"] * L["rM"], L["xta"] * L["rM"], Rf["xta"] * Rf["rM"]) if RE < v < 1.0e6 * E.KPC]))
    xs = np.concatenate([np.linspace(knots[i], knots[i + 1], 25)[:-1] for i in range(len(knots) - 1)] + [[knots[-1]]])
    tw = Mtot(RE) + sum(quad(integ, xs[j], xs[j + 1], epsrel=1e-9, limit=200)[0] for j in range(len(xs) - 1))
    return tw, RE, Mst
k7 = {}
RL.CFG.update(mode="adopted", shift=0.0, fast=True)
slow_lens = next(r for r in Pm if r["id"] not in FAST["canonical"] and r["tE"] >= 1.7)
fast_lens = next(BYID[i] for i in sorted(FAST["canonical"]) if i in BYID and BYID[i] in Sm)
for tagk, L_, fst in (("slow", slow_lens, False), ("fast", fast_lens, True)):
    b = 0.2; tw, RE, Mst = hand_si(L_, "canonical", b, fst)
    eng, z, REe, _, _, _ = E.build([L_]); got = float(eng.M2D(np.array([10.0 ** b]), E.FOOT["canonical"], "S")[0])
    k7[tagk] = dict(id=L_["id"], hand=tw, engine=got, rel=abs(got / tw - 1.0), R_E_m=RE, M_star_kg=Mst)
    P(f"  KA7 {tagk} lens {L_['id']} (canonical, b = 0.2): hand {tw:.6e} kg, engine {got:.6e} kg, rel {abs(got / tw - 1):.1e}")
RL.CFG.update(mode="law")
ka("KA7", all(v["rel"] <= 1e-3 for v in k7.values()), "SI hand check of the wrapped engine, one slow and one fast lens (1e-3)")
RES["KA5_detail"] = k5; RES["KA7_detail"] = k7
if not all(v["ok"] for v in KA.values()):
    P("A known answer fails: no label is printed."); finish(1)

# ================================================================== running a source script unmodified
def run_source(src, argv, out_dir):
    os.makedirs(out_dir, exist_ok=True); real_open = builtins.open; sreal = os.path.realpath(os.path.dirname(src)); red = []
    def open_(file, mode="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in mode for c in "wax+"):
            p = os.path.realpath(os.fspath(file))
            if os.path.dirname(p) == sreal: red.append(os.path.basename(p)); file = os.path.join(out_dir, os.path.basename(p))
        return real_open(file, mode, *a, **k)
    argv0 = sys.argv; sys.argv = [src] + argv; builtins.open = open_; buf = io.StringIO(); code = 0
    try:
        with contextlib.redirect_stdout(buf): runpy.run_path(src, run_name="__main__")
    except SystemExit as ex: code = ex.code if isinstance(ex.code, int) else (0 if ex.code is None else 9)
    finally: builtins.open = real_open; sys.argv = argv0
    open(os.path.join(out_dir, os.path.basename(src) + ".stdout.txt"), "w").write(buf.getvalue())
    return code, sorted(set(red))
for k in ("EUC17_MUTATE", "EUC20_MUTATE", "EUC1_MUTATE", "EUC4_MUTATE"): os.environ.pop(k, None)

def load_mod(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
X17 = load_mod("euc17_ro", os.path.join(EUC17D, "euc17.py")); M17 = X17.load_masks()
SRC16 = [r for r in csv.DictReader(open(os.path.join(EUC16D, "euc16_sources.csv"), newline="")) if r["in_P"] == "True" and r["class_TB"] == "SECURE" and r["b_S_canonical"].strip()]
MASK17 = {r["unique_identifier"]: float(r["mask_radius_arcsec"]) for r in csv.DictReader(open(os.path.join(EUC17D, "euc17_masks.csv"))) if r["has_mask"] == "1"}
Wm = [r for r in Sm if r["tE"] >= 1.7]

def gate_R3():
    sel = [BYID[r["unique_identifier"]] for r in SRC16]; zs = np.array([float(r["z_s"]) for r in SRC16])
    eng, z, RE, _, _, _ = E.build(sel); out = dict(N=len(sel)); bt = {}
    for nm in FOOTS:
        bt[nm] = eng.solve_b(math.pi * RE ** 2 * E.EUCLID.sigcr(z, zs), E.FOOT[nm], "S")
    ids = [r["id"] for r in sel]; te = E.arr(sel, "te"); n = E.arr(sel, "n")
    out["b_raw"] = {nm: bt[nm].tolist() for nm in FOOTS}
    for v in ("primary", "F1a", "F1b", "F2", "F3a", "F3b"):
        lf = X17.logf(ids, te, n, v, M17); out[v] = {}
        for nm in FOOTS:
            st = E.stats(bt[nm] + lf); st["word"] = X17.word_gate(st); out[v][nm] = st
    out["committed_b"] = {nm: [float(r["b_S_" + nm]) for r in SRC16] for nm in FOOTS}
    return out
def gate_G6():
    out = {}
    for v, sc in (("primary", 1.0), ("F1a", 0.80), ("F1b", 1.25)):
        lf = np.array([math.log10(float(E.M2D_frac(MASK17[r["id"]], r["te"] * sc, r["n"]))) for r in Wm])
        eng, z, RE, Re, n, _ = E.build(Wm, lm=E.arr(Wm, "lm") - lf); Mt = math.pi * RE ** 2 * E.EUCLID.sigcr(z, E.ZS_INF); out[v] = {}
        for nm in FOOTS:
            base = eng.M2D(1.0, E.FOOT[nm], "S"); need = Mt > base; dM = np.where(need, Mt - base, 0.0)
            q3 = lambda x: [float(t) for t in np.percentile(x, [50, 16, 84])]
            out[v][nm] = dict(N=len(Wm), frac_need=float(np.mean(need)), dM_Msun=q3(dM / E.MSUN), share=q3(dM / Mt))
    return out

MODES = [("law", dict(mode="law", shift=0.0, fast=True)), ("adopted", dict(mode="adopted", shift=0.0, fast=True)),
         ("Mm", dict(mode="adopted", shift=-0.3, fast=True)), ("Mp", dict(mode="adopted", shift=+0.3, fast=True)),
         ("allslow", dict(mode="adopted", shift=0.0, fast=False))]
RUN = {}
for md, cfg in MODES:
    RL.CFG.update(cfg); t1 = time.time(); od = os.path.join(HERE, "runs", md); RUN[md] = {}
    c17, r17 = run_source(os.path.join(EUC17D, "euc17.py"), ["--data-dir", DATA, "--A2"], os.path.join(od, "euc17"))
    RUN[md]["euc17"] = json.load(open(os.path.join(od, "euc17", "euc17_A2_results.json"))); RUN[md]["euc17_exit"] = c17
    c20, r20 = run_source(os.path.join(EUC20D, "euc20_bins.py"), ["--data-dir", DATA], os.path.join(od, "euc20"))
    RUN[md]["euc20"] = json.load(open(os.path.join(od, "euc20", "euc20_bins_results.json"))); RUN[md]["euc20_exit"] = c20
    RUN[md]["R3"] = gate_R3(); RUN[md]["G6"] = gate_G6()
    P(f"[{md}] EUC17 exit {c17} (wrote {r17}); EUC20 bins exit {c20} (wrote {r20}); R3, G6 done [{time.time() - t1:.0f} s]")
RL.CFG.update(mode="law", shift=0.0, fast=True)

# ================================================================== KA6: law mode reproduces each lane
C17 = json.load(open(os.path.join(EUC17D, "euc17_A2_results.json"))); C20 = json.load(open(os.path.join(EUC20D, "euc20_bins_results.json")))
def same_st(a, b, tp=1e-9, tb=0.01):
    if a.get("word") != b.get("word") or a.get("N") != b.get("N"): return False
    return all(abs(a[k] - b[k]) <= tp for k in ("f25", "f0", "b_med")) and all(abs(a[k] - b[k]) <= tb for k in ("f25_lo", "f25_hi", "b_med_lo", "b_med_hi"))
L = RUN["law"]; k6 = {}
k6["G1/G4 EUC17"] = all(same_st(L["euc17"]["reread"][v][g]["stats"]["S_" + nm], C17["reread"][v][g]["stats"]["S_" + nm]) for v in C17["reread"] for g in ("R1", "R2 W_B") for nm in FOOTS)
k6["EUC17 K0"] = bool(L["euc17"]["checks"]["K0"]["ok"]); k6["EUC17 K4 (reported, not counted)"] = bool(L["euc17"]["checks"]["K4"]["ok"])
k6["G5 EUC20 H0"] = bool(L["euc20"]["H0"])
k6["G5 EUC20 bins"] = all(same_st(L["euc20"]["reread"][v][g]["S_" + nm], C20["reread"][v][g]["S_" + nm]) for v in C20["reread"] for g in ("secondary", "complement", "W_B") for nm in FOOTS)
dR3 = max(abs(a - b) for nm in FOOTS for a, b in zip(L["R3"]["b_raw"][nm], L["R3"]["committed_b"][nm]))
k6["G2 R3 boosts"] = dR3 <= 6e-5
k6["G2 R3 b_med"] = all(abs(L["R3"]["primary"][nm]["b_med"] - C17["reread"]["primary"]["R3"]["stats"]["S_" + nm]["b_med"]) <= 5e-4 for nm in FOOTS)
E18 = {"canonical": (0.294, 1.98e11), "alt": (0.258, 1.75e11)}
k6["G6 shares"] = all(abs(L["G6"]["primary"][nm]["share"][0] / E18[nm][0] - 1) <= 0.01 + 0.0005 / E18[nm][0] and abs(L["G6"]["primary"][nm]["dM_Msun"][0] / E18[nm][1] - 1) <= 0.01 for nm in FOOTS)
for k, v in k6.items(): P(f"  KA6 {k}: {'PASS' if v else 'FAIL'}")
P(f"  KA6 R3 boosts against euc16_sources.csv: max |diff| {dR3:.1e} (6e-5)")
ka("KA6", all(v for k, v in k6.items() if "not counted" not in k), "law mode reproduces EUC17 (A2), EUC20's bins, R3 and EUC18's shortfall")
RES["KA6_detail"] = k6; RES["KA"] = KA
if not KA["KA6"]["ok"]:
    P("KA6 fails: the gates it covers print no label."); finish(1)

# ================================================================== the gates, words and labels
def w17(md, v, g, nm): return RUN[md]["euc17"]["reread"][v][g]["stats"]["S_" + nm]
def w20(md, v, g, nm): return RUN[md]["euc20"]["reread"][v][g]["S_" + nm]
GATES = {}
def label(gid, row, name, key, get, committed, brackets):
    GATES[gid] = dict(row=row, name=name, key=key, ft={})
    for nm in FOOTS:
        pri = get("adopted", "primary", nm); law = get("law", "primary", nm); w = pri["word"]
        diff = [f"{md}/{v}" for md, v in brackets if get(md, v, nm)["word"] != w]
        lab = ("READING UNCHANGED" if w == committed[nm] else "READING CHANGED") + (", FRAGILE" if diff else ", ROBUST")
        GATES[gid]["ft"][nm] = dict(committed=committed[nm], law=law, adopted=pri, label=lab, flips=diff,
                                    brackets={f"{md}/{v}": dict(word=get(md, v, nm)["word"], val=get(md, v, nm)[key], lo=get(md, v, nm)[key + "_lo"], hi=get(md, v, nm)[key + "_hi"]) for md, v in brackets},
                                    allslow=get("allslow", "primary", nm))
OWN17 = [("adopted", v) for v in ("F1a", "F1b", "F2", "F3a", "F3b", "F4", "F5")]
MB = [("Mm", "primary"), ("Mp", "primary")]
COM = {g: {nm: C17["labels"][g][nm]["corrected"] for nm in FOOTS} for g in ("R1", "R2 W_B", "R3")}
label("G1", 39, "EUC17 R1, f25 on P, source at infinity", "f25", lambda md, v, nm: w17(md, v, "R1", nm), COM["R1"], MB + OWN17)
label("G4", 40, "EUC17 R2, f25 on W_B (theta_E >= 1.7\")", "f25", lambda md, v, nm: w17(md, v, "R2 W_B", nm), COM["R2 W_B"], MB + OWN17)
label("G2", 39, "EUC17 R3, EUC1-F gate on 11 certified source redshifts", "b_med", lambda md, v, nm: RUN[md]["R3"][v][nm], COM["R3"], MB + [("adopted", v) for v in ("F1a", "F1b", "F2", "F3a", "F3b")])
label("G5", 40, "EUC20 G1, EUC4's secondary bin 1.3 to 1.7\"", "f25", lambda md, v, nm: w20(md, v, "secondary", nm), {nm: C20["labels_G1"][nm]["corrected"] for nm in FOOTS}, MB + [("adopted", "F1a"), ("adopted", "F1b")])
label("G5c", 40, "EUC20, EUC4's complement bin < 1.0\" (reported)", "f25", lambda md, v, nm: w20(md, v, "complement", nm), {nm: C20["reread"]["primary"]["complement"]["S_" + nm]["word"] for nm in FOOTS}, MB + [("adopted", "F1a"), ("adopted", "F1b")])
P("\n| gate | row | footing | committed word | value, law mode (KA6) | value, adopted | word, adopted | label | brackets with another word |")
P("|---|---|---|---|---|---|---|---|---|")
for gid, g in GATES.items():
    for nm in FOOTS:
        f = g["ft"][nm]; k = g["key"]; a, l_ = f["adopted"], f["law"]
        P(f"| {gid} | {g['row']} | {nm} | {f['committed']} | {k} {l_[k]:+.4f} [{l_[k + '_lo']:+.4f}, {l_[k + '_hi']:+.4f}] | {k} {a[k]:+.4f} [{a[k + '_lo']:+.4f}, {a[k + '_hi']:+.4f}] | {a['word']} | {f['label']} | {', '.join(f['flips']) or 'none'} |")
P("\nBrackets (value [lo, hi] word):")
for gid, g in GATES.items():
    for nm in FOOTS:
        f = g["ft"][nm]; P(f"  {gid} {nm}: " + "; ".join(f"{b} {x['val']:+.4f} [{x['lo']:+.4f}, {x['hi']:+.4f}] {x['word']}" for b, x in f["brackets"].items()) + f"; allslow {f['allslow'][g['key']]:+.4f} {f['allslow']['word']}")
P("\nG2 per-lens boosts, law -> adopted (canonical / alt), before log10 f:")
for i, r in enumerate(SRC16):
    P(f"  {r['unique_identifier']}: " + " / ".join(f"{RUN['law']['R3']['b_raw'][nm][i]:+.4f} -> {RUN['adopted']['R3']['b_raw'][nm][i]:+.4f}" for nm in FOOTS))
P("\nG6 (reading, no word): share of the wide lenses' lensing lower bound not supplied, median [16, 84 %]; excess mass median; fraction needing more")
for md in ("law", "adopted", "Mm", "Mp", "allslow"):
    for v in ("primary", "F1a", "F1b"):
        P(f"  {md:8s} {v:8s} " + " | ".join(f"{nm} {RUN[md]['G6'][v][nm]['share'][0]:.4f} [{RUN[md]['G6'][v][nm]['share'][1]:.3f}, {RUN[md]['G6'][v][nm]['share'][2]:.3f}], {RUN[md]['G6'][v][nm]['dM_Msun'][0]:.3e} Msun, {RUN[md]['G6'][v][nm]['frac_need']:.3f}" for nm in FOOTS))
RES["gates"] = GATES; RES["G6"] = {md: RUN[md]["G6"] for md in RUN}; RES["R3_b_raw"] = {md: RUN[md]["R3"]["b_raw"] for md in RUN}

# ================================================================== size of the change, per lens (B = 1, in-mask, source at infinity)
P("\nSize of the change (in-mask Salpeter stars, B = 1, source at infinity): Delta log10 M_form inside R_E, adopted against the lanes' law")
lfS = np.array([math.log10(float(E.M2D_frac(MASK17[r["id"]], r["te"], r["n"]))) if r["id"] in MASK17 else 0.0 for r in Sm])
SZ = {}
for nm in FOOTS:
    RL.CFG.update(mode="law"); eng, z, RE, Re, n, lm = E.build(Sm, lm=E.arr(Sm, "lm") - lfS); base = eng.M2D(1.0, E.FOOT[nm], "S")
    RL.CFG.update(mode="adopted", fast=True); ad = eng.M2D(1.0, E.FOOT[nm], "S")
    lMb = lm; Mb = 10.0 ** lMb * Msun_l; rM = np.sqrt(G_l * Mb / A0_l[nm]); u = RE / rM
    din = Mb * RL.interp3(TB[nm]["QI"], lMb, z, np.log10(u)) * u * u * RL.SIGN[0]
    dd = np.log10(ad / base); fst = eng.fast[nm]; tE = E.arr(Sm, "tE"); sl = ~fst
    inner = np.log10((base + din) / base)
    SZ[nm] = dict(N=len(Sm), slow_median=float(np.median(dd[sl])), slow_p2=float(np.percentile(dd[sl], 2.5)), slow_p98=float(np.percentile(dd[sl], 97.5)),
                  slow_min=float(dd[sl].min()), slow_max=float(dd[sl].max()), wide_median=float(np.median(dd[sl & (tE >= 1.7)])),
                  inner_median=float(np.median(inner[sl])), tail_median=float(np.median((dd - inner)[sl])),
                  fast_N=int(fst.sum()), fast_median=(float(np.median(dd[fst])) if fst.any() else None))
    P(f"  [{nm}] slow lenses {int(sl.sum()):,}: median {SZ[nm]['slow_median']:+.4f} dex (2.5-97.5 %: {SZ[nm]['slow_p2']:+.4f} to {SZ[nm]['slow_p98']:+.4f}; range {SZ[nm]['slow_min']:+.4f} to {SZ[nm]['slow_max']:+.4f}); theta_E >= 1.7\": {SZ[nm]['wide_median']:+.4f}; "
      f"inside r_ta {SZ[nm]['inner_median']:+.4f}, the law beyond r_ta removed {SZ[nm]['tail_median']:+.4f}; fast lenses {SZ[nm]['fast_N']}: median {SZ[nm]['fast_median'] if SZ[nm]['fast_median'] is None else round(SZ[nm]['fast_median'], 4)}")
RL.CFG.update(mode="law")
RES["size"] = SZ

# ================================================================== G7: LNJ1 bound
P("\nG7 (bound): LNJ1's class 'above the band' with the adopted layout's change for slow lenses (EUC20's in-mask rerun)")
G7 = {}
rowsL = list(csv.DictReader(open(RL.MEMB_CSV, newline="")))
zl = np.array([float(r["z_l"]) for r in rowsL]); th = np.array([float(r["theta_E_arcsec"]) for r in rowsL]); lms = np.array([float(r["log_Mstar_common"]) for r in rowsL])
REl = th * E.ARCSEC * E.EUCLID.DA(zl); obs = np.array([float(r["logM_obs_inf"]) for r in rowsL])
for nm, sk, lk, ak in (("canonical", "s_model_can", "logM_law_can", "above_band_can"), ("alt", "s_model_alt", "logM_law_alt", "above_band_alt")):
    s = np.array([float(r[sk]) for r in rowsL]); law = np.array([float(r[lk]) for r in rowsL]); ab = np.array([int(r[ak]) for r in rowsL], bool)
    kdef = bool(np.all(ab == (obs > law)))
    G7[nm] = dict(column_definition_ok=kdef)
    for md, sh in (("adopted", 0.0), ("Mm", -0.3), ("Mp", 0.3)):
        lMb = lms + math.log10(1.78) + sh; Mb = 10.0 ** lMb * Msun_l; rM = np.sqrt(G_l * Mb / A0_l[nm]); u = REl / rM
        dM = Mb * RL.interp3(TB[nm]["Q"], lMb, zl, np.log10(u)) * u * u * RL.SIGN[0] / Msun_l
        new = np.where(s < 1.0, np.log10(10.0 ** law + dM), law); abn = obs > new
        fl = int((abn != ab).sum()); lo, hi = s < 1.0, s >= 1.0
        fb = lambda a, m: float(a[m].mean()) if m.any() else float("nan")
        G7[nm][md] = dict(flips=fl, f_below_old=fb(ab, lo), f_above_old=fb(ab, hi), f_below_new=fb(abn, lo), f_above_new=fb(abn, hi), N_above=int(hi.sum()))
        P(f"  [{nm}] {md}: column check {'ok' if kdef else 'FAILS'}; lenses that change class {fl}; fraction above the band below / above v*: {fb(ab, lo):.4f} / {fb(ab, hi):.4f} -> {fb(abn, lo):.4f} / {fb(abn, hi):.4f} (N above v* {int(hi.sum())})")
    mv = max(abs((G7[nm][m]["f_above_new"] - G7[nm][m]["f_below_new"]) - (G7[nm][m]["f_above_old"] - G7[nm][m]["f_below_old"])) for m in ("adopted", "Mm", "Mp"))
    G7[nm]["max_move"] = mv; G7[nm]["label"] = "BOUND: CANNOT CHANGE THE READING" if (all(G7[nm][m]["flips"] == 0 for m in ("adopted", "Mm", "Mp")) or mv <= 0.02) and kdef else "BOUND: COULD CHANGE THE READING"
    P(f"  [{nm}] G7: {G7[nm]['label']} (largest move of f(s>=1) - f(s<1): {mv:.4f})")
RES["G7"] = G7

# ================================================================== G8: gas lanes bound
P("\nG8 (bound): the mass the gas must supply on the 316 wide lenses, least setting (source at infinity, stars +0.10 dex, in-mask)")
lfW = np.array([math.log10(float(E.M2D_frac(MASK17[r["id"]], r["te"], r["n"]))) for r in Wm])
RL.CFG.update(mode="law"); engW, zW, REW, ReW, nW, lmW = E.build(Wm, lm=E.arr(Wm, "lm") - lfW); MtW = math.pi * REW ** 2 * E.EUCLID.sigcr(zW, E.ZS_INF)
G8 = {}
COMM = dict(B30={"canonical": 21.6, "alt": 18.6}, B100={"canonical": 98.2, "alt": 82.2}, G2={"canonical": 1.21, "alt": 1.07})
MEAS, SIG = 3.83, 1.47; EXR = dict(EXR1=({"canonical": 141.7, "alt": 121.3}, {"canonical": 5.89, "alt": 5.89}), EXR2=({"canonical": 26.0, "alt": 22.3}, {"canonical": 7.0, "alt": 6.9}))
for nm in FOOTS:
    base = engW.M2D(10.0 ** 0.10, E.FOOT[nm], "S"); miss = np.maximum(MtW - base, 0.0); qs = {}
    for sh in (0.0, 0.2, 0.6, 0.9, 1.2):
        RL.CFG.update(mode="adopted", shift=sh, fast=True); ad = engW.M2D(10.0 ** 0.10, E.FOOT[nm], "S"); RL.CFG.update(mode="law", shift=0.0)
        new = np.maximum(MtW - ad, 0.0); qs[f"stars x 10^{0.1 + sh:.1f}"] = float(new.sum() / miss.sum() - 1.0)
    q = max(abs(v) for v in qs.values()); f1, f2 = (1 - 2 * q, 1 + 2 * q), ((1 - 2 * q) ** 2, (1 + 2 * q) ** 2)
    words = {}
    for fam in ("B30", "B100"):
        words[fam] = ["EXCLUDED" if MEAS + 2 * SIG < COMM[fam][nm] * f else "NOT EXCLUDED" for f in f1]
    words["G2"] = ["NO POWER" if COMM["G2"][nm] * f < 3 * SIG else "HAS POWER" for f in f1]
    for xx, (pr, lim) in EXR.items(): words[xx] = ["EXCLUDED" if lim[nm] < pr[nm] * f else "NOT EXCLUDED" for f in f2]
    ok = all(w == "EXCLUDED" for k in ("B30", "B100", "EXR1", "EXR2") for w in words[k]) and all(w == "NO POWER" for w in words["G2"])
    G8[nm] = dict(q_by_layout_mass=qs, q=q, factor_y=f1, factor_xray=f2, words=words, label="BOUND: CANNOT CHANGE THE READING" if ok else "BOUND: COULD CHANGE THE READING",
                  missing_sum_Msun=float(miss.sum() / E.MSUN))
    P(f"  [{nm}] change of the summed missing mass by layout mass: " + "; ".join(f"{k} {v:+.4f}" for k, v in qs.items()) + f"; q = {q:.4f}; y factor {f1[0]:.3f} to {f1[1]:.3f}, X-ray {f2[0]:.3f} to {f2[1]:.3f}")
    P(f"  [{nm}] words at both ends: " + "; ".join(f"{k} {' / '.join(v)}" for k, v in words.items()) + f" -> {G8[nm]['label']}")
RL.CFG.update(mode="law", shift=0.0, fast=True)
RES["G8"] = G8
P(f"\nwrapped engines {RL.STAT['engines_wrapped']}, plain {RL.STAT['engines_plain']}, adopted M2D calls {RL.STAT['m2d_calls']}")
finish(0)
