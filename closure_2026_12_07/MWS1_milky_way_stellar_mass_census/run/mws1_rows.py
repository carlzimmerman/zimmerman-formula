#!/usr/bin/env python3
"""MWS1 rows G12 (MWB1 + LFL1), KDR4, FTG1 (iii) and MWR1 on a census (MWS1_CRITERIA.md section 3), each row's own code
executed read-only; only the census list changes (and KDR4's kappa grid, widened as frozen).

  python3 -B mws1_rows.py <tag>          tag in mcm, N1, N2, N3 -> run/<tag>/rows.json, rows.out
  MWS1_MUTATE=1 ...                      census substitution skipped (K6 must fail) -> run/<tag>_MUTATE1/
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
"""
import contextlib, importlib.util, io, json, math, os, sys, types
import numpy as np
import mws1_common as M

tag = sys.argv[1]; OD = M.outdir(tag); R = M.ROOT
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); mod = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(mod)
    return mod


for k in ("MWB1_MUTATE", "LFL1_MUTATE", "KAP1_MUTATE", "CFG553_MUTATE"):
    os.environ.pop(k, None)
SB1 = os.path.join(R, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")
TAB = os.path.join(M.HERE, f"tab_{tag}" + ("_MUTATE1" if M.MUT == "1" else "") + ".json")
OUT = dict(tag=tag, census=M.CENSUS[tag], s_list_frozen=M.s_list(tag), mutate=M.MUT)
P(f"MWS1 rows, census {tag}: M* {M.CENSUS[tag][0]:.4e} +- {M.CENSUS[tag][1]:.4e}; s list " + ", ".join(f"{s:.4f}" for s in M.s_list(tag))
  + (f"   [MWS1_MUTATE={M.MUT}]" if M.MUT != "0" else ""))
P("kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")

# ------------------------------------------------------------------ K6: the census is really used
d = json.load(open(TAB))
mb = {k: v["Mb_grid"] for k, v in d["baryon_variants"].items()}
mcm = json.load(open(os.path.join(M.HERE, "tab_mcm.json")))
bv0 = mcm["baryon_variants"]; sl0 = mcm["settings"]["s_list"]
st0 = (bv0["B1_s+"]["Mb_grid"] - bv0["B1_s-"]["Mb_grid"]) / (sl0[-1] - sl0[0])   # McMillan's grid stars (Mb linear in s)
gas = bv0["B1_s1"]["Mb_grid"] - st0
want = M.s_list(tag)
ok6 = all(abs(a - b) < 1e-9 for a, b in zip(d["settings"]["s_list"], want))
ok6 = ok6 and abs((mb["B1_s1"] - gas) / (want[2] * st0) - 1) < 1e-6
P(f"K6 census used: tab s list {['%.4f' % s for s in d['settings']['s_list']]} vs frozen {['%.4f' % s for s in want]}; "
  f"B1_s1 grid stars {mb['B1_s1'] - gas:.4e} vs s x McMillan {want[2] * st0:.4e} -> {'PASS' if ok6 else 'FAIL'}")
OUT["K6"] = ok6

# ------------------------------------------------------------------ G12: MWB1 rows + LFL1 vector
MW = load("mwb1_score", os.path.join(R, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"))
LF = load("lfl1_score", os.path.join(R, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"))
A = json.load(open(SB1))
S = MW.Sealed(d); H = LF.Halo(S)
mwb = MW.score_analysis(S, A)
with contextlib.redirect_stdout(io.StringIO()):
    lfl = LF.score(S, H, A)
g12 = {}
for f in ("canonical", "alt"):
    labs = mwb[f]["labels"]; dt = lfl[f]["detail"]; vec = lfl[f]["labels"]["vector"]
    excl = [q for q, l in labs.items() if "EXCLUDED" in l]
    rival = vec in ("PREDICTED HALO PREFERRED", "BOTH EXCLUDED") or "PREDICTED HALO PREFERRED" in vec
    word = "FAILS" if (excl or rival) else "PASSES"
    g12[f] = dict(word=word, mwb1_labels=labs, mwb1_excluded=excl, lfl1_vector=vec, chi2_F=dt["chi2_F"], s_F=dt["s_F"],
                  chi2_L=dt["chi2_L"], chi2_L_best=dt["chi2_L_best"], best_mass=dt["best_mass"], delta=dt["delta"],
                  lfl1_scalars={q: v for q, v in lfl[f]["labels"].items() if q != "vector"})
    P(f"G12 [{f}] MWB1 rows: " + "; ".join(f"{q} {l}" for q, l in labs.items()))
    P(f"G12 [{f}] LFL1 vector: chi2 form B {dt['chi2_F']:.2f} (s {dt['s_F']:.3f}); predicted halo " + " / ".join(f"{c:.2f}" for c in dt["chi2_L"])
      + f" (best {dt['chi2_L_best']:.2f} at M200 {dt['best_mass'] / 1e12:.2f}e12); Delta {dt['delta']:+.2f} -> {vec}; G12 {word}")
OUT["G12"] = g12

# ------------------------------------------------------------------ KDR4 (kappa grid widened, criteria section 3)
KAP = os.path.join(R, "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py")
src = open(KAP).read()
src = M.sub(src, [(M.OLD_SLIST, M.new_slist(tag), 1),
                  ("KGRID = np.round(np.arange(0.300, 0.800 + 1e-9, 0.0025), 4)", "KGRID = np.round(np.arange(0.200, 2.000 + 1e-9, 0.0025), 4)", 1)],
            mutate_skip=(0,))
KD = types.ModuleType("kdr4_mws1"); KD.__file__ = KAP
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "kdr4_scan[MWS1]", "exec"), KD.__dict__)
Rk, Vk, stk, _ = KD.load_meas(SB1)
kd = KD.scan_curve(Rk, Vk, stk)
for f in ("canonical", "alt"):
    r = kd[f]
    for lab, v in r["variants"].items():
        P(f"KDR4 [{f}] B1_{lab:<5} kappa_best {v['kappa_best']:.4f} chi2_min {v['chi2_min']:.2f} (at 1/2: {v['chi2_at_half']:.2f}) "
          f"68% [{v['ci68'][0]:.4f}, {v['ci68'][1]:.4f}]{' open' if v['ci68'][2] or v['ci68'][3] else ''} 95% [{v['ci95'][0]:.4f}, {v['ci95'][1]:.4f}]")
    r["word"] = "INSIDE" if r["half_inside"] else "OUTSIDE"
    P(f"KDR4 [{f}] envelope (68%) [{r['envelope68'][0]:.4f}, {r['envelope68'][1]:.4f}] -> kappa = 1/2 {r['word']}")
OUT["KDR4"] = kd

# ------------------------------------------------------------------ FTG1 (iii): KDR4 combined with CFG493 (ftg1.py's formulas)
FJ = json.load(open(os.path.join(R, "closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.json")))
CFG = {"L": -10.1073, "s": 0.0985, "sys": 0.0385}; CFG["stat"] = math.sqrt(CFG["s"] ** 2 - CFG["sys"] ** 2)
ftg = {}
for f in ("canonical", "alt"):
    k0, c0 = FJ["kdr4"][f], FJ["direct"][f]
    A_REC = 10 ** k0["L"] * 0.5 / k0["kbest"]                      # FTG1's a0 at kappa 1/2 (recovered from its own json)
    LA = c0["L"] - c0["z_kappa_half"] * c0["s"]                   # log10 of the footing's a0, as FTG1 used it
    v = kd[f]["variants"]
    kb, lo, hi = v["s1"]["kappa_best"], v["s1"]["ci68"][0], v["s1"]["ci68"][1]
    s_stat = 0.5 * (math.log10(hi / kb) + math.log10(kb / lo)); s_sys = 0.5 * abs(math.log10(v["s-"]["kappa_best"] / v["s+"]["kappa_best"]))
    L = math.log10(A_REC * kb / 0.5); s = math.hypot(s_stat, s_sys)
    w1, w2 = 1 / CFG["s"] ** 2, 1 / s ** 2
    Lc = (w1 * CFG["L"] + w2 * L) / (w1 + w2); sc = 1 / math.sqrt(w1 + w2)
    kap = 0.5 * 10 ** (Lc - LA); z = (Lc - LA) / sc
    ftg[f] = dict(kdr4_L=L, kdr4_s=s, comb_L=Lc, comb_s=sc, kappa=kap, kappa_err=kap * math.log(10) * sc, z_kappa_half=z,
                  word="WITHIN 2 SIGMA" if abs(z) < 2 else "OUTSIDE 2 SIGMA")
    P(f"FTG1(iii) [{f}] KDR4 log a0 {L:+.4f} +- {s:.4f}; with CFG493 {Lc:+.4f} +- {sc:.4f} -> kappa {kap:.4f} +- {kap * math.log(10) * sc:.4f}, "
      f"{z:+.2f} sigma from 1/2 -> {ftg[f]['word']}")
OUT["FTG1"] = ftg

# ------------------------------------------------------------------ MWR1 (s band = census ends; calibration carried)
MWR = os.path.join(R, "closure_2026_12_04/MWR1_milky_way_rar_from_dr4")
lo_s, hi_s = M.s_list(tag)[0], M.s_list(tag)[-1]
csrc = M.sub(open(os.path.join(MWR, "mwr1_core.py")).read(), [("S_LO, S_HI = 1 - DS, 1 + DS", f"S_LO, S_HI = {lo_s!r}, {hi_s!r}  # MWS1 census {tag}", 1)],
             mutate_skip=(0,))
core = types.ModuleType("mwr1_core"); core.__file__ = os.path.join(MWR, "mwr1_core.py")
exec(compile(csrc, "mwr1_core[MWS1]", "exec"), core.__dict__)
sys.modules["mwr1_core"] = core
rsrc = M.sub(open(os.path.join(MWR, "mwr1_run.py")).read(), [('os.path.join(C.HERE, "mwr1_run.json")', repr(os.path.join(OD, "mwr1_run.json")), 1)])
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    ns = {"__file__": os.path.join(MWR, "mwr1_run.py"), "__name__": "__main__"}
    try:
        exec(compile(rsrc, "mwr1_run[MWS1]", "exec"), ns)
    except SystemExit:
        pass
open(os.path.join(OD, "mwr1_run.out"), "w").write(buf.getvalue())
mj = json.load(open(os.path.join(OD, "mwr1_run.json")))
OUT["MWR1"] = dict(words=mj["words"], a0={k: {q: v[q] for q in ("a0_med", "lo68", "hi68", "lo3s", "hi3s", "z_canonical", "z_alt", "out3s_canonical", "out3s_alt", "edge")}
                                          for k, v in mj["a0"].items()})
for k, v in OUT["MWR1"]["a0"].items():
    P(f"MWR1 a0 reading {k}: median {v['a0_med']:.3e}, 68% {v['lo68']:.3e}-{v['hi68']:.3e}; z can {v['z_canonical']:+.2f}, alt {v['z_alt']:+.2f}{' EDGE' if v['edge'] else ''}")
P("MWR1 words: " + json.dumps(mj["words"]))

json.dump(OUT, open(os.path.join(OD, "rows.json"), "w"), indent=1, default=float)
open(os.path.join(OD, "rows.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if ok6 else 1)
