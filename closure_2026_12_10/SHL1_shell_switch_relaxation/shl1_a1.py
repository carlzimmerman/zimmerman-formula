#!/usr/bin/env python3
# SHL1 addendum A1 (FROZEN_CRITERIA_A1.md): the energy known answer read up to the first fold, three checks not seen
# before the addendum was frozen, and the frozen gates read unchanged on the main run's rows.
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Cold dark energy; footings canonical / alt never pooled. Imports shl1.py (changes nothing in it); reads shl1.json.
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shl1 as M

T_WALL = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
MAIN = json.load(open(os.path.join(HERE, "shl1.json"))); RUNS = MAIN["runs"]; KA = MAIN["known_answers"]
T2G = MAIN["t2_Gyr"]; RES = dict(lane="SHL1", addendum="A1")
P("SHL1 addendum A1. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")

# ---------------- KA4' (seen): energy up to min(5 Gyr, first fold), tolerance unchanged
P("\nKA4' energy drift up to the first fold (main run's kick runs; line 1e-3 of the kick's kinetic energy) and the H1 identity (line 0.02)")
ok4 = True; RES["KA4p"] = {}
for kn, kv in KA["KA4"]["kicks"].items():
    ok = kv["ratio"] <= 1e-3; ok4 &= ok
    P("  %-7s kick: drift %.3e of the kick energy up to the fold %.4f Gyr after the kick -> %s" % (kn, kv["ratio"], kv["fold_after_Gyr"], "PASS" if ok else "FAIL"))
    RES["KA4p"][kn] = dict(ratio=kv["ratio"], fold_after_Gyr=kv["fold_after_Gyr"], pass_=bool(ok))
okh = bool(KA["KA4"]["pass_H1"]) and KA["KA4"]["H1_closure_rel"] <= 0.02; ok4 &= okh
P("  H1 identity closure %.3e -> %s" % (KA["KA4"]["H1_closure_rel"], "PASS" if okh else "FAIL"))
RES["KA4p"]["H1_closure_rel"] = KA["KA4"]["H1_closure_rel"]; RES["KA4p"]["pass_"] = bool(ok4)

# ---------------- A1-K1 (not seen): the fold time of a tapered kick scales inversely with the kick
P("\nA1-K1 tapered kick, 6e10 Msun, canonical, constant mu_f, %d shells: fold time at 5 %% and 2.5 %%" % M.NSH)
gal = M.Gal(6e10, 3.0, "canonical"); q, r_i, S_i, _ = M.start_state(gal); r_f, S_f, _ = M.final_state(gal, q, M.MU_F["canonical"])
gf = M.g_at(gal, q, r_f, np.array(M.RADS) * M.KPC); tf = {}
for amp in (0.05, 0.025):
    vk = amp * np.sqrt(M.G * (gal.Mb(r_f) + q) / r_f) * (1 - gal.rmin / r_f)
    res = M.evolve(gal, q, r_f, vk, S_f, [(M.T2, M.T2 + 5 * M.GYR, 1)], lambda t, s: M.MU_F["canonical"], lambda t, s: 0.0, gf=gf, e_every=20)
    L = res["ledger"]; drift = float(np.max(np.abs(L[:, 1] - L[0, 1])) / L[0, 3])
    tf[amp] = (res["fold"]["t_Gyr"] - M.T2 / M.GYR) if res["fold"] else None
    P("  kick %.1f %%: fold %s; energy drift up to the end of the run %.3e of the kick energy; wall reflections %d"
      % (100 * amp, ("%.4f Gyr after the kick at %.2f kpc" % (tf[amp], res["fold"]["r_kpc"])) if res["fold"] else "none in 5 Gyr", drift, res["nwall"]))
    RES.setdefault("A1K1", {})["%.3f" % amp] = dict(fold_after_Gyr=tf[amp], fold=res["fold"], drift=drift, nwall=res["nwall"])
same = tf[0.05] is not None and abs(tf[0.05] - KA["KA4"]["kicks"]["taper"]["fold_after_Gyr"]) <= 1e-6
ratio = (tf[0.025] / tf[0.05]) if (tf[0.025] and tf[0.05]) else None
ok1 = bool(same and ratio is not None and 1.6 <= ratio <= 2.4)
P("  5 %% run reproduces the main run's fold time: %s; ratio of fold times %s (line 1.6 to 2.4) -> %s" % (same, "none" if ratio is None else "%.3f" % ratio, "PASS" if ok1 else "FAIL"))
RES["A1K1"].update(ratio=ratio, reproduces_main=bool(same), pass_=ok1)

# ---------------- A1-K2 (not seen): the 1e9 Msun H1 fold at twice the shells and half the time step
P("\nA1-K2 1e9 Msun, H1, twice the shells and half the time step: the fold and its time counted from t_2 (line 5 %)")
ok2 = True; RES["A1K2"] = {}
for foot in M.A0:
    base = RUNS["%s|1e+09|59.5|H1" % foot]["fold"]
    g2 = M.Gal(1e9, 1.0, foot, n=2 * M.NSH); q2, r2i, S2i, _ = M.start_state(g2); r2f, S2f, _ = M.final_state(g2, q2, M.MU_F[foot])
    gf2 = M.g_at(g2, q2, r2f, np.array(M.RADS) * M.KPC); segs, mu, dml = M.hist("H1", M.MU_F[foot])
    res = M.evolve(g2, q2, r2i, np.zeros(g2.n), S2i, segs, mu, dml, frac=100.0, gf=gf2)
    if res["fold"] is None or base is None:
        ok = False; P("  %s: fine run fold %s, base fold %s -> FAIL" % (foot, res["fold"], base)); row = dict(fold_fine=res["fold"], fold_base=base, pass_=False)
    else:
        tb = base["t_Gyr"] - T2G; tfn = res["fold"]["t_Gyr"] - T2G; rel = abs(tfn / tb - 1); ok = res["fold"]["t_Gyr"] < M.T0 / M.GYR and rel <= 0.05
        P("  %s: fold %.4f Gyr after t_2 at %.2f kpc (fine) vs %.4f at %.2f kpc (base); shift %.2f %% -> %s"
          % (foot, tfn, res["fold"]["r_kpc"], tb, base["r_kpc"], 100 * rel, "PASS" if ok else "FAIL"))
        row = dict(fold_fine=res["fold"], fold_base=base, after_t2_fine_Gyr=tfn, after_t2_base_Gyr=tb, rel_shift=rel, pass_=bool(ok))
    ok2 &= ok; RES["A1K2"][foot] = row
RES["A1K2"]["pass_"] = bool(ok2)

# ---------------- A1-K3 (not seen): the 2e11 Msun canonical H1 run at twice the shells and half the time step
P("\nA1-K3 2e11 Msun, canonical, H1, twice the shells and half the time step: no fold and every reported D within 0.005 dex")
base = RUNS["canonical|2e+11|59.5|H1"]
g3 = M.Gal(2e11, 5.0, "canonical", n=2 * M.NSH); q3, r3i, S3i, _ = M.start_state(g3); r3f, S3f, _ = M.final_state(g3, q3, M.MU_F["canonical"])
gf3 = M.g_at(g3, q3, r3f, np.array(M.RADS) * M.KPC); segs, mu, dml = M.hist("H1", M.MU_F["canonical"])
res = M.evolve(g3, q3, r3i, np.zeros(g3.n), S3i, segs, mu, dml, frac=100.0, gf=gf3); s3 = M.summarize(res, g3)
if s3["fold"] is not None or base["fold"] is not None:
    ok3 = False; dd = None; P("  fold fine %s / base %s -> FAIL" % (s3["fold"], base["fold"]))
else:
    dd = float(max(np.max(np.abs(np.array(s3[k]) - np.array(base[k]))) for k in ("D_t0", "Dmax_last2"))); ok3 = dd <= 0.005
    P("  no fold; largest change of a reported D (at t_0, largest over the last 2 Gyr) %.5f dex (line 0.005) -> %s" % (dd, "PASS" if ok3 else "FAIL"))
    P("  D(t_0) fine: " + " ".join("%+.3f" % x for x in s3["D_t0"]) + " | base: " + " ".join("%+.3f" % x for x in base["D_t0"]))
RES["A1K3"] = dict(max_shift=dd, D_t0_fine=s3["D_t0"], Dmax_fine=s3["Dmax_last2"], fold_fine=s3["fold"], pass_=bool(ok3))

# ---------------- A1 words: the frozen gates of section 4, unchanged, on the main run's rows
def _ok(v):   # KA2 carries its verdicts per row
    if isinstance(v, dict): return bool(v["pass_"]) if v.get("pass_") is not None else all(r["pass_"] for r in v["rows"])
    return bool(v)
others = all(_ok(KA[k]) for k in KA if k != "KA4")
a1_ok = bool(others and ok4 and ok1 and ok2 and ok3)
P("\nA1 known answers: main run KA1-KA3, KA5, KA6, static family %s; KA4' %s; A1-K1 %s; A1-K2 %s; A1-K3 %s"
  % tuple("PASS" if x else "FAIL" for x in (others, ok4, ok1, ok2, ok3)))
WORDS = {}; RES["gates"] = {}
for foot in M.A0:
    for band, name in (("RC", "RC BAND"), ("LENS", "LENS BAND")):
        rows = {}; reached = []
        for hn in ("H1", "H2", "H3"):
            per = {}
            for Mb, _ah in M.MASSES:
                okg, why = M.gate(RUNS["%s|%.0e|59.5|%s" % (foot, Mb, hn)], band); per["%.0e" % Mb] = dict(pass_=bool(okg), reason=why)
            rows[hn] = per
            if all(v["pass_"] for v in per.values()): reached.append(hn)
            P("  [%s] %s %s: " % (foot, name, hn) + "; ".join("%s %s" % (k, v["reason"]) for k, v in per.items()))
        RES["gates"]["%s|%s" % (foot, band)] = rows
        w = "NOT EVALUABLE (A1)" if not a1_ok else ("%s: LAYOUT REACHED (A1) on %s" % (name, ", ".join(reached)) if reached else "%s: LAYOUT NOT REACHED (A1)" % name)
        WORDS["%s|%s" % (foot, band)] = w; P("WORD: [%s] %s" % (foot, w))
    h3 = RUNS["%s|6e+10|59.5|H3" % foot]
    if not a1_ok: w = "NOT EVALUABLE (A1)"
    elif h3["fold"] is not None: w = "FOLD FIRST (A1) (H3, 6e10 Msun: fold %.3f Gyr after the switch, before the early window opens)" % (h3["fold"]["t_Gyr"] - T2G)
    else: w = "damping not read here: the main run's series is needed (A1)"
    WORDS["%s|DAMP" % foot] = w; P("WORD: [%s] %s" % (foot, w))
P("WORD: as frozen and first run: NOT EVALUABLE (KA4 as frozen); the A1 words above are weaker than frozen words")
RES.update(words=WORDS, words_as_frozen="NOT EVALUABLE", a1_known_answers_pass=a1_ok)
P("wall time %.1f s" % (time.time() - T_WALL))
json.dump(RES, open(os.path.join(HERE, "shl1_a1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "shl1_a1.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if a1_ok else 1)
