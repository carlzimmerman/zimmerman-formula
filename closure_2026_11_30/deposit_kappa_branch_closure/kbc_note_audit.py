#!/usr/bin/env python3
"""Audit of the kappa-branch closure note (kit closure_2026_11_30/deposit_kappa_branch_closure): every number the TeX
quotes is re-derived from the lanes' output files (KPE1, D4F1, KAP32, HZN1, HZN2, NLX1, the record's k05 file and this
kit's Lean re-run log) and must appear in the TeX as printed. Copied in method from the horizon-roundup audit
(closure_2026_11_30/deposit_horizon_roundup/hzr_note_audit.py). Exit 0 = PASS.
--mutate      perturbs one lane value (k05's M sqrt(Lambda) at R* x 1.01) in memory: the audit must FAIL (last line ends BITES).
--mutate-tex  drops one quoted number from the TeX in memory: the audit must FAIL (last line ends BITES).
kappa = 1/2 and 5.41 FITTED; the theory is not closed (this closes the kappa branch only). Adopts nothing."""
import json, math, os, re, sys

H = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(H, "..")
REPO = os.path.join(H, "..", "..")
MUT = "--mutate" in sys.argv; MUTT = "--mutate-tex" in sys.argv
tex = open(os.path.join(H, "KBC_kappa_branch_closure_2026.tex"), encoding="utf-8").read()
if MUTT:
    tex = tex.replace("315.827", "315.828")
J = lambda p: json.load(open(os.path.join(R, p)))
T = lambda p: open(os.path.join(R, p), encoding="utf-8").read()
kp = J("KPE1_kappa_premise_engine/kpe1.json")
d4 = J("D4F1_why_four_dimensions/d4f1.json")
d4m_out = T("D4F1_why_four_dimensions/d4f1_MUTATE.out")
ka = J("KAP32_derive_the_four/kap32.json")
h1 = J("HZN1_horizon_mechanisms_triage/hzn1.json")
hc = J("HZN2_covariant_eg_perturbations/hzn2_num_canonical.json")
ha = J("HZN2_covariant_eg_perturbations/hzn2_num_alt.json")
nl = J("NLX1_nonlocal_metric_candidate/nlx1.json")
k05 = json.load(open(os.path.join(REPO, "kappa_closure", "k05_is_32pi_special_results.json")))
lean = open(os.path.join(H, "lean_rerun.txt"), encoding="utf-8").read()
checks = []
TN = " ".join(tex.split())                      # whitespace-normalised TeX: line breaks never decide a check
def need(s, what):
    checks.append((" ".join(s.split()) in TN, s, what))
def fact(ok, what):
    checks.append((bool(ok), "(lane fact)", what))

# KPE1
need("2562 premises", "KPE1 n"); fact(kp["n"] == 2562, "KPE1 n = 2562")
w = kp["words"]
fact(kp["candidates"] == [], "KPE1 no EXACT CANDIDATE")
need("EXACT CANDIDATE & 0\\\\", "KPE1 exact row")
need("POSIT (uses bare $G$) & %d\\\\" % w["POSIT"], "KPE1 POSIT")
need("D-TUNED (1/2 only at $D = 4$) & %d\\\\" % w["D-TUNED"], "KPE1 D-TUNED")
need("CONSISTENT (in band, not 1/2) & %d\\\\" % w["CONSISTENT"], "KPE1 CONSISTENT")
need("MISS & %d\\\\" % w["MISS"], "KPE1 MISS")
fact(sum(w.values()) == kp["n"], "KPE1 words sum to n")
nh = len(kp["half_premises"])
fact(nh == kp["decoys"]["1/2"] == w["POSIT"] + w["D-TUNED"], "KPE1 half count consistent")
need("all %d\npremises that give 1/2" % nh, "KPE1 19 abstract")
need("All %d D-TUNED premises contain" % w["D-TUNED"], "KPE1 13 body")
fact(all(".c7" in p["p"] or p["p"].startswith("c7") or "c7/" in p["p"] for p in kp["half_premises"] if p["word"] == "D-TUNED"), "KPE1 every D-TUNED contains c7")
fact(all(p["p"].startswith("c0") for p in kp["half_premises"] if p["word"] == "POSIT"), "KPE1 every POSIT uses c0")
cv = kp["c7_values"]
fact(cv["4"] == "1" and cv["5"] == "8/(3*pi)" and cv["6"] == "9/(4*pi)" and cv["7"] == "32/(5*pi**2)", "KPE1 c7 values")
need("$8/(3\\pi)$, $9/(4\\pi)$, $32/(5\\pi^2)$ at $D = 5, 6, 7$", "KPE1 c7 text")
c0v2 = next(p for p in kp["half_premises"] if p["p"] == "c0.V2.none")
c7v2 = next(p for p in kp["half_premises"] if p["p"] == "c7.V2.none")
fact(c0v2["k_sym"] == "D/2 - 3/2", "KPE1 c0.V2 = (D-3)/2"); need("$\\kappa(D) = (D-3)/2$", "KPE1 c0.V2 text")
need("(%.3f at $D = 5$)" % c7v2["k_at"]["5"], "KPE1 c7.V2 at D=5")
dc = kp["decoys"]
fact(kp["half_rank"] == 2 and dc["1"] == 20, "KPE1 rank")
need("1/2 has %d exact hits at $D = 4$ against %d for 1, rank %d of %d" % (dc["1/2"], dc["1"], kp["half_rank"], len(dc)), "KPE1 decoys")
need("the 1/2 hits fall to %d" % kp["d5_half_hits"], "KPE1 D=5 hits")
need("%.1f\\,\\%% of premises land in the measured band $[0.227, 0.607]$" % (100 * kp["band_fraction"]), "KPE1 band")
fact(kp["lane"] == "CLOSURE OVER THE GRAMMAR", "KPE1 word"); need("CLOSURE OVER THE GRAMMAR", "KPE1 word text")
fact(kp["premise_a_d4_specific"] and kp["no_dconst_ratio"], "KPE1 premise A D=4 specific, no D-const ratio")

# D4F1
fact(d4["part1_word"] == "D = 4 FORCED (CONDITIONAL)", "D4F1 word 1")
need("D = 4 FORCED\n(CONDITIONAL)", "D4F1 word 1 text")
fact(d4["part2_word"] == "MENU AT D = 4", "D4F1 word 2"); need("Word: MENU AT D = 4.", "D4F1 word 2 text")
routes = ", ".join(r["route"] for r in d4["routes"])
fact(all(r["D"] == [4] for r in d4["routes"]) and len(d4["forced"]) == 7, "D4F1 seven routes give [4]")
need("Seven routes give $D = 4$ alone: " + routes.replace("F6+F4", "F6+F4."), "D4F1 routes text")
need("Seven\ndata-free routes force $D = 4$", "D4F1 seven abstract")
fact(d4["kinds"]["F5p"] == "NO SELECTION" and d4["kinds"]["F5"] == "EXACT D = 4", "D4F1 F5 / F5'")
need("& no selection\\\\", "D4F1 F5' row")
for k, s in (("F1", "$D \\ge 4$"), ("F2", "$D \\ge 4$"), ("F3", "$D \\le 4$"), ("F4", "$D \\le 4$"), ("F7", "$D = 4$")):
    want = {"F1": [4, 13], "F2": [4, 13], "F3": [3, 5], "F4": [3, 5], "F7": [4, 5]}[k]
    fact(d4["allowed"][k] == list(range(*want)), "D4F1 allowed " + k)
fact(d4["allowed"]["F6"] == [4, 6, 8, 10, 12], "D4F1 allowed F6")
r0 = d4["R0"]; r0d = r0["distinct"] + (1 if MUT else 0)
need("holds %d distinct values of $\\kappa$, %d of %d premises equal to 1/2" % (r0d, r0["n_half"], r0["n"]), "D4F1 R0")
menu = {"1": "rate $c\\sqrt{G\\rho}$ & 1\\\\", "1/2": "horizon surface gravity $c^2/(2L)$ & 1/2\\\\",
        "2*pi": "thermal $\\times\\,2\\pi$ & $2\\pi$\\\\", "1/(2*pi)": "thermal $/\\,2\\pi$ & $1/(2\\pi)$\\\\",
        "4*pi/3": "Gauss ball & $4\\pi/3$\\\\", "8*pi/3": "escape & $8\\pi/3$\\\\"}
fact([r["kappa"] for r in d4["R2"]] == list(menu), "D4F1 R2 menu values")
fact(sum(r["half"] for r in d4["R2"]) == 1 and next(r for r in d4["R2"] if r["half"])["V"] == "V2", "D4F1 one half, V2")
for k, s in menu.items():
    need(s, "D4F1 menu " + k)
need("$\\{1, 1/2, 2\\pi, 1/(2\\pi), 4\\pi/3, 8\\pi/3\\}$", "D4F1 menu abstract")
m = re.search(r"TW3 \(Part 2 at D = 5\): R2 \[([^\]]+)\] -> BITES", d4m_out)
tw3 = m.group(1).replace(" ", "").split(",")
need(", ".join(tw3) + ", none of them 1/2", "D4F1 TW3 at D=5")
fact(all(abs(float(x) - 0.5) > 1e-3 for x in tw3), "D4F1 TW3 none 1/2")
fact(all(d4["known_answers"].values()), "D4F1 known answers")

# k05 S2 (Schwarzschild-de Sitter scan)
s2 = k05["numbers"]["S2"]
Mst = s2["M_at_Rstar"] * (1.01 if MUT else 1)
need("(maximum %.3f)" % s2["max_A_all"], "k05 max A Lambda")
fact(abs(s2["max_A_all"] - 12 * math.pi) < 1e-3, "k05 max = 12 pi")
fact(s2["max_A_all"] <= 12 * math.pi + 1e-6, "k05 every horizon r sqrt(Lambda) <= sqrt 3"); need("$r\\sqrt{\\Lambda} \\le \\sqrt{3}$", "k05 r bound")
need("$A\\Lambda = 32\\pi^2 =\n%.3f$" % s2["target"], "k05 target")
fact(abs(s2["target"] - 32 * math.pi ** 2) < 1e-9, "k05 target = 32 pi^2")
need("$L\\sqrt{\\Lambda} = %.4f$" % math.sqrt(s2["target"] / (4 * math.pi)), "k05 R* sqrt Lambda")
need("$M\\sqrt{\\Lambda} = %.3f$" % Mst, "k05 negative mass")
h1chk = next(c for c in k05["checks"] if c["name"].startswith("H1 "))
fact(h1chk["ok"] is False, "k05 H1 FAILED (no SdS horizon at R*)")
fact("PH2" in T("KAP32_derive_the_four/AMENDMENTS.md") and "NOT A DERIVATION (a ratio)" in T("KAP32_derive_the_four/AMENDMENTS.md"), "KAP32 PH2 present")

# KAP32
pf = ka["pool"]["full"]; pl = ka["pool"]["linear"]
fact(ka["derives"] == [] and ka["T1"] == "TRUE" and pl["exact_half"] == 0, "KAP32 nothing derives, T1 TRUE, linear 0")
need("pool of %d natural forms puts %.1f\\,\\%% in the band and %d at exactly 1/2" % (pf["forms"], 100 * pf["in_band_frac"], pf["exact_half"]), "KAP32 pool")
need("its linear class has %d" % pl["exact_half"], "KAP32 linear")
need("$\\kappa = %.3f$ (needing a factor %.3f)" % (ka["results"]["P3"]["kappa_can"], ka["results"]["P3"]["factor_to_half_num"]), "KAP32 P3")
need("$\\kappa = %.3f$ (needing %.3f)" % (ka["results"]["P5v1"]["kappa_can"], ka["results"]["P5v1"]["factor_to_half_num"]), "KAP32 P5v1")
fact("TRUE (13 of 13)" in T("KAP32_derive_the_four/RESULT.md"), "KAP32 T1 13 of 13"); need("(13 of 13)", "KAP32 T1 text")
fact(len({re.match(r"P(\d+)", k).group(1) for k in ka["results"] if re.match(r"P\d+", k)}) == 11, "KAP32 eleven principles")
need("eleven principles", "KAP32 eleven text")

# HZN1, HZN2, NLX1
fact("NO HORIZON MECHANISM PASSES G1-G4" in T("HZN1_horizon_mechanisms_triage/RESULT.md"), "HZN1 word")
need("NO HORIZON\nMECHANISM PASSES G1--G4", "HZN1 word text")
h2 = next(v for k, v in h1["G1"].items() if k.startswith("H2"))
need("$\\kappa = %.3f$,\nrests on a matching postulate" % h2["kappa_can"], "HZN1 H2 kappa")
zmax = {f: max(r["zend"] for r in d["Q1"][f].values() if isinstance(r, dict) and r.get("zend") is not None)
        for f, d in (("canonical", hc), ("alt", ha))}
need("$z = %d$ (canonical) / %d (alt)" % (round(zmax["canonical"]), round(zmax["alt"])), "HZN2 zmax")
gs = {f: nl["T0"][f]["graded_QX15"]["gstar_over_a0"] for f in ("canonical", "alt")}
need("$g = %.3f\\,a_0$ (canonical) / $%.3f\\,a_0$ (alt)" % (gs["canonical"], gs["alt"]), "NLX1 g*")
fact(all(nl["words"]["lane"][f] == "DEAD AT T0" for f in ("canonical", "alt")), "NLX1 word"); need("DEAD AT T0", "NLX1 word text")

# Lean re-run log
for f, e in (("KPE1", 0), ("D4F1", 0), ("HZN2", 0), ("NLX1", 0)):
    fact("%s.lean exit 0 errors 0" % f in lean, "Lean %s exit 0" % f)
    fact(re.search(r"%s_MUTATE\.lean exit 1 errors [1-9]" % f, lean), "Lean %s_MUTATE exit 1" % f)
need("Lean 4.34.0-rc2", "Lean version"); fact("Lean 4.34.0-rc2" in lean, "Lean version in log")

for s in ["9.3603", "1.1312", "NOT DERIVED", "The theory is NOT closed", "The\ntheory is not closed", "closed as a boundary",
          "Rule 6 stays ADOPTED", "Adopts nothing", "never pooled", "never a particle", "FITTED", "K848", "K849",
          "10.5281/zenodo.24670247", "10.5281/zenodo.24651726", "10.5281/zenodo.24667558", "10.5281/zenodo.24667539",
          "Lindemann", "post hoc", "PH2", "k05"]:
    need(s, "fixed string")
fact(not any(mk in tex for mk in ("/" + "Users/", "/" + "home/")), "no home path in TeX")

bad = [(s, w_) for ok, s, w_ in checks if not ok]
for ok, s, w_ in checks:
    print(("ok   " if ok else "MISS ") + w_ + ": " + s.replace("\n", " "))
if bad:
    print("AUDIT FAILS: %d of %d checks" % (len(bad), len(checks)) + (" -- MUTATE BITES" if (MUT or MUTT) else ""))
    sys.exit(0 if (MUT or MUTT) else 1)
print("AUDIT PASSES: %d of %d checks" % (len(checks), len(checks)) + (" -- MUTATE DOES NOT BITE" if (MUT or MUTT) else ""))
sys.exit(0 if not (MUT or MUTT) else 2)
