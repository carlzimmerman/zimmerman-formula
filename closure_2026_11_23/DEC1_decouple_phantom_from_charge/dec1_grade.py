#!/usr/bin/env python3
"""DEC1 words (FROZEN_CRITERIA.md sections 3-7; AMENDMENTS.md A1 POST HOC for KA3). Reads dec1_derive.json, dec1_numbers.json,
dec1_numbers_MUTATE.json, compile.txt, compile_MUTATE.txt.  nice -n 19 python3 -I -B dec1_grade.py dec1_grade.json > dec1_grade.out
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, json
H = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(H, "dec1_derive.json"))); N = json.load(open(os.path.join(H, "dec1_numbers.json")))
M = json.load(open(os.path.join(H, "dec1_numbers_MUTATE.json")))
lean_ok = open(os.path.join(H, "compile.txt")).read().strip().endswith("exit 0")
lean_mut_fails = not open(os.path.join(H, "compile_MUTATE.txt")).read().strip().endswith("exit 0")
FOOTS = ("canonical", "alt"); W = dict(criteria_sha256=N["criteria_sha256"], footings={}, KA={}, MUTATE={})
KA = {k: bool(v["pass_"]) for k, v in N["KA"].items()}; KA["KA6"] = bool(D["all_zero"]); W["KA"] = KA
# A1 post hoc: cell-by-cell against NDT1's ndt1_numbers.out
ndt1 = {"canonical": {"z0.0|k2": (1.320, 41), "z0.0|k3": (1.412, 44), "z0.3|k2": (1.400, 44), "z0.3|k3": (1.485, 47)},
        "alt": {"z0.0|k2": (1.361, 43), "z0.0|k3": (1.453, 45), "z0.3|k2": (1.441, 45), "z0.3|k3": (1.526, 48)}}
ka3_a1 = all(abs(N["rows"][f]["conformal"]["R_KiDS"]["cells"][c]["max_abs"] - v[0]) < 5e-4 and N["rows"][f]["conformal"]["R_KiDS"]["cells"][c]["n_over"] == v[1]
             for f in FOOTS for c, v in ndt1[f].items())
W["KA"]["KA3_A1_posthoc"] = ka3_a1
# construct tests (derive: S1d keyless only L = 0; S3 Bianchi residual -Theta' l; S4 edge rises)
C = dict(C1="FAILS: the field part must be (L - N)_+ (depends on the local charge: own-density key, closed MBS1 R1 / R8); keyless F double counts (S1d, Lean T3)",
         C2="FAILS: a fixed switch leaves d/dx T = -Theta' l != 0 where l != 0 (S3); a dynamical switch is the closed switch class (HE1 / DSW1)",
         C3="FAILS: the khronon's slaved P keeps demanding charge beyond x_s (S4, Lean T7 / T8)")
W["construct"] = C
for f in FOOTS:
    R = N["rows"][f]; o = {}
    da_s = {rd: max(R["D-a"][f"{rd}|k{k}"]["R_SPARC"]["worst"] for k in (2, 3)) for rd in ("beside", "total")}
    o["D-a"] = dict(word="ALREADY CLOSED (X6 C1b; MBS1 D4; HY1)",
                    rows_word="FAILS AT R-SPARC", R_SPARC_worst=da_s, fd_max={rd: R["D-a"][f"{rd}|k2"]["fd_max"] for rd in ("beside", "total")},
                    R_KiDS={rd: R["D-a"][f"{rd}|KiDS"]["word"] for rd in ("beside", "total")})
    c3 = [v for k, v in N["C3"].items() if k.startswith(f + "|")]
    for cls in ("D-b", "D-c"):
        br = {}
        for b in ("disformal", "conformal"):
            x = R[b]; ks = x["R_KiDS"]["word"]
            ks_frozen = ks if (b != "conformal" or KA["KA3"]) else "NO VERDICT (KA3)"
            ks_a1 = ks if (b != "conformal" or ka3_a1) else "NO VERDICT"
            rows = [("R-SPARC", x["R_SPARC"]["status"]), ("R-KiDS", ks_frozen), ("R-GW", x["R_GW"]["status"])]
            fail = [r for r, s in rows if s != "PASS"]
            rows_a1 = [("R-SPARC", x["R_SPARC"]["status"]), ("R-KiDS", ks_a1), ("R-GW", x["R_GW"]["status"])]
            fail_a1 = [r for r, s in rows_a1 if s != "PASS"]
            br[b] = dict(rows=dict(rows), rows_word=("SURVIVES THE ROWS GRADED" if not fail else f"FAILS AT {fail[0]}" if "NO VERDICT" not in dict(rows)[fail[0]] else f"NO VERDICT AT {fail[0]}"),
                         rows_word_A1_posthoc=("SURVIVES" if not fail_a1 else f"FAILS AT {fail_a1[0]}"), n_pass=sum(1 for r, s in rows if s == "PASS"))
            if b == "disformal": br[b]["GW_min_delay_3Mpc_s"] = x["R_GW"]["min_delay_3Mpc_s"]; br[b]["GW_min_delay_2Rs_s"] = x["R_GW"]["min_delay_2Rs_s"]
            br[b]["KiDS_max_abs_range"] = x["R_KiDS"]["max_abs_range"]
        o[cls] = dict(word="NOT CONSTRUCTIBLE (C1 CLOSED KEY; C2, C3 also fail)", branches=br)
    o["Einstein-frame reading"] = dict(word="ALREADY CLOSED (MBS1 D1; CBK1 EXCLUDED BY DESI)")
    o["C3_charge_beyond_x_s"] = dict(fixed_mass=[min(v["fixed_mass_demand"] for v in c3), max(v["fixed_mass_demand"] for v in c3)],
                                     self_consistent=[min(v["self_consistent_demand"] for v in c3), max(v["self_consistent_demand"] for v in c3)])
    np_ = {b: o["D-c"]["branches"][b]["n_pass"] for b in ("disformal", "conformal")}
    o["best"] = "D-c (tie with D-b); branches tie at " + str(np_)
    o["lane_word"] = ("NOT CONSTRUCTIBLE (closed key); as a rule FAILS AT R-GW (disformal) / R-KiDS conformal: "
                      + o["D-c"]["branches"]["conformal"]["rows_word"] + " as frozen, " + o["D-c"]["branches"]["conformal"]["rows_word_A1_posthoc"] + " under A1")
    mu = M["MUT"][f]
    W["MUTATE"][f] = dict(MT1="BITES" if mu["MT1"]["before"] == "PASS" and mu["MT1"]["R_KiDS"] == "FAIL" else "DOES NOT BITE",
                          MT2="BITES" if all(mu["MT2"][f"k{k}"] == "FAIL" for k in (2, 3)) else "DOES NOT BITE",
                          MT3="BITES" if all(mu["MT3"][f"k{k}"] == "PASS" for k in (2, 3)) else "DOES NOT BITE",
                          MT4="BITES" if mu["MT4"]["before"] == "FAIL" and mu["MT4"]["R_GW"] == "PASS" else "DOES NOT BITE")
    W["footings"][f] = o
W["MUTATE"]["MT5_lean_twin"] = "BITES (fails to compile)" if lean_mut_fails else "DOES NOT BITE"
W["lean_main_exit0"] = lean_ok
print(json.dumps(W, indent=1, default=float))
json.dump(W, open(sys.argv[1], "w"), indent=1, default=float)
