#!/usr/bin/env python3
"""NGX1 report: words per footing / variant / binary reading, T_min, sub-sets, flips, the line-free differential;
writes ngx1_result.json, ngx1_words.out, NGX1.lean and NGX1_MUTATE.lean.
Inputs: work/grid_<foot>.json, work/spline_*.json (ngx1_search.py), ngx1_controls*.json (ngx1_controls.py).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word."""
import os, sys, json, glob, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ngx1_core as C

VARS = ("E0", "E-A", "E-B")
P_ROWS = ("R1", "R2", "R3", "R4", "R5", "R6", "R7")
LINES = []
def say(s=""):
    print(s, flush=True); LINES.append(s)

SETS = {"A": (("R1", "R4", "R5", "R6", "R7"), False, False), "A'": (("R1", "R4", "R5", "R6", "R7"), True, False),
        "B": (("R1", "R4", "R5", "R6", "R7"), False, True), "P": (P_ROWS, False, False), "P'": (P_ROWS, True, False)}
SCR_E = {f: max(0.0, (abs(C.SCREENED_GAMMA - C.RAW2[f][0]) - 2 * C.RAW2[f][1]) / C.RAW2[f][1]) for f in C.FOOT}

def grid_rows(foot, var, armA=False, screenB=False):
    """flatten the grid into per-member row dicts {R1..R7: {v, ok, e}} for one variant."""
    G = json.load(open(os.path.join(HERE, "work", f"grid_{foot}.json")))["members"]
    out = []
    for row in G:
        r = dict(row["var"][var]); r["R2"] = row["R2"]; r["R3"] = row["R3"]; r["R4"] = row["R4A"] if armA else row["R4"]
        if screenB:
            r["R4"] = dict(v=C.SCREENED_GAMMA, ok=SCR_E[foot] == 0.0, e=SCR_E[foot])
        out.append(dict(name=row["name"], f=row["f"], rows=r))
    return out

_SPC = {}
def spline_rows(foot, var, armA=False, screenB=False):
    key = (foot, var, armA, screenB)
    if key in _SPC: return _SPC[key]
    """every spline-search best point (all objectives run on this variant, or E0 sub-sets re-graded), re-graded on all rows."""
    out = []
    for p in sorted(glob.glob(os.path.join(HERE, "work", f"spline_*_{foot}_*.json")) + glob.glob(os.path.join(HERE, "work", f"d7_*_{foot}_*.json"))):
        ck = json.load(open(p)); ck.setdefault("obj", ck.get("set"))
        for si, b in enumerate(ck["starts"]):
            if "sk" not in b: continue
            m = C.Member(f"spline {ck['fam']} [{ck['obj']} {ck['var']} start {si}]", C.lnnu_spline(b["sk"]), b["f"])
            g = C.grade(m, foot, var, armA=armA, screenB=screenB)
            out.append(dict(name=m.name, f=b["f"], rows=g["rows"], sk=b["sk"], lnC=b["lnC"], job=(ck["fam"], ck["obj"], ck["var"])))
    _SPC[key] = out
    return out

def T_of(rows, keys=P_ROWS):
    return max(rows[k]["e"] for k in keys)

def ok_of(rows, keys=P_ROWS):
    return all(rows[k]["ok"] for k in keys)

def sparc_words_ok(rows):
    return all(v for k, v in rows["R7"]["words"].items() if k != "line105")

def x_need(rows):
    lb = C.G10C["line105"]
    return max(-0.10 - rows["R5"]["v"], -0.10 - rows["R6"]["v"], lb - rows["R7"]["v"]["hud"])

def main():
    ctrl = json.load(open(os.path.join(HERE, "ngx1_controls.json")))
    ctrl_pre = json.load(open(os.path.join(HERE, "ngx1_controls_pre.json"))) if os.path.exists(os.path.join(HERE, "ngx1_controls_pre.json")) else {"checks": []}
    mutU = json.load(open(os.path.join(HERE, "ngx1_controls_MUTATE_U.json")))
    mut1 = json.load(open(os.path.join(HERE, "ngx1_controls_MUTATE_1_K1prime.json")))
    R = dict(words={}, tmin={}, subsets={}, flips={}, differential=ctrl.get("differential"), controls={})
    say("NGX1 — one acceleration law nu(y) with EFE against SPARC, Cassini, planets, wide binaries and the HUD rows")
    say("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. Changes no gate word (10/5/2).\n")
    # ---------------- controls per footing
    cks = ctrl["checks"]
    for foot in C.FOOT:
        mine = [c for c in cks if foot in c["name"] or ("canonical" not in c["name"] and "alt" not in c["name"])]
        mu = [c for c in mutU["checks"] if foot in c["name"]]
        okf = all(c["ok"] for c in mine) and all(c["ok"] for c in mu)
        R["controls"][foot] = dict(ok=okf, failed=[c["name"] for c in mine + mu if not c["ok"]])
    say("== Controls: " + "; ".join(f"{f}: {'all PASS' if R['controls'][f]['ok'] else 'FAILED ' + str(R['controls'][f]['failed'])}" for f in C.FOOT))
    say(f"   sign-flip MUTATE (information, D5) on K1' (D6): members passing {[mut1['K1'][f]['n_pass'] for f in C.FOOT]}")
    for foot in C.FOOT:
        R["words"][foot] = {}; R["tmin"][foot] = {}
        for tag, (keys, armA, scr) in SETS.items():
            for var in VARS:
                mem = grid_rows(foot, var, armA, scr) + spline_rows(foot, var, armA, scr)
                passing = [m for m in mem if ok_of(m["rows"], keys)]
                best = min(mem, key=lambda m: T_of(m["rows"], keys))
                T = T_of(best["rows"], keys)
                word = "MEMBER EXISTS (red team pending)" if passing else ("NO-GO" if T >= 3 else "UNDECIDED")
                if not R["controls"][foot]["ok"]:
                    word += " (NOT CERTIFIED: a control failed)"
                key = f"{tag} {var}"
                R["words"][foot][key] = word
                br = best["rows"]
                R["tmin"][foot][key] = dict(T=T, member=best["name"], f=best["f"], lnC=best.get("lnC"), sk=best.get("sk"),
                                            e={k: round(br[k]["e"], 3) for k in keys},
                                            v={k: (br[k]["v"] if k != "R7" else br[k]["v"]["hud"]) for k in keys},
                                            R7_words=br["R7"]["words"], n_members=len(mem), n_pass=len(passing))
                say(f"[{foot:9s}] {tag:2s} {var:4s}: {word:12s} T_min {T:6.2f} at {best['name']} f {best['f']:.3f}; "
                    f"e = {R['tmin'][foot][key]['e']}  ({len(mem)} members graded)")
        # ---------------- sub-sets on E0
        R["subsets"][foot] = {}
        sets = {"R1,R2,R3": ("R1", "R2", "R3"), "R1-R4 raw": ("R1", "R2", "R3", "R4"), "R1-R4' ArmA": ("R1", "R2", "R3", "R4"),
                "R1,R5": ("R1", "R5"), "R1,R6": ("R1", "R6"), "R1,R7": ("R1", "R7"), "R4,R5,R6 (no SPARC)": ("R4", "R5", "R6")}
        for nm, keys in sets.items():
            armA = "ArmA" in nm
            mem = grid_rows(foot, "E0", armA) + spline_rows(foot, "E0", armA)
            ps = [m for m in mem if ok_of(m["rows"], keys)]
            b = min(mem, key=lambda m: T_of(m["rows"], keys))
            R["subsets"][foot][nm] = dict(n_pass=len(ps), examples=[f"{m['name']} f {m['f']:.3f}" for m in ps[:8]],
                                          best=b["name"], best_f=b["f"], best_T=T_of(b["rows"], keys),
                                          gamma_range=[min(m["rows"]["R4"]["v"] for m in ps), max(m["rows"]["R4"]["v"] for m in ps)] if ps and "R4" in keys else None)
            say(f"   sub-set {nm:20s}: {len(ps):5d} pass; best {b['name']} f {b['f']:.3f} T {T_of(b['rows'], keys):.2f}"
                + (f"; gamma_m range of passers {R['subsets'][foot][nm]['gamma_range']}" if R['subsets'][foot][nm]['gamma_range'] else ""))
        # ---------------- flips (D3) on E0
        mem = grid_rows(foot, "E0") + spline_rows(foot, "E0")
        nonhud = [m for m in mem if ok_of(m["rows"], ("R1", "R2", "R3", "R4")) and sparc_words_ok(m["rows"])]
        if nonhud:
            bx = min(nonhud, key=lambda m: x_need(m["rows"]))
            R["flips"][foot] = dict(X_flip=x_need(bx["rows"]), member=bx["name"], f=bx["f"], n=len(nonhud),
                                    hud_now={k: (bx["rows"][k]["v"] if k != "R7" else bx["rows"][k]["v"]["hud"]) for k in ("R5", "R6", "R7")})
        else:
            R["flips"][foot] = dict(X_flip=None, n=0)
        p123 = [m for m in mem if ok_of(m["rows"], ("R1", "R2", "R3"))]
        if p123:
            gs = [m["rows"]["R4"]["v"] for m in p123]
            gh, sb, _ = C.RAW2[foot]
            R["flips"][foot]["gamma_m_range_R123"] = [min(gs), max(gs)]
            R["flips"][foot]["gamma_hat_window_R1to4"] = [min(gs) - 2 * sb, max(gs) + 2 * sb]
        say(f"   flip (D3): {R['flips'][foot]}")
        d = R["differential"][foot]["formB"] if R["differential"] else None
        if d:
            say(f"   matched-y HUD - SPARC differential (form B, line-free): {d['diff']:+.3f} +- {d['sigma']:.3f} "
                f"= {abs(d['diff']) / d['sigma']:.1f} sigma ({d['n_sparc_pts']} SPARC points, {d['n_sparc_gal']} galaxies)")
        say("")
    C.jdump(os.path.join(HERE, "ngx1_result.json"), R)
    open(os.path.join(HERE, "ngx1_words.out"), "w").write("\n".join(LINES) + "\n")
    write_lean(R, os.path.join(HERE, "NGX1.lean"), mutate=False)
    write_lean(R, os.path.join(HERE, "NGX1_MUTATE.lean"), mutate=True)

def write_lean(R, path, mutate):
    code = {"NO-GO": 2, "UNDECIDED": 1, "MEMBER EXISTS": 3}
    L = ["-- NGX1 certificate, generated by ngx1_report.py from ngx1_result.json (T x 100, integers).",
         "-- word codes: 3 MEMBER EXISTS, 2 NO-GO, 1 UNDECIDED. A word needs npass = 0 for NO-GO / UNDECIDED.",
         "def word (npass : Nat) (t100 : Nat) : Nat :=",
         "  if npass > 0 then 3 else if t100 ≥ 300 then 2 else 1", "",
         "-- S+ lemma, discrete form: F starts at 0 and never decreases (steps s - 1/2 >= 0), so F >= 0 everywhere,",
         "-- i.e. nu(y) >= y^(-1/2) when the deep coefficient is 1.",
         "def walk : Int → List Nat → Int", "  | c, [] => c", "  | c, x :: xs => walk (c + x) xs",
         "theorem walk_nonneg : ∀ (xs : List Nat) (c : Int), 0 ≤ c → 0 ≤ walk c xs",
         "  | [], _, h => h", "  | x :: xs, c, h => walk_nonneg xs (c + x) (by omega)", ""]
    for foot in C.FOOT:
        for key, w in R["words"][foot].items():
            t = R["tmin"][foot][key]
            base = w.split(" (")[0]
            c = code["MEMBER EXISTS"] if base.startswith("MEMBER") else code[base]
            if mutate and foot == "canonical" and key == "A E0":
                c = 3 if c != 3 else 2
            nm = f"{foot}_{key.replace(chr(39), 'p').replace(' ', '_').replace('-', '')}"
            L.append(f"theorem word_{nm} : word {t['n_pass']} {int(math.floor(t['T'] * 100))} = {c} := by decide")
        d = R["differential"][foot]["formB"]
        L.append(f"theorem diff_{foot}_beyond_3sigma : {int(round(abs(d['diff']) * 1e4))} ≥ 3 * {int(round(d['sigma'] * 1e4))} := by decide")
    open(path, "w").write("\n".join(L) + "\n")

if __name__ == "__main__":
    main()
