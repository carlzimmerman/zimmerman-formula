#!/usr/bin/env python3
"""SYN3: CFF1's word ("no function of the baryons passes") with the cluster rows that CLD03, CLD07 and CLD10 corrected afterwards. CFF1's own evaluator and minimax, unedited;
only the rows' values and errors change. First the unmodified copy must return CFF1's stored 2.20 (class A) and 3.27 (class C).   python3 -I -B syn3_cff1.py -> syn3_cff1.out, .json
The corrections are first-order shifts taken at the rule's own share. The fast evaluator is used (CFF1's direct graders read 0.05 higher in class A). Adopts nothing."""
import io, json, math, os, sys, contextlib, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
sp = importlib.util.spec_from_file_location("cff1_solve", os.path.join(D21, "CFF1_any_baryon_function", "cff1_solve.py")); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
L = lambda d: json.load(open(os.path.join(D21, "CLD_ten_cluster_doors", d, "shifts.json")))["formb"]
C3, C7, C10 = L("CLD03_efeds_against_xxl"), L("CLD07_gas_in_light_clusters"), L("CLD10_blind_recheck")
C6 = L("CLD06_which_shear_scale")
KN = {"G-IN-Mall": ("KiDS inner, all", .056), "G-MID-T1": ("KiDS middle band, cool", .141), "G-MID-T2": ("KiDS middle band, mid", .093), "G-MID-T3": ("KiDS middle band, hot", .060), "G-OUT-M1": ("KiDS outer, light", .392), "G-OUT-M2": ("KiDS outer, middle", .148), "G-OUT-M3": ("KiDS outer, heavy", .041)}   # row name, its own error in dex (cld_joint.rows)
KF = {"G-IN-Mall": .60, "G-OUT-M1": .54, "G-OUT-M2": .62, "G-OUT-M3": .92}; NM = {"eFEDS 2e+14": "eFEDS 2e14", "eFEDS 5e+13": "eFEDS 5e13"}
class M2(S.Model):
    fix = {}; kids = kshift = False                                        # fix[(row, h)] = (shift in dex, added error in dex)
    def score(s, lam):
        Z = s.raw(lam).copy()
        for i, (n, sub) in enumerate(s.lab):
            if n == "KiDS":
                k = sub.split(" ")[0]; hh = .672 if "0.672" in sub else .686
                if s.kids: Z[i] /= KF.get(k, 1.)
                if s.kshift and k in KN: Z[i] += sum(q[KN[k][0]][str(hh)][0] for q in (C6, C7) if KN[k][0] in q) / (KN[k][1] * KF.get(k, 1.))
                continue
            if n == "X-COP":
                x, e = s.lev["X-COP"]; d = [s.fix.get(("X-COP", h), (0, 0))[0] for h in S.HS]; v = [x + q for q in d]; Z[i] = max(v, key=abs) / .025; continue
            h = .672 if "0.672" in sub else .686; key = f"HSC {dict(outer='out').get(sub.split(' ')[0], 'anc' if sub.startswith('0.5') else 'A')} h{h}" if n == "HSC" else (f"{n} level h{h}" if n in ("LoCuSS", "CCCP", "CLASH", "XXL") else f"{n} h{h}")
            row = {"out": "HSC outer", "anc": "HSC 0.5-1.4 Mpc"}.get(key.split(" ")[1]) if n == "HSC" else NM.get(n, n); v, e = s.lev[key]; d, a = s.fix.get((row, h), (0., 0.)); Z[i] = (v + d) / math.hypot(e, a)
        return Z
def add(*src):
    o = {}
    for q in src:
        for r, v in q.items():
            for h in S.HS: a, b = o.get((r, h), (0., 0.)); o[r, h] = (a + v[str(h)][0], math.hypot(b, v[str(h)][1]))
    return o
no = lambda q, *k: {a: b for a, b in q.items() if a not in k}; only = lambda q, *k: {a: b for a, b in q.items() if a in k}
GAS = {"eFEDS 2e14": {str(h): [-1.15 * .1532, .035] for h in S.HS}, "eFEDS 5e13": {str(h): [-1.15 * .1532, .139] for h in S.HS}, **only(C7, "HSC outer", "HSC 0.5-1.4 Mpc")}   # CLD07: eFEDS's gas 0.153 dex higher, times the row's response to gas
CASES = [("unmodified copy", {}, False), ("XXL's stars only (CLD10)", add(only(C10, "XXL")), False), ("XXL and eFEDS on one footing (CLD03)", add(C3), False),
         ("CLD03 + CLD10's rows, KiDS errors as they were", add(C3, no(C10, "XXL")), False), ("CLD03 + CLD10 with KiDS's own errors", add(C3, no(C10, "XXL")), True), ("every supported correction (CLD03, 06, 07, 10)", add(C3, no(C10, "XXL"), GAS), True)]
RES = {}
for nm, f, k in CASES:
    m = M2(); m.fix = f; m.kids = k; m.kshift = nm.startswith('every'); one = np.ones(S.NK); r = {}
    if not f: assert np.allclose(m.score(one), m.raw(one)), "wrapper changes the unmodified scores"
    for c in ("A", "C"): t, l = S.minimax(m, c, starts=24 if c == "A" else 4); r[c] = (t, [round(float(x), 2) for x in l])
    RES[nm] = dict(record=float(np.abs(m.score(one)).max()), A=r["A"], C=r["C"]); P(f"{nm:52s} record {RES[nm]['record']:.2f}  any function {r['A'][0]:.2f}  only adds, never rises {r['C'][0]:.2f}"); P(f"     A {r['A'][1]}\n     C {r['C'][1]}"); P("     C worst: " + S.show(m, np.array(r["C"][1])))
ok = abs(RES["unmodified copy"]["A"][0] - 2.20) < .02 and abs(RES["unmodified copy"]["C"][0] - 3.27) < .02; P(f"known answer (CFF1: 2.20 and 3.27): {'PASS' if ok else 'FAIL'}")
json.dump(RES, open(os.path.join(HERE, "syn3_cff1.json"), "w"), indent=1); open(os.path.join(HERE, "syn3_cff1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
