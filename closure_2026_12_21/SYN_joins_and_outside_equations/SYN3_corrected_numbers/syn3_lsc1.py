#!/usr/bin/env python3
"""SYN3: LSC1 part D ("does any physical function of the baryons pass on one lensing scale?": STILL NONE) with the rows CLD03, CLD07 and CLD10 corrected afterwards.
LSC1's own evaluator and minimax, imported and not edited; layouts 1 and 2; class C = only adds and never rises with mass (the word's class), class A = any function.
First the unmodified copy must return LSC1's stored fast numbers.   python3 -B syn3_lsc1.py -> syn3_lsc1.out, .json.   First-order shifts; fast evaluator only. Adopts nothing."""
import importlib.util, json, math, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
def imp(n, p): sp = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
F = imp("lsc1_form", os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_form.py")); HS = F.HS
L = lambda d: json.load(open(os.path.join(D21, "CLD_ten_cluster_doors", d, "shifts.json")))["formb"]
C3, C7, C10 = L("CLD03_efeds_against_xxl"), L("CLD07_gas_in_light_clusters"), L("CLD10_blind_recheck")
only = lambda q, *k: {a: b for a, b in q.items() if a in k}; no = lambda q, *k: {a: b for a, b in q.items() if a not in k}
def add(*src):
    o = {}
    for q in src:
        for r, v in q.items():
            for h in HS: a, b = o.get((r, h), (0., 0.)); o[r, h] = (a + v[str(h)][0], math.hypot(b, v[str(h)][1]))
    return o
GAS = {"eFEDS 2e14": {str(h): [-1.15 * .1532, .028] for h in HS}, "eFEDS 5e13": {str(h): [-1.15 * .1532, .139] for h in HS}, **only(C7, "HSC outer", "HSC 0.5-1.4 Mpc")}
ROW = {("HSC", "outer"): "HSC outer", ("HSC", "0.5-1.4"): "HSC 0.5-1.4 Mpc", ("eFEDS 2e+14", "level"): "eFEDS 2e14", ("eFEDS 5e+13", "level"): "eFEDS 5e13", **{(n, "level"): n for n in ("XXL", "CCCP")}}
class M(F.M4):
    fix = {}
    def raw4(s, v):
        r = super().raw4(v); lam = np.asarray(v, float)[:F.NK]; e = s.errs(lam)
        for (n, q), i in s.idx.items():
            k = q.split(" ")[0]; h = .672 if "0.672" in q else .686
            if (n, k) in ROW and (ROW[n, k], h) in s.fix: d, a = s.fix[ROW[n, k], h]; er = e.get((n, q)) or s.pt[n, h][3]; r[i] = (r[i] * er + d) / math.hypot(er, a)
            if n == "X-COP" and q.startswith("mean") and s.fix: r[i] = max((r[i] + s.fix.get(("X-COP", h2), (0, 0))[0] / .025 for h2 in HS), key=abs)
        return r
CASES = [("unmodified copy", {}, None), ("XXL's stars only (CLD10)", add(only(C10, "XXL")), None), ("XXL and eFEDS on one footing (CLD03)", add(C3), None), ("CLD03 without its eFEDS steps", add(only(C3, "XXL")), None),
         ("CLD03 + CLD10's rows", add(C3, no(C10, "XXL")), None), ("CLD03 + CLD10 + CLD07's gas", add(C3, no(C10, "XXL"), GAS), None), ("the last, with CLD06's scale 0.029 +- 0.017", add(C3, no(C10, "XXL"), GAS), (.029, .017)), ("CLD03, with CLD06's scale", add(C3), (.029, .017))]
def job(a):
    nm, fix, sc, lay, c = a
    if sc: F.D0, F.SD = sc
    m = M(lay); m.fix = fix; t, v = F.minimax4(m, c, 8 if c == "A" else 6); return nm, lay, c, t, [round(float(x), 2) for x in v], F.show(m, v), float(np.abs(m.score(np.r_[np.ones(F.NK), 0.])).max())
if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex: R = list(ex.map(job, [(n, f, s, l, c) for n, f, s in CASES for l in (1, 2) for c in ("C", "A")]))
    RES = {}
    for n, l, c, t, v, w, r0 in R: RES[f"{n}|{l}{c}"] = dict(t=t, v=v, worst=w, record=r0)
    for n, *_ in CASES:
        q = {k: RES[f"{n}|{k}"] for k in ("1C", "2C", "1A", "2A")}; b = min(q["1C"]["t"], q["2C"]["t"]); P(f"{n:46s} unchanged rule {q['1C']['record']:.2f} | class C {q['1C']['t']:.2f} / {q['2C']['t']:.2f} | class A {q['1A']['t']:.2f} / {q['2A']['t']:.2f} | {'A PHYSICAL FUNCTION EXISTS' if b <= 2 else 'STILL NONE'}")
        k = min(("1C", "2C"), key=lambda k: q[k]["t"]); P(f"      class C, layout {k[0]}: lam " + " ".join(f"{x:.2f}" for x in q[k]["v"]) + f"\n      {q[k]['worst']}")
    u = RES["unmodified copy|1C"]["t"], RES["unmodified copy|2C"]["t"]; ok = abs(u[0] - KA[0]) < .03 and abs(u[1] - KA[1]) < .03 if (KA := (2.66, 2.68)) else 0
    P(f"known answer (LSC1 stored, class C 2.66 / 2.68): {u[0]:.2f} / {u[1]:.2f}: {'PASS' if ok else 'FAIL'}"); json.dump(RES, open(os.path.join(HERE, "syn3_lsc1.json"), "w"), indent=1); open(os.path.join(HERE, "syn3_lsc1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
