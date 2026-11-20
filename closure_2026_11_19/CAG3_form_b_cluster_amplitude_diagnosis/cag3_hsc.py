#!/usr/bin/env python3
"""CAG3 HSC key: ESH1's frozen statistic (esh1_grade.py definitions, read only) for the record's form B and each frozen candidate
(CANDIDATES_FROZEN.md, cag3_rules.py) on both footings, four cells, gas brackets; KA1 / KA3 checks; MUTATE twins.
Writes cag3_hsc.json / cag3_hsc.out. kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import numpy as np
import cag3_lib as L
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
E = L.E; RULES = open(os.path.join(HERE, "cag3_rules.py")).read()
def hook_for(cfg):
    if cfg is None: return None
    W = dict(L.NZ); W["zn1_fn"] = L.ORIG_ZN1; W["CAG_CFG"] = cfg; exec(RULES, W)
    return lambda f, foot, pp, z: W["cag_apply"](f, foot, pp, z)
FS = (0.034, 0.0615); HS = (0.672, 0.686); FT = ("canonical", "alt"); SETS = ("H_z1", "H_z2", "H_z3", "H_all63")
CLS = {"H_z1": E["ZB"]["H_z1"], "H_z2": E["ZB"]["H_z2"], "H_z3": E["ZB"]["H_z3"], "H_all63": E["A63"]}
DATA = {s: E["dset"](s) for s in SETS}
def run(cfg, gas_br=True):
    L.set_hook(hook_for(cfg)); out = {}
    for ft in FT:
        for fs in FS:
            for h in HS:
                k = f"{ft}|{fs}|{h}"; o = {}
                for gas in (("0", "+", "-") if gas_br else ("0",)):
                    g = {s: E["grade"](*DATA[s], E["stack"](CLS[s], DATA[s][0], lambda c, r: E["model_formb"](c, r, fs, h, "B", foot=ft, gas=gas))) for s in SETS}
                    hz = [g[s] for s in ("H_z1", "H_z2", "H_z3")]
                    anc = E["comb"]([dict(out=x["anc"]) for x in hz], "L")
                    o[gas] = dict(L=E["comb"](hz, "L"), A=E["comb"](hz, "A"), Lanc=anc, HA=dict(L=g["H_all63"]["out"]["L"], Z=g["H_all63"]["out"]["Z"], sL=g["H_all63"]["out"]["sL"],
                                  Lanc=g["H_all63"]["anc"]["L"], A=g["H_all63"]["A"], ZA=g["H_all63"]["ZA"], sA=g["H_all63"]["sA"]))
                out[k] = o
    return out
wd = lambda x: E["word"](x["v"], x["Z"], x["s"])
RES = {}
CFGS = {"BASE": None, "OFF": {"mode": "off"}}
for kk in ("K1", "K2", "K3", "K4", "K5"): CFGS[kk] = {"mode": kk}; CFGS[kk + "MUT"] = {"mode": kk, "mut": True}
for name, cfg in CFGS.items():
    RES[name] = run(cfg, gas_br=not name.endswith("MUT") and name != "OFF")
    for k, o in RES[name].items():
        c = o["0"]; P(f"{name:6s} {k:24s} L_out {c['L']['v']:+.3f} +- {c['L']['s']:.3f} (Z {c['L']['Z']:+.2f}) {wd(c['L']):22s} L_anc {c['Lanc']['v']:+.3f} (Z {c['Lanc']['Z']:+.2f}) {wd(c['Lanc']):22s} A {c['A']['v']:+.3f} (Z {c['A']['Z']:+.2f}) {wd(c['A']):10s} | H-A L_out {c['HA']['L']:+.3f} (Z {c['HA']['Z']:+.2f}) L_anc {c['HA']['Lanc']:+.3f}")
    P(f"   [{time.time() - T0:.0f} s]")
# checks
ER = json.load(open(os.path.join(E["HERE"], "esh1_results.json")))["HZ_combined"]["formB"]
ka1 = max(abs(RES["BASE"][f"canonical|{fs}|{h}"]["0"]["L"]["v"] - ER[f"canonical|{fs}|{h}"]["L"]["v"]) for fs in FS for h in HS)
ka3 = max(abs(RES["OFF"][k]["0"]["L"]["v"] - RES["BASE"][k]["0"]["L"]["v"]) + abs(RES["OFF"][k]["0"]["A"]["v"] - RES["BASE"][k]["0"]["A"]["v"]) for k in RES["BASE"])
P(f"KA1 base vs esh1_results.json H-Z combined L_out, max |d| {ka1:.1e}: {'PASS' if ka1 <= 1e-6 else 'FAIL'}")
P(f"KA3 hook mode off vs unhooked, max |d| {ka3:.1e}: {'PASS' if ka3 <= 1e-12 else 'FAIL'}")
MUT = {}
for kk in ("K1", "K2", "K3", "K4", "K5"):
    bites = True; txt = []
    for k in RES["BASE"]:
        b = RES["BASE"][k]["0"]["L"]["v"]; dc = RES[kk][k]["0"]["L"]["v"] - b; dm = RES[kk + "MUT"][k]["0"]["L"]["v"] - b
        ok = abs(dc) < 1e-9 or (np.sign(dm) == -np.sign(dc) and abs(dm) >= 0.5 * abs(dc)); bites &= bool(ok); txt.append((k, round(dc, 3), round(dm, 3)))
    MUT[kk] = dict(bites=bites, moves=txt); P(f"MUTATE {kk}: {'BITES' if bites else 'DOES NOT BITE'}; (cell, cand dL, mutant dL) {txt[:2]} ...")
json.dump(dict(res=RES, KA1=ka1, KA3=ka3, MUT=MUT), open(os.path.join(HERE, "cag3_hsc.json"), "w"), indent=1, default=float)
P(f"runtime {time.time() - T0:.0f} s"); open(os.path.join(HERE, "cag3_hsc.out"), "w").write("\n".join(LOG) + "\n")
