#!/usr/bin/env python3
"""CCF1 grader (FROZEN_CRITERIA.md b6ecbb1d02, sections 5 to 7). Reads parts/, ccf1_profiles.json, ccf1_matter_<foot>.json and, for KA1, XJ1's
parts_b2/. Data vector, covariance and interpolation are FWN1R's, as XJ1 build B grades them. Footings never pooled.
  python3 -B ccf1_grade.py -> ccf1_grade.json / .out, ccf1_grade_MUTATE.out (the twins). Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "2"
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import cho_solve
import ccf1_lib as C
X, ZB, ANCH = C.X, C.ZB, C.ANCH; HERE = C.HERE; SEEDS = list(range(8)); GROUP = dict(A=["R", "Ec3", "CC"], B=["CL", "CZ0", "CH"], C=["RT2", "CCT2"])
XJ = os.path.join(C.REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface"); BR = ("lam_x0.5", "lam_x2", "gam_1.2", "gam_1.6", "tau_x0.9", "tau_x1.1")
OUT, MUT = [], []
def P(*a, m=False): s = " ".join(map(str, a)); print(s, flush=True); (MUT if m else OUT).append(s)
FD = X.forest_data(); assert FD["md5"] == "33d7fc21bfd3d745ed71a0bbe80ca433" and FD["NB"] == 755
cf, lower = FD["CF"]; U = np.tril(cf).T if lower else np.triu(cf); COV = U.T @ U; ASEL = np.isin(FD["zs"], ANCH)
def chi(r, sel=None):
    d = (r - 1.0) * FD["Pd"]
    if sel is None: return float(d @ cho_solve(FD["CF"], d))
    return float(d[sel] @ np.linalg.solve(COV[np.ix_(sel, sel)], d[sel]))
PROF = json.load(open(os.path.join(HERE, "ccf1_profiles.json")))
RES = dict(lane="CCF1", criteria="b6ecbb1d02", note="Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.", footings={})
rd = lambda st, z, s, ft, g: json.load(open(os.path.join(HERE, "parts", f"{st}_z{z:.1f}_s{s}_{ft}_{g}.json")))
for ft in C.FOOTS:
    F, KV, meta, exp, p3, floor = {}, {}, 0.0, {}, {}, 0.0
    for z in ZB:
        for s in SEEDS:
            for g in GROUP:
                d = rd("prim", z, s, ft, g); KV[z] = np.array(d["kv"])
                for nm, v in d["flux"].items(): F[nm, z, s] = np.array(v["p"]); meta = max(meta, abs(v["meanF"] - v["target"])); floor = max(floor, d["floored"][nm])
                if "P3D" in d:
                    for nm in GROUP[g]: p3[nm, z, s] = np.array(d["P3D"][nm]); exp[nm, z] = d["expected"][nm]
                    p3["k", z] = np.array(d["P3D"]["k"])
    B = {(nm, z, s, b): np.array(v["p"]) for b in BR for z in ANCH for s in (0, 1) for nm, v in rd("br", z, s, ft, b)["flux"].items()}
    def ratio(nm, z, ss, get=lambda n, z, s: F[n, z, s]): return sum(get(nm, z, s) for s in ss) / sum(get(C.REF.get(nm, "R"), z, s) for s in ss)
    def points(f, zs):
        r = np.ones(FD["NB"])
        for z in zs: q = FD["zs"] == round(z, 2); r[q] = np.interp(np.log(FD["ks"][q]), np.log(KV[z][1:]), f(z)[1:])
        return r
    def D(nm, ss, zs=ZB, sel=None, get=lambda n, z, s: F[n, z, s]): return chi(points(lambda z: ratio(nm, z, ss, get), zs), sel)
    M = json.load(open(os.path.join(HERE, f"ccf1_matter_{ft}.json"))); R = dict(cases={}, ceilings={k: v for k, v in PROF["ceilings"][ft].items() if k != "all"})
    dev = 0.0; nf = 0                                                               # KA1, flux part
    for z in ZB:
        for s in range(4):
            old = json.load(open(os.path.join(XJ, "parts_b2", f"prim_z{z:.1f}_s{s}_{ft}.json")))["flux"]["primary"]; nf += 1
            dev = max(dev, max(float(np.max(np.abs(F[nm, z, s][1:] / np.array(old[nm]["p"])[1:] - 1))) for nm in ("R", "Ec3")))
    KA = dict(KA1=dict(files=nf, max_rel=dev, matter_rel=M["KA1_matter"]["rel"], pass_=bool(dev <= 1e-6 and M["KA1_matter"]["pass_"])), KA2=dict(pass_=bool(PROF["KA2_pass"] and M["KA2_matter"]["pass_"])),
              KA3=dict(pass_=bool(PROF["KA3_pass"])), KA4=dict(max_abs=meta, pass_=bool(meta <= 1e-4)), KA7=dict(pass_=bool(PROF["KA7_pass"])))
    for nm in C.GRADED:
        d = D(nm, SEEDS); dj = np.array([D(nm, [s for s in SEEDS if s != j]) for j in SEEDS]); n = len(SEEDS); se = math.sqrt((n - 1) / n * np.sum((dj - dj.mean()) ** 2))
        def sig(z):
            rj = np.array([ratio(nm, z, [s for s in SEEDS if s != j]) for j in SEEDS]); return 1.0 + np.sqrt((n - 1) / n * np.sum((rj - rj.mean(0)) ** 2, 0))
        dn = chi(points(sig, ZB)); per = {f"{z:.1f}": chi(points(lambda q: ratio(nm, q, SEEDS), [z]), FD["zs"] == z) for z in ZB}; k6 = {}; ok6 = True
        for z in ANCH:
            a = sum(p3[nm, z, s] for s in SEEDS); b = sum(p3[C.REF[nm], z, s] for s in SEEDS); g = b > 0
            for i, x in enumerate((1.0, 3.0, 5.0)):
                v = float(np.interp(math.log(x), np.log(p3["k", z][g]), a[g] / b[g])); e = exp[nm, z][i]; tol = 0.01 + 0.3 * abs(e - 1); k6[f"z{z} k{x:g}"] = [v, e, tol, bool(abs(v - e) <= tol)]; ok6 &= abs(v - e) <= tol
        k5 = dn <= 0.1 * max(d, 4.0); ok = all(q["pass_"] for q in KA.values()) and k5 and ok6
        lab = "NO VERDICT" if not ok else "HOLDS" if d + 2 * se < 4 else "FAILS" if d - 2 * se > 4 else "NO VERDICT"
        R["cases"][nm] = dict(D=d, SE=se, D_jack=dj.tolist(), D_4seeds=D(nm, SEEDS[:4]), anchors=D(nm, SEEDS, ANCH, ASEL), per_bin=per, KA5=dict(noise=dn, pass_=bool(k5)), KA6=dict(rows=k6, pass_=bool(ok6)), label=lab, matter=M["cases"][nm]["dchi2"], matter_word=M["cases"][nm]["word"],
                              flux_ratio={f"{z}": [float(np.interp(math.log(q), np.log(KV[z][1:]), ratio(nm, z, SEEDS)[1:])) for q in (0.003, 0.01, 0.03)] for z in ANCH})
        P(f"[{ft}] {nm:4s}: flux D {d:9.4g} (SE {se:.3g}) -> {lab}; matter level {M['cases'][nm]['dchi2']:.4g} {M['cases'][nm]['word']}; noise {dn:.3g} {'ok' if k5 else 'FAIL'}; KA6 {'ok' if ok6 else 'FAIL ' + str([q for q, v in k6.items() if not v[3]])}; flux ratio at k_v 0.003/0.01/0.03: " + "; ".join(f"z {z} " + "/".join(f"{v:.4f}" for v in R["cases"][nm]["flux_ratio"][f"{z}"]) for z in ANCH))
        P(f"[{ft}] {nm:4s} per bin: " + " ".join(f"{k}:{v:.3g}" for k, v in per.items()))
    st = {"canonical": 0.512, "alt": 0.691}[ft]; P(f"[{ft}] Ec3 on seeds 0 to 3: {R['cases']['Ec3']['D_4seeds']:.4g} (XJ1 stored {st})"); P(f"[{ft}] largest floored gas fraction {floor:.1e}")
    for k, v in KA.items(): P(f"[{ft}] {k}: {'PASS' if v['pass_'] else 'FAIL'} {({a: b for a, b in v.items() if a != 'pass_'}) or ''}")
    c = R["cases"]["CC"]; fr = {}
    for b in BR:
        a0, a1 = D("CC", (0, 1), ANCH, ASEL), D("CC", (0, 1), ANCH, ASEL, lambda n, z, s: B[n, z, s, b]); fr[b] = c["D"] * a1 / a0
    cross = [b for b, v in fr.items() if (v > 4) != (c["D"] > 4)]; P(f"[{ft}] CC under the gas brackets (12-bin estimate): " + "; ".join(f"{b} {v:.4g}" for b, v in fr.items()))
    a, t = c["anchors"], D("TW1", SEEDS, ANCH, ASEL); tw = dict(TW1=dict(anchors=a, doubled=t, factor=t / a, bites=bool(t / a >= 2.5)), TW2=dict(M["TW2"]))
    P(f"[{ft}] TW-1 change doubled at the anchors: {t:.4g} against {a:.4g} (x {t / a:.3g}) -> {'bites' if tw['TW1']['bites'] else 'DOES NOT BITE'}", m=True); P(f"[{ft}] TW-2 primary with 3 R_fold, matter level: {M['TW2']['dchi2']:.4g} -> {'bites' if M['TW2']['bites'] else 'DOES NOT BITE'}", m=True)
    lab = c["label"] if all(v["bites"] for v in tw.values()) else "NO VERDICT"; other = {"HOLDS": "FAILS", "FAILS": "HOLDS"}.get(lab); ch = [nm for nm in ("CCT2", "CL", "CH", "CZ0") if R["cases"][nm]["label"] == other]
    word = {"HOLDS": "THE FOREST ALLOWS THE COOLING CEILING", "FAILS": "THE FOREST REFUSES THE COOLING CEILING"}.get(lab, "NO VERDICT")
    if lab == "HOLDS" and c["matter_word"] == "FAIL" and M["cases"]["Ec3"]["word"] == "PASS": word += ", AT A COST AT MATTER LEVEL"
    if cross: word += f", FRAGILE ({'; '.join(cross)})"
    if ch: word += f", CHOICE-DEPENDENT ({'; '.join(ch)} read {other})"
    R.update(known_answers=KA, twins=tw, brackets=fr, lane_word=word); RES["footings"][ft] = R; P(f"[{ft}] LANE WORD: {word}")
json.dump(RES, open(os.path.join(HERE, "ccf1_grade.json"), "w"), indent=1); end = "\nAdopts nothing. kappa = 1/2 FITTED.\n"
open(os.path.join(HERE, "ccf1_grade.out"), "w").write("\n".join(OUT) + end); open(os.path.join(HERE, "ccf1_grade_MUTATE.out"), "w").write("\n".join(MUT) + end)
