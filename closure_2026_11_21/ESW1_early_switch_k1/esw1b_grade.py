#!/usr/bin/env python3
"""ESW1 build B grader (ESW1 FROZEN_CRITERIA.md 605d5cb38d, sections 2.2-2.4): a COPY of HYF1's hyf1b_grade.py with the
cases H1 (hybrid at the fold) and Ec1 (control: XJ1's first-pass E1; KA-CTRL against xj1b_grade.json E1 and XJ1's parts_b
R / E1 fluxes), KA-H read from esw1_ka_tables.json (k = 1), KA-K3 read from smoke/smoke_check.json, TW-B at H1, MU = H1 with
the draw to r_ta (= E1), words "HYBRID HOLDS / FAILS THE FOREST AT CAUSTIC 1". HYF1's docstring follows.
HYF1 build B grader (FROZEN_CRITERIA.md eb42065eba, sections 3 to 6): a COPY of BJ1's bj1b_grade.py
(closure_2026_11_14/BJ1_charge_budget_junction) with the cases changed to H2, H3 (JNC1's hybrid junction at the second and
third caustic) and Ec3 (control: XJ1's exact junction at the third caustic), BJ1's KA-B replaced by this lane's
profile-level KA-H and KA-JNC (hyf1_ka_tables.json), the control's known answer KA-CTRL added (Ec3's D and SE equal
XJ1's stored xj1b2_grade.json values to 1e-9 relative, and every primary part's Ec3 and R flux power equals XJ1's
parts_b2 file to 1e-9 relative), the twin TW-B at H3 (TWB = R + 2 (H3 - R) at the anchors), the MUTATE twin MU (H3 with
the draw to r_ta = XJ1's exact junction; graded value the Ec3 field's when KA-H e passes; bites if |D(H3) / D(MU) - 1| >
0.01), G-RC and G-L dropped (not graded for H), and this lane's words of criteria section 4. Estimator, D, SE, gate 4,
seed test, brackets and label rule are BJ1's / XJ1's unchanged. Reads parts_b/*.json, XJ1's parts_b/ (R) and parts_b2/
(R, Ec3).
  nice -n 19 python3 -I -B hyf1b_grade.py -> hyf1b_grade.json / .out, hyf1b_grade_MUTATE.json / .out
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, json, math, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import cho_solve
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ODIR = os.environ.get("ESW1B_ODIR") or HERE
import esw1_lib as BL
X = BL.X
XJ1 = BL.XJ1; G1DIR = XJ1
PARTS = os.environ.get("ESW1B_PARTS") or os.path.join(HERE, "parts_b"); PARTS1 = os.path.join(XJ1, "parts_b"); PARTS2 = os.path.join(XJ1, "parts_b2")
OUT, OUTM = [], []
def P(*a, m=False):
    s = " ".join(str(x) for x in a); print(s, flush=True); (OUTM if m else OUT).append(s)

FD = X.forest_data(); MD5OK = FD["md5"] == "33d7fc21bfd3d745ed71a0bbe80ca433"
cf, lower = FD["CF"]; Uc = np.tril(cf).T if lower else np.triu(cf); COV = Uc.T @ Uc
ALL = np.ones(FD["NB"], bool); ASEL = np.isin(FD["zs"], X.ANCH)
def dchi2(r, sel=ALL):
    d = ((r - 1.0) * FD["Pd"])
    if sel is ALL: return float(d @ cho_solve(FD["CF"], d))
    d = d[sel]; return float(d @ np.linalg.solve(COV[np.ix_(sel, sel)], d))
def at_points(kv, Rz):
    r = np.ones(FD["NB"])
    for z, R in Rz.items():
        s_ = FD["zs"] == round(z, 2); r[s_] = np.interp(np.log(FD["ks"][s_]), np.log(kv[z][1:]), R[1:])
    return r
JNT2 = dict(canonical=[170, 176, 181, 187, 192, 197, 202, 206, 211, 215, 219, 223], alt=[160, 166, 172, 177, 182, 187, 192, 196, 201, 205, 209, 213])
FWN1R_DIR = os.path.join(X.REPO, "closure_2026_11_14", "FWN1R_blind_split_f_ceiling")
FWN1R_PARTS = os.path.join(FWN1R_DIR, "parts"); FWN1R_G = json.load(open(os.path.join(FWN1R_DIR, "fwn1r_grade.json")))["footings"]
FRZ6R_G = json.load(open(os.path.join(X.REPO, "closure_2026_11_13", "FRZ6R_blind_forest_flux_candidate", "frz6r_grade.json")))["footings"]
KAH = json.load(open(os.path.join(HERE, "esw1_ka_tables.json"))); KAT3 = json.load(open(os.path.join(XJ1, "xj1_ka_tables3.json")))
G1 = json.load(open(os.path.join(G1DIR, "xj1b_grade.json")))["footings"]; G2 = json.load(open(os.path.join(G1DIR, "xj1b2_grade.json")))["footings"]
STORED_EC3 = dict(canonical=(3.937776247308877, 0.2629219046662042), alt=(5.366455246598798, 0.38982887305717245))   # ESW1 criteria 2.2: XJ1 E1
GR_ALL = ["H1", "Ec1"]; MU_TOL = 0.01

def load(stage, ft):
    out = {}
    for f in sorted(glob.glob(os.path.join(PARTS, f"{stage}_z*_s*_{ft}.json"))):
        d = json.load(open(f))
        if stage == "br" and d["seed"] in out.get(d["z"], {}):                     # one file per bracket: merge
            e = out[d["z"]][d["seed"]]; e["flux"].update(d["flux"]); e["floored"].update(d["floored"]); continue
        out.setdefault(d["z"], {})[d["seed"]] = d
    return out

def lane_words(ft, labels, mu_bites):
    """criteria section 4, per footing and case k = 2, 3: the forest gate only."""
    out = {}
    for nm in ("H1",):
        k = nm[1]; lab = labels.get(nm, dict(label="NO VERDICT (flux level not run)"))["label"]
        fr = (", " + lab.split(", ", 1)[1]) if ", FRAGILE" in lab else ""
        if lab.startswith("FOREST ROW HOLDS"): w = f"HYBRID HOLDS THE FOREST AT CAUSTIC {k}{fr}"
        elif lab.startswith("FOREST ROW FAILS"): w = f"HYBRID FAILS THE FOREST AT CAUSTIC {k}{fr}"
        else:
            cause = labels.get(nm, {}).get("no_verdict_cause") or lab
            w = f"NOT RESOLVED (caustic {k}): {cause}"
        if mu_bites is False: w += " (MUTATE DOES NOT BITE: H not separated from XJ1 at flux level)"
        out[nm] = w
    return out

RES = dict(lane="ESW1", build="B (FWN1R's library, BJ1's / XJ1's second-pass driver)", criteria="605d5cb38d13da4554cb440091866065d9dc72579701d5221987aebb894d2cc3", md5_ok=MD5OK,
           note="kappa = 1/2 FITTED; not theory closed. Adopts nothing.", footings={})
MUT = dict(lane="ESW1", note=RES["note"], footings={})
for ft in X.FOOTS:
    PR = load("prim", ft); BR = load("br", ft)
    have = [set(PR.get(z, {}).keys()) for z in X.ZB]
    GR = [c for c in GR_ALL if all(c in d["flux"]["primary"] for zz in PR for d in PR[zz].values())] if PR else []
    seeds = sorted(set.intersection(*have)) if all(have) else []; n = len(seeds)
    R = dict(seeds=seeds, n=n, cases={})
    P(f"[{ft}] seeds in all 12 bins: {seeds}")
    if n < 4:
        P(f"[{ft}] fewer than 4 seeds in all 12 bins: flux level not run or not finished; nothing graded"); R["labels"] = {nm: dict(label="NO VERDICT (flux level not run)") for nm in GR_ALL}
        R["lane_words"] = lane_words(ft, R["labels"], None); RES["footings"][ft] = R
        for k_, v_ in R["lane_words"].items(): P(f"[{ft}] lane word {k_}: {v_}")
        continue
    kv = {z: np.array(PR[z][seeds[0]]["kv"]) for z in X.ZB}
    def Rhat(parts, z, nm, ss, tag="primary"):
        num = sum(np.array(parts[z][s]["flux"][tag][nm]["p"]) for s in ss); den = sum(np.array(parts[z][s]["flux"][tag]["R"]["p"]) for s in ss)
        return num / den
    def Dof(nm, ss, zs=X.ZB, sel=ALL, parts=None, tag="primary"):
        parts = parts or PR
        return dchi2(at_points(kv, {z: Rhat(parts, z, nm, ss, tag) for z in zs}), sel)
    def DSE(nm, zs=X.ZB, sel=ALL):
        D = Dof(nm, seeds, zs, sel); Dj = np.array([Dof(nm, [s for s in seeds if s != j], zs, sel) for j in seeds])
        return D, math.sqrt((n - 1) / n * np.sum((Dj - Dj.mean()) ** 2)), Dj
    for nm in GR:
        D, SE, Dj = DSE(nm)
        sig = {}
        for z in X.ZB:
            Rj = np.array([Rhat(PR, z, nm, [s for s in seeds if s != j]) for j in seeds])
            sig[z] = np.sqrt((n - 1) / n * np.sum((Rj - Rj.mean(0)) ** 2, 0))
        Dn = dchi2(at_points(kv, {z: 1.0 + sig[z] for z in X.ZB}))
        perbin = {f"{z:.1f}": dchi2(at_points(kv, {z: Rhat(PR, z, nm, seeds)}), FD["zs"] == z) for z in X.ZB}
        A = Dof(nm, seeds, X.ANCH, ASEL)
        RF = {f"{z:.1f}": [float(np.interp(math.log(x), np.log(kv[z][1:]), Rhat(PR, z, nm, seeds)[1:])) for x in (0.003, 0.01, 0.03)] for z in X.ZB}
        li = {f"{z:.1f}": PR[z][seeds[0]].get("layout_info", {}).get(nm) for z in X.ZB}
        R["cases"][nm] = dict(D=D, SE=SE, D_jack=Dj.tolist(), KA_S=dict(D_noise=Dn, limit=0.1 * max(D, 4.0), pass_=bool(Dn <= 0.1 * max(D, 4.0))), A=A, per_bin=perbin,
                              R_F_at_0p003_0p01_0p03=RF, layout_info=li)
        P(f"[{ft}] {nm:4s}: D {D:.5g}  SE {SE:.3g}  D + 2 SE {D + 2 * SE:.5g}  D - 2 SE {D - 2 * SE:.5g}  (D_jack {', '.join(f'{x:.5g}' for x in Dj)}); seed test D_noise {Dn:.3g} vs {0.1 * max(D, 4):.3g} -> {'PASS' if Dn <= 0.1 * max(D, 4) else 'FAIL'}; anchors A {A:.4g}")
        P(f"[{ft}] {nm:4s} per bin: " + " ".join(f"{k}:{v:.3g}" for k, v in perbin.items()))
        P(f"[{ft}] {nm:4s} R_F at k_v 0.003/0.01/0.03: " + "; ".join(f"z {k} " + "/".join(f"{x:.5f}" for x in v) for k, v in RF.items()))
        P(f"[{ft}] {nm:4s} layout at z 2.2, 3.0, 4.4: " + "; ".join(f"z {zz}: {json.dumps(li[zz])}" if li.get(zz) else f"z {zz}: -" for zz in ("2.2", "3.0", "4.4")))
    KA = {}
    # KA-R: this lane's R against XJ1's first-pass R; the control J5 and KA-5 are XJ1's first pass's
    dev = 0.0; nfile = 0
    for z in X.ZB:
        for s in seeds:
            fo = os.path.join(PARTS1, f"prim_z{z:.1f}_s{s}_{ft}.json")
            if not os.path.exists(fo): continue
            old = json.load(open(fo))["flux"]["primary"]; nfile += 1
            dev = max(dev, float(np.max(np.abs(np.array(PR[z][s]["flux"]["primary"]["R"]["p"])[1:] / np.array(old["R"]["p"])[1:] - 1))))
    g1 = G1[ft]; D5, SE5 = g1["cases"]["J5"]["D"], g1["cases"]["J5"]["SE"]
    KA["KA_R"] = dict(max_dev=dev, files=nfile, pass_=bool(dev <= 1e-6 and nfile == 12 * n))
    KA["KA_5"] = dict(read_from="XJ1 xj1b_grade.json (first pass)", pass_=bool(g1["known_answers"]["KA_5"]["pass_"]), D=D5, SE=SE5)
    ok_ = FWN1R_G[ft]["known_answers"]
    KA["KA_C"] = dict(read_from="fwn1r_grade.json", pass_=bool(ok_["KA_C"]["pass_"]), D=ok_["KA_C"]["D"], SE=ok_["KA_C"]["SE"])
    KA["KA_INF"] = dict(read_from="fwn1r_grade.json", pass_=bool(ok_["KA_INF"]["pass_"]))
    gotp = [PR[z][seeds[0]]["n_above"] for z in X.ZB]; gott = [KAH["KA_H"][f"{ft}|{z}"]["n_above"] for z in X.ZB]   # ESW1: KA-H counts k 1 only
    KA["KA_N"] = dict(parts=gotp, tables=gott, JNT2=JNT2[ft], pass_=bool(gotp == JNT2[ft] and gott == JNT2[ft]))
    dm = 0.0
    for parts in (PR, BR):
        for z in parts:
            for d in parts[z].values():
                for tag, fl in d["flux"].items():
                    for v in fl.values(): dm = max(dm, abs(v["meanF"] - v["target"]))
    KA["KA_F"] = dict(max_abs=dm, pass_=bool(dm <= 1e-4))
    km = {}; okm = {}
    for nm in GR:
        okm[nm] = True
        for z in X.ANCH:
            k = np.array(PR[z][seeds[0]]["P3D"]["k"]); num = sum(np.array(PR[z][s]["P3D"][nm]) for s in seeds); den = sum(np.array(PR[z][s]["P3D"]["R"]) for s in seeds)
            g = (den > 0) & np.isfinite(num); rr = num[g] / den[g]
            for i, x in enumerate((1.0, 3.0, 5.0)):
                v = float(np.interp(math.log(x), np.log(k[g]), rr)); E = PR[z][seeds[0]]["expected"][nm][i]; tol = 0.01 + 0.3 * abs(E - 1)
                km[f"{nm} z{z} k{x:g}"] = dict(realised=v, expected=E, tol=tol, ok=bool(abs(v - E) <= tol)); okm[nm] &= abs(v - E) <= tol
    KA["KA_M"] = dict(rows=km, pass_by_case={k: bool(v) for k, v in okm.items()})
    KA["KA_H"] = dict(read_from="hyf1_ka_tables.json (items a to f)", pass_=bool(all(KAH["KA_H"][f"{ft}|{z}"]["pass_"] for z in X.ZB)),
                      worst_e_MU_vs_exact_fn=max(KAH["KA_H"][f"{ft}|{z}"]["e"] for z in X.ZB))
    SMK = json.load(open(os.path.join(HERE, "smoke", "smoke_check.json"))) if os.path.exists(os.path.join(HERE, "smoke", "smoke_check.json")) else {}
    KA["KA_K3"] = dict(read_from="smoke/smoke_check.json", pass_=bool(SMK.get(ft, {}).get("KA_K3_pass", False)), **{k_: v_ for k_, v_ in SMK.get(ft, {}).items() if k_ != "KA_K3_pass"})
    KA["KA_JNC"] = dict(read_from="esw1_ka_tables.json (JNC1's H items as printed)", pass_=bool(KAH["KA_JNC_pass"]))
    # KA-CTRL (ESW1): the control Ec1 equals XJ1's stored first-pass E1 values
    cdev = 0.0; cfile = 0
    for z in X.ZB:
        for s in seeds:
            fo = os.path.join(PARTS1, f"prim_z{z:.1f}_s{s}_{ft}.json")
            if not os.path.exists(fo): continue
            old = json.load(open(fo))["flux"]["primary"]; cfile += 1
            for nm_, on_ in (("R", "R"), ("Ec1", "E1")):
                cdev = max(cdev, float(np.max(np.abs(np.array(PR[z][s]["flux"]["primary"][nm_]["p"])[1:] / np.array(old[on_]["p"])[1:] - 1))))
    if "Ec1" in R["cases"]:
        Dc, Sc = R["cases"]["Ec1"]["D"], R["cases"]["Ec1"]["SE"]; Dst, Sst = STORED_EC3[ft]
        assert abs(G1[ft]["cases"]["E1"]["D"] / Dst - 1) < 1e-15 and abs(G1[ft]["cases"]["E1"]["SE"] / Sst - 1) < 1e-15
        dD, dS = abs(Dc / Dst - 1), abs(Sc / Sst - 1)
    else: Dc = Sc = dD = dS = float("nan")
    KA["KA_CTRL"] = dict(D=Dc, SE=Sc, D_stored=STORED_EC3[ft][0], SE_stored=STORED_EC3[ft][1], rel_D=dD, rel_SE=dS, part_flux_max_rel=cdev, files=cfile,
                         pass_=bool(dD <= 1e-9 and dS <= 1e-9 and cdev <= 1e-9 and cfile == 12 * n))
    KA["KA_K"] = dict(read_from="XJ1 xj1_ka_tables3.json", **{k: v for k, v in KAT3["KA_K"].items()})
    fl = [v for z in PR for d in PR[z].values() for k, v in d["floored"].items()]
    KA["floored_max_primary"] = max(fl)
    R["known_answers"] = KA
    for k, v in KA.items():
        if isinstance(v, dict): P(f"[{ft}] known answer {k}: " + ("PASS" if v.get("pass_", all(v.get("pass_by_case", {}).values())) else "FAIL") + " " + json.dumps({kk: vv for kk, vv in v.items() if kk not in ("pass_", "rows")})[:600])
    worst = sorted(km.items(), key=lambda kv_: -abs(kv_[1]["realised"] - kv_[1]["expected"]) / kv_[1]["tol"])[:6]
    P(f"[{ft}] KA_M worst rows: " + "; ".join(f"{k}: {v['realised']:.5f} vs {v['expected']:.5f} (tol {v['tol']:.4f})" for k, v in worst))
    P(f"[{ft}] floored gas fraction, primary fields: max {max(fl):.2e}")
    # twins
    A1_ = R["cases"]["H1"]["A"] if "H1" in R["cases"] else Dof("H1", seeds, X.ANCH, ASEL); AB = Dof("TWB", seeds, X.ANCH, ASEL); twa = FWN1R_G[ft]["twins"]["TWA"]; tb1 = g1["twins"]["TWB"]; small = A1_ < 0.05
    TW = dict(TWA=dict(read_from="fwn1r_grade.json", bites=bool(twa["bites"]), ratio=twa["ratio"]),
              TWB=dict(A=AB, A_H1=A1_, factor=AB / A1_ if A1_ > 0 else float("inf"), replaced_by_XJ1_first_pass_TWB=bool(small), first_pass_bites=bool(tb1["bites"]),
                       bites=bool(tb1["bites"]) if small else bool(AB / A1_ >= 2.5)))
    # MUTATE twin MU: H3 with the draw to r_ta (= XJ1's exact junction, KA-H e); its graded value is the Ec3 field's
    if "H1" in R["cases"] and "Ec1" in R["cases"]:
        Dh, Sh = R["cases"]["H1"]["D"], R["cases"]["H1"]["SE"]; Dm, Sm = R["cases"]["Ec1"]["D"], R["cases"]["Ec1"]["SE"]
        mub = bool(KA["KA_H"]["pass_"]) and abs(Dh / Dm - 1) > MU_TOL
        TW["MU"] = dict(D_H1=Dh, D_MU=Dm, rel_diff=Dh / Dm - 1, diff_in_SE=(Dh - Dm) / max(Sh, Sm), tol=MU_TOL, KA_H_e_pass=bool(KA["KA_H"]["pass_"]), bites=mub)
        P(f"[{ft}] MUTATE MU (draw to r_ta = XJ1 exact E1, graded through Ec1): D(H1) {Dh:.5g} vs D(MU) {Dm:.5g}, rel {Dh / Dm - 1:+.4f}, {(Dh - Dm) / max(Sh, Sm):+.2f} SE -> {'bites' if mub else 'DOES NOT BITE'}", m=True)
    else: TW["MU"] = dict(bites=None)
    R["twins"] = TW; MUT["footings"][ft] = TW
    P(f"[{ft}] twin TW-A boundary removed at f = inf (read from FWN1R's grade file): ratio {twa['ratio']:.3g} -> {'bites' if TW['TWA']['bites'] else 'DOES NOT BITE'}", m=True)
    P(f"[{ft}] twin TW-B difference doubled at H1: anchors {AB:.4g} vs {A1_:.4g} (x {TW['TWB']['factor']:.3g})" + (" [H1's anchors below 0.05: replaced by XJ1's first-pass TW-B]" if small else "") + f" -> {'bites' if TW['TWB']['bites'] else 'DOES NOT BITE'}", m=True)
    # brackets
    bs = sorted(set.intersection(*[set(BR.get(z, {}).keys()) for z in X.ANCH])) if all(z in BR for z in X.ANCH) else []
    BRK = {}
    if bs:
        for nm in GR:
            Ap = Dof(nm, bs, X.ANCH, ASEL); BRK[nm] = {}
            for tag in ("lam_x0.5", "lam_x2", "gam_1.2", "gam_1.6", "tau_x0.9", "tau_x1.1", "lam_91.4", "lam_138.6"):
                if not all(tag in BR[z][s]["flux"] for z in X.ANCH for s in bs): continue
                Ab = Dof(nm, bs, X.ANCH, ASEL, parts=BR, tag=tag); D = R["cases"][nm]["D"]
                BRK[nm][tag] = dict(A=Ab, A_primary_same_seeds=Ap, est_12bin=D * Ab / Ap if Ap > 0 else float("nan"))
            P(f"[{ft}] {nm:4s} brackets (12-bin est.): " + "; ".join(f"{t} {v['est_12bin']:.4g}" for t, v in BRK[nm].items()))
    R["brackets"] = dict(seeds=bs, cases=BRK)
    # labels
    kaok = all(KA[k]["pass_"] for k in ("KA_R", "KA_5", "KA_C", "KA_INF", "KA_N", "KA_F", "KA_H", "KA_JNC", "KA_CTRL", "KA_K", "KA_K3"))
    twok = TW["TWA"]["bites"] and TW["TWB"]["bites"]
    LAB = {}; frozen_br = ("lam_x0.5", "lam_x2", "gam_1.2", "gam_1.6", "tau_x0.9", "tau_x1.1")
    for nm in GR:
        c = R["cases"][nm]; D, SE = c["D"], c["SE"]; ok = kaok and twok and c["KA_S"]["pass_"] and KA["KA_M"]["pass_by_case"][nm]
        lab = "FOREST ROW HOLDS AT FLUX LEVEL" if (ok and D + 2 * SE < 4) else "FOREST ROW FAILS AT FLUX LEVEL" if D - 2 * SE > 4 else "NO VERDICT"
        cross = [t for t in frozen_br if t in BRK.get(nm, {}) and ((BRK[nm][t]["est_12bin"] > 4) != (D > 4))]
        if cross: lab += ", FRAGILE (" + "; ".join(cross) + ")"
        missing = [t for t in frozen_br if t not in BRK.get(nm, {})]
        fails = [k for k in ("KA_R", "KA_5", "KA_C", "KA_INF", "KA_N", "KA_F", "KA_H", "KA_JNC", "KA_CTRL", "KA_K", "KA_K3") if not KA[k]["pass_"]] + ([] if c["KA_S"]["pass_"] else ["KA_S"]) + ([] if KA["KA_M"]["pass_by_case"][nm] else ["KA_M"]) \
            + [k for k in ("TWA", "TWB") if not TW[k]["bites"]]
        cause = None
        if lab.startswith("NO VERDICT"):
            cause = "unresolved: |D - 4| <= 2 SE" if abs(D - 4) <= 2 * SE else ("known answer or twin: " + ", ".join(fails))
        mr = {}
        for t in ("lam_91.4", "lam_138.6"):
            if t in BRK.get(nm, {}):
                ap = BRK[nm][t]; sc = ap["A"] / ap["A_primary_same_seeds"] if ap["A_primary_same_seeds"] > 0 else float("nan"); Dm, Sm = D * sc, SE * sc
                mr[t] = dict(D=Dm, SE=Sm, word=("HOLDS" if (ok and Dm + 2 * Sm < 4) else "FAILS" if Dm - 2 * Sm > 4 else "NO VERDICT"))
        LAB[nm] = dict(label=lab, D=D, SE=SE, no_verdict_cause=cause, known_answer_or_twin_failures=fails, missing_brackets=missing, measured_range=mr)
        P(f"[{ft}] {nm}: {lab}" + (f" [{cause}]" if cause else "") + f"  (D {D:.5g}, SE {SE:.3g}; failures {fails or 'none'}; missing brackets {missing or 'none'}; measured range " + "; ".join(f"{t}: D {v['D']:.4g} -> {v['word']}" for t, v in mr.items()) + ")")
    P(f"[{ft}] control J5 (first pass): D {D5:.5g} SE {SE5:.3g} -> {'FAILS' if D5 - 2 * SE5 > 4 else 'does not fail'}")
    for nm in GR_ALL:
        if nm not in LAB: LAB[nm] = dict(label="NO VERDICT (flux level not run)")
    R["lane_words"] = lane_words(ft, LAB, TW["MU"]["bites"])
    for k_, v_ in R["lane_words"].items(): P(f"[{ft}] lane word {k_}: {v_}")
    R["labels"] = LAB; RES["footings"][ft] = R
json.dump(RES, open(os.path.join(ODIR, "esw1b_grade.json"), "w"), indent=1)
open(os.path.join(ODIR, "esw1b_grade.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 FITTED; not theory closed. Adopts nothing.\n")
json.dump(MUT, open(os.path.join(ODIR, "esw1b_grade_MUTATE.json"), "w"), indent=1)
open(os.path.join(ODIR, "esw1b_grade_MUTATE.out"), "w").write("\n".join(OUTM) + "\nkappa = 1/2 FITTED; not theory closed. Adopts nothing.\n")
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.
