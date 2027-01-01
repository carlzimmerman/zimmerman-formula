#!/usr/bin/env python3
"""MPD5: the round reading (RM-v, re-derived on each count) and the predicted halo on MPD2's 25 star-and-gas counts,
against Widmark et al. 2021's potential at 400 pc (FROZEN_CRITERIA.md, d4c92dcbf3).

    python3 -I -B mpd5.py all                       full run -> mpd5.out, mpd5_results.json
    MPD5_SAB=S1|S2|S3 python3 -I -B mpd5.py checks  sabotage runs (known answers only) -> mpd5_checks_SABOTAGE_*.out

MPD1's and MPD2's programs are imported unchanged (their functions only; neither main runs).
Units inside: kpc, km/s, Msun; potentials in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SAB = os.environ.get("MPD5_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
# S3: rescaling not applied, through MPD2's own switch (its S1 sets the factor to 1 inside `rescaled`)
os.environ["MPD2_SAB"] = "S1" if SAB == "S3" else ""
os.environ["MPD1_SAB"] = ""
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


_argv = sys.argv; sys.argv = [_argv[0], "import"]
P1 = load("mpd1_mod", os.path.join(ROOT, "closure_2027_01_01", "MPD1_midplane_total_density", "mpd1.py"))
P2 = load("mpd2_mod", os.path.join(ROOT, "closure_2027_01_01", "MPD2_potential_at_400_pc_across_censuses", "mpd2.py"))
sys.argv = _argv
S = P2.S; TB = P1.TB; G = S.G; ACC = S.ACC; R0 = S.R0; PC3 = 1e9
FOOT = ("canonical", "alt")
ROWS = P2.ROWS; LABEL = P2.LABEL; RHO = P2.RHO
MASSES = P1.MASSES
MEAS = P2.MEAS; CW = P2.CW; CENS = P2.CENS
assert MEAS == {"W-A": (301.8, 6.0), "W-B": (312.9, 11.2)} and CW == (265.0, 16.0) and CENS == {"C-McKee": 0.084, "C-HF": 0.095}

# ---------------------------------------------------------------- known answers (page section 0 and 4), from mpd1.out / MPD2
MPD1_RMV_ODF1 = {"canonical": 333.7, "alt": 336.6}
MPD1_RMV_DPS1 = {"canonical": {"R_Lian_F_Lia": 249.8, "R_Lian_F_Val": 261.3, "R_APO_L_Lia": 317.6, "R_APO_L_Val": 327.0},
                 "alt": {"R_Lian_F_Lia": 251.7, "R_Lian_F_Val": 263.6, "R_APO_L_Lia": 320.0, "R_APO_L_Val": 329.8}}
MPD1_H = {("H_M085", "R_APO_L_Lia"): 320.6, ("H_M085", "R_APO_L_Val"): 331.4, ("H_M085", "R_Lian_F_Lia"): 254.3, ("H_M085", "R_Lian_F_Val"): 267.1, ("H_M085", "mcm"): 338.7,
          ("H_M101", "R_APO_L_Lia"): 321.6, ("H_M101", "R_APO_L_Val"): 332.5, ("H_M101", "R_Lian_F_Lia"): 255.2, ("H_M101", "R_Lian_F_Val"): 268.0, ("H_M101", "mcm"): 339.8,
          ("H_M117", "R_APO_L_Lia"): 322.5, ("H_M117", "R_APO_L_Val"): 333.4, ("H_M117", "R_Lian_F_Lia"): 255.9, ("H_M117", "R_Lian_F_Val"): 268.8, ("H_M117", "mcm"): 340.8,
          ("H_M138", "R_APO_L_Lia"): 323.5, ("H_M138", "R_APO_L_Val"): 334.4, ("H_M138", "R_Lian_F_Lia"): 256.7, ("H_M138", "R_Lian_F_Val"): 269.8, ("H_M138", "mcm"): 341.9}
MPD2_N_MCM = 308.0
MPD2_WORD = "POTENTIAL AT 400 PC EXCLUDES THE FLATTENED SHAPE (both footings; MPD2 RESULT.md, quoted)"


# ---------------------------------------------------------------- the pieces
def newton(f, rho):
    gr = P2.grid(f); M = gr.cell_mass(rho); sN = S.solve(gr, M); FN = S.Field(gr, sN["P"])
    return gr, M, FN, sN


def base_fn(FN):
    def fn(R, z):
        gR, gz = FN(R, z); return np.asarray(gR), np.asarray(gz)
    return fn


def rmv_on_count(f, rho, foot, pre=None):
    """ODF1's own RM-v class on the count's baryons (MPD1's rmv_odf1, with rho in place of McMillan's)."""
    gr, M, FN, sN = pre if pre is not None else newton(f, rho)
    a0 = S.A0[foot] * (2.0 if SAB == "S1" else 1.0)
    rm = TB.RMv(gr, M, FN, a0)
    def Mc(r):
        r = np.atleast_1d(np.asarray(r, float)); gNR = -FN(r, np.zeros_like(r))[0]
        v2 = r * TB.law(gNR, a0); return r * v2 / G - rm.Mb(r)
    out = P1.round_model("count", Mc, base_fn(FN), rho)
    out["Mc_R0"] = float(Mc(np.array([R0]))[0])
    return out


def halo_mass(m, tag):
    TH, TN = P1.F[f"{m}__{tag}"], P1.F[f"N__{tag}"]
    def Mdm(r):
        r = np.atleast_1d(np.asarray(r, float)); pts = np.stack([r, np.zeros_like(r)], -1)
        return -(TH["iR"](pts) - TN["iR"](pts)) / ACC * r * r / G
    return Mdm


def halo_on_count(m, tag, rho, pre):
    gr, M, FN, sN = pre
    Mdm = halo_mass(m, tag)
    if SAB == "S2":
        Mdm = lambda r: np.zeros_like(np.atleast_1d(np.asarray(r, float)))
    return P1.round_model(tag, Mdm, base_fn(FN), rho)


def nsig(phi, sm=0.0, sc=0.0):
    return {k: (phi - v) / math.sqrt(s * s + sm * sm + sc * sc) for k, (v, s) in MEAS.items()}


def tension2(n):
    return (n["W-A"] > 3 and n["W-B"] > 3) or (n["W-A"] < -3 and n["W-B"] < -3)


def tension1(n):
    return n["W-A"] > 3 and n["W-B"] > 3


def allowed(n):
    return abs(n["W-A"]) < 2 or abs(n["W-B"]) < 2


def counts():
    models = {}
    for tag in RHO:
        models[(tag, "C-own", "-")] = (RHO[tag], 1.0)
        for c in CENS:
            for way in ("glob", "loc"):
                models[(tag, c, way)] = P2.rescaled(tag, c, way)
    return models


def word(cases):
    """cases: list of dict(key=(tag, count, way), allowed, tension) over 25 counts."""
    mcm_own = [c for c in cases if c["key"] == ("mcm", "C-own", "-")][0]
    rows_ok = all(any(c["allowed"] for c in cases if c["key"][0] == tag) for tag in RHO)
    if mcm_own["allowed"] and rows_ok:
        return "PASSES"
    if all(c["tension"] for c in cases):
        return "EXCLUDED"
    return "CANNOT TELL"


def case(key, phi, sm=0.0, extra=None):
    n = nsig(phi, sm)
    d = dict(key=key, Phi400=phi, nA=n["W-A"], nB=n["W-B"], tension=tension2(n), tension_one_sided=tension1(n), allowed=allowed(n))
    if extra:
        d.update(extra)
    return d


def fmt(c):
    t = "TENSION" if c["tension"] else ("allowed" if c["allowed"] else "-")
    return f"{LABEL[c['key'][0]]:12s} {c['key'][1]:8s} {c['key'][2]:4s} Phi400 {c['Phi400']:6.1f}  n {c['nA']:+6.1f} / {c['nB']:+6.1f} {t}"


# ---------------------------------------------------------------- checks only (sabotage runs)
def checks_only():
    ok = P2.k2(); say(f"K5 (MPD2's K2) rescaled models hit the census: {'PASS' if ok else 'FAIL'}")
    P1.F = P1.EV.load_fields(ROOT)
    pre = newton(1, RHO["mcm"])
    for foot in FOOT:
        v = rmv_on_count(1, RHO["mcm"], foot, pre)["Phi400"]; g = abs(v / MPD1_RMV_ODF1[foot] - 1) <= 0.01; ok &= g
        say(f"K1 {foot} RM-v McMillan own {v:.1f} vs MPD1 {MPD1_RMV_ODF1[foot]} (1 %): {v / MPD1_RMV_ODF1[foot] - 1:+.4f} {'PASS' if g else 'FAIL'}")
    k2 = True
    for tag in RHO:
        pre_t = pre if tag == "mcm" else newton(1, RHO[tag])
        for m in MASSES:
            v = halo_on_count(m, tag, RHO[tag], pre_t)["Phi400"]; ref = MPD1_H[(m, tag)]; g = abs(v / ref - 1) <= 0.01; k2 &= g
            if not g or tag == "mcm":
                say(f"K2 {m} {LABEL[tag]:12s} {v:.1f} vs MPD1 {ref} (1 %): {v / ref - 1:+.4f} {'PASS' if g else 'FAIL'}")
    say(f"K2 all 20 halo values: {'PASS' if k2 else 'FAIL'}"); ok &= k2
    p = P2.phi400(pre[2]); g = abs(p / MPD2_N_MCM - 1) <= 0.005; ok &= g
    say(f"K3 Newton McMillan own {p:.1f} vs MPD2 {MPD2_N_MCM} (0.5 %): {'PASS' if g else 'FAIL'}")
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if ok else 'SOME FAIL'}")
    return ok


# ---------------------------------------------------------------- main
def main():
    say(f"MPD5 full run; frozen page d4c92dcbf3; sabotage {SAB or 'none'}")
    P1.F = P1.EV.load_fields(ROOT)
    okK5 = P2.k2()
    models = counts()
    R = dict(N={}, RMv={}, H={}, K={}, words={}, wayA={}, both={})
    pres = {}
    for key, (rho, s) in models.items():
        pres[key] = newton(1, rho)
        R["N"]["|".join(key)] = P2.phi400(pres[key][2])
    say("\nBaryons alone (Newton, f = 1), Phi400:")
    for key in models:
        say("   " + fmt(case(key, R["N"]["|".join(key)])))
    k3 = abs(R["N"]["mcm|C-own|-"] / MPD2_N_MCM - 1) <= 0.005
    say(f"K3 Newton McMillan own {R['N']['mcm|C-own|-']:.1f} vs MPD2 {MPD2_N_MCM} (0.5 %): {'PASS' if k3 else 'FAIL'}")
    # RM-v, each footing
    k1 = True; k4 = True
    for foot in FOOT:
        say(f"\n==================== RM-v, {foot}")
        cs = []
        for key, (rho, s) in models.items():
            o = rmv_on_count(1, rho, foot, pres[key])
            cs.append(case(key, o["Phi400"], extra=dict(round_share=o["Phi400"] - R["N"]["|".join(key)], Mc_R0=o["Mc_R0"], round0=o["round0"])))
            say("   " + fmt(cs[-1]) + f"  (round share {cs[-1]['round_share']:5.1f}; M_c(<R0) {o['Mc_R0'] / 1e9:.2f}e9; round density at R0 {o['round0']:.4f} Msun/pc^3)")
        R["RMv"][foot] = cs
        own = {c["key"][0]: c for c in cs if c["key"][1] == "C-own"}
        g = abs(own["mcm"]["Phi400"] / MPD1_RMV_ODF1[foot] - 1) <= 0.01; k1 &= g
        say(f"   K1 RM-v McMillan own {own['mcm']['Phi400']:.1f} vs MPD1 {MPD1_RMV_ODF1[foot]}: {own['mcm']['Phi400'] / MPD1_RMV_ODF1[foot] - 1:+.4f} {'PASS' if g else 'FAIL'}")
        for tag, ref in MPD1_RMV_DPS1[foot].items():
            g = abs(own[tag]["Phi400"] / ref - 1) <= 0.02; k4 &= g
            say(f"   K4 RM-v {LABEL[tag]:12s} own, ODF1 class {own[tag]['Phi400']:.1f} vs MPD1's DPS1 table {ref}: {own[tag]['Phi400'] / ref - 1:+.4f} {'PASS' if g else 'FAIL'}")
    R["K"].update(K1=k1, K3=k3, K4=k4, K5=okK5)
    # halo, footing-free
    say("\n==================== predicted halo (held fixed per row; footing-free)")
    k2 = True
    for m in MASSES:
        cs = []
        for key, (rho, s) in models.items():
            o = halo_on_count(m, key[0], rho, pres[key])
            cs.append(case(key, o["Phi400"], extra=dict(halo_share=o["Phi400"] - R["N"]["|".join(key)])))
            if key[1] == "C-own":
                ref = MPD1_H[(m, key[0])]; g = abs(o["Phi400"] / ref - 1) <= 0.01; k2 &= g
                say(f"   K2 {m} {LABEL[key[0]]:12s} own {o['Phi400']:.1f} vs MPD1 {ref}: {o['Phi400'] / ref - 1:+.4f} {'PASS' if g else 'FAIL'}")
        R["H"][m] = cs
        say(f"   --- {m}")
        for c in cs:
            say("   " + fmt(c) + f"  (halo share {c['halo_share']:5.1f})")
    R["K"]["K2"] = k2
    # K6 convergence for RM-v
    say("\nK6 convergence (RM-v re-solved on f = 2):")
    for foot in FOOT:
        cs = R["RMv"][foot]; mgen = min(cs, key=lambda c: abs(c["nA"]))
        picks = [mgen["key"]] + ([("mcm", "C-own", "-")] if mgen["key"] != ("mcm", "C-own", "-") else [])
        worst = 0.0; wabs = 0.0
        for key in picks:
            rho = models[key][0]; o2 = rmv_on_count(2, rho, foot); c1 = [c for c in cs if c["key"] == key][0]
            d = abs(o2["Phi400"] / c1["Phi400"] - 1)
            if d > worst:
                worst, wabs = d, abs(o2["Phi400"] - c1["Phi400"])
            say(f"   {foot} {'|'.join(key)}: f = 1 {c1['Phi400']:.1f}, f = 2 {o2['Phi400']:.1f} ({d * 100:.2f} %)")
        extra = 0.0 if worst <= 0.03 else wabs
        R["K"]["K6_" + foot] = dict(worst=worst, extra_sigma=extra)
        if extra:
            R["RMv"][foot] = [case(c["key"], c["Phi400"], extra, {k: c[k] for k in ("round_share", "Mc_R0", "round0")}) for c in cs]
            say(f"   {foot}: difference {extra:.1f} added to sigma_model")
    # words
    say("\nWords (page section 3):")
    for foot in FOOT:
        cs = R["RMv"][foot]; w = word(cs)
        if not k4:
            w = w + " (K4 failed: read with DPS1's table on C-own too, see RESULT)"
        gen = min(cs, key=lambda c: abs(c["nA"])); hard = max(cs, key=lambda c: abs(c["nA"]))
        R["words"]["RMv_" + foot] = dict(word="ROUND READING " + w, allowed=sum(c["allowed"] for c in cs), tension=sum(c["tension"] for c in cs),
                                          tension_one_sided=sum(c["tension_one_sided"] for c in cs), most_generous=gen, least_generous=hard)
        say(f"   RM-v {foot}: ROUND READING {w}  (allowed {R['words']['RMv_' + foot]['allowed']}/25, in tension {R['words']['RMv_' + foot]['tension']}/25, "
            f"one-sided tension {R['words']['RMv_' + foot]['tension_one_sided']}/25)")
        say(f"      most generous: {fmt(gen)}")
        say(f"      least generous: {fmt(hard)}")
    hw = {m: word(R["H"][m]) for m in MASSES}
    allH = [c for m in MASSES for c in R["H"][m]]
    Hword = "HALO PASSES" if any(v == "PASSES" for v in hw.values()) else ("HALO EXCLUDED" if all(c["tension"] for c in allH) else "HALO CANNOT TELL")
    genH = min(allH, key=lambda c: abs(c["nA"])); hardH = max(allH, key=lambda c: abs(c["nA"]))
    R["words"]["H"] = dict(word=Hword, per_M200=hw, allowed=sum(c["allowed"] for c in allH), tension=sum(c["tension"] for c in allH),
                           tension_one_sided=sum(c["tension_one_sided"] for c in allH), most_generous=genH, least_generous=hardH)
    say(f"   halo (footing-free): {Hword}  per M200 {hw}; allowed {R['words']['H']['allowed']}/100, in tension {R['words']['H']['tension']}/100, "
        f"one-sided {R['words']['H']['tension_one_sided']}/100")
    for m in MASSES:
        cs = R["H"][m]; say(f"      {m}: allowed {sum(c['allowed'] for c in cs)}/25, tension {sum(c['tension'] for c in cs)}/25; "
                             f"McMillan own {'allowed' if cs[0]['allowed'] else 'not allowed'} (n {cs[0]['nA']:+.1f} / {cs[0]['nB']:+.1f})")
    say(f"      most generous: {fmt(genH)}"); say(f"      least generous: {fmt(hardH)}")
    say(f"   ODF1's flattened shape, quoted: {MPD2_WORD}")
    # counts where RM-v and baryons alone are both allowed (and the halo)
    say("\nCounts where more than one model is allowed (information):")
    for i, key in enumerate(models):
        nN = case(key, R["N"]["|".join(key)])
        a = {"N": nN["allowed"], "RMv_can": R["RMv"]["canonical"][i]["allowed"], "RMv_alt": R["RMv"]["alt"][i]["allowed"],
             "H_any": any(R["H"][m][i]["allowed"] for m in MASSES)}
        R["both"]["|".join(key)] = a
        say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} baryons {'Y' if a['N'] else '-'}  RM-v can {'Y' if a['RMv_can'] else '-'}  alt {'Y' if a['RMv_alt'] else '-'}  halo (any M200) {'Y' if a['H_any'] else '-'}"
            f"  {'<- RM-v (both footings) and baryons both allowed' if a['N'] and a['RMv_can'] and a['RMv_alt'] else ''}")
    # way A, information
    say("\nWay A (additive, information only): share on C-W (265.0 +- 16.0) and on each row's own baryons")
    for foot in FOOT:
        shares = {c["key"][0]: c["round_share"] for c in R["RMv"][foot] if c["key"][1] == "C-own"}
        sa = []
        for cl, cp, csig in [(LABEL[t], R["N"][t + "|C-own|-"], 0.0) for t in RHO] + [("C-W", CW[0], CW[1])]:
            for t, sp in shares.items():
                n = nsig(cp + sp, 0.0, csig); sa.append(dict(count=cl, share=LABEL[t], Phi400=cp + sp, nA=n["W-A"], nB=n["W-B"], allowed=allowed(n), tension=tension2(n)))
        R["wayA"]["RMv_" + foot] = sa
        say(f"   RM-v {foot}: allowed {sum(d['allowed'] for d in sa)}/30, tension {sum(d['tension'] for d in sa)}/30; on C-W: " +
            ", ".join(f"{d['share']} {d['Phi400']:.1f} ({d['nA']:+.1f}/{d['nB']:+.1f})" for d in sa if d["count"] == "C-W"))
    for m in MASSES:
        shares = {c["key"][0]: c["halo_share"] for c in R["H"][m] if c["key"][1] == "C-own"}
        sa = []
        for cl, cp, csig in [(LABEL[t], R["N"][t + "|C-own|-"], 0.0) for t in RHO] + [("C-W", CW[0], CW[1])]:
            for t, sp in shares.items():
                n = nsig(cp + sp, 0.0, csig); sa.append(dict(count=cl, share=LABEL[t], Phi400=cp + sp, nA=n["W-A"], nB=n["W-B"], allowed=allowed(n), tension=tension2(n)))
        R["wayA"]["H_" + m] = sa
        say(f"   {m}: allowed {sum(d['allowed'] for d in sa)}/30, tension {sum(d['tension'] for d in sa)}/30; on C-W: " +
            ", ".join(f"{d['share']} {d['Phi400']:.1f} ({d['nA']:+.1f}/{d['nB']:+.1f})" for d in sa if d["count"] == "C-W"))
    sound = all(R["K"][k] for k in ("K1", "K2", "K3", "K5"))
    say(f"\nKnown answers K1 {k1}, K2 {k2}, K3 {k3}, K4 {k4}, K5 {okK5}: {'all PASS' if sound and k4 else 'SOME FAIL'}; run time {time.time() - T0:.0f} s")
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        return o
    json.dump(clean(R), open(os.path.join(HERE, "mpd5_results.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "mpd5.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        ok = checks_only()
        open(os.path.join(HERE, f"mpd5_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
        sys.exit(0 if ok else 1)
    main()
