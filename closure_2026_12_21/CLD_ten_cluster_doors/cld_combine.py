#!/usr/bin/env python3
"""CLD combined run, by the frozen rule (FROZEN_CRITERIA.md) and ADDENDUM_A1. Reads the lanes' stored shifts.json and JCF1's stored rows; fits nothing.
    python3 -I cld_combine.py  -> cld_combine.out, cld_combine.json
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; gate G13a is not touched."""
import json, math, os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, warnings; warnings.filterwarnings("ignore"); import cld_joint as CJ; from scipy.stats import chi2
LN, NM, N = math.log(10), CJ.NAME, CJ.N; H = (.672, .686); OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(s)
def load(d): p = os.path.join(HERE, d, "shifts.json"); return json.load(open(p)) if os.path.exists(p) else None
L = {k: load(d) for k, d in dict(c01="CLD01_rule5_as_written", c03="CLD03_efeds_against_xxl", c04="CLD04_neighbouring_matter", c06="CLD06_which_shear_scale", c07="CLD07_gas_in_light_clusters", c08="CLD08_star_masses", c09="CLD09_kids_on_efeds", c10="CLD10_blind_recheck").items()}
L["c02"] = load("CLD02_same_loss_curve"); _b = os.path.join(HERE, "CLD04_neighbouring_matter", "shifts_bracket.json"); L["x04"] = json.load(open(_b)) if os.path.exists(_b) else None      # x04: neighbours by exclusion, both models
# A.1 KiDS rows: measured own error over the one JCF1 used (CLD10 kidserr.out); middle band 1
STAT = np.array([.60, 1, 1, 1, .54, .62, .92]); RHO = .85                      # C: correlation of the KiDS and HSC shear errors (CLD06)
WH = {"eFEDS 2e14": .67, "eFEDS 5e13": .84}; SMALL = {"eFEDS 2e14": .028, "eFEDS 5e13": .044}; OLD = {"eFEDS 2e14": .034, "eFEDS 5e13": .048}   # D: HSC's weight in CLD09's combined weighing and its smaller scale error
def run(model="formb", foot="canonical", h=.672, on=("c03", "c06", "c07", "c09"), fixA=True, hidden=True, rho=RHO, gas_e=None, c06cen=None, des=None, tau=None, small=True, star=False, gal=True, galv=None):
    c06, c07 = "c06" in on and L["c06"], "c07" in on and L["c07"]; t = {}
    t["tau"] = tuple(c06["terms"]["tau"]) if c06 else ((.055, .055) if fixA else (.059, .059)); t["cen"] = tuple(c06cen or c06["terms"]["cen"]) if c06 else (0., 0.)
    if tau: t["tau"] = tau
    if c07: t["ge"], t["de"] = tuple(c07["terms"]["ge"]), tuple(c07["terms"]["de"])
    if c07 and gas_e is not None: t["de"] = (gas_e - t["ge"][0], t["de"][1])
    if model == "formb": r, S, q, st = CJ.rows(foot, h); T = CJ.terms(q, st, **t)
    else: r, S, T, u = CJ.rival(h, "own"); T = CJ.terms(np.zeros(N), T[10][1], resp=T[7][1], dep=u, **t)
    r, S = r.copy(), S.copy(); hid = c06 and hidden; hv = np.zeros(N)
    if fixA:
        S[:7, :7] *= np.outer(STAT, STAT)                                      # A.1
        if not hid: S[0, 0] += .02 ** 2                                       # D: CLD10's inner allowance only without CLD06's hidden-source shift
        ten = {k: v for k, v in L["c10"][model].items() if k != "XXL" or "c03" not in on}; r, S = CJ.put(r, S, ten, h)       # A.2, A.3, A.5
        if model == "lcdm": r, S = CJ.put(r, S, L["c01"]["lcdm"], h)          # A.4
    if hid:                                                                    # hidden sources: shift on the KiDS rows, one common error (D7 of CLD06)
        ch = {k: {x: [v[x][0], 0.] for x in v} for k, v in c06[model].items()}; r, S = CJ.put(r, S, ch, h)
        for k, v in c06[model].items(): hv[NM.index(k)] = v[str(h)][1] * (1 + LN * r[NM.index(k)])
    for k in ("c03", "c04", "x04", "c02", "c07", "c09"):
        if k in on and L[k]:
            ch = L[k].get(model, {})
            if k == "c03" and "c09" in on and L["c09"]: ch = {n: ({x: [v[x][0] * WH[n], v[x][1]] for x in v} if n in WH else v) for n, v in ch.items()}
            r, S = CJ.put(r, S, ch, h)
    if "c09" in on and small:
        for n in WH: i = NM.index(n); S[i, i] += SMALL[n] ** 2 - OLD[n] ** 2
    if star: r, S = CJ.put(r, S, L["c08"].get(model, {}), h)
    xr = []                                                                    # extra rows: (names, values, covariance, responses, survey)
    if gal and G5:
        v, e = galv or G5[model][str(h)]; g = {"formb": -1.07, "lcdm": -1.02}[model]; iH = NM.index("HSC outer"); sH = next(w for nm, w, _, _ in T if nm == "stars")[iH]
        v += g * ((.022 - t["ge"][0]) if c07 else .005); e = math.hypot(e, abs(g) * .0206 if c07 else 0.)      # CLD07's gas centre at this mass (+0.022 +- 0.021 on the bare catalogue gas); JCF1's centre counts from gas x 10^0.005
        if "c02" in on: d2 = L["c02"][model]["HSC 0.5-1.4 Mpc"][str(h)]; v += d2[0]; e = math.hypot(e, d2[1])      # loss curve on this row: taken from the HSC row of the same clusters and mass
        xr.append((["galaxy motions"], [v], [[e * e]], {"pointed gas scale": [g], "eRASS1 gas scale": [g], "stars": [sH], "depletion factor": [g + sH]}, None))
    if des:
        d = J6["rows"][f"DES|{model}|{h}"]; xr.append((["DES light", "DES heavy"], d["row"], np.array(d["cov"]) + np.eye(2) * (0 if des is True else des) ** 2, {"pointed gas scale": d["gas"], "eRASS1 gas scale": d["gas"], "stars": d["stars"], "gas beyond R500": d["outer"], "depletion factor": np.array(d["gas"]) + np.array(d["stars"])}, 2))
    n0 = len(r); names = list(NM); B = np.zeros((n0, 3)); B[:7, 0] = 1; B[7:12, 1] = 1
    if c06 and rho: T = [x for x in T if x[0] not in ("KiDS shear scale", "HSC shear scale")]
    for nn, val, cov, resp, sv in xr:
        k = len(nn); names += nn; r = np.r_[r, val]; S = np.block([[S, np.zeros((len(S), k))], [np.zeros((k, len(S))), np.array(cov)]]); T = [(nm, np.r_[v, resp.get(nm, [0.] * k)], c, z) for nm, v, c, z in T]; bb = np.zeros((k, 3)); bb[:, sv if sv is not None else 0] = sv is not None; B = np.r_[B, bb]; hv = np.r_[hv, np.zeros(k)]
    if c06 and rho:                                                            # C: CLD06's measured scale matrix (KiDS and HSC errors 0.85 correlated), DES third
        mT = np.array(J6["T"]["mean"]).copy(); mT[:2] = -np.array(t["cen"]); Lc = np.linalg.cholesky(np.array(J6["T"]["cov"])); T = [("shear centres", -B @ mT, 1., 0.)] + [(nm, B @ Lc[:, j], 0., 1.) for j, nm in enumerate(("shared shear scale", "HSC against KiDS", "DES against both"))] + list(T)
    if hid: T = list(T) + [("hidden sources", hv, 0., 1.)]
    x, n, p, rt, C = CJ.evaluate(r, S, T)
    own = np.sqrt(np.diag(S)); V = np.array([v * z for _, v, _, z in T]).T
    return dict(chi2=x, n=n, p=p, word=CJ.word(p), rt=rt, err=np.sqrt(np.diag(C)), own=r / own, raw=r, sown=own, T=T, S=S, r=r, V=V, C=C, names=names)
J6 = json.load(open(os.path.join(HERE, "CLD06_which_shear_scale", "cld06_results.json"))); G5 = json.load(open(os.path.join(HERE, "CLD05_galaxy_motions", "row.json")))
def pulls(o):
    V = o["V"]; Si = np.linalg.inv(o["S"]); y = np.linalg.solve(V.T @ Si @ V + np.eye(V.shape[1]), V.T @ Si @ o["rt"]); return ", ".join(f"{t[0]} {a:+.1f}" for t, a in zip(o["T"], y) if abs(a) >= .8)
def line(t, **k):
    s = f"{t:66s}"
    for m in ("formb", "lcdm"): a = [run(m, h=h, **k) for h in H]; RES.setdefault(t, {})[m] = [(round(o["chi2"], 2), round(o["p"], 4), o["n"]) for o in a]; s += f" {a[0]['chi2']:5.2f} / {a[1]['chi2']:5.2f}  p {a[0]['p']:.3f} / {a[1]['p']:.3f} {a[0]['word'][:5]}/{a[1]['word'][:5]} |"
    P(s)
if __name__ == "__main__":
    ALL = tuple(k for k in ("c03", "c06", "c07", "c09") if L[k]); P("CLD combined run. Lanes in: " + ", ".join("CLD" + k[1:] for k in ALL) + ", CLD05 (extra row), and the corrections of JCF1 from CLD01 and CLD10. OUT by the frozen rule: CLD04 (its mutation does not bite), CLD08 (its known answer fails). Apart: CLD01, CLD02"); P("each line: form B canonical h 0.672 / 0.686 | standard cosmology (own distances) h 0.672 / 0.686")
    a, b = run(on=(), fixA=False, gal=False), run("lcdm", on=(), fixA=False, gal=False); P(f"check: nothing put in returns {a['chi2']:.2f} and {b['chi2']:.2f} (JCF1: 22.30 and 28.15): {'PASS' if abs(a['chi2'] - 22.30) < .01 and abs(b['chi2'] - 28.15) < .01 else 'FAIL'}")
    c = run(on=("c06",), fixA=False, hidden=False, rho=0, gal=False); P(f"check: CLD06's scales alone, independent, {c['chi2']:.2f} (that lane: 22.97): {'PASS' if abs(c['chi2'] - 22.97) < .02 else 'FAIL'}")
    line("JCF1 as published", on=(), fixA=False, gal=False); line("JCF1 with its own errors corrected (A): the baseline, 17 rows", on=(), gal=False); line("   the same with the galaxy-motion row (18 rows)", on=()); line("HEADLINE: everything that is supported (18 rows)", on=ALL)
    for ft in ("alt",): o = [run("formb", ft, h, ALL) for h in H]; P(f"   form B alt: {o[0]['chi2']:.2f} / {o[1]['chi2']:.2f}, p {o[0]['p']:.3f} / {o[1]['p']:.3f}"); RES["headline alt"] = [(round(x["chi2"], 2), round(x["p"], 4)) for x in o]
    P("left out in turn:"); [line("   without CLD" + k[1:], on=tuple(j for j in ALL if j != k)) for k in ALL]; line("   without CLD05 (galaxy motions; 17 rows)", on=ALL, gal=False)
    P("variants named in the addendum:"); line("   JCF1's own KiDS and other errors NOT corrected", on=ALL, fixA=False); line("   shear errors of KiDS and HSC independent (A1 expected: too lenient)", on=ALL, rho=0); line("   without the hidden-source shift", on=ALL, hidden=False); line("   CLD06 without its DES direct piece", on=ALL, c06cen=(.0072, -.0138)); line("   eFEDS gas +0.07 only", on=ALL, gas_e=.07); line("   eFEDS's lensing error not made smaller by CLD09", on=ALL, small=False)
    if L["c08"]: line("   CLD08 (stars) put in", on=ALL, star=True)
    line("   CLD04 as given (neighbours summed on form B: counts twice)", on=ALL + ("c04",)); line("   CLD04, neighbours by exclusion in both models", on=ALL + ("x04",))
    line("   galaxy motions with the 21 pointed clusters as zero point", on=ALL, galv=(.093, .068)); P("   (that last value exists for form B at h 0.672 only; the standard-cosmology and 0.686 numbers on that line use the same +0.093 and are not meaningful)")
    line("   DES rows in (20 rows)", on=ALL, des=True); line("   DES rows in, with 0.05 dex method error (20 rows)", on=ALL, des=.05)
    P("printed apart, Carl's decision to use or not: the published loss curve of CLD02 on the corrected rows (rule 5 as written | standard cosmology with the same curve)")
    line("   loss curve on JCF1's rows with A (XXL's stars corrected)", on=("c02",)); line("   loss curve on the headline rows", on=ALL + ("c02",))
    for k in ("c03", "c06", "c07"): line("     the same without CLD" + k[1:], on=tuple(j for j in ALL if j != k) + ("c02",))
    line("     the same without CLD05 (17 rows)", on=ALL + ("c02",), gal=False); line("     the same, DES rows in, 0.05 method error (their loss shift not known, none applied)", on=ALL + ("c02",), des=.05)
    for m, t in (("formb", "form B canonical"), ("lcdm", "standard cosmology")):
        for lab_, on_ in (("fixed retained share", ALL), ("with the loss curve", ALL + ("c02",))):
            w = [];
            for h in H: o = run(m, h=h, on=on_); sl = CJ.pattern(o["rt"], o["C"], -.84 * np.r_[CJ.x0, CJ.x0[NM.index("HSC outer")]]); w.append(sl)
            P(f"   mass trend b left, {t}, {lab_}: " + " / ".join(f"{a[0]:+.2f} +- {a[1]:.2f}" for a in w)); RES[f"trend {m} {lab_}"] = [[float(a[0]), float(a[1])] for a in w]
    P("what the headline fit could notice (form B canonical, h 0.672 / 0.686)"); IX = lambda *k: [i for i, n in enumerate(NM) if any(n.startswith(q) for q in k)]
    for t, ix, d in (("mutation: HSC and eFEDS lensing +0.10 dex", IX("HSC", "eFEDS"), .10), ("mutation (CLD10's): four pointed rows -0.10 dex", IX("LoCuSS", "CCCP", "CLASH", "SPT"), -.10)):
        w = []
        for h in H: o = run(on=ALL, h=h); q = o["rt"].copy(); q[ix] += d; x = float(q @ np.linalg.solve(o["C"], q)); w.append((o["chi2"], x, float(chi2.sf(x, len(q)))))
        P(f"   {t}: " + " / ".join(f"{a:.2f} -> {b:.2f}, p {c:.2g}" for a, b, c in w) + ("  BITES" if max(c for *_, c in w) < .05 else "  DOES NOT CHANGE THE WORD")); RES[t] = w
    for ft in ("canonical", "alt"):
        for h in H: o = run(on=ALL, h=h, foot=ft); sh = CJ.share(o["rt"], o["C"]); sl = CJ.pattern(o["rt"], o["C"], -.84 * np.r_[CJ.x0, CJ.x0[NM.index('HSC outer')]]); P(f"   form B {ft}, h {h}: constant cold share the rows ask for {sh[0]:.2f} of the rule's ({sh[1]:.2f} to {sh[2]:.2f}); mass trend b {sl[0]:+.2f} +- {sl[1]:.2f}"); RES[f"share {ft} {h}"] = [float(v) for v in (*sh[:3], *sl[:2])]
    for m, t in (("formb", "form B canonical"), ("lcdm", "standard cosmology")):
        o = run(m, on=ALL); P(f"rows, {t}, h 0.672: data/prediction, (over its own lensing error), with every error"); [P(f"    {n:26s} {a:+.3f} ({s:+.1f})   {c:+.3f} +- {e:.3f} ({c / e:+.1f})") for n, a, s, c, e in zip(o["names"], o["raw"], o["own"], o["rt"], o["err"])]; P("    pulls: " + pulls(o)); RES["rows " + m] = {n: (float(a), float(s), float(c), float(e)) for n, a, s, c, e in zip(o["names"], o["raw"], o["own"], o["rt"], o["err"])}
    json.dump(RES, open(os.path.join(HERE, "cld_combine.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld_combine.out"), "w").write("\n".join(OUT) + "\n")
