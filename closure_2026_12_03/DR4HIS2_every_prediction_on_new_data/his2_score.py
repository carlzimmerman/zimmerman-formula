#!/usr/bin/env python3
"""DR4HIS2: every wide-binary prediction of the record, scored by its own row's rule on every DR4 measurement now available
(criteria FROZEN_CRITERIA.md in this folder, committed alone first as c4590fcebe).

POST HOC, information only. DR4HIS1's wb_score.py / wb_h2.py / wb_rows_meta.py are imported read-only and never edited.
No registered word changes; a word printed on a post hoc input (M2-M4) is information. Nothing here says data confirm,
support, rule out or close anything. kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.

  nice -n 17 python3 -I -B his2_score.py --scr <session scratch dir>
writes his2_score.out and his2_results.json in this folder; DR4HIS1's main (twin T1) writes only into <scr>/t1.
"""
import sys
sys.dont_write_bytecode = True
import argparse, contextlib, importlib.util, io, json, math, os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HIS1 = os.path.join(ROOT, "closure_2026_12_02/DR4HIS1_every_prediction_tested")
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
D3 = os.path.join(ROOT, "closure_2026_12_03")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


WB = load("wb_score", os.path.join(HIS1, "wb_score.py"))      # inserts HIS1 in sys.path; disables sockets
import wb_h2 as H2  # noqa: E402  (DR4HIS1's independent second evaluation, unchanged)

FOOT = ("canonical", "alt")
OUT = []
NOTE = ("POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. "
        "No registered word changes; words on M2-M4 are information.")


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def jl(p):
    return json.load(open(p))


# ------------------------------------------------------------------ inputs (criteria section 2)
def inputs():
    om = jl(os.path.join(REL, "outcome_map_dr4.json"))
    fit1 = WB.parse_fitlines(os.path.join(REL, "pipeline_dr4_fitlines.out"))
    ug = jl(os.path.join(D3, "DR4UG1_combined_gamma_empirical_error/ug1_result.json"))["head"]
    bf = jl(os.path.join(D3, "DR4BF1_bright_versus_faint_pairs/bf1_result.json"))["head"]
    shell = dict(canonical=dict(g=1.0525, sf=0.0300, kappa=1.0671, gN=0.9793, stot=0.0365),
                 alt=dict(g=1.0450, sf=0.0287, kappa=1.0688, gN=0.9788, stot=0.0405))
    # check the shell numbers against DR4CS1's committed score output
    txt = open(os.path.join(D3, "DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score.out")).read()
    for s in ("gamma-hat canonical 1.0525 +- 0.0300 (kappa 1.0671)", "alt 1.0450 +- 0.0287 (kappa 1.0688)",
              "gamma-hat: x +1.0525  sigma_fit 0.0300", "gamma_N +0.9793", "gamma-hat: x +1.0450  sigma_fit 0.0287", "gamma_N +0.9788",
              "recipe (b): sigma_tot 0.0365"):
        assert s in txt, s
    M = {}
    M["M1"] = {f: dict(g=fit1[f]["g"], sf=fit1[f]["sf"], kappa=fit1[f]["kappa"], sig_rank=om["footings"][f]["sigma_b"],
                       m_rank=fit1[f]["g"]) for f in FOOT}
    M["M2raw"] = {f: dict(g=shell[f]["g"], sf=shell[f]["sf"], kappa=shell[f]["kappa"]) for f in FOOT}
    M["M2ref"] = {f: dict(g=1 + shell[f]["g"] - shell[f]["gN"], sf=shell[f]["sf"], kappa=shell[f]["kappa"]) for f in FOOT}
    M["M2"] = {f: dict(m_rank=1 + shell[f]["g"] - shell[f]["gN"], sig_rank=shell[f]["stot"]) for f in FOOT}
    M["M3"] = {f: dict(g=1 + ug[f]["delta"], sf=ug[f]["sigma"], kappa=None, m_rank=1 + ug[f]["delta"], sig_rank=ug[f]["sigma"]) for f in FOOT}
    M["M4"] = {f: dict(g=1 + bf[f]["comb"]["delta"], sf=bf[f]["comb"]["sigma"], kappa=None, m_rank=1 + bf[f]["comb"]["delta"],
                       sig_rank=bf[f]["comb"]["sigma"]) for f in FOOT}
    return M, fit1, om


def fitstruct(X):
    return {f: dict(g=X[f]["g"], sf=X[f]["sf"], kappa=X[f]["kappa"], gated=[], chi2=float("nan"), bins=0) for f in FOOT}


def stab(tag, f, FIT, SIG, RUWE):
    if tag == "M1":
        return WB.stability(f, FIT, SIG, RUWE)
    if tag.startswith("M2"):
        st = WB.stability(f, FIT, None, None)      # kappa requirement applied with the shell's kappa; ladder not read
        st["missing"] = [m for m in st["missing"]] + ["the shell's ladder file is a different format and is not read"]
        return st
    return dict(fail=False, parts=["kappa not defined (combined value of several fits)"],
                missing=["kappa of a single frozen fit", "ladder rungs (O12 / O12r) for this combination",
                         "rung 'RV-screened subsample only' (never built)"])


def score_set(tag, X, SIG, RUWE):
    FIT = fitstruct(X)
    R = {}
    for f in FOOT:
        st = stab(tag, f, FIT, SIG, RUWE)
        g, sf, k = FIT[f]["g"], FIT[f]["sf"], FIT[f]["kappa"]
        r = {}
        c, w, _ = WB.score_P0(f, FIT, st)
        r["P0"] = dict(code=c, text=w)
        floor = {"canonical": 1.1614, "alt": 1.1917}[f]
        if k is None and floor <= g <= 1.23:
            r["P3"] = dict(code="NOT-EVALUABLE", text="in band and kappa not defined for this input: NOT EVALUABLE")
        else:
            if k is None:
                FIT[f]["kappa"] = float("nan")       # never read by score_P3 outside the band
            c, w, info = WB.score_P3(f, FIT)
            r["P3"] = dict(code=c, text=w, info=info)
            FIT[f]["kappa"] = k
        c, w = WB.score_P4(f, FIT)
        r["P4"] = dict(code=c, text=w)
        for rid in ("P5", "P8"):
            c, w, _ = WB.score_armC(f, FIT, st, rid)
            r[rid] = dict(code=c, text=w)
        c, w, info = WB.score_P6(f, FIT, st)
        r["P6"] = dict(code=c, text=w, info=info)
        c, w = WB.score_S5(f, FIT)
        r["S5"] = dict(code=c, text=w)
        # class B arithmetic, as in wb_score.main
        r["P1"] = dict(code="COMPARED", d_gated=(g - 1.0005) / sf, d_109=(g - 1.09) / sf)
        r["P2"] = dict(code="COMPARED", **{k2: (g - v) / sf for k2, v in (("1.0310", 1.0310), ("1.1582", 1.1582), ("1.2139", 1.2139), ("1.2592", 1.2592))})
        r["S4"] = dict(code="COMPARED", d_gamma={k2: (g - v[0]) / sf for k2, v in WB.CW1_G[f].items()})
        r["S7"] = dict(code="COMPARED", pooled=(g - 1.095) / sf if g < 1.095 else (g - 1.111) / sf if g > 1.111 else 0.0)
        r["S8"] = dict(code="COMPARED", pos="below" if g < 1.047 else "above" if g > 1.11 else "inside",
                       d_lo=(g - 1.047) / sf, d_hi=(g - 1.11) / sf)
        r["_stab"] = dict(fail=st["fail"], parts=st["parts"], missing=st["missing"])
        r["_in"] = dict(g=g, sf=sf, kappa=k)
        R[f] = r
    return R, FIT


def h2_set(tag, R, SIG, RUWE):
    """wb_h2's independent rule functions on the same numbers; returns (ok, lines)."""
    ok, lines = True, []
    for f in FOOT:
        g, sf, k = R[f]["_in"]["g"], R[f]["_in"]["sf"], R[f]["_in"]["kappa"]
        if tag == "M1":
            gate = H2._stab_fail(f, k, SIG, RUWE)
        elif tag.startswith("M2"):
            gate = "SYSLIM" if not (0.95 <= k <= 1.05) else "STAB-NOT-EVALUABLE"
        else:
            gate = "STAB-NOT-EVALUABLE"
        mine = {"P0": H2._p0(g, sf, gate), "P4": "KILLED" if g >= 1.084 else "NOT-KILLED", "P5": H2._armc(g, sf, gate),
                "P8": H2._armc(g, sf, gate), "P6": H2._chain(g, f, gate), "S5": H2._fn6(g, f)}
        if R[f]["P3"]["code"] != "NOT-EVALUABLE":
            mine["P3"] = H2._armA(g, sf, 1.0 if k is None else k, f)
        for rid, c in mine.items():
            same = R[f][rid]["code"] == c
            ok &= same
            if not same:
                lines.append(f"  H2 DISAGREE {tag} {rid} [{f}] wb_score {R[f][rid]['code']} wb_h2 {c}")
    return ok, lines


# ------------------------------------------------------------------ binned profiles (criteria section 3)
EDGES = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
G018_EDGES = [1.0, 3.0, 6.0, 10.0, 15.0, 22.0, 30.0]
G018_T = [1.0020, 1.0134, 1.0287, 1.0386, 1.0440, 1.0467]
_cen = np.sqrt(np.array(G018_EDGES[:-1]) * np.array(G018_EDGES[1:]))
G018_R = list(1.06 + 0.045 * np.log(_cen / _cen[0]) / np.log(_cen[-1] / _cen[0]))
S_CAP = 7.435


def tab_factor(s, edges, vals, below=1.0):
    j = np.searchsorted(edges, s, "right") - 1
    return np.where(j < 0, below, np.asarray(vals)[np.clip(j, 0, len(vals) - 1)])


PROFILES = {
    "G018t": lambda s: tab_factor(s, G018_EDGES, G018_T),
    "G018r": lambda s: tab_factor(s, G018_EDGES, G018_R),
    "S8lo": lambda s: np.where(s >= 7.4, 1.047, 1.0),
    "S8hi": lambda s: np.where(s >= 7.4, 1.11, 1.0),
    "E6E7": lambda s: 1.0 + 0.047 * np.minimum(s, S_CAP) / S_CAP,
}
PSTAT = {"G018t": "S7, IN FORCE (information row)", "G018r": "S7, IN FORCE (information row; G018's reading paragraph)",
         "S8lo": "S8, IN FORCE (information row)", "S8hi": "S8, IN FORCE (information row)",
         "E6E7": "S10, NOT A REGISTRATION (this lane's reading of E6/E7)"}


def template(name):
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        s = np.exp(np.linspace(np.log(lo), np.log(hi), 4001))
        s = 0.5 * (s[1:] + s[:-1])
        out.append(float(np.mean(PROFILES[name](s) - 1.0)))
    return np.array(out)


def gls(y, X, C):
    Ci = np.linalg.inv(C)
    F = X.T @ Ci @ X
    Cov = np.linalg.inv(F)
    p = Cov @ X.T @ Ci @ y
    r = y - X @ p
    return float(r @ Ci @ r), p, np.sqrt(np.diag(Cov))


def fit_profile(Ds, Cs, S):
    """Ds, Cs: one or two samples (one flat offset each); S: list of templates (same order) or None (N). Returns dict."""
    n = [len(d) for d in Ds]
    y = np.concatenate(Ds)
    C = np.zeros((sum(n), sum(n)))
    o = 0
    for c in Cs:
        C[o:o + len(c), o:o + len(c)] = c
        o += len(c)
    cols, o = [], 0
    for k in n:
        v = np.zeros(sum(n)); v[o:o + k] = 1; cols.append(v); o += k
    X0 = np.array(cols).T
    c2N, pN, _ = gls(y, X0, C)
    out = dict(chi2_N=c2N, offsets_N=list(pN), nbins=sum(n), dof_N=sum(n) - len(n))
    if S is None:
        return out
    St = np.concatenate(S)
    c21, p1, _ = gls(y - St, X0, C)
    c2f, pf, ef = gls(y, np.column_stack([X0, St]), C)
    out.update(chi2_A1=c21, offsets_A1=list(p1), A=float(pf[-1]), sA=float(ef[-1]), chi2_Afree=c2f, offsets_Afree=list(pf[:-1]),
               dof_A1=sum(n) - len(n), dof_Afree=sum(n) - len(n) - 1)
    return out


def profiles():
    sr = jl(os.path.join(D3, "DR4SR1_slight_rise_templates/sr1_results.json"))["table"]
    ux = jl(os.path.join(D3, "DR4UX1_union_rise_with_separation/ux1_results.json"))
    DU = np.array(sr["Delta"], float)[:12]
    CU = np.array(sr["C"]["H0"], float)
    DV = np.array(ux["Delta_V"], float)[:12]
    sV = np.array(ux["sigma_V"], float)[:12]
    sm = np.array(ux["measured"]["sig"], float)[:12]
    CV = np.array(ux["Cboot_V"], float) + np.diag(np.maximum(sV ** 2 - sm ** 2, 0.0))
    T = {k: template(k) for k in PROFILES}
    res = dict(templates={k: list(v) for k, v in T.items()}, fits={})
    P()
    P("#" * 110)
    P("SECTION 3. BINNED PROFILES vs MEASURED r_b BY BIN (12 bins 0.3-30 kAU; flat offset free; DR4SR1 form (i)); information, no words")
    P("#" * 110)
    P("  bins: " + " ".join(f"{lo:g}-{hi:g}" for lo, hi in zip(EDGES[:-1], EDGES[1:])))
    P("  Delta U (DR4SR1): " + " ".join(f"{x:+.3f}" for x in DU))
    P("  Delta V (DR4UX1): " + " ".join(f"{x:+.3f}" for x in DV))
    for k, v in T.items():
        P(f"  template {k:6s} (r_b ~ gamma - 1, log-uniform bin mean): " + " ".join(f"{x:.4f}" for x in v))
    # K1
    P("  K1 analytic templates vs mock-forward templates (max |difference| over the 12 bins):")
    k1 = {}
    for k in ("G018t", "G018r", "S8lo", "S8hi"):
        d = float(np.max(np.abs(T[k] - np.array(sr["shapes"][k], float)[:12])))
        k1["U_" + k] = d
        P(f"    U {k:6s} vs DR4SR1 mock: {d:.4f}")
    d = float(np.max(np.abs(T["G018t"] - np.array(ux["shapes_V"]["G018t"], float)[:12])))
    k1["V_G018t"] = d
    P(f"    V G018t  vs DR4UX1 mock: {d:.4f}")
    # K2
    ref = {"G018t": (1.17, 0.49), "G018r": (0.27, 0.15), "S8lo": (0.71, 0.42), "S8hi": (0.31, 0.18)}
    k2 = True
    P("  K2 this fitter with DR4SR1's own mock templates and C[h] on U, against DR4SR1's printed amplitudes (tolerance 0.01):")
    for k, (A0, s0) in ref.items():
        r = fit_profile([DU], [np.array(sr["C"][k], float)], [np.array(sr["shapes"][k], float)[:12]])
        ok = abs(r["A"] - A0) <= 0.01 and abs(r["sA"] - s0) <= 0.01
        k2 &= ok
        P(f"    {k:6s}: A {r['A']:.3f} +- {r['sA']:.3f} vs {A0:.2f} +- {s0:.2f} -> {'ok' if ok else 'DIFFERS'}")
    # K3
    r = fit_profile([DU, DV], [np.array(sr["C"]["G018t"], float), CV],
                    [np.array(sr["shapes"]["G018t"], float)[:12], np.array(ux["shapes_V"]["G018t"], float)[:12]])
    jt = ux["joint"]["G018t|canonical"]
    k3 = abs(r["A"] - jt["A"]) <= 0.15
    P(f"  K3 joint G018t with the mock shapes, this lane's C_V: A {r['A']:.3f} +- {r['sA']:.3f}, chi2(A=1) {r['chi2_A1']:.1f}; DR4UX1 "
      f"{jt['A']:.3f} +- {jt['sA']:.3f}, chi2 {jt['chi2_fixed']:.1f} -> {'within 0.15' if k3 else 'DIFFERS'} (information)")
    res["checks"] = dict(K1=k1, K2=k2, K3=dict(A=r["A"], sA=r["sA"], ux1_A=jt["A"], within=k3))
    # the fits
    P()
    P("  sample     profile  status                                                  chi2 N   chi2 A=1    A +- sA          chi2 A free  (bins / dof N, A=1, free)")
    for samp, Ds, Cs in (("U 250pc", [DU], [CU]), ("V shell", [DV], [CV]), ("U+V joint", [DU, DV], [CU, CV])):
        for k in PROFILES:
            S = [T[k]] * len(Ds)
            r = fit_profile(Ds, Cs, S)
            res["fits"][f"{samp}|{k}"] = r
            P(f"  {samp:10s} {k:7s}  {PSTAT[k]:55s} {r['chi2_N']:6.1f}   {r['chi2_A1']:7.1f}   {r['A']:+.2f} +- {r['sA']:.2f}   "
              f"{r['chi2_Afree']:7.1f}      ({r['nbins']} / {r['dof_N']}, {r['dof_A1']}, {r['dof_Afree']})")
    P("  (A = 1 is the profile at its printed size; the offset absorbs the flat excess level. No calibrated p, so no words.)")
    P("  deepseek_push/dr4_scorer.py: NOT RUN. Its RIDGE input is per-pair rows (P_yr, s_kAU, gamma_v); no DR4 catalogue of the record "
      "carries per-pair orbital periods, which the P-s ridge and E7's break in the period-separation diagram need.")
    return res


# ------------------------------------------------------------------ ranking (criteria section 4)
def predictions(f):
    c = f == "canonical"
    L = [("P0-N", (1.00, 1.00), "SUPERSEDED (targets)"), ("P0-MI", (1.09, 1.09), "SUPERSEDED (targets)"),
         ("P0-MG", (1.137, 1.137), "SUPERSEDED (targets)"), ("P0-MOND", (1.33, 1.33), "SUPERSEDED (targets)"),
         ("P1-gated", (1.0004, 1.0006), "WITHDRAWN"),
         ("P2-a2", (1.0310, 1.0310), "SUPERSEDED"), ("P2-RA", (1.1582, 1.1582), "SUPERSEDED"),
         ("P2-MG1", (1.2139, 1.2139), "SUPERSEDED"), ("P2-MG2", (1.2592, 1.2592), "SUPERSEDED"),
         ("P3-ArmA", (1.1614, 1.1814) if c else (1.1917, 1.2267), "IN FORCE (row/info, no verdict weight)"),
         ("P4-ArmB", (0.9975, 1.0025), "IN FORCE (row/info, no verdict weight)"),
         ("P5-ArmC", (1.0, 1.0), "IN FORCE as information (v1.1: retired)"),
         ("P6-chain", (1.0, 1.0725) if c else (1.0, 1.09), "IN FORCE (row/info, no verdict weight)"),
         ("P8-settle", (1.0, 1.0), "IN FORCE as information"),
         ("S1-v3s", (1.0, 1.0), "IN FORCE (headline; read only)"),
         ("S2-anchor", (1.1614, 1.1614) if c else (1.1917, 1.1917), "IN FORCE (headline; read only)")]
    for k, v in WB.CW1_G[f].items():
        L.append((f"S4-{k}", (v[0], v[0]), "IN FORCE (information)"))
    for nm, gi, _ in WB.FN6[f]:
        L.append((f"S5{nm.replace(' ', '')}", (gi, gi), "IN FORCE (description, not adopted)"))
    L += [("S6-env", (1.0, 1.0009), "IN FORCE (scored only through R)"),
          ("S7-brkt", (1.095, 1.111), "IN FORCE (information row)"),
          ("S8-plat", (1.047, 1.11), "IN FORCE (information row)"),
          ("S10-E6", (1.047, 1.047), "NOT A REGISTRATION (info sentence)"),
          ("W4-BL", (1.1875, 1.1950) if c else (1.2375, 1.2425), "IN FORCE (branch never a verdict)")]
    return L


def dist(m, s, lo, hi):
    if lo <= m <= hi:
        return 0.0
    return (m - (hi if m > hi else lo)) / s


AB = {"NOT-FALSIFIED": "notF", "FALSIFIED": "FALS", "NOT-KILLED": "notK", "KILLED": "KILL", "CONSISTENT": "CONS", "NOT-A-KILL": "NAK",
      "DISFAVORED-SUB": "DSUB", "GUARD": "GUARD", "SYSLIM": "SYSL", "STAB-NOT-EVALUABLE": "STNE", "NOT-EVALUABLE": "NE",
      "C": "C", "D": "D", "N": "N", "E": "EXCL", "T": "TENS"}


def word_for(key, R, f):
    if R is None:
        return "-"
    r = R[f]
    if key.startswith("P0-"):
        h = {"P0-N": "1", "P0-MI": "1.09", "P0-MG": "1.137", "P0-MOND": "1.33"}[key]
        c = r["P0"]["code"]
        if c == "GUARD":
            return "GUARD"
        tok = [t for t in c.split("|") if t.split(":")[0] == h]
        return AB.get(tok[0].split(":", 1)[1], tok[0]) if tok else "?"
    m = {"P3-ArmA": "P3", "P4-ArmB": "P4", "P5-ArmC": "P5", "P6-chain": "P6", "P8-settle": "P8"}
    if key in m:
        return AB.get(r[m[key]]["code"], r[m[key]]["code"])
    if key.startswith("S5"):
        code = r["S5"]["code"].split("|")[0]
        names = [nm.replace(" ", "") for nm, _, _ in WB.FN6[f]]
        i = names.index(key[2:])
        return AB[code[i]]
    return "-"


def ranking(M, RS, his1):
    res = {}
    for f in FOOT:
        P()
        P("#" * 110)
        P(f"SECTION 4. RANKING, {f.upper()} FOOTING (a0 {'9.36e-11' if f == 'canonical' else '1.13e-10'}); ordered by |d| from M3 (combined)")
        P("#" * 110)
        ms = {t: (M[t][f]["m_rank"], M[t][f]["sig_rank"]) for t in ("M1", "M2", "M3", "M4")}
        P("  measurements: " + "; ".join(f"{t} {v[0]:.4f} +- {v[1]:.4f}" for t, v in ms.items()))
        P("  d = (m - p)/sigma_m (band: 0 inside, else to the nearest edge). Words: the row's own rule on M1 (DR4HIS1 inputs) / M2 / M3 / M4;")
        P("  on M2-M4 every word is POST HOC information (M2 word: M2-ref for Newton-referenced rows P0, P5, P8; M2-raw otherwise).")
        rows = []
        for key, (lo, hi), stt in predictions(f):
            d = {t: dist(ms[t][0], ms[t][1], lo, hi) for t in ms}
            newt = key in ("P0-N", "P0-MI", "P0-MG", "P0-MOND", "P5-ArmC", "P8-settle")
            w = [word_for(key, RS["M1"], f), word_for(key, RS["M2ref" if newt else "M2raw"], f), word_for(key, RS["M3"], f),
                 word_for(key, RS["M4"], f)]
            if key == "S1-v3s" or key == "S2-anchor":
                w[0] = his1["S2"] + " (chain)"
            if key == "W4-BL":
                w[0] = "branch " + his1["W4"][f]
            rows.append(dict(key=key, lo=lo, hi=hi, status=stt, d=d, words=w))
        rows.sort(key=lambda r: abs(r["d"]["M3"]))
        P(f"  {'row':16s} {'prediction':15s} {'status':40s} {'d M1':>6s} {'d M2':>6s} {'d M3':>6s} {'d M4':>6s}   words M1 / M2 / M3 / M4")
        for r in rows:
            pv = f"{r['lo']:.4f}" if r["lo"] == r["hi"] else f"{r['lo']:.4f}-{r['hi']:.4f}"
            P(f"  {r['key']:16s} {pv:15s} {r['status']:40s} " + " ".join(f"{r['d'][t]:+6.2f}" for t in ("M1", "M2", "M3", "M4")) +
              "   " + " / ".join(r["words"]))
        P("  S12 (gemini38)   listed only     NOT A REGISTRATION (owner quarantine): not scored, not ranked")
        P("  note: S4 and S5 values are through-the-pipeline numbers (their Newton is 1.002 / 1.010 and 0.9919 / 0.9794); M2-M4 are")
        P("  gamma-equivalents over a conditioned Newton reference and M1 is the raw registered gamma-hat: offsets of up to ~0.02 between conventions.")
        within1 = [r["key"] for r in rows if all(abs(r["d"][t]) <= 1 for t in ms)]
        far2 = [r["key"] for r in rows if sum(abs(r["d"][t]) >= 3 for t in ms) >= 2]
        P(f"  (a) |d| <= 1 on all four: {', '.join(within1) or 'none'}")
        P(f"  (b) |d| >= 3 on at least two: {', '.join(far2) or 'none'}")
        twins = {}
        for r in rows:
            twins[r["key"]] = [q["key"] for q in rows if q is not r and all(abs(q["d"][t] - r["d"][t]) < 1 for t in ms)]
        P("  (c) rows that cannot be told apart from each row (distances differ by < 1 on every measurement):")
        for r in rows:
            P(f"      {r['key']:16s}: {', '.join(twins[r['key']]) or '-'}")
        res[f] = dict(measurements=ms, rows=rows, within1_all=within1, ge3_two=far2, indistinguishable=twins)
    return res


# ------------------------------------------------------------------ twins (criteria section 5)
def twin_T1(scr):
    out = os.path.join(scr, "t1")
    os.makedirs(out, exist_ok=True)
    WB.HERE = out
    WB.OUT.clear()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = WB.main(["--release-dir", REL, "--catalog", os.path.join(REL, "wide_binaries_dr4.csv")])
    WB.HERE = HIS1
    new = jl(os.path.join(out, "wb_rows_dr4.json"))
    old = jl(os.path.join(HIS1, "wb_rows_dr4.json"))
    same = {k: json.dumps(new[k], sort_keys=True) == json.dumps(old[k], sort_keys=True) for k in ("results", "fit", "checks", "inputs", "counts")}
    sout = open(os.path.join(out, "wb_score_dr4.out")).read() == open(os.path.join(HIS1, "wb_score_dr4.out")).read()
    return dict(rc=rc, same=same, out_text_identical=sout, PASS=all(same.values()))


def twin_T2():
    exp = {"i": dict(P0="GUARD", P3="GUARD", P4="KILLED", P5="GUARD", P8="GUARD", P6="GUARD"),
           "ii": dict(P0="1:STAB-NOT-EVALUABLE", P3="FALSIFIED", P4="NOT-KILLED", P5="DISFAVORED-SUB", P8="DISFAVORED-SUB", P6="CONSISTENT")}
    plant = {"i": dict(g=1.25, sf=0.03, kappa=1.0), "ii": dict(g=0.90, sf=0.02, kappa=1.0)}
    res, ok = {}, True
    for k, X in plant.items():
        R, _ = score_set("M3", {f: dict(X) for f in FOOT}, None, None)
        for f in FOOT:
            for rid, e in exp[k].items():
                got = R[f][rid]["code"]
                hit = (e in got) if rid == "P0" and k == "ii" else (got == e)
                ok &= hit
                res[f"{k}|{f}|{rid}"] = dict(expected=e, got=got, hit=hit)
    return dict(PASS=ok, rows=res)


def twin_T3(M, SIG, RUWE):
    WB.TWIN = True
    R, _ = score_set("M1", M["M1"], SIG, RUWE)
    WB.TWIN = False
    ok, lines = h2_set("M1", R, SIG, RUWE)
    caught = (not ok) and any(" P4 " in ln for ln in lines)
    return dict(PASS=caught, lines=lines)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scr", required=True)
    a = ap.parse_args()
    P("=" * 110)
    P("DR4HIS2: every wide-binary prediction of the record on every DR4 measurement now available (POST HOC, information only)")
    P("=" * 110)
    P(NOTE)
    M, fit1, om = inputs()
    SIG = jl(os.path.join(REL, "sigma_sys_dr4.json"))
    RUWE = jl(os.path.join(REL, "sigma_sys_dr4_ruwe_info.json"))
    his1j = jl(os.path.join(HIS1, "wb_rows_dr4.json"))
    his1 = dict(S2=om["footings"]["canonical"]["label"], W4={f: his1j["results"]["W4"][f]["code"] for f in FOOT})
    labels = {"M1": "registered 250 pc (DR4HIS1 original)", "M2raw": "shell raw gamma-hat (POST HOC input)",
              "M2ref": "shell over its own Newton reference (POST HOC input)", "M3": "combined, DR4UG1 (iv) (POST HOC input)",
              "M4": "brightest third, DR4BF1 (POST HOC input)"}
    RS = {}
    P()
    P("#" * 110)
    P("SECTION 1. CLASS A RULES (DR4HIS1's functions, unchanged) AND CLASS B COMPARISONS ON EACH INPUT")
    P("#" * 110)
    h2all, h2lines = True, []
    for tag in ("M1", "M2raw", "M2ref", "M3", "M4"):
        R, _ = score_set(tag, M[tag], SIG, RUWE)
        RS[tag] = R
        ok, ln = h2_set(tag, R, SIG, RUWE)
        h2all &= ok
        h2lines += ln
        P()
        P(f"--- {tag}: {labels[tag]}")
        for f in FOOT:
            r = R[f]
            P(f"  [{f}] input gamma {r['_in']['g']:.4f} +- {r['_in']['sf']:.4f}, kappa "
              f"{'n/a' if r['_in']['kappa'] is None else format(r['_in']['kappa'], '.4f')}; stability: "
              + ("FAILS (" + "; ".join(r["_stab"]["parts"]) + ")" if r["_stab"]["fail"] else "NOT EVALUABLE (" + "; ".join(r["_stab"]["missing"]) + ")"))
            for rid in ("P0", "P3", "P4", "P5", "P8", "P6", "S5"):
                P(f"    {rid}: {r[rid]['code']}  | {r[rid]['text'][:170]}" + ("" if tag == "M1" else "  [POST HOC: information]"))
            P(f"    P1: {r['P1']['d_gated']:+.2f} sigma from the gated 1.0005, {r['P1']['d_109']:+.2f} from 1.09 (compared, no label)")
            P("    P2: " + "; ".join(f"{k}: {v:+.2f}" for k, v in r["P2"].items() if k != "code") + " (compared, no label)")
            P("    S4 gamma: " + "; ".join(f"{k} {v:+.2f}" for k, v in r["S4"]["d_gamma"].items()) + " (Q part NOT EVALUABLE: needs the per-pair catalogue)")
            P(f"    S7 pooled vs bracket 1.095-1.111: {r['S7']['pooled']:+.2f}; S8 pooled vs band 1.047-1.11: {r['S8']['pos']} "
              f"({r['S8']['d_lo']:+.2f} / {r['S8']['d_hi']:+.2f})")
        if tag == "M1":
            same = all(R[f][rid]["code"] == his1j["results"][rid][f]["code"] for f in FOOT for rid in ("P0", "P3", "P4", "P5", "P8", "P6", "S5"))
            P(f"  M1 codes equal DR4HIS1's committed wb_rows_dr4.json: {same}")
    P()
    P("  NOT EVALUABLE on M2-M4: P7 (needs the direction split of the frozen pipeline on that sample); W4 (needs an O15 label, DR4BR1 bins and an")
    P("  NSS-off rung for that sample); P9 / S6 R part (once-only R statistic); S4 Q part; S2, S3, W1, W2, W8 (chain rows, read only, never rescored);")
    P("  class C and D rows as DR4HIS1 classed them. S12: NOT A REGISTRATION (owner quarantine), not scored.")
    P(f"  H2 (wb_h2's independent rule functions reproduce every class A code on M1, M2raw, M2ref, M3, M4, both footings): {'PASS' if h2all else 'FAIL'}")
    for ln in h2lines:
        P(ln)
    PR = profiles()
    RK = ranking(M, RS, his1)
    P()
    P("#" * 110)
    P("SECTION 5. TWINS")
    P("#" * 110)
    t2 = twin_T2()
    P(f"  T2 planted inputs change the rows as fixed in the criteria: {'PASS' if t2['PASS'] else 'FAIL'}")
    for k, v in t2["rows"].items():
        if not v["hit"]:
            P(f"    miss {k}: expected {v['expected']} got {v['got']}")
    t3 = twin_T3(M, SIG, RUWE)
    P(f"  T3 mutated rule (Arm B's inequality reversed) caught by H2: {'PASS' if t3['PASS'] else 'FAIL'}")
    for ln in t3["lines"]:
        P("  " + ln)
    t1 = twin_T1(a.scr)
    P(f"  T1 DR4HIS1's main re-run on its original inputs reproduces wb_rows_dr4.json: {'PASS' if t1['PASS'] else 'FAIL'} "
      f"(blocks equal {t1['same']}; exit {t1['rc']}; .out text identical {t1['out_text_identical']})")
    P()
    P(NOTE)
    open(os.path.join(HERE, "his2_score.out"), "w").write("\n".join(OUT) + "\n")
    clean = {t: {f: {k: v for k, v in RS[t][f].items()} for f in FOOT} for t in RS}
    json.dump(dict(lane="DR4HIS2", criteria_commit="c4590fcebe", note=NOTE,
                   inputs={t: M[t] for t in M}, rules=clean, h2=dict(PASS=h2all, lines=h2lines), profiles=PR, ranking=RK,
                   twins=dict(T1=t1, T2=t2, T3=t3)),
              open(os.path.join(HERE, "his2_results.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o) if isinstance(o, np.floating) else str(o))
    return 0


if __name__ == "__main__":
    sys.exit(main())
