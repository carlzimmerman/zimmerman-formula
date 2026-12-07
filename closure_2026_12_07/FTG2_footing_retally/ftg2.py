#!/usr/bin/env python3
"""FTG2: which footing sits nearer the data across the record, at kappa = 1/2 (FTG1 re-tallied with the rows since 12-03).

Criteria: FROZEN_CRITERIA.md (committed alone first); departure D1 (K1's target). POST HOC, NOT BLIND. Information only;
adopts nothing; any footing choice is the owner's dated decision. Machinery copied with provenance from
closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.py @ c14ec3e741 (SI path, need/cite, blocks A1/C/D, rescale,
word rule, twin device, mutant, direct-a0 combination). Every copied number is asserted against a literal in its source.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. No network.

Run: caffeinate -i nice -n 17 python3 -I -B ftg2.py            -> ftg2.out / ftg2.json / FTG2.lean / FTG2_MUTATE.lean
     caffeinate -i nice -n 17 python3 -I -B ftg2.py --mutate   -> ftg2_MUTATE.out / ftg2_MUTATE.json   (run this first)
"""
import json, math, os, re, subprocess, sys
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
GIT = "/opt/homebrew/bin/git" if os.path.exists("/opt/homebrew/bin/git") else "git"
OUT_LINES = []


def P(s=""):
    print(s)
    OUT_LINES.append(s)


def src(path):
    return open(os.path.join(REPO, path)).read()


def commit(path):
    r = subprocess.run([GIT, "-C", REPO, "log", "-1", "--format=%h", "--", path], capture_output=True, text=True)
    return r.stdout.strip() or "UNCOMMITTED"


def need(path, literal):
    assert literal in src(path), f"literal not found in {path}: {literal!r}"
    return literal


SOURCES = {}


def cite(key, path):
    SOURCES[key] = {"file": path, "commit": commit(path)}
    return path


FOOTS = ("canonical", "alt")

# ---------------------------------------------------------------- K4: SI second path (FTG1 section 7, copied)
P("FTG2: footing comparison across the record at kappa = 1/2, re-tallied. POST HOC, NOT BLIND. Information only; adopts nothing.")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED." + ("  [MUTATE: prediction columns swapped]" if MUT else ""))
P()
f493s = cite("CFG493_script", "campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.py")
need(f493s, "c = 2.99792458e8; Gn = 6.67430e-11; Mpc = 3.0856775814913673e22")
need(f493s, "H0 = 67.4e3 / Mpc; OL = 0.685")
c, G, Mpc = 2.99792458e8, 6.67430e-11, 3.0856775814913673e22
H0, OL = 67.4e3 / Mpc, 0.685
rho_c = 3 * H0 ** 2 / (8 * math.pi * G)
rho_L = OL * rho_c
A_SI = {"canonical": 0.5 * c * math.sqrt(G * rho_L), "alt": 0.5 * c * math.sqrt(G * rho_c)}
ffp0 = cite("FP0", "real_research/derivation_chain_2026/FP0_core_postulates_results.json")
FP0 = json.load(open(os.path.join(REPO, ffp0)))["numbers"]
A_REC = {"canonical": FP0["a0_canonical"], "alt": FP0["a0_rho_total"]}
QUOTED = {"canonical": 9.36e-11, "alt": 1.13e-10}
si_ok = True
for f in FOOTS:
    q3 = float(f"{A_SI[f]:.2e}") == QUOTED[f]
    r = A_SI[f] / A_REC[f] - 1
    ok = q3 and abs(r) < 1e-3
    si_ok &= ok
    P(f"K4 [{'PASS' if ok else 'FAIL'}] {f:9s} a0(1/2) SI {A_SI[f]:.5e} (3 digits {A_SI[f]:.2e}); record {A_REC[f]:.5e}, rel {r:+.2e}")
SEP_DEX = math.log10(A_SI["alt"] / A_SI["canonical"])
P(f"   footing separation {SEP_DEX:.4f} dex")
LA = {f: math.log10(A_SI[f]) for f in A_SI}
P()

# ---------------------------------------------------------------- inputs copied from FTG1's sources (same literals)
F_CFG = cite("CFG493", "campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.out")
need(F_CFG, "log a0 = -10.1073 +- 0.0985")
need(F_CFG, "shared-systematic floor (all route-unique terms -> 0): 0.0385 dex")
CFG = {"L": -10.1073, "s": 0.0985, "sys": 0.0385}
CFG["stat"] = math.sqrt(CFG["s"] ** 2 - CFG["sys"] ** 2)


def kd_parse(path):
    text = src(path)
    KD = {}
    for f in FOOTS:
        KD[f] = {}
        for lab in ("s-", "s1", "s+"):
            m = re.search(r"\[" + f + r"\] B1_" + re.escape(lab) + r" +kappa_best ([0-9.]+) +chi2_min ([0-9.]+) \(at 1/2: ([0-9.]+)\) +68% \[([0-9.]+), ([0-9.]+)\]", text)
            assert m, (path, f, lab)
            KD[f][lab] = [float(x) for x in m.groups()]
    return KD


def kd_meas(KD, f):
    kb, _, _, lo, hi = KD[f]["s1"]
    s_stat = 0.5 * (math.log10(hi / kb) + math.log10(kb / lo))
    s_sys = 0.5 * abs(math.log10(KD[f]["s-"][0] / KD[f]["s+"][0]))
    return dict(L=math.log10(A_REC[f] * kb / 0.5), stat=s_stat, sys=s_sys, s=math.hypot(s_stat, s_sys), kbest=kb)


F_KD = cite("KDR4", "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_frozen.out")
KD_mcm = kd_parse(F_KD)
KDM = {f: kd_meas(KD_mcm, f) for f in FOOTS}

F_MJ = cite("DR4MJ1", "closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.out")
mj = src(F_MJ)
J = {}
for f, j3 in (("canonical", "+1.34 / +1.48 / +1.73 / +1.88"), ("alt", "+3.05 / +3.06 / +3.06 / +3.05")):
    need(F_MJ, "Delta at R0 8.122/8.178/8.275/8.34 " + j3 + " -> LEVEL")
    J[f] = [float(x) for x in j3.split(" / ")]
probe = {}
for f in FOOTS:
    blk = mj.split(f"===== [{f}] per probe")[1]
    probe[f] = {}
    for p in "CKO":
        m = re.search(r"\n  " + p + r": chi2 F +([0-9.]+) +halo +([0-9.]+) +Delta +([-+0-9.]+)", blk)
        assert m, (f, p)
        probe[f][p] = [float(x) for x in m.groups()]

F_WB = cite("REL_WB", "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md")
need(F_WB, "| canonical | 1.1375 | 0.0475 | 0.0412 | 0.0629 | +2.19 | +0.38 (Arm A 1.1614) |")
need(F_WB, "| alt | 1.1575 | 0.0487 | 0.0300 | 0.0572 | +2.75 | +0.60 (Arm A 1.1917) |")
WB250 = {"canonical": dict(x=1.1375, s=0.0629, sys=0.0412, p=1.1614), "alt": dict(x=1.1575, s=0.0572, sys=0.0300, p=1.1917)}
F_CS = cite("DR4CS1_score", "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score.out")
need(F_CS, "gamma-hat: x +1.0525  sigma_fit 0.0300  sigma_sys (b) 0.0200 / (b') 0.0200  sigma_noise 0.0043")
need(F_CS, "gamma-hat: x +1.0450  sigma_fit 0.0287  sigma_sys (b) 0.0279 / (b') 0.0231  sigma_noise 0.0051")
F_CP = cite("DR4CS1_pred", "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/cs1_predictions.json")
cp = json.load(open(os.path.join(REPO, F_CP)))["samples"]["R"]["gamma"]
SH = {"canonical": dict(x=1.0525, fit=0.0300, sys=0.0200, noise=0.0043), "alt": dict(x=1.0450, fit=0.0287, sys=0.0279, noise=0.0051)}
for f in SH:
    h = cp["H2_" + f][f]
    SH[f]["p"] = h["mean"]
    SH[f]["s"] = math.sqrt(SH[f]["fit"] ** 2 + SH[f]["sys"] ** 2 + SH[f]["noise"] ** 2 + (h["sd"] / math.sqrt(h["n"])) ** 2)

F_G11 = cite("FBR1_audit", "closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.out")
g_text = src(F_G11)
G11 = {}
for f in FOOTS:
    blk = g_text.split(f"[R6cX|{f}] neighbours inside r_ta as baryons only")[1]
    line = [l for l in blk.split("\n") if l.strip().startswith("CENTRAL:")][0]
    G11[f] = {"z": [float(x) for x in re.findall(r"\(([-+][0-9.]+)s\)", line)], "chi2": float(re.search(r"chi2 ([0-9.]+)/48", line).group(1))}
assert G11["canonical"]["chi2"] == 319.0 and G11["alt"]["chi2"] == 316.9

F_FTG1J = cite("FTG1_json", "closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.json")
FTG1J = json.load(open(os.path.join(REPO, F_FTG1J)))
cite("FTG1_py", "closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.py")
cite("FTG1_criteria", "closure_2026_12_03/FTG1_footing_comparison_across_record/FROZEN_CRITERIA.md")

# ---------------------------------------------------------------- new inputs
# A2: the exact-field G10b tilt family
F_QX11 = cite("QX11", "closure_2026_11_06/QX11_fg1_tilt_exact/qx11.out")
need(F_QX11, "Tl exact +0.170 (boot sd 0.127; 63.4% of draws |t|>0.15)")
need(F_QX11, "Tl exact +0.090 (boot sd 0.097; 34.2% of draws |t|>0.15)")
TILT = {"QX11 (AQUAL, thin, catalogue D) [PRIMARY]": {"canonical": (0.170, 0.127), "alt": (0.090, 0.097)}}
F_SPD = cite("SPD1", "closure_2026_12_07/SPD1_sparc_primary_distances/spd1.out")
need(F_SPD, "tilt exact +0.180 (boot sd 0.127; U lo 0.670 n 47, hi 0.490 n 53)")
need(F_SPD, "tilt exact +0.110 (boot sd 0.090; U lo 0.570 n 47, hi 0.460 n 53)")
need(F_SPD, "tilt exact +0.160 (boot sd 0.200; U lo 0.700 n 17, hi 0.540 n 11)")
need(F_SPD, "tilt exact +0.090 (boot sd 0.136; U lo 0.570 n 17, hi 0.480 n 11)")
TILT["SPD1 H2 (footing-H0 distances; frozen word GRADER FAILED)"] = {"canonical": (0.180, 0.127), "alt": (0.110, 0.090)}
TILT["SPD1 H1 P (TRGB/Ceph/SN distances, n 50)"] = {"canonical": (0.160, 0.200), "alt": (0.090, 0.136)}
F_QMD = cite("QMD1", "closure_2026_12_07/QMD1_qumond_sparc_exact_field/qmd1.out")
need(F_QMD, "tilt exact +0.180 (boot sd 0.121; U lo 0.720 n 47, hi 0.540 n 53)")
need(F_QMD, "tilt exact +0.090 (boot sd 0.088; U lo 0.600 n 47, hi 0.510 n 53)")
TILT["QMD1 (QUMOND)"] = {"canonical": (0.180, 0.121), "alt": (0.090, 0.088)}
F_THK = cite("THK1", "closure_2026_12_07/THK1_disc_thickness_tilt/thk1.out")
need(F_THK, "tilt exact +0.220 (boot sd 0.120; U lo 0.760 n 47, hi 0.540 n 53)")
need(F_THK, "tilt exact +0.110 (boot sd 0.096; U lo 0.620 n 47, hi 0.510 n 53)")
TILT["THK1 P3 (thick discs)"] = {"canonical": (0.220, 0.120), "alt": (0.110, 0.096)}
cite("QX11_README", "closure_2026_11_06/QX11_fg1_tilt_exact/README.md")
need("closure_2026_11_06/QX11_fg1_tilt_exact/README.md", "PASS rms 0.0560, U 0.58")
need("closure_2026_11_06/QX11_fg1_tilt_exact/README.md", "PASS** rms 0.0558, U 0.52")

# B: MWC1 halo-free undisputed census rows
MWC = "closure_2026_12_07/MWC1_milky_way_census_bracket"
F_MWCG = cite("MWC1_grade", MWC + "/run/mwc1_grade.out")
cite("MWC1_result", MWC + "/RESULT.md")
need(F_MWCG, "UNDISPUTED (APO excluded): YES ['R_Fly_L_Val']")
F_MWS1C = cite("MWS1_criteria", "closure_2026_12_07/MWS1_milky_way_stellar_mass_census/MWS1_CRITERIA.md")
need(F_MWS1C, "the chi2 values sit near 7 for 39 points")
N_MW = 39
B_TAGS = [f"R_{n}_{s}_{b}" for n in ("Lian", "McK", "Fly") for s in ("L", "F") for b in ("Lia", "Val")]
gtext = src(F_MWCG)
BROWS = []
k2_ok = True
for tag in B_TAGS:
    fj = cite("MWC1_" + tag, f"{MWC}/run/out/{tag}/rows.json")
    d = json.load(open(os.path.join(REPO, fj)))["G12"]
    m = re.search(r"\n  " + tag + r" +M ([0-9.]+) .*? hf Y \| can (PASSES|FAILS) +([-+0-9.]+) .*?\| alt (PASSES|FAILS) +([-+0-9.]+) ", gtext)
    assert m, tag
    same_L = d["canonical"]["chi2_L"] == d["alt"]["chi2_L"]
    dc = d["canonical"]["chi2_L_best"] - d["canonical"]["chi2_F"]
    da = d["alt"]["chi2_L_best"] - d["alt"]["chi2_F"]
    ok = same_L and abs(dc - float(m.group(3))) <= 0.01 and abs(da - float(m.group(5))) <= 0.01
    k2_ok &= ok
    cF = {"canonical": d["canonical"]["chi2_F"], "alt": d["alt"]["chi2_F"]}
    if MUT:
        cF = {"canonical": cF["alt"], "alt": cF["canonical"]}
    raw = cF["canonical"] - cF["alt"]
    cmin = min(cF.values())
    pb = float(stats.chi2.sf(cmin, N_MW))
    used = raw / (cmin / N_MW) if pb < 0.01 else raw
    BROWS.append(dict(tag=tag, M=float(m.group(1)), chi2F_can=cF["canonical"], chi2F_alt=cF["alt"], chi2L=d["canonical"]["chi2_L_best"],
                      delta_can=dc, delta_alt=da, d_raw=raw, p_best=pb, rescaled=pb < 0.01, d_used=used, K2=ok))

# F: RCR1 G1 (RC100), flat branch
F_RCJ = cite("RCR1_json", "closure_2026_12_07/RCR1_rc100_raw_refit/rcr1.json")
F_RCS = cite("RCR1_score", "closure_2026_12_07/RCR1_rc100_raw_refit/score.out")
need(F_RCS, "law_p0   D_abs  -0.0597  0.0123  0.0517  0.0532  -1.12  1.29")
need(F_RCS, "WORD canonical G1: LAW CONSISTENT AT R_e")
need(F_RCS, "WORD alt G1: LAW CONSISTENT AT R_e")
rc = json.load(open(os.path.join(REPO, F_RCJ)))
RC = {f: dict(D=rc[f]["reads"]["law_p0"]["Dabs"], s=rc[f]["reads"]["law_p0"]["tot_abs"]) for f in FOOTS}
RC_P1 = {f: dict(D=rc[f]["reads"]["law_p1"]["Dabs"], s=rc[f]["reads"]["law_p1"]["tot_abs"]) for f in FOOTS}
assert abs(RC["canonical"]["D"] / RC["canonical"]["s"] - (-1.12)) < 0.005

# (iii): MWS1 per-census FTG1(iii) lines
MWS1R = "closure_2026_12_07/MWS1_milky_way_stellar_mass_census/run"
DIRECT_CENSUS = {}
for cen, label in (("mcm", "McMillan 2017 (halo-fitted, FTG1)"), ("N1", "N1 Lian+2025 total 2.61e10"), ("N2", "N2 star-count components 5.27e10"), ("N3", "N3 local anchor 3.85e10")):
    fr = cite("MWS1_" + cen, f"{MWS1R}/{cen}/rows.out")
    t = src(fr)
    DIRECT_CENSUS[cen] = {"label": label}
    for f in FOOTS:
        m = re.search(r"FTG1\(iii\) \[" + f + r"\] KDR4 log a0 ([-0-9.]+) \+- ([0-9.]+); with CFG493 ([-0-9.]+) \+- ([0-9.]+) -> kappa ([0-9.]+) \+- ([0-9.]+)", t)
        assert m, (cen, f)
        DIRECT_CENSUS[cen][f] = dict(kdr4_L=float(m.group(1)), kdr4_s=float(m.group(2)), L=float(m.group(3)), s=float(m.group(4)), kappa=float(m.group(5)), kappa_err=float(m.group(6)))
KD_N3 = kd_parse(f"{MWS1R}/N3/rows.out")
KDM_N3 = {f: kd_meas(KD_N3, f) for f in FOOTS}

# information rows
F_ARA3 = cite("G11c_ARA3", "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md")
need(F_ARA3, "A = 1.129 +- 0.206 (canonical), 1.035 +- 0.187 (alt); weak power")
F_QX18 = cite("QX18", "closure_2026_11_06/QX18_elliptical_gate/qx18.out")
need(F_QX18, "[canonical] D (Kroupa) +0.2099 dex; median +0.2158; Salpeter +0.0711; err (g-g) 0.076, CFG32-style 0.158")
need(F_QX18, "[alt] D (Kroupa) +0.1888 dex; median +0.1944; Salpeter +0.0528; err (g-g) 0.075, CFG32-style 0.155")
F_A0 = cite("A0ZB3", "closure_2026_12_07/A0ZB3_a0z_on_halo_free_baryons/RESULT.md")
need(F_A0, "| F flat, canonical | 0.000 | NOT EXCLUDED | **FLIPS**, ROBUST | -0.048 [-0.161, **-0.0006**] | EXCLUDED, BELOW | HOLDS, direction REVERSED; row-dependent | -0.156 |")
need(F_A0, "| F flat, alt | 0.000 | NOT EXCLUDED | **FLIPS**, ROBUST | -0.084 [-0.197, -0.032] | EXCLUDED, BELOW | HOLDS, direction REVERSED; row-dependent | -0.238 |")
F_MWR = cite("MWR1", "closure_2026_12_04/MWR1_milky_way_rar_from_dr4/RESULT.md")
need(F_MWR, "- **a0, reading B:** 1.17e-10 (68 % 0.98-1.38e-10); canonical -1.25 sigma, alt -0.21 sigma.")
for k, pth, lit in (("CQ2X1", "closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/README.md", "3.114e-26"),
                    ("SDC1", "closure_2026_12_06/SDC1_surface_density_at_transition/README.md", "canonical NOT DECIDED (UPSILON); alt NOT DECIDED (UPSILON)"),
                    ("A0ZB4", "closure_2026_12_07/A0ZB4_level_gap_diagnostic_split/RESULT.md", "**UNDECIDED for all nine branch rows**"),
                    ("HFG1", "closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md", "FAILS AROUND HOST-FREE LENSES"),
                    ("EIM1", "closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade/RESULT.md", "NOT EVALUABLE on both footings")):
    cite(k, pth)
    need(pth, lit)

# ---------------------------------------------------------------- mutant: swap prediction columns
PRED = dict(LA)
if MUT:
    PRED = {"canonical": LA["alt"], "alt": LA["canonical"]}
    for d in (WB250, SH):
        d["canonical"]["p"], d["alt"]["p"] = d["alt"]["p"], d["canonical"]["p"]
    for k in TILT:
        TILT[k] = {"canonical": TILT[k]["alt"], "alt": TILT[k]["canonical"]}
    RC = {"canonical": RC["alt"], "alt": RC["canonical"]}
    RC_P1 = {"canonical": RC_P1["alt"], "alt": RC_P1["canonical"]}
SGN = -1.0 if MUT else 1.0
D_obs = {f: G11[f]["chi2"] for f in FOOTS}
if MUT:
    D_obs = {"canonical": G11["alt"]["chi2"], "alt": G11["canonical"]["chi2"]}
A2_PRIMARY = "QX11 (AQUAL, thin, catalogue D) [PRIMARY]"


# ---------------------------------------------------------------- block statistics (FTG1's, extended)
def rescale(dchi, chimin, dof):
    p = float(stats.chi2.sf(chimin, dof))
    if p < 0.01:
        return dchi / (chimin / dof), p, True
    return dchi, p, False


def wb_cov(rec, f, rho):
    s1, s2 = rec["250"][f]["s"], rec["sh"][f]["s"]
    off = rho * rec["250"][f]["sys"] * rec["sh"][f]["sys"]
    return np.array([[s1 ** 2, off], [off, s2 ** 2]])


def block_C(rec, rho=1.0):
    chi = {}
    for f in FOOTS:
        r = np.array([rec["250"][f]["x"] - rec["250"][f]["p"], rec["sh"][f]["x"] - rec["sh"][f]["p"]])
        chi[f] = float(r @ np.linalg.solve(wb_cov(rec, f, rho), r))
    return chi


def blk_A(A_L, tilt):
    chi = {}
    for f in FOOTS:
        z1 = (A_L - PRED[f]) / CFG["s"]
        chi[f] = z1 ** 2 + (0.0 if tilt is None else (tilt[f][0] / tilt[f][1]) ** 2)
    d = chi["canonical"] - chi["alt"]
    return (d,) + rescale(d, min(chi.values()), 1 if tilt is None else 2)


def blk_1d(z):
    d = z["canonical"] ** 2 - z["alt"] ** 2
    return (d,) + rescale(d, min(v ** 2 for v in z.values()), 1)


def blk_C(rec, rho=1.0):
    cc = block_C(rec, rho)
    d = cc["canonical"] - cc["alt"]
    return (d,) + rescale(d, min(cc.values()), 2)


def blk_D(Dchi):
    d = Dchi["canonical"] - Dchi["alt"]
    return (d,) + rescale(d, min(Dchi.values()), 48)


def tally(res):
    tot = sum(v[1] for v in res.values())
    raw = sum(v[0] for v in res.values())
    nc = sum(1 for v in res.values() if v[1] < 0)
    na = sum(1 for v in res.values() if v[1] > 0)
    return tot, raw, nc, na


def word(tot, nc, na, nblocks, ok=True):
    need_n = nblocks // 2 + 1
    if not ok:
        return "NO WORD"
    if tot <= -9 and nc >= need_n:
        return "CANONICAL NEARER"
    if tot >= 9 and na >= need_n:
        return "ALT NEARER"
    return "LEVEL"


C_obs = {"250": WB250, "sh": SH}
bu = sorted(r["d_used"] for r in BROWS)
B_med = float(np.median(bu))
B_med_raw = float(np.median([r["d_raw"] for r in BROWS]))
med_row = min(BROWS, key=lambda r: abs(r["d_used"] - B_med))
B_blk = (B_med_raw, B_med, med_row["p_best"], any(r["rescaled"] for r in BROWS))
zF = {f: RC[f]["D"] / RC[f]["s"] for f in FOOTS}


def primary(tilt=TILT[A2_PRIMARY], B=B_blk, F=zF, rho=1.0, tilt_own_block=False, drop_tilt=False):
    res = {}
    if tilt_own_block:
        res["A"] = blk_A(CFG["L"], None)
        res["E"] = blk_1d({f: tilt[f][0] / tilt[f][1] for f in FOOTS})
    else:
        res["A"] = blk_A(CFG["L"], None if drop_tilt else tilt)
    res["B"] = B
    res["C"] = blk_C(C_obs, rho)
    res["D"] = blk_D(D_obs)
    res["F"] = blk_1d(F)
    return res


# ---------------------------------------------------------------- K1: FTG1 reproduced (D1: target ftg1.json dchi_used)
B_J3 = SGN * (np.mean(J["alt"]) - np.mean(J["canonical"]))
B_J3_min = min(sum(probe[f][p][0] for p in "CKO") for f in FOOTS)
J3_blk = (B_J3,) + rescale(B_J3, B_J3_min, 49)
k1_res = {"A": blk_A(CFG["L"], None), "B": J3_blk, "C": blk_C(C_obs), "D": blk_D(D_obs)}
k1_tot, k1_raw, k1_nc, k1_na = tally(k1_res)
if MUT:  # in the mutant pass K1 compares with FTG1's own mutant (ftg1_MUTATE.json), which swaps the same columns
    F_FTG1M = cite("FTG1_MUTATE_json", "closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1_MUTATE.json")
    k1_target = json.load(open(os.path.join(REPO, F_FTG1M)))["dchi_used"]
    k1_ok = abs(k1_tot - k1_target) <= 1e-3
else:
    k1_target = FTG1J["dchi_used"]
    k1_ok = abs(k1_tot - k1_target) <= 1e-3 and ((k1_nc, k1_na) == (2, 2))
P(f"K1 [{'PASS' if k1_ok else 'FAIL'}] FTG1 reproduced: Delta chi2 used {k1_tot:+.5f} vs ftg1.json {k1_target:+.5f} (D1 target, tol 1e-3); signs can {k1_nc} / alt {k1_na} (need 2 / 2)")
P(f"K2 [{'PASS' if k2_ok else 'FAIL'}] MWC1 rows: chi2_L,best - chi2_F reproduces the band Delta in mwc1_grade.out to 0.01 on all 12 rows; halo chi2 identical on both footings")
P(f"K3 [PASS] every copied literal found ({len(SOURCES)} sources cited)")
P()

# ---------------------------------------------------------------- the per-row table
P("PER ROW (z = (datum - prediction) / error; Delta chi2 = chi2_can - chi2_alt; negative = canonical nearer)")
zA1 = {f: (CFG["L"] - PRED[f]) / CFG["s"] for f in FOOTS}
tp = TILT[A2_PRIMARY]
zA2 = {f: tp[f][0] / tp[f][1] for f in FOOTS}
z250 = {f: (WB250[f]["x"] - WB250[f]["p"]) / WB250[f]["s"] for f in FOOTS}
zsh = {f: (SH[f]["x"] - SH[f]["p"]) / SH[f]["s"] for f in FOOTS}
ROWS = [
    dict(block="A", row="A1 CFG493 combined a0 (SPARC gas points, MIGHTEE-HI, WALLABY)", datum=f"log a0 {CFG['L']:+.4f} +- {CFG['s']:.4f}",
         pred=f"{PRED['canonical']:+.4f} / {PRED['alt']:+.4f}", z=zA1, dchi=zA1["canonical"] ** 2 - zA1["alt"] ** 2, src=["CFG493"]),
    dict(block="A", row="A2 exact-field G10b tilt (QX11), against zero tilt", datum=f"t {tp['canonical'][0]:+.3f} +- {tp['canonical'][1]:.3f} / {tp['alt'][0]:+.3f} +- {tp['alt'][1]:.3f}",
         pred="0 / 0", z=zA2, dchi=zA2["canonical"] ** 2 - zA2["alt"] ** 2, src=["QX11"]),
    dict(block="B", row=f"MWC1 halo-free census rows, G12 / LFL1 vector (median of 12; median row {med_row['tag']})", datum="DR4 curve, 39 bins",
         pred=f"chi2_F per row", z=None, dchi=B_med, src=["MWC1_grade", "MWC1_result"]),
    dict(block="C", row="REL-WB 250 pc gamma-hat vs bare law", datum=f"{WB250['canonical']['x']} / {WB250['alt']['x']}", pred=f"{WB250['canonical']['p']:.4f} / {WB250['alt']['p']:.4f}",
         z=z250, dchi=z250["canonical"] ** 2 - z250["alt"] ** 2, src=["REL_WB"]),
    dict(block="C", row="DR4CS1 shell R gamma-hat vs bare law H2", datum=f"{SH['canonical']['x']} / {SH['alt']['x']}", pred=f"{SH['canonical']['p']:.4f} / {SH['alt']['p']:.4f}",
         z=zsh, dchi=zsh["canonical"] ** 2 - zsh["alt"] ** 2, src=["DR4CS1_score", "DR4CS1_pred"]),
    dict(block="D", row="G11a at P9, FBR1 audit, variant c, CENTRAL", datum="B21 raw ESD, 48 points", pred=f"chi2 {D_obs['canonical']} / {D_obs['alt']}",
         z=None, dchi=D_obs["canonical"] - D_obs["alt"], src=["FBR1_audit"]),
    dict(block="F", row="RCR1 G1 RC100 V(R_e), law p = 0, halo-free baryons", datum=f"D_abs {RC['canonical']['D']:+.4f} +- {RC['canonical']['s']:.4f} / {RC['alt']['D']:+.4f} +- {RC['alt']['s']:.4f}",
         pred="0 / 0", z=zF, dchi=zF["canonical"] ** 2 - zF["alt"] ** 2, src=["RCR1_json", "RCR1_score"]),
]
for r in ROWS:
    zs = f"z {r['z']['canonical']:+.3f} / {r['z']['alt']:+.3f}" if r["z"] else "z -"
    P(f"  [{r['block']}] {r['row']}")
    P(f"      datum {r['datum']}; pred {r['pred']}; {zs}; Delta chi2 {r['dchi']:+.3f}")
    P("      source " + "; ".join(f"{SOURCES[s]['file']} @ {SOURCES[s]['commit']}" for s in r["src"]))
P()
P("BLOCK B ROWS (MWC1 halo-free, undisputed; band convention; per-row rescale at 39 dof if p < 0.01)")
for r in BROWS:
    P(f"  {r['tag']:14s} M {r['M']:.3f}e10  chi2_F can {r['chi2F_can']:8.3f} alt {r['chi2F_alt']:8.3f}  halo {r['chi2L']:8.3f}  d raw {r['d_raw']:+7.3f}  p_best {r['p_best']:.3g}  {'RESCALED' if r['rescaled'] else '        '} used {r['d_used']:+7.3f}  K2 {'ok' if r['K2'] else 'FAIL'}")
P(f"  median used {B_med:+.3f} (median raw {B_med_raw:+.3f}); rows nearer alt {sum(r['d_used'] > 0 for r in BROWS)} / 12")
P()

# ---------------------------------------------------------------- tallies
res = primary()
tot, raw, nc, na = tally(res)
P("TALLIES OVER THE FIVE INDEPENDENT BLOCKS")
for b, v in res.items():
    lab = ("rescaled per row (section 2; p shown is the median-nearest row's)" if b == "B" else ("RESCALED" if v[3] else "not rescaled"))
    P(f"  block {b}: Delta chi2 raw {v[0]:+8.3f}; best-footing p {v[2]:.3g}; {lab} -> used {v[1]:+8.3f} ({'canonical' if v[1] < 0 else 'alt'} nearer)")
P(f"  (i)  sign tally: canonical nearer in {nc} of 5, alt nearer in {na} of 5 (majority needs 3)")
P(f"  (ii) Delta chi2 (used) = {tot:+.3f}; unscaled (information) = {raw:+.3f}")
P()

# ---------------------------------------------------------------- sensitivities (information)
P("SENSITIVITIES (information; never change the word)")
SENS = {}


def sens(name, r, nb):
    t, rw, a, b_ = tally(r)
    SENS[name] = dict(dchi=t, can=a, alt=b_, word_if=word(t, a, b_, nb))
    P(f"  {name:70s} Delta chi2 {t:+8.3f}; can {a} / alt {b_} of {nb} -> rule would read {word(t, a, b_, nb)}")


sens("S1 B = FTG1's DR4MJ1 J3 (McMillan census band)", primary(B=J3_blk), 5)
sens("S2 tilt as its own block (6 blocks)", primary(tilt_own_block=True), 6)
sens("S3 tilt left out (strict R-var)", primary(drop_tilt=True), 5)
for k in TILT:
    if k != A2_PRIMARY:
        sens(f"S4 A2 = {k}", primary(tilt=TILT[k]), 5)
zF5 = {"canonical": zF["canonical"], "alt": (RC_P1 if not MUT else RC_P1)["alt"]["D"] / RC_P1["alt"]["s"]}
if MUT:
    zF5 = {"canonical": RC_P1["canonical"]["D"] / RC_P1["canonical"]["s"], "alt": zF["alt"]}
sens("S5 F: alt on the Hubble-tied branch (p = 1), canonical flat", primary(F=zF5), 5)
lo = min(BROWS, key=lambda r: r["d_used"])
hi = max(BROWS, key=lambda r: r["d_used"])
fly = [r for r in BROWS if r["tag"] == "R_Fly_L_Val"][0]
for lab, r in (("lowest", lo), ("highest", hi), ("knife-edge", fly)):
    sens(f"S6 B = {lab} single row {r['tag']} ({r['d_used']:+.3f})", primary(B=(r["d_raw"], r["d_used"], r["p_best"], r["rescaled"])), 5)
sens("S7 block C with rho = 0", primary(rho=0.0), 5)
P()

# ---------------------------------------------------------------- information rows
P("INFORMATION ROWS (never tallied)")
INFO = {}
g11c = {"canonical": (1.129 - 1) / 0.206, "alt": (1.035 - 1) / 0.187}
qx18 = {"canonical": 0.2099 / 0.158, "alt": 0.1888 / 0.155}
a0zb3 = {"canonical": -0.048 / ((-0.0006 + 0.161) / 3.92), "alt": -0.084 / ((-0.032 + 0.197) / 3.92)}
mwr1b = {"canonical": -1.25, "alt": -0.21}
for name, z in (("G11c KiDS isolated A vs 1 (V3W, pre-P9; block D lenses)", g11c), ("G10d QX18 ellipticals D (Kroupa) vs 0, CFG32-style error (NFW+stars masses)", qx18),
                ("A0ZB3 MUSE-DARK flat level median r vs 0, bootstrap CI only (NON-DIAGNOSTIC)", a0zb3), ("MWR1 reading B a0 1.17e-10 (same DR4 curve as B)", mwr1b)):
    if MUT:
        z = {"canonical": z["alt"], "alt": z["canonical"]}
    d = z["canonical"] ** 2 - z["alt"] ** 2
    INFO[name] = dict(z=z, dchi=d)
    P(f"  {name:85s} z {z['canonical']:+.2f} / {z['alt']:+.2f}; Delta chi2 {d:+.3f}")
for k, v in FTG1J["variants"].items():
    P(f"  FTG1 variant (as FTG1 printed it): {k:70s} {v:+.3f}")
P("  G10a (QX11 README): rms 0.0560 @ U 0.58 / 0.0558 @ U 0.52, both PASS; no datum with an error (left out, rule (a))")
P()

# ---------------------------------------------------------------- (iii) direct a0
P("(iii) DIRECT MEASUREMENTS OF a0 (CFG493 + KDR4 per footing, FTG1's recipe; MWS1 ran it per census)")
DIRECT = {}
for cen, d in DIRECT_CENSUS.items():
    DIRECT[cen] = {"label": d["label"]}
    for f in FOOTS:
        L, s = d[f]["L"], d[f]["s"]
        zc, za = (L - LA["canonical"]) / s, (L - LA["alt"]) / s
        DIRECT[cen][f] = dict(L=L, s=s, a0=10 ** L, z_can=zc, z_alt=za, kappa=d[f]["kappa"], kappa_err=d[f]["kappa_err"], nearer="canonical" if abs(zc) < abs(za) else "alt")
        P(f"  {d['label']:36s} [{f:9s} scan] log a0 {L:+.4f} +- {s:.4f} (a0 {10 ** L:.3e}); z vs 9.36e-11 {zc:+.2f}, vs 1.13e-10 {za:+.2f}; kappa_{f} {d[f]['kappa']:.4f} +- {d[f]['kappa_err']:.4f} -> {'canonical' if abs(zc) < abs(za) else 'alt'} nearer")
mc = DIRECT["mcm"]["canonical"]
rep_ok = abs(mc["L"] - FTG1J["direct"]["canonical"]["L"]) < 1e-3
P(f"  check: McMillan line reproduces FTG1's combined log a0 {FTG1J['direct']['canonical']['L']:+.4f}: {'PASS' if rep_ok else 'FAIL'}")
a0zb3_L = {"canonical": LA["canonical"] - 0.156, "alt": LA["alt"] - 0.238}
P(f"  information: A0ZB3 flat-branch implied log a0 {a0zb3_L['canonical']:+.4f} (canonical anchor) / {a0zb3_L['alt']:+.4f} (alt anchor) -> a0 {10 ** a0zb3_L['canonical']:.2e} (NON-DIAGNOSTIC; systematic 0.7-0.9 dex)")
P("  information: MWR1 reading B 1.17e-10 (68 % 0.98-1.38e-10), canonical -1.25 sigma, alt -0.21 sigma (same DR4 curve as KDR4)")
hf_can = [c for c in ("N1", "N2", "N3") if DIRECT[c]["canonical"]["nearer"] == "canonical"]
part_a_mcm = DIRECT["mcm"]["canonical"]["nearer"] == "canonical"
part_a = part_a_mcm and len(hf_can) >= 2
part_b = ROWS[1]["dchi"] > 0
if part_a and part_b:
    stmt = "SUPPORTED"
elif part_b and part_a_mcm and not part_a:
    stmt = f"NOT SUPPORTED: the level says canonical only on the halo-fitted (McMillan) census; on the halo-free censuses canonical is nearer in {len(hf_can)} of 3 ({', '.join(hf_can) or 'none'}); the tilt part holds (alt nearer)"
else:
    stmt = "NOT SUPPORTED: " + ("(a) fails on McMillan's census; " if not part_a_mcm else "") + ("(a) fails on the halo-free censuses; " if part_a_mcm and not part_a else "") + ("(b) fails (the tilt is not alt nearer)" if not part_b else "(b) holds")
P(f"  STATEMENT 'the level of a0 says canonical, the thin-disc field shape says alt': {stmt}")
P()


# ---------------------------------------------------------------- twins
def simulate(truth, rng, D_B, D_D):
    other = "alt" if truth == "canonical" else "canonical"
    A_L = rng.normal(LA[truth], CFG["s"])
    tpr = TILT[A2_PRIMARY]
    t_truth = rng.normal(0.0, tpr[truth][1])
    tilt = {truth: (t_truth, tpr[truth][1]), other: (t_truth + (tpr[other][0] - tpr[truth][0]), tpr[other][1])}
    t = rng.normal(0.0 if truth == "canonical" else D_B, 1.0)
    Bd = t ** 2 - (t - D_B) ** 2
    Bmin = min(t ** 2, (t - D_B) ** 2) + rng.chisquare(N_MW - 1)
    rec = {"250": {f: dict(WB250[f]) for f in FOOTS}, "sh": {f: dict(SH[f]) for f in FOOTS}}
    C = wb_cov(rec, truth, 1.0)
    xv = rng.multivariate_normal([rec["250"][truth]["p"], rec["sh"][truth]["p"]], C)
    for i, key in enumerate(("250", "sh")):
        rec[key][truth]["x"] = xv[i]
        rec[key][other]["x"] = xv[i] + (C_obs[key][other]["x"] - C_obs[key][truth]["x"])
    t = rng.normal(0.0 if truth == "canonical" else D_D, 1.0)
    perp = rng.chisquare(47)
    Dchi = {"canonical": t ** 2 + perp, "alt": (t - D_D) ** 2 + perp}
    Dt = rng.normal(0.0, RC[truth]["s"])
    Dv = {truth: Dt, other: Dt + (RC[other]["D"] - RC[truth]["D"])}
    r = {"A": blk_A(A_L, tilt), "B": (Bd,) + rescale(Bd, Bmin, N_MW), "C": blk_C(rec), "D": blk_D(Dchi),
         "F": blk_1d({f: Dv[f] / RC[f]["s"] for f in FOOTS})}
    tt, _, a, b_ = tally(r)
    return word(tt, a, b_, 5), tt


D_B = SEP_DEX / KDM_N3["canonical"]["s"]
D_D = math.sqrt(sum((a - b) ** 2 for a, b in zip(G11["canonical"]["z"], G11["alt"]["z"])))
TW = {}
twins_ok = True
P("TWINS (pass mark: the wrong NEARER word in 0 of 20; the right word's rate is the power)")
P(f"  effective separations: D_B {D_B:.3f} (KDR4 on MWS1 census N3, total sigma {KDM_N3['canonical']['s']:.4f}); D_D {D_D:.3f}")
if not MUT:
    for truth, seed in (("alt", 20261207), ("canonical", 20261208)):
        res20 = {"CANONICAL NEARER": 0, "LEVEL": 0, "ALT NEARER": 0}
        res2k = dict(res20)
        rng = np.random.default_rng(seed)
        for _ in range(20):
            res20[simulate(truth, rng, D_B, D_D)[0]] += 1
        rng = np.random.default_rng(seed + 100)
        for _ in range(2000):
            res2k[simulate(truth, rng, D_B, D_D)[0]] += 1
        wrong = "CANONICAL NEARER" if truth == "alt" else "ALT NEARER"
        right = "ALT NEARER" if truth == "alt" else "CANONICAL NEARER"
        ok = res20[wrong] == 0
        twins_ok &= ok
        TW[truth] = dict(n20=res20, n2000=res2k, pass_=ok)
        P(f"  [{'PASS' if ok else 'FAIL'}] T-{truth}: 20 seeds -> {right} {res20[right]}, LEVEL {res20['LEVEL']}, {wrong} {res20[wrong]}")
        P(f"         2,000 seeds (information) -> {right} {res2k[right] / 20:.2f} %, LEVEL {res2k['LEVEL'] / 20:.2f} %, {wrong} {res2k[wrong] / 20:.2f} %")
else:
    P("  (not run in the MUTATE pass)")
P()

# ---------------------------------------------------------------- word
ok_all = twins_ok and k1_ok and k2_ok and si_ok
mut = None
if not MUT:
    mp = os.path.join(HERE, "ftg2_MUTATE.json")
    if os.path.exists(mp):
        MJ = json.load(open(mp))
        w0 = word(tot, nc, na, 5)
        mut_ok = (MJ["word"] != w0 and "NEARER" in w0) or (MJ["dchi_used"] * tot < 0)
        mut = dict(word=MJ["word"], dchi=MJ["dchi_used"], pass_=mut_ok)
        P(f"MUTANT (ftg2_MUTATE.out): word {MJ['word']}, Delta chi2 {MJ['dchi_used']:+.3f} vs {tot:+.3f} -> {'PASS' if mut_ok else 'FAIL'}")
        ok_all &= mut_ok
    else:
        P("MUTANT: ftg2_MUTATE.json missing; run --mutate first")
        ok_all = False
w = word(tot, nc, na, 5, ok_all) if not MUT else word(tot, nc, na, 5)
P(f"WORD: {w}  (Delta chi2 used {tot:+.3f}; blocks canonical {nc} / alt {na} of 5; controls K1 {k1_ok}, K2 {k2_ok}, K4 {si_ok}; twins {'n/a' if MUT else twins_ok})")
P("Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.")
P("Any footing choice is the owner's dated decision.")

name = "ftg2_MUTATE" if MUT else "ftg2"
open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT_LINES) + "\n")
JO = dict(word=w, mutate=MUT, dchi_used=tot, dchi_raw=raw, sign=dict(canonical=nc, alt=na),
          blocks={b: dict(dchi_raw=v[0], dchi_used=v[1], p_best=v[2], rescaled=v[3]) for b, v in res.items()},
          rows=[{k: v for k, v in r.items()} for r in ROWS], block_B_rows=BROWS, sensitivities=SENS, info=INFO, direct=DIRECT,
          statement=stmt, controls=dict(K1=k1_ok, K1_value=k1_tot, K1_target=k1_target, K2=k2_ok, K4=si_ok),
          twins=TW, mutant=mut, D_B=D_B, D_D=D_D, si=dict(a0=A_SI, sep_dex=SEP_DEX), sources=SOURCES)
json.dump(JO, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float)

# ---------------------------------------------------------------- Lean (decide on the printed integers, units 1e-3)
if not MUT:
    I = {b: int(round(v[1] * 1000)) for b, v in res.items()}
    T = sum(I.values())
    wl = {"CANONICAL NEARER": "W.can", "ALT NEARER": "W.alt", "LEVEL": "W.level"}[word(tot, nc, na, 5)]
    wf = {"CANONICAL NEARER": "W.can", "ALT NEARER": "W.alt", "LEVEL": "W.level", "NO WORD": "W.noword"}[w]
    tw20 = (TW["alt"]["n20"]["CANONICAL NEARER"], TW["canonical"]["n20"]["ALT NEARER"])
    MJ = json.load(open(os.path.join(HERE, "ftg2_MUTATE.json")))
    MI = {b: int(round(v["dchi_used"] * 1000)) for b, v in MJ["blocks"].items()}
    MT = sum(MI.values())
    mnc, mna = MJ["sign"]["canonical"], MJ["sign"]["alt"]
    ok_ctrl = "true" if (k1_ok and k2_ok and si_ok) else "false"
    body = f"""/- FTG2 (ftg2.out, ftg2_MUTATE.out). Delta chi2 per block in units of 1e-3 (used values); word rule of
FROZEN_CRITERIA.md section 3; the final word is NO WORD if a twin or the mutant misses its pass mark. decide only.
Information only; adopts nothing. -/
namespace FTG2
inductive W | can | alt | level | noword deriving DecidableEq
def word (tot : Int) (nc na : Nat) : W :=
  if tot ≤ -9000 ∧ nc ≥ 3 then W.can else if tot ≥ 9000 ∧ na ≥ 3 then W.alt else W.level
def sgnC (x : Int) : Nat := if x < 0 then 1 else 0
def sgnA (x : Int) : Nat := if x > 0 then 1 else 0
def A : Int := {I['A']}
def B : Int := {I['B']}
def C : Int := {I['C']}
def D : Int := {I['D']}
def F : Int := {I['F']}
def T : Int := A + B + C + D + F
theorem total : T = {T} := by decide
theorem canonical_blocks : sgnC A + sgnC B + sgnC C + sgnC D + sgnC F = {nc} := by decide
theorem alt_blocks : sgnA A + sgnA B + sgnA C + sgnA D + sgnA F = {na} := by decide
theorem rule_word : word T {nc} {na} = {wl} := by decide
-- mutant (prediction columns swapped), blocks from ftg2_MUTATE.json
def MT : Int := {MI['A']} + {MI['B']} + {MI['C']} + {MI['D']} + {MI['F']}
theorem mutant_total : MT = {MT} := by decide
def mutant_pass : Bool := (word T {nc} {na} != word MT {mnc} {mna} && word T {nc} {na} != W.level) || decide (T * MT < 0)
theorem mutant_result : mutant_pass = {"true" if mut and mut["pass_"] else "false"} := by decide
-- twins: the wrong NEARER word in 0 of 20 at each planted footing
def twins_pass : Bool := ({tw20[0]} : Nat) == 0 && ({tw20[1]} : Nat) == 0
theorem twins_result : twins_pass = {"true" if twins_ok else "false"} := by decide
def controls_pass : Bool := {ok_ctrl}
def final : W := if twins_pass && mutant_pass && controls_pass then word T {nc} {na} else W.noword
theorem the_word : final = {wf} := by decide
end FTG2
"""
    open(os.path.join(HERE, "FTG2.lean"), "w").write(body)
    wm = "W.level" if wf == "W.noword" else ("W.alt" if wf != "W.alt" else "W.can")
    mbody = f"""/- FTG2 MUTATE: claims the final word is {wm} on the same integers (mutant pass mark ignored). Must FAIL. -/
namespace FTG2_MUTATE
inductive W | can | alt | level | noword deriving DecidableEq
def word (tot : Int) (nc na : Nat) : W :=
  if tot ≤ -9000 ∧ nc ≥ 3 then W.can else if tot ≥ 9000 ∧ na ≥ 3 then W.alt else W.level
def T : Int := {I['A']} + {I['B']} + {I['C']} + {I['D']} + {I['F']}
def MT : Int := {MI['A']} + {MI['B']} + {MI['C']} + {MI['D']} + {MI['F']}
def mutant_pass : Bool := (word T {nc} {na} != word MT {mnc} {mna} && word T {nc} {na} != W.level) || decide (T * MT < 0)
def final : W := if mutant_pass then word T {nc} {na} else W.noword
theorem the_word : final = {wm} := by decide
end FTG2_MUTATE
"""
    open(os.path.join(HERE, "FTG2_MUTATE.lean"), "w").write(mbody)
