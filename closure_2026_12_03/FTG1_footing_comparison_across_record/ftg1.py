#!/usr/bin/env python3
"""FTG1: which footing sits nearer the data across the record, at kappa = 1/2.

Criteria: FROZEN_CRITERIA.md (committed alone first). POST HOC, not blind. Information only; adopts nothing.
Every copied number is parsed from its cited file and asserted against a literal string there. No network.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.

Run: caffeinate -i nice -n 17 python3 -I -B ftg1.py            -> ftg1.out / ftg1.json
     caffeinate -i nice -n 17 python3 -I -B ftg1.py --mutate   -> ftg1_MUTATE.out (prediction columns swapped)
"""
import json, math, os, re, subprocess, sys
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
OUT_LINES = []


def P(s=""):
    print(s)
    OUT_LINES.append(s)


def rel(path):
    return os.path.relpath(path, REPO)


def src(path):
    full = os.path.join(REPO, path)
    return open(full).read()


def commit(path):
    r = subprocess.run(["git", "-C", REPO, "log", "-1", "--format=%h", "--", path], capture_output=True, text=True)
    return r.stdout.strip() or "UNCOMMITTED"


def need(path, literal):
    text = src(path)
    assert literal in text, f"literal not found in {path}: {literal!r}"
    return literal


SOURCES = {}


def cite(key, path):
    SOURCES[key] = {"file": path, "commit": commit(path)}
    return path


# ---------------------------------------------------------------- 7. second path: the two a0 values in SI
P("FTG1: footing comparison across the record at kappa = 1/2. POST HOC, not blind. Information only; adopts nothing.")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED." + ("  [MUTATE: prediction columns swapped]" if MUT else ""))
P()
f493 = cite("CFG493_script", "campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.py")
need(f493, "c = 2.99792458e8; Gn = 6.67430e-11; Mpc = 3.0856775814913673e22")
need(f493, "H0 = 67.4e3 / Mpc; OL = 0.685")
c, G, Mpc = 2.99792458e8, 6.67430e-11, 3.0856775814913673e22
H0, OL = 67.4e3 / Mpc, 0.685
rho_c = 3 * H0 ** 2 / (8 * math.pi * G)
rho_L = OL * rho_c
A_SI = {"canonical": 0.5 * c * math.sqrt(G * rho_L), "alt": 0.5 * c * math.sqrt(G * rho_c)}
ffp0 = cite("FP0", "real_research/derivation_chain_2026/FP0_core_postulates_results.json")
FP0 = json.load(open(os.path.join(REPO, ffp0)))["numbers"]
A_REC = {"canonical": FP0["a0_canonical"], "alt": FP0["a0_rho_total"]}
QUOTED = {"canonical": 9.36e-11, "alt": 1.13e-10}
P("SECOND PATH (SI, record constants from CFG493's script: H0 67.4, Omega_Lambda 0.685, G 6.67430e-11)")
P(f"  rho_crit {rho_c:.5e} kg/m^3; rho_Lambda {rho_L:.5e} kg/m^3 (FP0 rho_Lambda {FP0['rho_Lambda']:.5e}, rel {rho_L / FP0['rho_Lambda'] - 1:+.2e})")
si_ok = True
for f in ("canonical", "alt"):
    q3 = float(f"{A_SI[f]:.2e}") == QUOTED[f]
    r = A_SI[f] / A_REC[f] - 1
    ok = q3 and abs(r) < 1e-3
    si_ok &= ok
    P(f"  [{'PASS' if ok else 'FAIL'}] {f:9s} a0(1/2) = {A_SI[f]:.5e}; 3 digits {A_SI[f]:.2e} vs quoted {QUOTED[f]:.2e}: {q3}; vs record FP0 {A_REC[f]:.5e} rel {r:+.2e} (tol 1e-3)")
SEP_DEX = math.log10(A_SI["alt"] / A_SI["canonical"])
P(f"  footing separation log10(a0_alt / a0_can) = {SEP_DEX:.4f} dex (= -0.5 log10 Omega_Lambda {-0.5 * math.log10(OL):.4f}); ratio {A_SI['alt'] / A_SI['canonical']:.4f}")
if not si_ok:
    P("  SECOND PATH FAILS: reported first; the lane continues on the SI values.")
LA = {f: math.log10(A_SI[f]) for f in A_SI}
P()

# ---------------------------------------------------------------- copy the inputs
F_CFG = cite("CFG493", "campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.out")
need(F_CFG, "log a0 = -10.1073 +- 0.0985")
need(F_CFG, "shared-systematic floor (all route-unique terms -> 0): 0.0385 dex")
need(F_CFG, "-> dominant group: statistics")
need(F_CFG, "without S_gas               : sigma_hat 0.0859 (reduction 0.0126)")
CFG = {"L": -10.1073, "s": 0.0985, "sys": 0.0385}
CFG["stat"] = math.sqrt(CFG["s"] ** 2 - CFG["sys"] ** 2)

F_KD = cite("KDR4", "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_frozen.out")
kd_text = src(F_KD)
KD = {}
for f in ("canonical", "alt"):
    KD[f] = {}
    for lab in ("s-", "s1", "s+"):
        m = re.search(r"\[" + f + r"\] B1_" + re.escape(lab) + r" +kappa_best ([0-9.]+) +chi2_min ([0-9.]+) \(at 1/2: ([0-9.]+)\) +68% \[([0-9.]+), ([0-9.]+)\]", kd_text)
        assert m, (f, lab)
        KD[f][lab] = [float(x) for x in m.groups()]

F_MJ = cite("DR4MJ1", "closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.out")
mj = src(F_MJ)
J = {}
for f, j3, j4 in (("canonical", "+1.34 / +1.48 / +1.73 / +1.88", "-5.15 / -5.25 / -5.44 / -5.58"),
                  ("alt", "+3.05 / +3.06 / +3.06 / +3.05", "+0.66 / +0.60 / +0.46 / +0.34")):
    need(F_MJ, "Delta at R0 8.122/8.178/8.275/8.34 " + j3 + " -> LEVEL")
    need(F_MJ, "Delta at R0 8.122/8.178/8.275/8.34 " + j4 + " -> LEVEL")
    J[f] = {"J3": [float(x) for x in j3.split(" / ")], "J4": [float(x) for x in j4.split(" / ")]}
probe = {}
for f in ("canonical", "alt"):
    blk = mj.split(f"===== [{f}] per probe")[1]
    probe[f] = {}
    for p in "CKOQ":
        m = re.search(r"\n  " + p + r": chi2 F +([0-9.]+) +halo +([0-9.]+) +Delta +([-+0-9.]+)", blk)
        assert m, (f, p)
        probe[f][p] = [float(x) for x in m.groups()]
for p in "CKOQ":
    assert probe["canonical"][p][1] == probe["alt"][p][1], "halo chi2 differs between footings"

F_WB = cite("REL_WB", "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md")
need(F_WB, "| canonical | 1.1375 | 0.0475 | 0.0412 | 0.0629 | +2.19 | +0.38 (Arm A 1.1614) |")
need(F_WB, "| alt | 1.1575 | 0.0487 | 0.0300 | 0.0572 | +2.75 | +0.60 (Arm A 1.1917) |")
WB250 = {"canonical": dict(x=1.1375, s=0.0629, sys=0.0412, p=1.1614), "alt": dict(x=1.1575, s=0.0572, sys=0.0300, p=1.1917)}
F_CS = cite("DR4CS1_score", "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score.out")
need(F_CS, "gamma-hat: x +1.0525  sigma_fit 0.0300  sigma_sys (b) 0.0200 / (b') 0.0200  sigma_noise 0.0043")
need(F_CS, "gamma-hat: x +1.0450  sigma_fit 0.0287  sigma_sys (b) 0.0279 / (b') 0.0231  sigma_noise 0.0051")
F_CP = cite("DR4CS1_pred", "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/cs1_predictions.json")
cp = json.load(open(os.path.join(REPO, F_CP)))["samples"]["R"]["gamma"]
H2 = {f: cp["H2_" + f][f] for f in ("canonical", "alt")}
SH = {"canonical": dict(x=1.0525, fit=0.0300, sys=0.0200, noise=0.0043), "alt": dict(x=1.0450, fit=0.0287, sys=0.0279, noise=0.0051)}
for f in SH:
    d = SH[f]
    d["p"] = H2[f]["mean"]
    d["s"] = math.sqrt(d["fit"] ** 2 + d["sys"] ** 2 + d["noise"] ** 2 + (H2[f]["sd"] / math.sqrt(H2[f]["n"])) ** 2)

F_G11 = cite("FBR1_audit", "closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.out")
g_text = src(F_G11)
G11 = {}
for f in ("canonical", "alt"):
    blk = g_text.split(f"[R6cX|{f}] neighbours inside r_ta as baryons only")[1]
    line = [l for l in blk.split("\n") if l.strip().startswith("CENTRAL:")][0]
    zs = [float(x) for x in re.findall(r"\(([-+][0-9.]+)s\)", line)]
    chi = float(re.search(r"chi2 ([0-9.]+)/48", line).group(1))
    G11[f] = {"z": zs, "chi2": chi, "line": line.strip()}
assert G11["canonical"]["chi2"] == 319.0 and G11["alt"]["chi2"] == 316.9

# variants
F_OUT4 = cite("OUT4", "closure_2026_11_12/OUT4_kappa_window/RESULT.md")
need(F_OUT4, "| external RAR (FINAL-16 J0) | 1.20e-10 | 0.641384 ± 0.1283 (syst) |")
need(F_OUT4, "`c√(Gρ_Λ) = 1.870954e-10 m/s²`")
cfg_text = src(F_CFG)
VAR_A = []
for name in ("SPARC estimator A (Planck-consistent)", "SPARC estimator B (shape only)", "SPARC estimator C (profile likelihood)",
             "SPARC Hubble-flow gas points (tabulated H0 73)", "PAPER43 pool (quadrature kernel, mixed H0)",
             "Desmond 2023 (literature, SPARC, free M/L)", "KiDS late, z 0.20 (stat only; M* band +-0.17)", "KiDS late, z 0.40"):
    m = re.search(re.escape(name) + r" +log a0 ([-0-9.]+) \+- ([0-9.]+)", cfg_text)
    assert m, name
    VAR_A.append((name, float(m.group(1)), float(m.group(2))))
k_rar, sk_rar = 0.641384, 0.1283
VAR_A.append(("external SPARC RAR (OUT4 table, FINAL-16 J0)", math.log10(k_rar * 1.870954e-10), sk_rar / k_rar / math.log(10)))

F_HIS = cite("DR4HIS2", "closure_2026_12_03/DR4HIS2_every_prediction_on_new_data/RESULT.md")
need(F_HIS, "| M3 | DR4UG1 combined, all 20,527 pairs (empirical error) | 1.1087 +- 0.047 | 1.1022 +- 0.037 |")
need(F_HIS, "| S2 law-first anchor | 1.1614 |")
need(F_HIS, "| S2 law-first anchor | 1.1917 |")
need(F_CS, "gamma-hat: x +1.1400  sigma_fit 0.0662  sigma_noise 0.0008  H0 +0.9854  H4 +0.0604 (validated True)  H1a +1.0779  H1b=T'_f +1.1168  H2 +1.1737")
need(F_CS, "recipe (b): sigma_sys 0.0375 sigma_tot 0.0765 (Newton side 0.0823); distances Newton +1.14, H1a +0.81, H1b +0.30, H2 -0.44 -> UNDECIDED")
need(F_CS, "gamma-hat: x +1.1500  sigma_fit 0.0625  sigma_noise 0.0043  H0 +0.9856  H4 +0.0679 (validated True)  H1a +1.0803  H1b=T'_f +1.1355  H2 +1.2331")
need(F_CS, "recipe (b): sigma_sys 0.0362 sigma_tot 0.0729 (Newton side 0.0804); distances Newton +1.20, H1a +0.96, H1b +0.20, H2 -1.14 -> UNDECIDED")
F_XJ = cite("XJ1", "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md")
need(F_XJ, "early-type z: Ec2 +0.2764 / +0.8530, Ec3 +0.5674 / +1.0407")
F_WL = cite("WLJ2", "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md")
need(F_WL, "| REF (value) | 5.409 | 1.481 | 2.159 | 5.408 | 1.499 | 2.105 | - |")
need(F_WL, "| Ec3 | +0.352 | +0.376 | +0.044 | +0.453 | +0.734 | +0.105 | WORSENS / WORSENS |")
cite("FBR1_result", "closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md")
cite("KDR4_result", "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md")
cite("DR4CS1_result", "closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md")

# ---------------------------------------------------------------- mutant: swap prediction columns
PRED = dict(LA)
if MUT:
    PRED = {"canonical": LA["alt"], "alt": LA["canonical"]}
    for d in (WB250, SH):
        d["canonical"]["p"], d["alt"]["p"] = d["alt"]["p"], d["canonical"]["p"]
SGN = -1.0 if MUT else 1.0          # blocks known only through Delta chi2 are negated


# ---------------------------------------------------------------- block statistics
def kd_meas(f):
    kb, _, _, lo, hi = KD[f]["s1"]
    s_stat = 0.5 * (math.log10(hi / kb) + math.log10(kb / lo))
    s_sys = 0.5 * abs(math.log10(KD[f]["s-"][0] / KD[f]["s+"][0]))
    L = math.log10(A_REC[f] * kb / 0.5)
    return dict(L=L, stat=s_stat, sys=s_sys, s=math.hypot(s_stat, s_sys), kbest=kb)


KDM = {f: kd_meas(f) for f in ("canonical", "alt")}
D_B = SEP_DEX / KDM["canonical"]["s"]
D_D = math.sqrt(sum((a - b) ** 2 for a, b in zip(G11["canonical"]["z"], G11["alt"]["z"])))
DOF = {"A": 1, "B": 49, "C": 2, "D": 48}


def wb_cov(rec, f, rho):
    s1, s2 = rec["250"][f]["s"], rec["sh"][f]["s"]
    off = rho * rec["250"][f]["sys"] * rec["sh"][f]["sys"]
    return np.array([[s1 ** 2, off], [off, s2 ** 2]])


def block_C(rec, rho=1.0):
    chi = {}
    for f in ("canonical", "alt"):
        r = np.array([rec["250"][f]["x"] - rec["250"][f]["p"], rec["sh"][f]["x"] - rec["sh"][f]["p"]])
        chi[f] = float(r @ np.linalg.solve(wb_cov(rec, f, rho), r))
    return chi


def rescale(dchi, chimin, dof):
    p = stats.chi2.sf(chimin, dof)
    if p < 0.01:
        return dchi / (chimin / dof), p, True
    return dchi, p, False


def evaluate(A_L, B_dchi, B_chimin, C_rec, D_chi, rho=1.0):
    """Return per-block (dchi raw, dchi used, chimin, p, rescaled) and totals."""
    res = {}
    zc, za = (A_L - PRED["canonical"]) / CFG["s"], (A_L - PRED["alt"]) / CFG["s"]
    d = zc ** 2 - za ** 2
    res["A"] = (d,) + rescale(d, min(zc ** 2, za ** 2), 1)
    res["B"] = (B_dchi,) + rescale(B_dchi, B_chimin, DOF["B"])
    cc = block_C(C_rec, rho)
    d = cc["canonical"] - cc["alt"]
    res["C"] = (d,) + rescale(d, min(cc.values()), 2)
    d = D_chi["canonical"] - D_chi["alt"]
    res["D"] = (d,) + rescale(d, min(D_chi.values()), DOF["D"])
    tot = sum(v[1] for v in res.values())
    raw = sum(v[0] for v in res.values())
    n_can = sum(1 for v in res.values() if v[1] < 0)
    n_alt = sum(1 for v in res.values() if v[1] > 0)
    return res, tot, raw, n_can, n_alt


def word(tot, n_can, n_alt, twins_ok=True):
    if not twins_ok:
        return "NO WORD"
    if tot <= -9 and n_can > 2:
        return "CANONICAL NEARER"
    if tot >= 9 and n_alt > 2:
        return "ALT NEARER"
    return "LEVEL"


# observed record
B_dchi_obs = SGN * (np.mean(J["alt"]["J3"]) - np.mean(J["canonical"]["J3"]))
B_chimin_obs = min(sum(probe[f][p][0] for p in "CKO") for f in ("canonical", "alt"))
C_obs = {"250": WB250, "sh": SH}
D_obs = {f: G11[f]["chi2"] for f in G11}
if MUT:
    D_obs = {"canonical": G11["alt"]["chi2"], "alt": G11["canonical"]["chi2"]}
res, tot, raw, n_can, n_alt = evaluate(CFG["L"], B_dchi_obs, B_chimin_obs, C_obs, D_obs)

# ---------------------------------------------------------------- 3. per row table
P("PER ROW (z = (datum - prediction) / error; Delta chi2 = chi2_canonical - chi2_alt; negative = canonical nearer)")
rows = []


def row(block, name, datum, err, pc, pa, zc, za, srcs, note=""):
    rows.append(dict(block=block, row=name, datum=datum, err=err, pred_can=pc, pred_alt=pa, z_can=zc, z_alt=za,
                     dchi=(zc ** 2 - za ** 2) if (zc is not None and za is not None) else None,
                     sources=[(SOURCES[s]["file"], SOURCES[s]["commit"]) for s in srcs], note=note))


zc, za = (CFG["L"] - PRED["canonical"]) / CFG["s"], (CFG["L"] - PRED["alt"]) / CFG["s"]
row("A", "CFG493 combined a0 (SPARC gas, MIGHTEE-HI, WALLABY)", f"log a0 {CFG['L']:+.4f}", f"{CFG['s']:.4f} dex",
    f"{PRED['canonical']:+.4f}", f"{PRED['alt']:+.4f}", zc, za, ["CFG493"])
for f in ("canonical", "alt"):
    pass
row("B", "DR4MJ1 J3 (curve + vertical force + RR Lyrae slope), mean over 4 R0", "joint profile", "chi2",
    f"Delta_J3 {np.mean(J['canonical']['J3']):+.4f}", f"Delta_J3 {np.mean(J['alt']['J3']):+.4f}", None, None, ["DR4MJ1"],
    note=f"chi2_formB,can - chi2_formB,alt = {B_dchi_obs:+.4f} (halo chi2 identical on both footings)")
rows[-1]["dchi"] = B_dchi_obs
for f in ("canonical", "alt"):
    pass
z250 = {f: (WB250[f]["x"] - WB250[f]["p"]) / WB250[f]["s"] for f in WB250}
zsh = {f: (SH[f]["x"] - SH[f]["p"]) / SH[f]["s"] for f in SH}
row("C", "REL-WB 250 pc gamma-hat vs bare law (law-first anchor)", f"{WB250['canonical']['x']} / {WB250['alt']['x']}",
    f"{WB250['canonical']['s']} / {WB250['alt']['s']}", f"{WB250['canonical']['p']:.4f}", f"{WB250['alt']['p']:.4f}",
    z250["canonical"], z250["alt"], ["REL_WB"], note="the datum depends on the footing")
row("C", "DR4CS1 shell R gamma-hat vs bare law H2 (mock mean)", f"{SH['canonical']['x']} / {SH['alt']['x']}",
    f"{SH['canonical']['s']:.4f} / {SH['alt']['s']:.4f}", f"{SH['canonical']['p']:.4f}", f"{SH['alt']['p']:.4f}",
    zsh["canonical"], zsh["alt"], ["DR4CS1_score", "DR4CS1_pred"], note="the datum depends on the footing")
row("D", "G11a at P9, rule 6 layout, audit fix, variant c, CENTRAL", "B21 raw ESD (48 points)", "chi2/48",
    f"chi2 {D_obs['canonical']}", f"chi2 {D_obs['alt']}", None, None, ["FBR1_audit"])
rows[-1]["dchi"] = D_obs["canonical"] - D_obs["alt"]
for r in rows:
    zs = f"z {r['z_can']:+.3f} / {r['z_alt']:+.3f}" if r["z_can"] is not None else "z -"
    P(f"  [{r['block']}] {r['row']}")
    P(f"      datum {r['datum']} +- {r['err']}; pred can {r['pred_can']}, alt {r['pred_alt']}; {zs}; Delta chi2 {r['dchi']:+.3f}")
    P(f"      source " + "; ".join(f"{a} @ {b}" for a, b in r["sources"]) + (f"  ({r['note']})" if r["note"] else ""))
P()

# ---------------------------------------------------------------- 4. tallies
P("TALLIES OVER THE FOUR INDEPENDENT BLOCKS (shared systematics inside each block)")
for b in "ABCD":
    d_raw, d_use, p, rs = res[b]
    P(f"  block {b}: Delta chi2 raw {d_raw:+8.3f}; best-footing p {p:.3g}; {'RESCALED by chi2_min/dof' if rs else 'not rescaled'} -> used {d_use:+8.3f}  ({'canonical' if d_use < 0 else 'alt'} nearer)")
P(f"  (i)  sign tally: canonical nearer in {n_can} of 4 blocks, alt nearer in {n_alt} of 4")
P(f"  (ii) Delta chi2 (used) = {tot:+.3f}; unscaled sum (information) = {raw:+.3f}")
resC0 = evaluate(CFG["L"], B_dchi_obs, B_chimin_obs, C_obs, D_obs, rho=0.0)
P(f"       information: block C with rho = 0: raw {resC0[0]['C'][0]:+.3f}, used {resC0[0]['C'][1]:+.3f}; total used {resC0[1]:+.3f}")
P(f"       information: without block C: {tot - res['C'][1]:+.3f}; block B at R0 8.178 only: {SGN * (J['alt']['J3'][1] - J['canonical']['J3'][1]):+.3f}")
P(f"       block B rescale test used the per-probe profile sum chi2_F(C+K+O) = {B_chimin_obs:.3f} as chi2_min (joint chi2 not printed; DEPARTURES D1)")
P()

# ---------------------------------------------------------------- (iii) direct a0 subset
P("(iii) DIRECT MEASUREMENTS OF THE ACCELERATION SCALE (CFG493 + KDR4; inverse variance in log a0, per footing)")
comb = {}
for f in ("canonical", "alt"):
    k = KDM[f]
    P(f"  KDR4 [{f}]: kappa_best {k['kbest']:.4f} -> log a0 {k['L']:+.4f} (a0 {10 ** k['L']:.4e}); stat {k['stat']:.4f}, sys (stellar mass) {k['sys']:.4f}, total {k['s']:.4f} dex")
for f in ("canonical", "alt"):
    k = KDM[f]
    w1, w2 = 1 / CFG["s"] ** 2, 1 / k["s"] ** 2
    L = (w1 * CFG["L"] + w2 * k["L"]) / (w1 + w2)
    s = 1 / math.sqrt(w1 + w2)
    st = math.sqrt((w1 * CFG["stat"]) ** 2 + (w2 * k["stat"]) ** 2) / (w1 + w2)
    sy = math.sqrt((w1 * CFG["sys"]) ** 2 + (w2 * k["sys"]) ** 2) / (w1 + w2)
    cons = (CFG["L"] - k["L"]) / math.hypot(CFG["s"], k["s"])
    kap = 0.5 * 10 ** (L - LA[f])
    comb[f] = dict(L=L, s=s, stat=st, sys=sy, a0=10 ** L, z_can=(L - LA["canonical"]) / s, z_alt=(L - LA["alt"]) / s,
                   kappa=kap, kappa_err=kap * math.log(10) * s, z_kappa_half=(L - LA[f]) / s, consistency=cons)
    c_ = comb[f]
    P(f"  [{f} scan] combined log a0 {L:+.4f} +- {s:.4f} (stat {st:.4f}, sys {sy:.4f}) -> a0 {10 ** L:.4e} m/s^2; CFG493 vs KDR4 {cons:+.2f} sigma")
    P(f"      z vs canonical 9.36e-11: {c_['z_can']:+.2f};  z vs alt 1.13e-10: {c_['z_alt']:+.2f};  kappa_{f} = {kap:.4f} +- {c_['kappa_err']:.4f} ({c_['z_kappa_half']:+.2f} sigma from 1/2)")
P("  variants (each replaces CFG493 in the combination; canonical scan for KDR4):")
var_rows = []
for name, Lv, sv in VAR_A:
    k = KDM["canonical"]
    w1, w2 = 1 / sv ** 2, 1 / k["s"] ** 2
    L = (w1 * Lv + w2 * k["L"]) / (w1 + w2)
    s = 1 / math.sqrt(w1 + w2)
    dch = ((Lv - PRED["canonical"]) / sv) ** 2 - ((Lv - PRED["alt"]) / sv) ** 2
    var_rows.append(dict(name=name, L=Lv, s=sv, dchi_alone=dch, comb_L=L, comb_s=s, z_can=(L - LA["canonical"]) / s, z_alt=(L - LA["alt"]) / s))
    P(f"    {name:52s} log a0 {Lv:+.4f} +- {sv:.4f} (alone: Delta chi2 {dch:+6.2f}) -> with KDR4 {L:+.4f} +- {s:.4f}; z can {(L - LA['canonical']) / s:+.2f}, z alt {(L - LA['alt']) / s:+.2f}")
P()

# ---------------------------------------------------------------- other variants (information)
P("VARIANTS (information only; never in a tally)")
vb = {}
vb["B: J4 (adds quasar glide), mean over 4 R0"] = SGN * (np.mean(J["alt"]["J4"]) - np.mean(J["canonical"]["J4"]))
vb["B: curve alone (DR4MJ1 C, profile)"] = SGN * (probe["canonical"]["C"][0] - probe["alt"]["C"][0])
vb["B: curve alone (KDR4 chi2 at kappa = 1/2)"] = SGN * (KD["canonical"]["s1"][2] - KD["alt"]["s1"][2])
for p in "KOQ":
    vb[f"B: probe {p} alone (DR4MJ1)"] = SGN * (probe["canonical"][p][0] - probe["alt"][p][0])
m3 = {"canonical": (1.1087, 0.047, WB250["canonical"]["p"]), "alt": (1.1022, 0.037, WB250["alt"]["p"])}
vb["C: DR4HIS2 M3 (all 20,527 pairs, empirical error) vs law-first anchor"] = (((m3["canonical"][0] - m3["canonical"][2]) / m3["canonical"][1]) ** 2 - ((m3["alt"][0] - m3["alt"][2]) / m3["alt"][1]) ** 2)
c1 = {"canonical": (1.1400, 0.0765, 1.1737), "alt": (1.1500, 0.0729, 1.2331)}
if MUT:
    c1 = {"canonical": (1.1400, 0.0765, 1.2331), "alt": (1.1500, 0.0729, 1.1737)}
vb["C: DR4CS1 C1 (3,591 pairs) vs H2"] = ((c1["canonical"][0] - c1["canonical"][2]) / c1["canonical"][1]) ** 2 - ((c1["alt"][0] - c1["alt"][2]) / c1["alt"][1]) ** 2
vb["C: block C, rho = 0 (raw)"] = resC0[0]["C"][0]
vb["D: row 11 (XJ1 Ec3 early-type z, pre-P9)"] = SGN * (0.5674 ** 2 - 1.0407 ** 2)
for i, lab in enumerate(("T1 raw KiDS", "T3 Legacy", "T2 DES")):
    can = (5.409, 1.481, 2.159)[i] + (0.352, 0.376, 0.044)[i]
    alt = (5.408, 1.499, 2.105)[i] + (0.453, 0.734, 0.105)[i]
    vb[f"row 25 (WLJ2 Ec3, pre-P9) {lab}: {can:.3f} / {alt:.3f} widths"] = SGN * (can ** 2 - alt ** 2)
for k_, v in vb.items():
    P(f"  {k_:75s} Delta chi2 {v:+8.3f}  ({'canonical' if v < 0 else 'alt'} nearer)")
P()


# ---------------------------------------------------------------- 6. twins
def simulate(truth, rng):
    pc, pa = LA["canonical"], LA["alt"]
    A_L = rng.normal(pc if truth == "canonical" else pa, CFG["s"])
    t = rng.normal(0.0 if truth == "canonical" else D_B, 1.0)
    perp = rng.chisquare(DOF["B"] - 1)
    B_d = t ** 2 - (t - D_B) ** 2
    B_min = min(t ** 2, (t - D_B) ** 2) + perp
    rec = {"250": {f: dict(WB250[f]) for f in WB250}, "sh": {f: dict(SH[f]) for f in SH}}
    for key, base in (("250", WB250), ("sh", SH)):
        pass
    C = wb_cov(rec, truth, 1.0)
    xv = rng.multivariate_normal([rec["250"][truth]["p"], rec["sh"][truth]["p"]], C)
    other = "alt" if truth == "canonical" else "canonical"
    for i, key in enumerate(("250", "sh")):
        rec[key][truth]["x"] = xv[i]
        rec[key][other]["x"] = xv[i] + (C_obs[key][other]["x"] - C_obs[key][truth]["x"])
    t = rng.normal(0.0 if truth == "canonical" else D_D, 1.0)
    perp = rng.chisquare(DOF["D"] - 1)
    Dchi = {"canonical": t ** 2 + perp, "alt": (t - D_D) ** 2 + perp}
    r_, tot_, raw_, nc, na = evaluate(A_L, B_d, B_min, rec, Dchi)
    return word(tot_, nc, na), tot_


def twin(truth, n, seed0):
    rng = np.random.default_rng(seed0)
    words = {"CANONICAL NEARER": 0, "LEVEL": 0, "ALT NEARER": 0}
    tots = []
    for _ in range(n):
        w, t = simulate(truth, rng)
        words[w] += 1
        tots.append(t)
    return words, float(np.median(tots))


P("TWINS (pass marks frozen: the wrong word in 0 of 20; the right word's rate is the lane's power)")
P(f"  effective separations: D_B = {D_B:.3f} (KDR4 total sigma, canonical scan); D_D = {D_D:.3f} (G11a group z, 1 decimal)")
twins_ok = True
tw = {}
if not MUT:
    for truth, seed in (("alt", 20261203), ("canonical", 20261204)):
        w20, med20 = twin(truth, 20, seed)
        w2k, med2k = twin(truth, 2000, seed + 100)
        wrong = "CANONICAL NEARER" if truth == "alt" else "ALT NEARER"
        right = "ALT NEARER" if truth == "alt" else "CANONICAL NEARER"
        ok = w20[wrong] == 0
        twins_ok &= ok
        tw[truth] = dict(n20=w20, n2000=w2k, median_dchi_20=med20, median_dchi_2000=med2k, pass_=ok)
        P(f"  [{'PASS' if ok else 'FAIL'}] T-{truth}: 20 seeds -> {right} {w20[right]}, LEVEL {w20['LEVEL']}, {wrong} {w20[wrong]} (median Delta chi2 {med20:+.2f}); power {w20[right]}/20")
        P(f"         2,000 seeds (information) -> {right} {w2k[right] / 20:.2f} %, LEVEL {w2k['LEVEL'] / 20:.2f} %, {wrong} {w2k[wrong] / 20:.2f} % (median {med2k:+.2f})")
else:
    P("  (not run in the MUTATE pass)")
P()

# ---------------------------------------------------------------- 8. forecast
need_dex = abs(SEP_DEX) / 3
P("FORECAST")
P(f"  separation {abs(SEP_DEX):.4f} dex; a datum on one footing puts the other at 3 sigma when sigma <= {need_dex:.4f} dex = {100 * (10 ** need_dex - 1):.1f} % in a0")
P(f"  today: direct subset sigma {comb['canonical']['s']:.4f} dex ({100 * (10 ** comb['canonical']['s'] - 1):.1f} %) -> separation = {abs(SEP_DEX) / comb['canonical']['s']:.2f} sigma")
P(f"  CFG493's shared-systematic floor alone {CFG['sys']:.4f} dex ({100 * (10 ** CFG['sys'] - 1):.1f} %) > {need_dex:.4f}: the gas-mass scale (S_gas, the largest systematic; removing it cuts sigma by 0.0126 dex) sets that floor")
P(f"  KDR4's stellar-mass term alone {KDM['canonical']['sys']:.4f} dex ({100 * (10 ** KDM['canonical']['sys'] - 1):.1f} %) vs {need_dex:.4f}")
P()

# ---------------------------------------------------------------- words
mut_info = ""
w = word(tot, n_can, n_alt, twins_ok)
mut_ok = None
if not MUT:
    mpath = os.path.join(HERE, "ftg1_MUTATE.json")
    if os.path.exists(mpath):
        MJ = json.load(open(mpath))
        mut_ok = (MJ["word"] != w and "NEARER" in w) or (MJ["dchi_used"] * tot < 0)
        P(f"MUTANT (prediction columns swapped; ftg1_MUTATE.out): word {MJ['word']}, Delta chi2 used {MJ['dchi_used']:+.3f} vs {tot:+.3f} -> {'PASS (sign changes)' if mut_ok else 'FAIL'}")
        twins_ok &= mut_ok
        w = word(tot, n_can, n_alt, twins_ok)
    else:
        P("MUTANT: ftg1_MUTATE.json missing; run --mutate first")
        twins_ok = False
        w = word(tot, n_can, n_alt, twins_ok)
P(f"WORD: {w}  (Delta chi2 used {tot:+.3f}; sign tally canonical {n_can} / alt {n_alt}; twins and mutant {'not run in this pass' if MUT else ('PASS' if twins_ok else 'FAIL')})")
P("Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")

out_name = "ftg1_MUTATE" if MUT else "ftg1"
open(os.path.join(HERE, out_name + ".out"), "w").write("\n".join(OUT_LINES) + "\n")
J_OUT = dict(word=w, mutate=MUT, si=dict(a0=A_SI, record=A_REC, sep_dex=SEP_DEX, pass_=si_ok), rows=rows,
             blocks={b: dict(dchi_raw=res[b][0], dchi_used=res[b][1], p_best=res[b][2], rescaled=res[b][3]) for b in res},
             dchi_used=tot, dchi_raw=raw, sign=dict(canonical=n_can, alt=n_alt), direct=comb, kdr4=KDM,
             variants_a=var_rows, variants=vb, twins=tw, D_B=D_B, D_D=D_D, forecast_dex=need_dex, sources=SOURCES)
json.dump(J_OUT, open(os.path.join(HERE, out_name + ".json"), "w"), indent=1, default=float)
