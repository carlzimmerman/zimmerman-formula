#!/usr/bin/env python3
"""V4K2: the v4-KDBI tidal gate W(T) and a0 = c H_Lambda/(2 pi), graded as FROZEN_CRITERIA.md (28e24c23e0).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED.
Footings never pooled. No network. Read-only imports: MASTER_SCREEN harness, QX8 SPARC loader.
Run:  OMP_NUM_THREADS=1 python3 -B v4k2.py [--mutate] > v4k2.out   (writes v4k2.json or v4k2_MUTATE.json)
--mutate: T_V x 1e3 (numbers MUTATE; the G2 / G6 words must move)."""
import os, sys, json, math, time
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MS = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE9", "MASTER_SCREEN")
sys.path.insert(0, MS)
import ms_common as M          # noqa: E402
import ms_harness as H         # noqa: E402

MUT = "--mutate" in sys.argv
t0 = time.time()
G, MSUN, AU, CL = M.G, M.MSUN, M.AU, M.CL
PC = 3.0856775814913673e16
A0 = M.K.A0
FOOT = M.K.FOOT
TV = 1.0e-27 * (1e3 if MUT else 1.0)        # s^-2
EPS = 2e-3
P = dict(Tstar=2.0 * TV, n=2.0)             # W = S_pow(T_rec; 2 T_V, 2), sqrt(T) = T_rec / 2 (sympy D1)
OUT = {"T_V": TV, "params": P, "mutate": MUT}


def say(s=""):
    print(s, flush=True)


def W_tau(tau):
    return 1.0 / (1.0 + tau)


def rV(Mkg):
    return (G * Mkg / TV) ** (1.0 / 3.0)


# ------------------------------------------------------------------ 1. SI check of the proposal's numbers
say("== 1. SI check (W = 1/(1 + (r_V/r)^6), r_V = (G M / T_V)^(1/3))")
si = {}
r1 = rV(MSUN)
si["rV_1Msun_AU"] = r1 / AU
si["W_7.6kAU"] = W_tau((r1 / (7.6e3 * AU)) ** 6)
si["W_20kAU"] = W_tau((r1 / (20e3 * AU)) ** 6)
si["rV_1e7_pc"] = rV(1e7 * MSUN) / PC
si["W_1e7_1kpc"] = W_tau((rV(1e7 * MSUN) / (1e3 * PC)) ** 6)
si["rV_1e11_pc"] = rV(1e11 * MSUN) / PC
si["a0_over_TV_pc"] = {f: A0[f] / TV / PC for f in FOOT}
for k, v in si.items():
    say(f"  {k}: {v}")
say("  proposal: 34,100 AU; 1.2e-4; 0.039; 36 pc; 0.99998; 768 pc")
OUT["si"] = si

# ------------------------------------------------------------------ 2. MASTER_SCREEN harness: controls then cells
say("\n== 2. MASTER_SCREEN cells for pow T* = %.3e, n = 2" % P["Tstar"])
B = H.BinsHarness(verbose=False)
G1 = H.G1Harness(ngrid=2401, verbose=False)
AN = H.AnchorHarness()
Q = H.G10cHarness()
AR = H.ArmHarness(verbose=False)
ctl = {}
cb = B.control()
ctl["bins"] = {f: dict(powA4=cb[f]["pow_A4"]["chi2"], S1=cb[f]["S1"]["chi2"], S0=cb[f]["S0"]["chi2"]) for f in FOOT}
ok_b = (abs(cb["canonical"]["pow_A4"]["chi2"] - 8.186896) < 1e-4 and abs(cb["alt"]["pow_A4"]["chi2"] - 9.1168) < 1e-3
        and abs(cb["canonical"]["S1"]["chi2"] - 48.831) < 2e-3 and abs(cb["canonical"]["S0"]["chi2"] - 27.672) < 2e-3)
cg = G1.control()
ok_g = abs(cg["canonical"]["mine"]["total_park"] - 1.4284) < 2e-3 and abs(cg["alt"]["mine"]["total_park"] - 1.6021) < 2e-3
ctl["g1"] = {f: cg[f]["mine"]["total_park"] for f in FOOT}
ca = AR.control()
ok_a = all(abs(ca[f]["S1"]["mean"] - ca[f]["ref1"]["mean"]) < 1e-4 and abs(ca[f]["S0"]["mean"] - ca[f]["ref0"]["mean"]) < 1e-4
           for f in FOOT) if isinstance(ca["canonical"]["ref1"], dict) else None
ctl["arm"] = {f: dict(S1=ca[f]["S1"]["mean"], S0=ca[f]["S0"]["mean"], ref1=ca[f]["ref1"], ref0=ca[f]["ref0"]) for f in FOOT}
if ok_a is None:      # stored refs may be plain numbers
    ok_a = all(abs(ca[f]["S1"]["mean"] - float(ca[f]["ref1"])) < 1e-4 and abs(ca[f]["S0"]["mean"] - float(ca[f]["ref0"])) < 1e-4
               for f in FOOT)
# K1: the committed pow n=2 stage-1 rows at 1e-27 and 3.16e-27
k1 = {}
for line in open(os.path.join(MS, "stage1.jsonl")):
    d = json.loads(line)
    if d["family"] == "pow" and abs(d["params"]["n"] - 2.0) < 1e-9 and \
            any(abs(math.log10(d["params"]["Tstar"]) - v) < 1e-6 for v in (-27.0, -26.5)):
        mine = {f: B.gate(d["family"], d["params"], f)["chi2"] for f in FOOT}
        k1[d["key"]] = dict(stored={f: d["bins"][f]["chi2"] for f in FOOT}, mine=mine,
                            ok=all(abs(mine[f] - d["bins"][f]["chi2"]) < 1e-6 for f in FOOT))
ok_k1 = len(k1) == 2 and all(v["ok"] for v in k1.values())
ctl.update(ok_bins=bool(ok_b), ok_g1=bool(ok_g), ok_arm=bool(ok_a), K1=k1, ok_K1=bool(ok_k1))
say(f"  controls: bins {ok_b}, G1 {ok_g}, Arm A {ok_a}, K1 {ok_k1} ({len(k1)} rows)")
OUT["controls"] = ctl

cells = {}
for f in FOOT:
    bi = B.gate("pow", P, f)
    g1 = G1.gate("pow", P, f)
    arm = AR.gpool("pow", P, f)
    cells[f] = dict(bins=dict(zmax=bi["zmax"], chi2=bi["chi2"], z=bi["z"], template=bi["template"], PASS=bi["all_ci"]),
                    g1=dict(total_park=g1["total_park"], template_park=g1["template_park"], sp_park=g1["sp_park"],
                            PASS=bool(g1["total_park"] <= 1.0)),
                    arm=dict(mean=arm["mean"], spread=arm["spread"], band=M.K.BAND[f], PASS=arm["in_band"]))
an = AN.gate("pow", P)
q = Q.gate("pow", P)
cells["anchors"] = an
cells["g10c"] = dict(words=q["words"], n_words=q["n_words"], PASS=q["pass_"], hud_med=q["rows"]["hud"]["med"],
                     all_rms_disp=q["rows"]["all"]["rms_disp"])
for f in FOOT:
    c = cells[f]
    say(f"  [{f}] DR4 bins zmax {c['bins']['zmax']:.3f} chi2 {c['bins']['chi2']:.3f} -> {c['bins']['PASS']}; "
        f"G1 {c['g1']['total_park']:.4f} Park -> {c['g1']['PASS']}; Arm A gamma {c['arm']['mean']:.5f} "
        f"(band {c['arm']['band']}) -> {c['arm']['PASS']}")
say(f"  Pal 4 S max/min {an['pal4_max']:.6f}/{an['pal4_min']:.6f}: G6 central {an['g6_central']}, corner {an['g6_corner']}; "
    f"SS max {an['ss_max']:.3e} -> {an['ss_ok']}; S(1 AU) {an['ss_1au']:.3e}")
say(f"  G10c words {q['words']} -> {q['pass_']}")
# RAW2 beside (no word)
raw2 = {"canonical": (1.0683, 0.0339), "alt": (1.0757, 0.0333)}
cells["raw2_beside"] = {f: dict(gamma_hat=raw2[f][0], sigma=raw2[f][1], gated_gamma=cells[f]["arm"]["mean"],
                                pull=(raw2[f][0] - cells[f]["arm"]["mean"]) / raw2[f][1]) for f in FOOT}
for f in FOOT:
    say(f"  RAW2 beside [{f}]: gamma-hat {raw2[f][0]} vs gated {cells[f]['arm']['mean']:.4f}: pull {cells['raw2_beside'][f]['pull']:+.2f} sigma")
OUT["cells"] = cells

# ------------------------------------------------------------------ 3. dwarfs (ALT1 band), G16, SPARC per point
say("\n== 3. dwarfs, G16, SPARC per point")
Tdw = 10 ** np.linspace(-31.81, -29.03, 200)
Wdw = M.S_of("pow", P, Tdw)
dw = dict(minW=float(Wdw.min()), PASS=bool(Wdw.min() >= 0.98))
say(f"  dwarfs (ALT1 T band): min W {dw['minW']:.6f} -> {dw['PASS']}")
# G16: pulsars in the MW disc near the Sun: host tide + local midplane density (rho0 = 0.1 Msun/pc^3, generous)
rho0 = 0.1 * MSUN / PC ** 3
sqT16 = math.sqrt((M.T_HOST / 2) ** 2 + (5 / 6) * (4 * math.pi * G * rho0) ** 2)
W16 = 1 / (1 + (sqT16 / TV) ** 2)
g16 = dict(sqrtT=sqT16, W=W16, word="UNCHANGED (NOT DECIDED)" if W16 >= 0.98 else "CHANGED")
say(f"  G16: sqrt(T) {sqT16:.3e} s^-2, W {W16:.8f} -> {g16['word']}")
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import qx8 as Q8   # noqa: E402
GAL = Q8.load_sparc()
iu = int(np.argmin(abs(Q8.UPS - 0.50)))
sh_all, sh_low, sh_all_d, sh_low_d = [], [], [], []
for g_ in GAL:
    gb = g_["GB"][:, iu]; R = g_["Rm"]; ok = g_["OK"][:, iu]
    for f in FOOT:
        pass
    a0 = A0["canonical"]
    nu_ = Q8.nu(gb / a0)
    # tide 1: g_bar / r ; tide 2: add the stellar midplane density, h_z = 0.196 R_d^0.633 kpc, Upsilon 0.5 / 0.7
    Rd = max(g_["meta"]["Rdisk"], 0.1)
    hz = 0.196 * Rd ** 0.633 * 1e3 * PC
    Sig = (0.5 * g_["SBd"] + 0.7 * g_["SBb"]) * MSUN / PC ** 2
    rho = Sig / (2 * hz)
    for k, sqT in ((0, gb / R), (1, np.sqrt((gb / R) ** 2 + (5 / 6) * (4 * math.pi * G * rho) ** 2))):
        Wp = 1 / (1 + (sqT / TV) ** 2)
        d = np.log10(nu_ / (1 + Wp * (nu_ - 1)))
        (sh_all if k == 0 else sh_all_d).extend(d[ok].tolist())
        (sh_low if k == 0 else sh_low_d).extend(d[ok & (gb < a0)].tolist())
sp_ = {}
for tag, a, l in (("tide_g_over_r", sh_all, sh_low), ("tide_plus_disc_density", sh_all_d, sh_low_d)):
    a, l = np.array(a), np.array(l)
    sp_[tag] = dict(n=int(len(a)), rms=float(np.sqrt(np.mean(a ** 2))), max_all=float(a.max()),
                    n_low=int(len(l)), max_low=float(l.max()),
                    PASS=bool(np.sqrt(np.mean(a ** 2)) <= 0.0344 and l.max() <= 0.01))
    say(f"  SPARC [{tag}] n {len(a)}: rms shift {sp_[tag]['rms']:.2e} dex, max {sp_[tag]['max_all']:.2e}; "
        f"g_bar < a0: n {len(l)}, max {sp_[tag]['max_low']:.2e} -> {sp_[tag]['PASS']}")
OUT.update(dwarfs=dw, g16=g16, sparc=sp_)

# ------------------------------------------------------------------ 4. Cassini (D3) and stability (D5)
say("\n== 4. Cassini bound (D3) and the k^4 sign (D5)")


def S_of_s(s):
    x = math.sqrt(s)
    return 2 * x - 2 * math.log1p(x) if x > 1e-4 else s - (2 / 3) * s ** 1.5


cas = {}
for f in FOOT:
    a0 = A0[f]
    r = AU; gN = G * MSUN / r ** 2; tau = (G * MSUN / r ** 3 / TV) ** 2
    Wr = 1 / (1 + tau)
    rel_small = (2 / 3) * tau / (1 + tau) ** 2
    rel_large = (4 / 3) * (a0 / gN) * tau / (1 + tau) ** 2
    bound = Wr * 1.0 + max(rel_small, rel_large)
    cas[f] = dict(tau=tau, W=Wr, psi_rel_small_s=rel_small, psi_rel_large_s=rel_large, gamma_bound=bound,
                  PASS=bool(bound < 2.3e-5))
    say(f"  [{f}] 1 AU: tau {tau:.3e}, W {Wr:.3e}, |gamma-1| <= {bound:.3e} -> {cas[f]['PASS']}")
stab = {}
for f in FOOT:
    a0 = A0[f]; rows = []
    for lab, r in (("1 AU", AU), ("100 AU", 100 * AU), ("0.5 r_V", 0.5 * r1), ("r_V", r1), ("1.1 r_V", 1.1 * r1),
                   ("1.2 r_V", 1.2 * r1)):
        gN = G * MSUN / r ** 2; tau = (r1 / r) ** 6; fTT = 0.75
        Gam = (4 * fTT * tau / (1 + tau) - 1) / (1 + tau) ** 2
        s = (gN / a0) ** 2
        CS = (1 - EPS) * a0 ** 2 * S_of_s(s)      # 8 pi G C S
        if Gam > 0:
            kc = math.sqrt(3 * TV ** 2 / (CS * Gam))
            rate = lambda k: CL * k * math.sqrt(k * k / kc ** 2 - 1)
            rows.append(dict(at=lab, tau=tau, Gamma=Gam, unstable=True, k_c=kc, lambda_c_m=2 * math.pi / kc,
                             kc_rV=kc * r1, rate_2kc=rate(2 * kc), rate_10kc=rate(10 * kc)))
        else:
            rows.append(dict(at=lab, tau=tau, Gamma=Gam, unstable=False))
    stab[f] = rows
    for rw in rows:
        if rw["unstable"]:
            say(f"  [{f}] {rw['at']}: tau {rw['tau']:.3e} UNSTABLE, lambda_c {rw['lambda_c_m']:.3e} m (k_c r_V {rw['kc_rV']:.2f}), "
                f"rate at 2 k_c {rw['rate_2kc']:.3e} /s, at 10 k_c {rw['rate_10kc']:.3e} /s")
        else:
            say(f"  [{f}] {rw['at']}: tau {rw['tau']:.3e} stable (Gamma {rw['Gamma']:.3e})")
OUT.update(cassini=cas, stability=stab)

# ------------------------------------------------------------------ 5. a0_GHY on SPARC (G10a harness)
say("\n== 5. a0_GHY = c H_Lambda / (2 pi)")
H0 = 67.4e3 / (1e6 * PC); OL = 0.685
a0g = CL * H0 * math.sqrt(OL) / (2 * math.pi)
a0r = {"GHY": a0g, "canonical": A0["canonical"], "alt": A0["alt"]}
say(f"  a0_GHY {a0g:.5e} m/s^2: {100 * (a0g / A0['canonical'] - 1):+.2f} % vs canonical, {100 * (a0g / A0['alt'] - 1):+.2f} % vs alt")
lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
Tg = [np.load(os.path.join(Q8.PARTS, "canonical", f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GAL))]
a0res = {}
for lab, a0 in a0r.items():
    fl, fe = [], []
    for i, q_ in enumerate(GAL):
        lgl = np.log10(np.maximum((0.5 + np.sqrt(0.25 + a0 / np.maximum(q_["GB"], 1e-300))) * q_["GB"], 1e-300))
        Tn = Tg[i] if lab in ("GHY", "canonical") else np.load(os.path.join(Q8.PARTS, "alt", f"{i:03d}.npz"))["T"]
        Tf = np.array([np.interp(lU, lN, Tn[:, j]) for j in range(Tn.shape[1])])
        fl.append(Q8.fit_one(q_, lgl)); fe.append(Q8.fit_one(q_, lgl + Tf))
    Sl, Se = Q8.pooled(fl), Q8.pooled(fe)
    line = lambda S: bool(S["rms"] <= 0.0660 and 0.50 <= S["U_median"] <= 0.80)
    a0res[lab] = dict(a0=a0, law=Sl, exact=Se, law_pass=line(Sl), exact_pass=line(Se),
                      exact_note="transplanted canonical grid" if lab == "GHY" else "own grid")
    say(f"  [{lab}] a0 {a0:.4e}: algebraic rms {Sl['rms']:.4f} U {Sl['U_median']:.2f} -> {line(Sl)}; "
        f"exact-field rms {Se['rms']:.4f} U {Se['U_median']:.2f} -> {line(Se)} ({a0res[lab]['exact_note']})")
ctl_a0 = abs(a0res["canonical"]["law"]["rms"] - 0.0541) < 6e-4 and abs(a0res["canonical"]["law"]["U_median"] - 0.52) < 0.011 \
    and abs(a0res["alt"]["law"]["rms"] - 0.0537) < 6e-4 and abs(a0res["alt"]["law"]["U_median"] - 0.44) < 0.011
pull = (math.log10(a0g) - (-10.0159)) / 0.0592
excl = (not a0res["GHY"]["law_pass"] and not a0res["GHY"]["exact_pass"]) or abs(pull) > 3
a0word = "A0_GHY EXCLUDED" if excl else "A0_GHY SURVIVES"
say(f"  control (QX8 0.0541 @ 0.52 / 0.0537 @ 0.44): {ctl_a0}")
say(f"  precision: log a0_GHY {math.log10(a0g):.4f} vs record combined -10.0159 +- 0.0592: pull {pull:+.2f} sigma")
say(f"  inside M/L priors (median Upsilon in [0.50, 0.80]): {0.50 <= a0res['GHY']['law']['U_median'] <= 0.80}")
say(f"  WORD: {a0word}")
OUT["a0"] = dict(results=a0res, control_ok=bool(ctl_a0), pull=pull, word=a0word)

# ------------------------------------------------------------------ 6. words
fails = []
for f in FOOT:
    for k, lab in (("arm", "G2"), ("bins", "DR4 bins"), ("g1", "G1 quadrupole")):
        if not cells[f][k]["PASS"]:
            fails.append(f"{lab} ({f})")
    if not cas[f]["PASS"]:
        fails.append(f"Cassini ({f})")
if not an["ss_ok"]:
    fails.append("Solar System")
if not an["g6_central"]:
    fails.append("G6 central")
if not an["g6_corner"]:
    fails.append("G6 corner")
if not dw["PASS"]:
    fails.append("dwarfs")
if not all(v["PASS"] for v in sp_.values()):
    fails.append("SPARC")
if not q["pass_"]:
    fails.append("G10c")
if any(rw["unstable"] for f in FOOT for rw in stab[f]):
    fails.append("Stability (k^4)")
ne = [] if (ok_b and ok_g and ok_a and ok_k1) else ["harness control"]
word = "TIDAL GATE PASSES" if not fails else "TIDAL GATE FAILS (" + ", ".join(fails) + ")"
if ne:
    word += " [NOT EVALUABLE: " + ", ".join(ne) + "]"
say(f"\n== WORD (1): {word}")
say(f"== WORD (2): {a0word}")
OUT["words"] = dict(tidal=word, failing_rows=fails, a0=a0word)
OUT["wall_s"] = round(time.time() - t0, 1)
json.dump(OUT, open(os.path.join(HERE, "v4k2_MUTATE.json" if MUT else "v4k2.json"), "w"), indent=1, default=float)
say(f"done in {time.time() - t0:.0f} s")
