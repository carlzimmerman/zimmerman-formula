#!/usr/bin/env python3
"""MWD1 part 1 (POST HOC, information only): odds between form B and the halo predicted in advance on the existing
39-point self-built DR4 curve, the ceiling of the frozen scorer on that curve, and a power table for designs.

Reads only files already in the record: the two SB1 DR4 measurement files (frozen and random-only variant) and the
frozen scorer LFL1 / MWB1 (imported unchanged; its pinned-file checks run on import). No Gaia row is read.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

  python3 -B mwd1_odds.py            odds + ceiling + model curves  -> mwd1_odds.out / .json
  python3 -B mwd1_odds.py --power    power table (mocks)            -> mwd1_power.out / .json
"""
import importlib.util, json, math, os, sys
import numpy as np
from scipy.special import logsumexp
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
_spec = importlib.util.spec_from_file_location("lfl1_score", os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"))
L1 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(L1)
MW = L1.MW
MD = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen")
FILES = {"frozen": os.path.join(MD, "sb1_dr4_mwb1.json"), "random_only": os.path.join(MD, "sb1_dr4_mwb1_random_only.json")}
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

S = MW.Sealed(MW.load_sealed()); H = L1.Halo(S)
FL = S.floors["P2"]; SG = S.sg; NS = len(SG)
MASSES = L1.MASSES
MNAMES = [f"{m / 1e12:.2f}e12" for m in MASSES]


def load(f, R0_used=None):
    A = json.load(open(f)); c = A["curve"]; R0u = float(A["R0_kpc"]) if R0_used is None else R0_used
    R = np.array(c["R"], float) * 8.122 / R0u; V = np.array(c["V"], float); st = np.array(c["sigma_stat"], float)
    keep = (R >= S.Rc[0]) & (R <= S.Rc[-1])
    return R[keep], V[keep], st[keep], float(c.get("norm_frac", 0.0))


def model_mats(foot, R):
    M = {"F": S.curve("RMv", foot, R)}
    for i in range(len(MASSES)):
        M[f"L{i}"] = H.curve(str(i), foot, R)
    return M


def chi2_all(M, V, st, nf):
    """MWB1's chi2 for every s on the 201 grid at once (Sherman-Morrison on diag + rank 1), plus ln det C."""
    D = st[None, :] ** 2 + (FL * M) ** 2; u = nf * V; r = V[None, :] - M
    a = np.sum(r * r / D, 1); b = np.sum(u[None, :] * r / D, 1); c = np.sum(u[None, :] ** 2 / D, 1)
    return a - b * b / (1.0 + c), np.sum(np.log(D), 1) + np.log1p(c)


def label(pF, pL, delta):
    return L1.lfl_label(pF, pL, delta)


def score_fast(M, V, st, nf):
    N = len(V); cF = chi2_all(M["F"], V, st, nf)[0].min()
    cL = [chi2_all(M[f"L{i}"], V, st, nf)[0].min() for i in range(len(MASSES))]
    k = int(np.argmin(cL)); d = cL[k] - cF
    return d, label(float(chi2dist.sf(cF, N)), float(chi2dist.sf(cL[k], N)), d), cF, cL


def check_fast():
    worst = 0.0
    for name, f in FILES.items():
        for foot in MW.FOOTS:
            R, V, st, nf = load(f); M = model_mats(foot, R)
            for key, mod, obj in [("F", "RMv", S)] + [(f"L{i}", str(i), H) for i in range(len(MASSES))]:
                ref = MW.chi2_min(obj, mod, foot, R, V, st, nf, FL)
                c2 = chi2_all(M[key], V, st, nf)[0]; j = int(np.argmin(c2))
                worst = max(worst, abs(c2[j] - ref[0]) / ref[0], abs(SG[j] - ref[1]))
    return worst


def odds_block(R, V, st, nf, foot, wmass):
    M = model_mats(foot, R); out = {}
    cF, ldF = chi2_all(M["F"], V, st, nf)
    lnLF = -0.5 * (cF + ldF); lnLF0 = -0.5 * cF
    cL, lnZL, lnZL0 = [], [], []
    for i in range(len(MASSES)):
        c, ld = chi2_all(M[f"L{i}"], V, st, nf); cL.append(c)
        lnZL.append(logsumexp(-0.5 * (c + ld)) - math.log(NS)); lnZL0.append(logsumexp(-0.5 * c) - math.log(NS))
    lnZF = logsumexp(lnLF) - math.log(NS); lnZF0 = logsumexp(lnLF0) - math.log(NS)
    k = int(np.argmin([c.min() for c in cL]))
    delta = cL[k].min() - cF.min()
    out["chi2_F_min"] = float(cF.min()); out["s_F"] = float(SG[int(np.argmin(cF))])
    out["chi2_L_min"] = [float(c.min()) for c in cL]; out["best_mass"] = MNAMES[k]; out["delta"] = float(delta)
    out["profile_LR_F_over_L"] = float(math.exp(0.5 * delta))
    for tag, w in wmass.items():
        lw = np.log(np.array(w))
        lz = logsumexp(np.array(lnZL) + lw); lz0 = logsumexp(np.array(lnZL0) + lw)
        out[f"BF_F_over_L[{tag}]"] = float(math.exp(lnZF - lz))
        out[f"BF_F_over_L[{tag}]_chi2only"] = float(math.exp(lnZF0 - lz0))
    out["BF_F_over_L[single 1.17e12]"] = float(math.exp(lnZF - lnZL[2]))
    return out


def odds():
    w = {"uniform over the four masses": [0.25] * 4}
    g = np.exp(-0.5 * ((np.array(MASSES) - 1.08e12) / 0.18e12) ** 2); w["mass-informed (Gaussian 1.08 +- 0.18 e12)"] = list(g / g.sum())
    P("MWD1 part 1, POST HOC on the existing self-built DR4 curve (39 points). Information only; no label changes.")
    P("kappa = 1/2 FITTED; footings never pooled; not theory closed. Self-built only. Nothing here says the data favour the framework.")
    P(f"fast chi2 (Sherman-Morrison) vs MWB1.chi2_min, every model, both files, both footings: largest relative/abs difference {check_fast():.2e}")
    P("mass weights, mass-informed: " + ", ".join(f"{n} {x:.3f}" for n, x in zip(MNAMES, w['mass-informed (Gaussian 1.08 +- 0.18 e12)'])))
    res = {}
    for name, f in FILES.items():
        for foot in MW.FOOTS:
            for R0u in [8.178] + [r for r in MW.R0_SET if abs(r - 8.178) > 1e-9]:
                R, V, st, nf = load(f, R0u); o = odds_block(R, V, st, nf, foot, w)
                res[f"{name}|{foot}|{R0u}"] = o
                P(f"[{name}] [{foot}] R0 {R0u}: chi2 F {o['chi2_F_min']:.2f} (s {o['s_F']:.3f}); halo " + " / ".join(f"{c:.2f}" for c in o["chi2_L_min"])
                  + f"; Delta {o['delta']:+.2f}; profile LR(F:L) {o['profile_LR_F_over_L']:.2f}; "
                  + "; ".join(f"BF {t.split(' (')[0]} {o[f'BF_F_over_L[{t}]']:.2f} (chi2-only {o[f'BF_F_over_L[{t}]_chi2only']:.2f})" for t in w)
                  + f"; BF vs 1.17e12 alone {o['BF_F_over_L[single 1.17e12]']:.2f}")
    # posterior probability under equal prior odds, headline cells
    P("")
    P("Headline (frozen file, analysis R0 8.178), equal prior odds between the two named predictions only:")
    for foot in MW.FOOTS:
        o = res[f"frozen|{foot}|8.178"]
        for t in w:
            B = o[f"BF_F_over_L[{t}]"]; P(f"  [{foot}] {t}: Bayes factor F:L {B:.2f} -> P(form B | data, F or L) {B / (1 + B):.2f}, P(halo) {1 / (1 + B):.2f}")
        B = o["profile_LR_F_over_L"]; P(f"  [{foot}] profile likelihood ratio (each at its best s; halo at its best mass): {B:.2f} -> {B / (1 + B):.2f} / {1 / (1 + B):.2f}")
    # the ceiling: the same curve, smaller assigned errors, scorer unchanged
    P("")
    P("Ceiling of the frozen scorer on THIS curve (DR4 values unchanged; only the assigned errors change; 2 % model floor kept):")
    R, V, st_f, nf_f = load(FILES["frozen"]); _, _, st_r, _ = load(FILES["random_only"])
    boot = st_r / V
    EM = {"registered (boot + 3 %/15 %, norm 3 %)": (st_f, 0.03), "random only, norm 3 %": (st_r, 0.03),
          "boot + 2 %, norm 1 %": (np.hypot(st_r, 0.02 * V), 0.01), "boot + 1 %, norm 1 %": (np.hypot(st_r, 0.01 * V), 0.01),
          "boot + 0.5 %, norm 0.5 %": (np.hypot(st_r, 0.005 * V), 0.005), "random only, norm 0": (st_r, 0.0),
          "0.1 % per point, norm 0 (zero-error limit)": (0.001 * V, 0.0)}
    ceil = {}
    for foot in MW.FOOTS:
        M = model_mats(foot, R)
        for tag, (st, nf) in EM.items():
            d, lab, cF, cL = score_fast(M, V, st, nf); ceil[f"{foot}|{tag}"] = dict(delta=d, label=lab, chi2_F=cF, chi2_L=cL)
            P(f"  [{foot}] {tag}: chi2 F {cF:.2f}, halo best {min(cL):.2f} ({MNAMES[int(np.argmin(cL))]}), Delta {d:+.2f} -> {lab}")
    # model curves at their best s on the random-only fit, and the data residuals
    P("")
    P("Model curves at their best s (random-only errors, norm 3 %), and the DR4 curve; percent differences:")
    Rg = np.array([6.25, 8.22, 10.25, 12.24, 14.23, 16.24, 18.27, 20.23, 22.23, 24.55, 26.91, 30.0, 40.0, 50.0, 60.0])
    curves = {}
    for foot in MW.FOOTS:
        M = model_mats(foot, R); Mg = model_mats(foot, Rg)
        jF = int(np.argmin(chi2_all(M["F"], V, st_r, 0.03)[0])); row = {"F": Mg["F"][jF]}
        for i in range(len(MASSES)):
            j = int(np.argmin(chi2_all(M[f"L{i}"], V, st_r, 0.03)[0])); row[f"L{i}"] = Mg[f"L{i}"][j]; row[f"sL{i}"] = SG[j]
        curves[foot] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in row.items()}
        P(f"  [{foot}] form B s {SG[jF]:.3f}; halo s " + " / ".join(f"{row[f'sL{i}']:.3f}" for i in range(len(MASSES))))
        P("     R    data   formB  " + "  ".join(f"L{m}" for m in MNAMES) + "   (F/L-1 %, best-fit mass 1.17e12)")
        for q, r in enumerate(Rg):
            dv = f"{np.interp(r, R, V):6.1f}" if r <= R.max() else "   -  "
            P(f"  {r:5.2f} {dv} {row['F'][q]:6.1f} " + " ".join(f"{row[f'L{i}'][q]:8.1f}" for i in range(len(MASSES)))
              + f"   {100 * (row['F'][q] / row['L2'][q] - 1):+5.2f}")
    json.dump(dict(odds=res, ceiling=ceil, curves=curves, Rg=Rg.tolist()), open(os.path.join(HERE, "mwd1_odds.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mwd1_odds.out"), "w").write("\n".join(OUT) + "\n")


def power(nmock=300, seed=20261203):
    """Truths x designs x footings. Mock noise = the design's measurement covariance (diag + common normalisation);
    the 2 % model floor is the scorer's and is not drawn. Label at the analysis R0 only (the registered rule also asks
    the same label at four R0 values, which can only turn a preference into LEVEL)."""
    rng = np.random.default_rng(seed)
    P("MWD1 power table (synthetic truths; scorer = LFL1 unchanged, 2 % floor kept). Information for the design draft.")
    P("kappa = 1/2 FITTED; footings never pooled. Nothing here says the data favour the framework.")
    R, V, st_f, _ = load(FILES["frozen"]); _, _, st_r, _ = load(FILES["random_only"]); boot = st_r / V
    Rout = np.array([30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0])
    DES = {"D0 registered (boot+3 %/15 %, norm 3 %)": (R, st_f / V, 0.03),
           "D1 boot+2 %, norm 1 %": (R, np.hypot(boot, 0.02), 0.01),
           "D2 boot+1 %, norm 1 %": (R, np.hypot(boot, 0.01), 0.01),
           "D3 boot+0.5 %, norm 0.5 %": (R, np.hypot(boot, 0.005), 0.005),
           "D4 = D2 + 7 outer points 30-60 kpc at 5 %": (np.concatenate([R, Rout]), np.concatenate([np.hypot(boot, 0.01), np.full(7, 0.05)]), 0.01),
           "D5 = D3 + 7 outer points 30-60 kpc at 3 %": (np.concatenate([R, Rout]), np.concatenate([np.hypot(boot, 0.005), np.full(7, 0.03)]), 0.005)}
    res = {}
    for foot in MW.FOOTS:
        Mdat = model_mats(foot, R)
        sF = int(np.argmin(chi2_all(Mdat["F"], V, st_r, 0.03)[0]))
        sL = [int(np.argmin(chi2_all(Mdat[f"L{i}"], V, st_r, 0.03)[0])) for i in range(len(MASSES))]
        P(f"[{foot}] truths' s from the DR4 random-only fit: form B {SG[sF]:.3f}; halo " + " / ".join(f"{SG[j]:.3f}" for j in sL))
        for dname, (Rd, ef, nf) in DES.items():
            Md = model_mats(foot, Rd)
            truths = {f"form B at DR4 s ({SG[sF]:.3f})": Md["F"][sF]}
            for t in (0, 50, 100, 150, 200):
                truths[f"form B at s {SG[t]:.3f}"] = Md["F"][t]
            for i in range(len(MASSES)):
                truths[f"halo {MNAMES[i]} at DR4 s ({SG[sL[i]]:.3f})"] = Md[f"L{i}"][sL[i]]
            if len(Rd) == len(R):
                truths["the DR4 curve itself (data as truth)"] = V
            for tname, T in truths.items():
                st = ef * T
                d0, lab0, _, _ = score_fast(Md, T, st, nf)
                labs = {}
                for _ in range(nmock):
                    Vm = T * (1.0 + nf * rng.standard_normal()) + st * rng.standard_normal(len(T))
                    d, lab, _, _ = score_fast(Md, Vm, ef * Vm, nf); labs[lab] = labs.get(lab, 0) + 1
                fr = {k: v / nmock for k, v in sorted(labs.items())}
                res[f"{foot}|{dname}|{tname}"] = dict(asimov_delta=d0, asimov_label=lab0, mock_fractions=fr)
                P(f"  [{foot}] {dname} | truth {tname}: noise-free Delta {d0:+7.2f} ({lab0}); mocks " + ", ".join(f"{k} {v:.2f}" for k, v in fr.items()))
    json.dump(res, open(os.path.join(HERE, "mwd1_power.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mwd1_power.out"), "w").write("\n".join(OUT) + "\n")


def ppower(nmock=400, seed=20261204):
    """Posterior-predictive power: truths drawn from what the existing DR4 curve allows under each hypothesis
    (s for form B; mass x s for the halo, masses equally likely), weights exp(-chi2/2) from the REGISTERED file's
    chi2 (A2.8 errors). Then each design's noise, then LFL1's word at the analysis R0. Information for the draft."""
    rng = np.random.default_rng(seed)
    P("MWD1 posterior-predictive power (truths drawn from the DR4 curve's own likelihood under each hypothesis).")
    P("kappa = 1/2 FITTED; footings never pooled. Nothing here says the data favour the framework.")
    R, V, st_f, nf_f = load(FILES["frozen"]); _, _, st_r, _ = load(FILES["random_only"]); boot = st_r / V
    Rout = np.array([30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0])
    DES = {"D0 registered": (R, st_f / V, 0.03), "D1 2 %": (R, np.hypot(boot, 0.02), 0.01), "D2 1 %": (R, np.hypot(boot, 0.01), 0.01),
           "D3 0.5 %": (R, np.hypot(boot, 0.005), 0.005),
           "D4 D2 + outer 5 %": (np.concatenate([R, Rout]), np.concatenate([np.hypot(boot, 0.01), np.full(7, 0.05)]), 0.01),
           "D5 D3 + outer 3 %": (np.concatenate([R, Rout]), np.concatenate([np.hypot(boot, 0.005), np.full(7, 0.03)]), 0.005)}
    res = {}
    for foot in MW.FOOTS:
        Mdat = model_mats(foot, R)
        cF = chi2_all(Mdat["F"], V, st_f, nf_f)[0]; wF = np.exp(-0.5 * (cF - cF.min())); wF /= wF.sum()
        cL = np.array([chi2_all(Mdat[f"L{i}"], V, st_f, nf_f)[0] for i in range(len(MASSES))])
        wL = np.exp(-0.5 * (cL - cL.min())); wL /= wL.sum()
        sF_mean = float(np.sum(wF * SG)); sF_sd = float(np.sqrt(np.sum(wF * (SG - sF_mean) ** 2)))
        P(f"[{foot}] DR4 posterior: form B s {sF_mean:.3f} +- {sF_sd:.3f}; halo masses " + ", ".join(f"{n} {wL[i].sum():.2f}" for i, n in enumerate(MNAMES))
          + f"; halo s mean {float(np.sum(wL * SG[None, :])):.3f}")
        for dname, (Rd, ef, nf) in DES.items():
            Md = model_mats(foot, Rd)
            for hyp in ("form B true", "predicted halo true"):
                labs = {}; deltas = []
                for _ in range(nmock):
                    if hyp == "form B true":
                        T = Md["F"][rng.choice(NS, p=wF)]
                    else:
                        flat = rng.choice(wL.size, p=wL.ravel()); i, j = divmod(flat, NS); T = Md[f"L{i}"][j]
                    Vm = T * (1.0 + nf * rng.standard_normal()) + ef * T * rng.standard_normal(len(T))
                    d, lab, _, _ = score_fast(Md, Vm, ef * Vm, nf); labs[lab] = labs.get(lab, 0) + 1; deltas.append(d)
                fr = {k: v / nmock for k, v in sorted(labs.items())}
                q = np.percentile(deltas, [16, 50, 84])
                res[f"{foot}|{dname}|{hyp}"] = dict(fractions=fr, delta_16_50_84=q.tolist())
                P(f"  [{foot}] {dname:18s} | {hyp:20s}: Delta median {q[1]:+6.2f} (16-84 % {q[0]:+6.2f}..{q[2]:+6.2f}); " + ", ".join(f"{k} {v:.2f}" for k, v in fr.items()))
    json.dump(res, open(os.path.join(HERE, "mwd1_ppower.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mwd1_ppower.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    ppower() if "--ppower" in sys.argv else (power() if "--power" in sys.argv else odds())
