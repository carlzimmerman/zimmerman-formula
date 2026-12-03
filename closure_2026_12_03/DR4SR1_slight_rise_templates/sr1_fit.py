#!/usr/bin/env python3
"""DR4SR1 fits, words, twins and information rows (criteria FROZEN_CRITERIA.md, b5e44965e6).  Reads only the sky / bootstrap
checkpoints written by sr1_skies.py.  POST HOC on post hoc, information only.  kappa = 1/2 and 5.41 FITTED; footings never
pooled; adopts nothing.  No line here says data confirm, support, rule out or close anything.
  caffeinate -i nice -n 17 python3 -I -B sr1_fit.py
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sr1")
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0]
F = np.arange(12)
R = 64
FOOTS = ("canonical", "alt")
TPL = {"canonical": dict(N="H0", TP6="TP6_canonical", TP0="TP0_canonical", THAT="T_canonical", G018t="G018t", G018r="G018r",
                         S8lo="S8lo", S8hi="S8hi", BL="H2_canonical", COMP="COMP"),
       "alt": dict(N="H0", TP6="TP6_alt", TP0="TP6_alt", THAT="T_alt", G018t="G018t", G018r="G018r",
                   S8lo="S8lo", S8hi="S8hi", BL="H2_alt", COMP="COMP")}
KEYS = list(TPL["canonical"])
SLIGHT = ("TP6", "TP0", "G018t", "G018r", "S8lo")
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."


def load(name):
    z = np.load(os.path.join(SCR, name))
    dd = {}
    for k in z.files:
        sn, h = k.split("|")
        dd.setdefault(sn, {})[h] = z[k]
    return dd


MAIN = load("sr1_main.npz")
CAL = {}
for ch in range(4):
    d = load(f"sr1_cal_{ch}.npz")
    for sn, dh in d.items():
        for h, a in dh.items():
            CAL.setdefault(sn, {}).setdefault(h, []).append(a)
CAL = {sn: {h: np.concatenate(v) for h, v in dh.items()} for sn, dh in CAL.items()}
TW = load("sr1_twins.npz")
BOOT = dict(np.load(os.path.join(SCR, "sr1_boot.npz")))
MEAS = dict(np.load(os.path.join(SCR, "sr1_meas.npz")))
LOG = json.load(open(os.path.join(SCR, "sr1_skies_log.json")))


class Sub:
    """everything for one subset: N mean, data Delta, covariances, template shapes."""
    def __init__(self, sn):
        self.sn = sn
        M = MAIN[sn]
        self.Nm = np.nanmean(M["H0"], 0)
        self.D = MEAS[sn] - self.Nm
        self.Cboot = np.cov(BOOT[sn][:, F].T)
        self.CN = np.cov(M["H0"][:, F].T) / R
        self.S = {h: np.nanmean(M[h], 0) - self.Nm for h in M}
        self.C = {"H0": self.Cboot + self.CN}
        for h in M:
            if h not in ("H0",):
                self.C[h] = self.Cboot + self.CN + np.cov((M[h] - M["H0"])[:, F].T) / R
        self.E = self.S["H0_flat"]


def gls(y, X, Ci):
    """y (12,), X (12, p) or None, Ci inverse covariance: returns beta, cov_beta, chi2."""
    if X is None or X.shape[1] == 0:
        return np.zeros(0), np.zeros((0, 0)), float(y @ Ci @ y)
    A_ = X.T @ Ci @ X
    Cb = np.linalg.inv(A_)
    b = Cb @ X.T @ Ci @ y
    r = y - X @ b
    return b, Cb, float(r @ Ci @ r)


def fit(D, sub, h, form, afree):
    """form 'i' (b), 'ii' (f E), 'iii' (b + c S_COMP); template h (H0 = no template).  Returns dict."""
    Ci = np.linalg.inv(sub.C[h])
    S = sub.S[h][F] if h != "H0" else np.zeros(12)
    cols, names = [], []
    if form in ("i", "iii"):
        cols.append(np.ones(12)); names.append("b")
    if form == "ii":
        cols.append(sub.E[F]); names.append("f")
    if form == "iii":
        cols.append(sub.S["COMP"][F]); names.append("c")
    y = D[F].copy()
    if h != "H0":
        if afree:
            cols.append(S); names.append("A")
        else:
            y = y - S
    X = np.array(cols).T
    b, Cb, c2 = gls(y, X, Ci)
    out = dict(chi2=c2, dof=12 - len(names), par={n_: float(v) for n_, v in zip(names, b)},
               err={n_: float(math.sqrt(Cb[i, i])) for i, n_ in enumerate(names)})
    if "A" in names and "c" in names:
        i, j = names.index("A"), names.index("c")
        out["corr_A_c"] = float(Cb[i, j] / math.sqrt(Cb[i, i] * Cb[j, j]))
    return out


def chi2_skies(skies, sub, h, form, afree):
    return np.array([fit(s - sub.Nm, sub, h, form, afree)["chi2"] for s in skies])


def w1(p, dchi=None):
    if p < 0.003:
        return "FAR FROM THE DATA"
    if p < 0.05:
        return "STRAINED"
    if dchi is None:
        return "AT THE DATA"
    if dchi <= -4:
        return "AT THE DATA, AHEAD OF NO RISE"
    if dchi >= 4:
        return "AT THE DATA, BEHIND NO RISE"
    return "AT THE DATA, LEVEL WITH NO RISE"


def w2(A, sA):
    z0, z1 = A / sA, (A - 1) / sA
    w = "RISE SEEN AT THIS SHAPE" if z0 >= 3 else ("NO RISE SEEN AT THIS SHAPE" if z0 < 2 else "UNDECIDED")
    q = "SIZE AS PREDICTED" if abs(z1) < 2 else ("SIZE BELOW PREDICTION" if z1 <= -2 else "SIZE ABOVE PREDICTION")
    return f"{w}, {q}", z0, z1


def w3(sA):
    return "SEPARABLE FROM COMPANIONS" if sA <= 1 / 3 else ("PARTLY SEPARABLE" if sA <= 0.5 else "NOT SEPARABLE FROM COMPANIONS")


def analyse(sub, foot, forms=("i", "ii", "iii"), cache=None):
    """every template x form x (A fixed, A free) with calibrated p.  cache: calibration chi2 arrays."""
    res = {}
    cal = CAL[sub.sn]
    for form in forms:
        cN = fit(sub.D, sub, "H0", form, False)
        cN_sk = chi2_skies(cal["H0"], sub, "H0", form, False)
        res.setdefault("N", {})[form] = dict(fixed=cN, p_cal=float(np.mean(cN_sk >= cN["chi2"])),
                                             p_asym=float(CHI2.sf(cN["chi2"], cN["dof"])))
        res["N"][form]["word"] = w1(res["N"][form]["p_cal"])
        for key in KEYS[1:]:
            h = TPL[foot][key]
            if form == "iii" and key == "COMP":
                continue
            r_ = {}
            for af in (False, True):
                ff = fit(sub.D, sub, h, form, af)
                sk = chi2_skies(cal[h], sub, h, form, af)
                p = float(np.mean(sk >= ff["chi2"]))
                d_ = dict(fit=ff, p_cal=p, p_asym=float(CHI2.sf(ff["chi2"], ff["dof"])))
                if not af:
                    dchi = ff["chi2"] - cN["chi2"]
                    d_["dchi2_vs_N"] = dchi
                    # calibrated delta chi2 (information)
                    dN_sk = chi2_skies(cal["H0"], sub, h, form, False) - cN_sk
                    dk_sk = sk - chi2_skies(cal[h], sub, "H0", form, False)
                    d_["frac_N_skies_dchi_le_data"] = float(np.mean(dN_sk <= dchi))
                    d_["frac_k_skies_dchi_ge_data"] = float(np.mean(dk_sk >= dchi))
                    d_["word"] = w1(p, dchi)
                else:
                    A, sA = ff["par"]["A"], ff["err"]["A"]
                    d_["word"], d_["z0"], d_["z1"] = w2(A, sA)
                    if form == "iii":
                        d_["sep_word"] = w3(sA)
                r_["fixed" if not af else "free"] = d_
            res.setdefault(key, {})[form] = r_
    return res


def w4(res):
    c2 = {k: (res[k]["i"]["fixed"]["chi2"] if k == "N" else res[k]["i"]["fixed"]["fit"]["chi2"]) for k in KEYS}
    pc = {k: res[k]["i"]["p_cal"] if k == "N" else res[k]["i"]["fixed"]["p_cal"] for k in KEYS}
    ks = sorted(KEYS, key=lambda k: c2[k])
    best = ks[0]
    ok = [k for k in KEYS if pc[k] >= 0.05]
    if not ok:
        return "NO TEMPLATE AT THE DATA", c2, pc
    if pc[best] >= 0.05 and all(c2[k] >= c2[best] + 4 for k in KEYS if k != best):
        return f"PREFERRED SHAPE: {best}", c2, pc
    near = [k for k in ks if pc[k] >= 0.05 and c2[k] < c2[best] + 4]
    if len(near) >= 2:
        return "NOT SEPARATED AMONG {" + ", ".join(near) + "}", c2, pc
    return f"UNDECIDED (best {best}, p_cal {pc[best]:.3f})", c2, pc


def main():
    lines = []
    P = lambda s="": (print(s, flush=True), lines.append(s))
    OUT = {"criteria_commit": "b5e44965e6", "skies_log": LOG}
    P("DR4SR1: rise-with-separation shapes on top of a free baseline (POST HOC on post hoc, information only). " + HDR)
    P(f"  checks from sr1_skies: K1 {LOG['K1']} (max diff {LOG['K1_maxdiff']:.1e}), K2 {LOG['K2']}, K3 {LOG['K3']}, K4 {LOG['K4']}")
    subs = {sn: Sub(sn) for sn in ("all", "clean", "top", "th4")}
    A_ = subs["all"]
    sx1sig = np.array(json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/sx1_results.json")))["measured"]["all"]["sig"], float)
    ratio = np.sqrt(np.diag(A_.Cboot)) / sx1sig[F]
    k5 = bool(np.all((ratio > 1 / 1.5) & (ratio < 1.5)))
    P(f"  K5 bootstrap diagonal / DR4SX1 sigma_b per fit bin: {' '.join(f'{x:.2f}' for x in ratio)} -> {k5}")
    sky_sd = np.nanstd(MAIN["all"]["H0"][:, F], 0, ddof=1)
    P(f"  information: N sky-to-sky SD / bootstrap SD per bin: {' '.join(f'{x:.2f}' for x in sky_sd / np.sqrt(np.diag(A_.Cboot)))}")
    Cb = A_.Cboot; cr = Cb / np.sqrt(np.outer(np.diag(Cb), np.diag(Cb)))
    P(f"  information: largest |off-diagonal correlation| of the bootstrap covariance: {np.max(np.abs(cr - np.eye(12))):.3f}")
    checks = dict(K1=LOG["K1"], K2=LOG["K2"], K3=LOG["K3"], K4=LOG["K4"], K5=k5)
    OUT["checks"] = checks
    if not all(checks.values()):
        json.dump(OUT, open(os.path.join(HERE, "sr1_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "sr1_results.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("a check failed: stopping before words")
    # ---------------- per-bin table
    P("")
    P("Per bin (sample U): Delta = measured r_b - Newton (mean of 64 skies); template shapes S = template - Newton (r_b units)")
    hs = ["TP6_canonical", "TP0_canonical", "TP6_alt", "T_canonical", "T_alt", "G018t", "G018r", "S8lo", "S8hi", "H2_canonical", "H2_alt", "COMP", "H0_flat"]
    P("  bin kAU     | Delta +- sqrt(Cboot)  | " + " | ".join(f"{h[:10]:>10s}" for h in hs))
    for j in range(15):
        e = math.sqrt(A_.Cboot[j, j]) if j < 12 else float("nan")
        tag = "" if j < 12 else " (info)"
        P(f"  {EDGES[j]:5.2f}-{EDGES[j + 1]:6.2f} | {A_.D[j]:+.4f} +- {e:.4f}{tag:7s} | " + " | ".join(f"{A_.S[h][j]:+10.4f}" for h in hs))
    OUT["table"] = dict(Delta=A_.D.tolist(), Nmean=A_.Nm.tolist(), shapes={h: A_.S[h].tolist() for h in A_.S},
                        Cboot=A_.Cboot.tolist(), C={h: A_.C[h].tolist() for h in A_.C})
    # ---------------- main analysis
    res = {f: analyse(A_, f) for f in FOOTS}
    OUT["fits_all"] = res
    for f in FOOTS:
        P("")
        P(f"=== {f} footing (a0 {'9.36e-11' if f == 'canonical' else '1.13e-10'}) ===")
        for form in ("i", "ii", "iii"):
            nm = {"i": "(i) flat offset b", "ii": "(ii) eccentricity mix f", "iii": "(iii) flat offset b + COMP amplitude c"}[form]
            N_ = res[f]["N"][form]
            P(f" form {nm}:  N: chi2 {N_['fixed']['chi2']:.2f} / {N_['fixed']['dof']} dof, p_cal {N_['p_cal']:.3f} (asym {N_['p_asym']:.3f}), "
              f"{N_['fixed']['par']} -> {N_['word']}")
            for key in KEYS[1:]:
                if key not in res[f] or form not in res[f][key]:
                    continue
                x = res[f][key][form]
                fx, fr = x["fixed"], x["free"]
                ex = f"; corr(A,c) {fr['fit']['corr_A_c']:+.2f}, c {fr['fit']['par']['c']:+.2f} -> {fr['sep_word']}" if form == "iii" else ""
                bpar = {k: round(v, 4) for k, v in fx["fit"]["par"].items()}
                P(f"   {key:5s} A=1: chi2 {fx['fit']['chi2']:6.2f}/{fx['fit']['dof']} dchi2 {fx['dchi2_vs_N']:+6.2f} p_cal {fx['p_cal']:.3f} "
                  f"(asym {fx['p_asym']:.3f}) base {bpar} -> {fx['word']}")
                P(f"         A free: A {fr['fit']['par']['A']:+.2f} +- {fr['fit']['err']['A']:.2f} (z0 {fr['z0']:+.1f}, z1 {fr['z1']:+.1f}), chi2 "
                  f"{fr['fit']['chi2']:.2f}/{fr['fit']['dof']}, p_cal {fr['p_cal']:.3f} -> {fr['word']}{ex}")
                if form == "i":
                    P(f"         calibrated dchi2: N skies with dchi2 <= data {fx['frac_N_skies_dchi_le_data']:.3f}; "
                      f"{key} skies with dchi2 >= data {fx['frac_k_skies_dchi_ge_data']:.3f}")
        # N under (iii)
        P(f"   N under (iii): b {res[f]['N']['iii']['fixed']['par']['b']:+.4f} +- {res[f]['N']['iii']['fixed']['err']['b']:.4f}, "
          f"c {res[f]['N']['iii']['fixed']['par']['c']:+.2f} +- {res[f]['N']['iii']['fixed']['err']['c']:.2f}")
    # ---------------- twins
    P("")
    P("Twins (20 skies each, seeds 20261209900 + k)")
    tw = {}
    # pre-computed calibration arrays for p_cal on the twins (form (i))
    calc = {}
    for f in FOOTS:
        for key in KEYS:
            h = TPL[f][key]
            if h not in calc:
                calc[h] = chi2_skies(CAL["all"][h], A_, h, "i", False)
    calN = calc["H0"]
    calNshift = calN

    def w1sky(Dsky, f, key):
        h = TPL[f][key]
        c2 = fit(Dsky, A_, h, "i", False)["chi2"]
        return c2, float(np.mean(calc[h] >= c2))
    # TWa, TWb
    for t in ("TWa", "TWb"):
        As, sAs, words_, bN = [], [], [], []
        for s in TW["all"][t]:
            Ds = s - A_.Nm
            ff = fit(Ds, A_, "G018t", "i", True)
            As.append(ff["par"]["A"]); sAs.append(ff["err"]["A"]); words_.append(w2(ff["par"]["A"], ff["err"]["A"])[0])
            bN.append(fit(Ds, A_, "H0", "i", False)["par"]["b"])
        As, sAs = np.array(As), np.array(sAs)
        tw[t] = dict(A=As.tolist(), sA=sAs.tolist(), words=words_, bN=bN)
    a = tw["TWa"]; A1 = np.array(a["A"]); s1 = np.array(a["sA"])
    tw["TWa"]["pass"] = bool(abs(A1.mean() - 1) < 0.20 and np.sum(np.abs(A1 - 1) < 2 * s1) >= 16)
    b = tw["TWb"]; A2 = np.array(b["A"])
    nno = sum(w.startswith("NO RISE SEEN") for w in b["words"])
    tw["TWb"]["pass"] = bool(nno >= 16 and abs(A2.mean()) < 0.20)
    P(f"  TWa planted G018t x 1.038: mean A {A1.mean():+.3f} (SD {A1.std(ddof=1):.3f}, median sigma_A {np.median(s1):.3f}); "
      f"|A-1|<2 sigma in {int(np.sum(np.abs(A1 - 1) < 2 * s1))}/20 -> {'PASS' if tw['TWa']['pass'] else 'FAIL'}")
    P(f"  TWb planted N x 1.038: mean A {A2.mean():+.3f} (SD {A2.std(ddof=1):.3f}); NO RISE SEEN in {nno}/20; N's b mean "
      f"{np.mean(b['bN']):+.4f} (planted scale 0.038) -> {'PASS' if tw['TWb']['pass'] else 'FAIL'}")
    # TWc
    nC, nNstr, nslight, slight_who = 0, 0, 0, []
    for s in TW["all"]["COMP"]:
        Ds = s - A_.Nm
        c2N, pN = w1sky(Ds, "canonical", "N")
        _, pC = w1sky(Ds, "canonical", "COMP")
        nC += pC >= 0.05
        nNstr += pN < 0.05
        hit = []
        for f in FOOTS:
            for key in SLIGHT:
                c2k, pk = w1sky(Ds, f, key)
                if pk >= 0.05 and c2k - c2N <= -4:
                    hit.append(f"{key}_{f}")
        nslight += bool(hit); slight_who.append(hit)
    tw["TWc"] = dict(n_comp_at_data=int(nC), n_N_strained_or_far=int(nNstr), n_reads_slight_boost=int(nslight), who=slight_who,
                     pass_=bool(nC >= 16 and nNstr >= 10))
    P(f"  TWc planted COMP: COMP p_cal >= 0.05 in {nC}/20; N STRAINED or FAR in {nNstr}/20 -> {'PASS' if tw['TWc']['pass_'] else 'FAIL'}; "
      f"reads as a slight boost (some slight template AHEAD OF NO RISE) in {nslight}/20")
    # TWd
    nlow = 0
    sh = 5 * math.sqrt(A_.C["H0"][7, 7])
    for s in TW["all"]["TWb"]:
        Ds = s - A_.Nm
        Ds = Ds.copy(); Ds[7] += sh
        c2 = fit(Ds, A_, "H0", "i", False)["chi2"]
        nlow += float(np.mean(calNshift >= c2)) < 0.01
    tw["TWd"] = dict(n_p_below_001=int(nlow), shift=sh, pass_=bool(nlow >= 18))
    P(f"  TWd TWb skies with the 5-7 kAU bin raised by 5 sigma ({sh:.4f}): N p_cal < 0.01 in {nlow}/20 -> {'PASS' if tw['TWd']['pass_'] else 'FAIL'}")
    OUT["twins"] = tw
    okW2 = tw["TWa"]["pass"] and tw["TWb"]["pass"]
    okW3 = tw["TWc"]["pass_"]
    okW1 = tw["TWd"]["pass_"]
    # ---------------- words
    P("")
    P("WORDS (form (i) headline; POST HOC on post hoc, no evidential weight)")
    words = {}
    for f in FOOTS:
        words[f] = {}
        r = res[f]
        for key in KEYS:
            if key == "N":
                w_1 = r["N"]["i"]["word"]
                words[f][key] = dict(W1=w_1 if okW1 else f"NO WORD (twin failed); the rule alone gives {w_1}")
                P(f"  {f:9s} {key:5s} W1 {words[f][key]['W1']}")
                continue
            x = r[key]
            w_1 = x["i"]["fixed"]["word"]; w_2 = x["i"]["free"]["word"]
            w_3 = x["iii"]["free"]["sep_word"] if "iii" in x else "n/a"
            d = dict(W1=w_1 if okW1 else f"NO WORD (twin failed); the rule alone gives {w_1}",
                     W2=w_2 if okW2 else f"NO WORD (twin failed); the rule alone gives {w_2}",
                     W3=(w_3 if okW3 else f"NO WORD (twin failed); the rule alone gives {w_3}") if w_3 != "n/a" else "n/a")
            words[f][key] = d
            P(f"  {f:9s} {key:5s} W1 {d['W1']} | W2 {d['W2']} | W3 {d['W3']}")
        w_4, c2, pc = w4(r)
        words[f]["W4"] = w_4 if okW1 else f"NO WORD (twin failed); the rule alone gives {w_4}"
        P(f"  {f:9s} W4 {words[f]['W4']}")
        P("            chi2 (form i, A=1): " + ", ".join(f"{k} {c2[k]:.1f} (p {pc[k]:.3f})" for k in sorted(KEYS, key=lambda k: c2[k])))
    OUT["words"] = words
    # ---------------- information subsets
    P("")
    P("Information rows (no words): forms (i) and (iii), A = 1 and A free, calibrated p on each subset's own skies")
    info = {}
    for sn, lab in (("clean", "RUWE cleanest third"), ("top", "RUWE top third"), ("th4", "theta >= 4 arcsec")):
        sb = subs[sn]
        info[sn] = {f: analyse(sb, f, forms=("i", "iii")) for f in FOOTS}
        P(f"  {lab}: Delta per fit bin " + " ".join(f"{v:+.3f}" for v in sb.D[F]))
        for f in FOOTS:
            rr = info[sn][f]
            parts = [f"N {rr['N']['i']['fixed']['chi2']:.1f} (p {rr['N']['i']['p_cal']:.2f}, b {rr['N']['i']['fixed']['par']['b']:+.3f})"]
            for key in KEYS[1:]:
                x = rr[key]["i"]
                parts.append(f"{key} {x['fixed']['fit']['chi2']:.1f} (p {x['fixed']['p_cal']:.2f}; A {x['free']['fit']['par']['A']:+.2f}+-{x['free']['fit']['err']['A']:.2f})")
            P(f"    {f}: form (i) chi2 A=1: " + "; ".join(parts))
            p3 = []
            for key in KEYS[1:]:
                if key == "COMP":
                    continue
                x = rr[key]["iii"]["free"]
                p3.append(f"{key} A {x['fit']['par']['A']:+.2f}+-{x['fit']['err']['A']:.2f}")
            P(f"    {f}: form (iii) A free: " + "; ".join(p3))
    OUT["info"] = info
    P("")
    P("Bins 30-100 kAU (information only, never fitted): Delta " + " ".join(f"{A_.D[j]:+.3f}" for j in (12, 13, 14)))
    P(HDR)
    json.dump(OUT, open(os.path.join(HERE, "sr1_results.json"), "w"), indent=1,
              default=lambda o: o.tolist() if isinstance(o, np.ndarray) else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "sr1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
