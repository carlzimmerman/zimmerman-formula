#!/usr/bin/env python3
"""DR4SC1 analysis (FROZEN_CRITERIA.md sections 1, 2, 4, 5, 6): shares of the observed extra variance explained by each
(estimator, truth) pair, words per footing, information tables, twins.  Reads sc1_data_fits.json and the mock part files.
  python3 -I -B sc1_analyse.py <parts_dir>
POST HOC, information only; changes no registered word.  Writes sc1_analysis.out and sc1_result.json in this folder.
kappa = 1/2 FITTED (the fit's normalisation is a different quantity); footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glob, json, math
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FOOTS = ("canonical", "alt")
DN = ["D_0_125", "D_125_190", "D_190_250", "D_250_310", "D_310_375", "D_375_440", "D_440_500"]
GN = ["G_0", "G_1", "G_2"]
FAM = {"D": DN, "G": GN}
ESTS = ("F", "K", "W", "KW")
TRUTHS = ("H0", "TP6", "T", "C", "HI")
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out a theory."
L = []


def P(s=""):
    print(s, flush=True); L.append(s)


def hname(X, f):
    return X if X in ("H0", "C", "HI") else f"{X}_{f}"


def tau2_of(r, s):
    r, s = np.asarray(r, float), np.asarray(s, float)
    w = 1 / s ** 2; mu = np.sum(w * r) / np.sum(w)
    Q = float(np.sum(w * (r - mu) ** 2)); dof = len(r) - 1
    S1, S2 = np.sum(w), np.sum(w ** 2)
    return dict(tau2=float((Q - dof) / (S1 - S2 / S1)), Q=Q, dof=dof, p=float(stats.chi2.sf(Q, dof)))


def main():
    pdir = sys.argv[1]
    D = json.load(open(os.path.join(HERE, "sc1_data_fits.json")))
    parts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(pdir, "k*.json")))]
    NR = len(parts)
    P("DR4SC1 between-sample scatter: analysis (POST HOC, information only; changes no registered word). " + HDR)
    P(f"mock skies R = {NR}; families D (7 distance slices) and G (3 terciles of the fainter star's G); K0 {D['K0']}")
    out = {"R": NR, "K0": D["K0"]}

    def arr(hyp, sn, f, E, j=0):
        a = []
        for p in parts:
            try:
                a.append(p[hyp][sn][f][E][j])
            except (KeyError, IndexError):
                a.append(np.nan)
        return np.array(a, float)

    def dat(sn, f, E, j=0):
        return D["fits"][sn][f][E][j]

    def ms(E, X, sn, f, drop=None):
        g = arr(hname(X, f), sn, f, E)
        if drop is not None:
            g = np.delete(g, drop)
        return float(np.nanmean(g)), float(np.nanstd(g, ddof=1))

    # ------------------------------------------------ data tau2 per (E, X), shares, errors
    MS = {}
    for f in FOOTS:
        for E in ESTS:
            for X in TRUTHS:
                for sn in DN + GN:
                    MS[(E, X, sn, f)] = ms(E, X, sn, f)

    def data_tau(E, X, F, f, msd=None):
        msd = MS if msd is None else msd
        r = [dat(sn, f, E) - msd[(E, X, sn, f)][0] for sn in FAM[F]]
        s = [max(dat(sn, f, E, 1), msd[(E, X, sn, f)][1]) for sn in FAM[F]]
        return tau2_of(r, s)

    def pseudo_tau(E, X, F, f, j, refX=None):
        """sky j of truth X as pseudo-data with estimator E, against leave-one-out m, s of truth refX (default X)."""
        refX = X if refX is None else refX
        same = refX == X
        r, s = [], []
        for sn in FAM[F]:
            g = arr(hname(X, f), sn, f, E); sf = arr(hname(X, f), sn, f, E, 1)
            gr = arr(hname(refX, f), sn, f, E)
            if same:
                gr = np.delete(gr, j)
            m_, s_ = np.nanmean(gr), np.nanstd(gr, ddof=1)
            r.append(g[j] - m_); s.append(max(sf[j], s_))
        if not np.all(np.isfinite(r)) or not np.all(np.isfinite(s)):
            return None
        return tau2_of(r, s)

    rng = np.random.default_rng(20261231)
    BOOT = [rng.integers(0, NR, NR) for _ in range(200)]
    SH = {}
    P("\n[1] observed extra variance tau2_obs = tau2(F, H0) (untruncated DL moment; DR4UG1's sigma rule)")
    for f in FOOTS:
        for F in FAM:
            t = data_tau("F", "H0", F, f)
            P(f"  {f:9s} {F}: Q {t['Q']:.1f} / {t['dof']} (p {t['p']:.4f}); tau2_obs {t['tau2']:+.5f} (tau {math.sqrt(max(t['tau2'], 0)):.4f})")
            out.setdefault("tau_obs", {})[f"{F}_{f}"] = t
    P("\n[2] share of tau2_obs explained by each (estimator, truth) pair: share = 1 - tau2(E,X) / tau2_obs +- sigma_share "
      "[a = pseudo-data noise, b = sky bootstrap]; p_X = P(Q of an X sky against Newton references >= data Q)")
    for f in FOOTS:
        for F in FAM:
            t_obs = out["tau_obs"][f"{F}_{f}"]["tau2"]
            Qd = out["tau_obs"][f"{F}_{f}"]["Q"]
            P(f"\n  {f} / family {F} (tau2_obs {t_obs:+.5f})")
            P("    E  | X   | tau2(E,X) | share +- err | (a, b) | residual p | p_X")
            for E in ESTS:
                for X in TRUTHS:
                    t = data_tau(E, X, F, f)
                    ps = [pseudo_tau(E, X, F, f, j) for j in range(NR)]
                    a = float(np.std([q["tau2"] for q in ps if q is not None], ddof=1))
                    bs = []
                    for ix in BOOT:
                        msb = {}
                        for sn in FAM[F]:
                            g = arr(hname(X, f), sn, f, E)[ix]
                            msb[(E, X, sn, f)] = (float(np.nanmean(g)), float(np.nanstd(g, ddof=1)))
                        bs.append(data_tau(E, X, F, f, msb)["tau2"])
                    b = float(np.std(bs, ddof=1))
                    pX = None
                    if E == "F":
                        qs = [pseudo_tau("F", X, F, f, j, refX="H0") if X != "H0" else ps[j] for j in range(NR)]
                        pX = float(np.mean([q["Q"] >= Qd for q in qs if q is not None]))
                    if t_obs > 0:
                        sh = 1 - t["tau2"] / t_obs; er = math.hypot(a, b) / t_obs
                    else:
                        sh, er = float("nan"), float("nan")
                    SH[(E, X, F, f)] = dict(tau2=t["tau2"], share=sh, err=er, a=a, b=b, p=t["p"], pX=pX)
                    P(f"    {E:2s} | {X:3s} | {t['tau2']:+.5f} | {sh:+.2f} +- {er:.2f} | ({a:.5f}, {b:.5f}) | {t['p']:.3f} | "
                      + ("-" if pX is None else f"{pX:.3f}"))
    out["shares"] = {f"{E}|{X}|{F}|{f}": v for (E, X, F, f), v in SH.items()}

    # ------------------------------------------------ twins
    P("\n[6] twins (pseudo-data = mock skies)")
    TW = {}
    for f in FOOTS:
        tw = {}
        # TW-A
        okA = True; rows = []
        for F in FAM:
            t_obs = out["tau_obs"][f"{F}_{f}"]["tau2"]
            ps = [pseudo_tau("F", "H0", F, f, j) for j in range(NR)]
            fr = float(np.mean([q["p"] < 0.05 for q in ps])); mt = float(np.mean([q["tau2"] for q in ps]))
            # information: sigma_fit alone
            fr2 = []
            for j in range(NR):
                r, s = [], []
                for sn in FAM[F]:
                    g = np.delete(arr("H0", sn, f, "F"), j)
                    r.append(arr("H0", sn, f, "F")[j] - np.nanmean(g)); s.append(arr("H0", sn, f, "F", 1)[j])
                fr2.append(tau2_of(r, s)["p"] < 0.05)
            ok = fr <= 0.10 and abs(mt) <= 0.25 * abs(t_obs)
            okA &= ok
            rows.append(dict(family=F, frac_p05=fr, mean_tau2=mt, bound=0.25 * abs(t_obs), frac_p05_sigmafit_only=float(np.mean(fr2)), ok=bool(ok)))
            P(f"  {f} TW-A {F}: p < 0.05 in {fr:.3f} of Newton skies; mean tau2 {mt:+.5f} (bound {0.25 * abs(t_obs):.5f}); "
              f"with sigma_fit alone p < 0.05 in {np.mean(fr2):.3f} -> {'PASS' if ok else 'FAIL'}")
        tw["TW-A"] = dict(rows=rows, PASS=bool(okA))
        # TW-B
        hyp = f"DSYS_{f}"
        frp, shD, shT = [], [], []
        for j in range(NR):
            q0 = pseudo_tau("F", "DSYS", "D", f, j, refX="H0")
            if q0 is None:
                continue
            frp.append(q0["p"] < 0.05)
            qd = pseudo_tau("F", "DSYS", "D", f, j)
            qt = pseudo_tau("F", "DSYS", "D", f, j, refX="TP6")
            if q0["tau2"] > 0:
                shD.append(1 - qd["tau2"] / q0["tau2"]); shT.append(1 - qt["tau2"] / q0["tau2"])
        okB = np.mean(frp) >= 0.80 and np.median(shD) >= 2 / 3 and np.median(shT) <= 1 / 3
        tw["TW-B"] = dict(frac_p05=float(np.mean(frp)), median_share_DSYS=float(np.median(shD)), median_share_TP6=float(np.median(shT)),
                          n_pos=len(shD), PASS=bool(okB))
        P(f"  {f} TW-B planted distance systematic: D family p < 0.05 in {np.mean(frp):.3f}; median share(F,DSYS) {np.median(shD):+.2f}; "
          f"median share(F,TP6) {np.median(shT):+.2f} ({len(shD)} skies with tau2 > 0) -> {'PASS' if okB else 'FAIL'}")
        # TW-C
        hits, z3 = [], []
        for j in range(NR):
            dd, ss = [], []
            for sn in DN:
                m_, s_ = MS[("F", "H0", sn, f)]
                dd.append(arr(f"MUT_{f}", sn, f, "F")[j] - m_); ss.append(max(arr(f"MUT_{f}", sn, f, "F", 1)[j], s_))
            zs = []
            for i in range(7):
                o = [x for x in range(7) if x != i]
                w = 1 / np.array([ss[x] for x in o]) ** 2
                mo = np.sum(w * np.array([dd[x] for x in o])) / np.sum(w); eo = 1 / math.sqrt(np.sum(w))
                zs.append((dd[i] - mo) / math.hypot(ss[i], eo))
            z3.append(zs[3]); hits.append(zs[3] >= 3 and int(np.argmax(zs)) == 3)
        okC = np.mean(hits) >= 0.80
        tw["TW-C"] = dict(frac_caught=float(np.mean(hits)), mean_z=float(np.mean(z3)), PASS=bool(okC))
        P(f"  {f} TW-C mutated 250-310 pc slice: caught in {np.mean(hits):.3f} (mean z {np.mean(z3):+.2f}) -> {'PASS' if okC else 'FAIL'}")
        sp = D.get("second_path", {})
        tw["second_path"] = sp.get("PASS")
        P(f"  {f} second path (CLI): " + ("not run" if sp.get("PASS") is None else ("PASS" if sp["PASS"] else "FAIL")))
        TW[f] = tw
    out["twins"] = TW

    # ------------------------------------------------ words
    P("\n[5] words (point shares; both families must reach the threshold)")
    WORDS = {}
    for f in FOOTS:
        def both(E, X, thr):
            return all(SH[(E, X, F, f)]["share"] >= thr for F in FAM)
        singles = {
            "estimator (a) TP6": ("F", "TP6"), "estimator (a) T": ("F", "T"), "estimator (b) normalisation fixed": ("K", "H0"),
            "companions C": ("F", "C"), "companions HI": ("F", "HI"), "composition": ("W", "H0")}
        q = [k for k, (E, X) in singles.items() if both(E, X, 2 / 3)]
        words = []
        if any(k.startswith("estimator") for k in q):
            words.append("SCATTER EXPLAINED BY THE ESTIMATOR")
        if any(k.startswith("companions") for k in q):
            words.append("SCATTER EXPLAINED BY COMPANIONS")
        if "composition" in q:
            words.append("SCATTER EXPLAINED BY COMPOSITION")
        best = max(((E, X) for E in ESTS for X in TRUTHS), key=lambda ex: min(SH[(ex[0], ex[1], F, f)]["share"] for F in FAM))
        bmin = min(SH[(best[0], best[1], F, f)]["share"] for F in FAM)
        if not words:
            words = ["SCATTER PARTLY EXPLAINED"] if bmin >= 0.5 else ["SCATTER NOT EXPLAINED"]
        twin_ok = TW[f]["TW-A"]["PASS"] and TW[f]["TW-B"]["PASS"] and TW[f]["TW-C"]["PASS"] and TW[f]["second_path"] is not False
        final = " + ".join(words) if twin_ok else "NO WORD (twin failed)"
        WORDS[f] = dict(rule=words, final=final, qualifying=q, best_pair=list(best), best_min_share=bmin, twins_ok=bool(twin_ok))
        P(f"  {f}: rule -> {' + '.join(words)}; twins {'all PASS' if twin_ok else 'FAILED'} -> **{final}**; best pair {best} "
          f"(smaller of the two family shares {bmin:+.2f})")
        for k, (E, X) in singles.items():
            P(f"    {k:36s} D {SH[(E, X, 'D', f)]['share']:+.2f} +- {SH[(E, X, 'D', f)]['err']:.2f} | "
              f"G {SH[(E, X, 'G', f)]['share']:+.2f} +- {SH[(E, X, 'G', f)]['err']:.2f}")
    out["words"] = WORDS

    # ------------------------------------------------ information: sigma_fit honesty
    P("\n[4a] sigma_fit honesty on mock skies: subset | N | SD(g)/median(sigma_fit) | P(|g-m|/sigma_fit>2) | floor/ceiling | fallback | "
      "SD(k_fit) | corr(g, k_fit)")
    names = list(parts[0]["H0"].keys()); names = [n for n in names if n != "_info"]
    HON = {}
    for f in FOOTS:
        for X in ("H0", "TP6"):
            hyp = hname(X, f)
            P(f"  {f} / {X}")
            groups = [("U", ["U"])] + [(n, [n]) for n in DN + GN] + [(f"R{s}", [f"R{s}_{j}" for j in range(3)]) for s in (1000, 2000, 3000)]
            for lab, ns in groups:
                rat, out2, fl, fb, sdk, cor = [], [], [], [], [], []
                for sn in ns:
                    g = arr(hyp, sn, f, "F"); s = arr(hyp, sn, f, "F", 1); k = arr(hyp, sn, f, "F", 2); b = arr(hyp, sn, f, "F", 3)
                    rat.append(np.std(g, ddof=1) / np.median(s))
                    out2.append(np.mean(np.abs(g - np.mean(g)) / s > 2))
                    fl.append(np.mean((g <= 0.9001) | (g >= 1.4999))); fb.append(np.mean(b > 0))
                    sdk.append(np.std(k, ddof=1)); cor.append(np.corrcoef(g, k)[0, 1])
                n = int(sum(1 for _ in ns))
                HON[f"{f}|{X}|{lab}"] = dict(ratio=float(np.mean(rat)), frac_out2=float(np.mean(out2)), floor_ceiling=float(np.mean(fl)),
                                            fallback=float(np.mean(fb)), sd_k=float(np.mean(sdk)), corr_gk=float(np.mean(cor)))
                h = HON[f"{f}|{X}|{lab}"]
                P(f"    {lab:10s} ratio {h['ratio']:.2f}  out>2sig {h['frac_out2']:.3f}  floor/ceil {h['floor_ceiling']:.3f}  "
                  f"fallback {h['fallback']:.3f}  SD(k_fit) {h['sd_k']:.4f}  corr {h['corr_gk']:+.2f}")
    out["honesty"] = HON

    # ------------------------------------------------ information: the data per subset and companion patterns
    P("\n[4b] data per subset: F gamma (k_fit) and minus own H0 reference | K | W | C - H0 and HI - H0 model shifts (F)")
    DT = {}
    for f in FOOTS:
        P(f"  {f}: k_fit(U) = {dat('U', f, 'F', 2):.4f}")
        for F in FAM:
            ks, gs = [], []
            for sn in FAM[F]:
                row = {E: [dat(sn, f, E), dat(sn, f, E) - MS[(E, 'H0', sn, f)][0]] for E in ESTS}
                row["k_fit"] = dat(sn, f, "F", 2)
                row["C_shift"] = MS[("F", "C", sn, f)][0] - MS[("F", "H0", sn, f)][0]
                row["HI_shift"] = MS[("F", "HI", sn, f)][0] - MS[("F", "H0", sn, f)][0]
                row["k_fit_H0_mean"] = float(np.nanmean(arr("H0", sn, f, "F", 2)))
                row["k_fit_C_mean"] = float(np.nanmean(arr("C", sn, f, "F", 2)))
                DT[f"{sn}|{f}"] = row
                ks.append(row["k_fit"]); gs.append(row["F"][1])
                P(f"    {sn:10s} F {row['F'][0]:.4f} ({row['F'][1]:+.3f}; k_fit {row['k_fit']:.4f}, Newton-mock mean {row['k_fit_H0_mean']:.4f}, "
                  f"C-mock mean {row['k_fit_C_mean']:.4f}) | K {row['K'][0]:.4f} ({row['K'][1]:+.3f}) | W {row['W'][0]:.4f} ({row['W'][1]:+.3f}) | "
                  f"KW ({row['KW'][1]:+.3f}) | C {row['C_shift']:+.3f} HI {row['HI_shift']:+.3f}")
            c = float(np.corrcoef(gs, ks)[0, 1])
            DT[f"corr_{F}|{f}"] = c
            P(f"    corr(Delta, k_fit) across family {F}: {c:+.2f}")
    out["data_rows"] = DT

    # ------------------------------------------------ information: combined error after a candidate (DR4UG1 sky regions)
    ug = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4UG1_combined_gamma_empirical_error/ug1_result.json")))
    P("\n[4c] DR4UG1 headline (iv) recomputed with tau_emp replaced by the largest residual family tau after a pair (information; "
      "no reference shift unless a candidate qualifies)")
    CE = {}
    for f in FOOTS:
        dS = np.array([ug["subsets"][f"S_{r}"][f]["delta"] for r in range(8)]); sS = np.array([ug["subsets"][f"S_{r}"][f]["sigma"] for r in range(8)])
        for lab, (E, X) in (("none (tau_emp of DR4UG1)", (None, None)), ("best pair", tuple(WORDS[f]["best_pair"])),
                            ("composition", ("W", "H0")), ("normalisation fixed", ("K", "H0")), ("companions C", ("F", "C"))):
            if E is None:
                t2 = ug["tau_emp"][f] ** 2
            else:
                t2 = max(0.0, max(SH[(E, X, F, f)]["tau2"] for F in FAM))
            w = 1 / (sS ** 2 + t2); mu = float(np.sum(w * dS) / np.sum(w)); e = float(1 / math.sqrt(np.sum(w)))
            CE[f"{f}|{lab}"] = dict(tau=math.sqrt(t2), delta=mu, err=e)
            P(f"  {f:9s} {lab:26s} tau {math.sqrt(t2):.4f} -> Delta {mu:+.4f} +- {e:.4f} ({mu / e:+.2f} sigma from companion-free Newton mocks)")
    out["combined_error"] = CE
    json.dump(out, open(os.path.join(HERE, "sc1_result.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "sc1_analysis.out"), "w").write("\n".join(L) + "\n")
    P("\nDone. " + HDR)


if __name__ == "__main__":
    main()
