#!/usr/bin/env python3
"""OORT1 step C: predictions per model, power forecast on mock catalogues, twins.
Reads runs/*.npz (templates); writes oort1_forecast.json and prints compact tables."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_common as C
import oort1_stats as S

NMOCK = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
rng = np.random.default_rng(20261203)
R = lambda f: os.path.join(HERE, "runs", f)

T = {}
for name, f in [("newton", "tpl_newton.npz"), ("newton_rho008", "tpl_newton_rho008.npz"),
                ("newton_rho012", "tpl_newton_rho012.npz"), ("formb", "tpl_formb_canonical.npz"),
                ("U_can", "tpl_unscreened_canonical.npz"), ("U_alt", "tpl_unscreened_alt.npz"),
                ("U_can_flip", "tpl_unscreened_canonical_flip.npz"), ("U_can_outer", "tpl_unscreened_canonical_outer.npz"),
                ("S_can", "tpl_slight_canonical.npz"), ("S_alt", "tpl_slight_alt.npz"),
                ("fwd_newton", "fwd_newton.npz"), ("fwd_U_can", "fwd_unscreened_canonical.npz"),
                ("fwd_U_alt", "fwd_unscreened_alt.npz"), ("fwd_S_can", "fwd_slight_canonical.npz"),
                ("fwd_S_alt", "fwd_slight_alt.npz")]:
    if os.path.exists(R(f)):
        T[name] = S.load_template(R(f), name)

out = {"templates": {}, "forecast": {}, "twins": {}, "confounders": {}}
# ---- A: predicted patterns (no selection, isotropic-sky reference 2/3 for both indices)
print("A. predicted aphelion patterns of dynamically new comets (weighted template means)")
print(f"{'template':14s} {'neff':>7s} {'<|sin2b|>':>10s} {'<|sin2thGC|>':>13s} {'V(no sel)':>10s} {'G(no sel)':>10s}")
for k, t in T.items():
    mb = float(np.sum(t.w * S.fb(t.aph)))
    mg = float(np.sum(t.w * S.fg(t.aph)))
    lam, sb = S.ecl_lam_sb(t.aph)
    V0 = float(np.sum(t.w * (S.fb(t.aph) - S.eiso_b(sb))))
    G0 = float(np.sum(t.w * (S.fg(t.aph) - S.eiso_g(sb))))
    # sky pattern in Galactic latitude: 6 bins of |sin b|, ratio to isotropic
    hb = np.histogram(np.abs(t.aph[:, 2]), bins=6, range=(0, 1), weights=t.w)[0] * 6
    # and in angle from the Galactic-centre axis (|cos theta_GC|)
    hg = np.histogram(np.abs(t.aph[:, 0]), bins=6, range=(0, 1), weights=t.w)[0] * 6
    out["templates"][k] = dict(neff=t.neff, mean_abs_sin2b=mb, mean_abs_sin2thGC=mg, V_nosel=V0, G_nosel=G0,
                               sinb_profile=hb.round(3).tolist(), cosGC_profile=hg.round(3).tolist())
    print(f"{k:14s} {t.neff:7.0f} {mb:10.4f} {mg:13.4f} {V0:+10.4f} {G0:+10.4f}  |sin b| bins {np.round(hb,2)}  |cos thGC| bins {np.round(hg,2)}")


def run_mocks(src, N, nm, c=0.0, strength=1.0, plane_avoid=0.0, gc_frac=0.0, refs=("U_can", "U_alt")):
    res = {r: [] for r in refs}
    Vs = []
    for _ in range(nm):
        a = S.mock(T[src], N, rng, c=c, strength=strength, plane_avoid=plane_avoid, gc_frac=gc_frac, gc_pole=(135.0, 30.0))
        V, s_iso, s_emp = S.V_stat(a)
        VN = S.V_pred(T["newton"], a)
        Vs.append(V)
        for r in refs:
            VU = S.V_pred(T[r], a)
            res[r].append(S.word(V, s_emp, VN, VU))
    return res, np.array(Vs)


WORDS = ["ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW", "NO ANISOTROPY BEYOND THE NEWTONIAN TIDE",
         "UNSCREENED-LAW SIZE DISFAVOURED", "UNDECIDED"]
ABBR = {"ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW": "AP", "NO ANISOTROPY BEYOND THE NEWTONIAN TIDE": "NN",
        "UNSCREENED-LAW SIZE DISFAVOURED": "SD", "UNDECIDED": "UD"}

print("\nC. power forecast (mocks: template + selection; contamination c by isotropic comets)")
print("   seen2/seen3 = fraction with V at least 2/3 sigma below the Newton band floor (1 - C_MAX) V_N")
print("   NN-ok = fraction with V at least 3 sigma above the unscreened prediction; words AP/NN/SD/UD")
cases = [("U_can", 0.0), ("U_alt", 0.0), ("U_can", 0.3), ("U_can_flip", 0.0), ("U_can_outer", 0.0),
         ("S_can", 0.0), ("S_alt", 0.0), ("fwd_U_can", 0.0), ("fwd_U_alt", 0.0), ("fwd_S_can", 0.0),
         ("newton", 0.0), ("newton", 0.3), ("newton", 0.4), ("formb", 0.0), ("newton_rho008", 0.2),
         ("newton_rho012", 0.2), ("fwd_newton", 0.2)]
for N in (100, 300, 1000):
    nm = NMOCK if N <= 300 else max(200, NMOCK // 2)
    for src, c in cases:
        if src not in T:
            continue
        ref = "U_alt" if src.endswith("alt") else "U_can"
        res, Vs = run_mocks(src, N, nm, c=c, refs=(ref,))
        w = res[ref]
        dNlo = np.array([x[2] for x in w]); dU = np.array([x[1] for x in w])
        wc = {ABBR[k]: float(np.mean([x[0] == k for x in w])) for k in WORDS}
        rec = dict(N=N, c=c, ref=ref, nmock=nm, V_mean=float(Vs.mean()), V_sd=float(Vs.std()),
                   seen2=float(np.mean(dNlo <= -2)), seen3=float(np.mean(dNlo <= -3)),
                   Uexcl3=float(np.mean(np.abs(dU) >= 3)), words=wc)
        out["forecast"][f"{src}|c={c}|N={N}"] = rec
        print(f"N={N:5d} {src:14s} c={c:.1f} ref={ref:6s} V={Vs.mean():+.4f}+-{Vs.std():.4f} "
              f"seen2={rec['seen2']:.2f} seen3={rec['seen3']:.2f} |dU|>=3:{rec['Uexcl3']:.2f} "
              + " ".join(f"{k}={v:.2f}" for k, v in wc.items()))

print("\nTwins (N = 300 and 1000, mocks as above)")
twins = {}
for N in (300, 1000):
    nm = max(200, NMOCK // 2)
    # T1: planted modulation of the predicted size is recovered (unscreened pattern planted -> AP or V within 2 sigma of V_U)
    res, Vs = run_mocks("U_can", N, nm, refs=("U_can",))
    t1 = float(np.mean([abs(x[1]) <= 2 for x in res["U_can"]]))
    # T1b: planted Newtonian modulation recovered (V within 2 sigma of Newton band)
    res, Vs = run_mocks("newton", N, nm, c=0.2, refs=("U_can",))
    t1b = float(np.mean([(x[2] >= -2) and (x[3] <= 2) for x in res["U_can"]]))
    # T2: Newton + strong selection reads no excess beyond the tide (no AP word); strength 2.5
    res, Vs = run_mocks("newton", N, nm, c=0.0, strength=2.5, refs=("U_can",))
    t2 = float(np.mean([x[0] != WORDS[0] for x in res["U_can"]]))
    t2b = float(np.mean([abs(x[3]) <= 2 for x in res["U_can"]]))
    # T3: great-circle pattern unrelated to the Galactic centre (pole l=135, b=30; 30 % of comets) not read as AP
    res, Vs = run_mocks("newton", N, nm, c=0.0, gc_frac=0.3, refs=("U_can",))
    t3 = float(np.mean([x[0] != WORDS[0] for x in res["U_can"]]))
    # confounder: Galactic-plane discovery avoidance (perihelia |b| < 10 deg suppressed by 50 %)
    res, Vs = run_mocks("newton", N, nm, c=0.2, plane_avoid=0.5, refs=("U_can",))
    cf = float(np.mean([x[0] == WORDS[0] for x in res["U_can"]]))
    # confounder: isotropic population only (all contamination) -> how often read AP
    res, Vs = run_mocks("newton", N, nm, c=1.0, refs=("U_can",))
    ciso = float(np.mean([x[0] == WORDS[0] for x in res["U_can"]]))
    twins[N] = dict(T1_unscreened_recovered=t1, T1b_newton_recovered=t1b, T2_newton_strong_selection_not_AP=t2,
                    T2b_newton_strong_selection_within2_of_VN=t2b, T3_great_circle_not_AP=t3,
                    conf_plane_avoid_AP_rate=cf, conf_all_isotropic_AP_rate=ciso)
    print(f"N={N}: " + " ".join(f"{k}={v:.3f}" for k, v in twins[N].items()))
out["twins"] = twins

# second path agreement on Newton and U mocks (N = 300)
print("\nSecond path (eta mixture fit) vs V on mocks, N = 300")
agree = {}
for src, c in (("newton", 0.2), ("U_can", 0.0), ("U_alt", 0.0)):
    e, V = [], []
    for _ in range(200):
        a = S.mock(T[src], 300, rng, c=c)
        e.append(S.eta_fit(a, T["newton"])[0]); V.append(S.V_stat(a)[0])
    e, V = np.array(e), np.array(V)
    agree[src] = dict(eta_mean=float(e.mean()), eta_sd=float(e.std()), V_mean=float(V.mean()), corr=float(np.corrcoef(e, V)[0, 1]))
    print(f"{src:8s} c={c}: eta {e.mean():+.3f}+-{e.std():.3f}  V {V.mean():+.4f}  corr(eta,V) {agree[src]['corr']:.2f}")
out["second_path"] = agree
json.dump(out, open(os.path.join(HERE, "oort1_forecast.json"), "w"), indent=1)
print("\nwrote oort1_forecast.json")
