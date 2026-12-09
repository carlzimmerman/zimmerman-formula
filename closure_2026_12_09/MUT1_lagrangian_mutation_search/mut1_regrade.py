"""MUT1 verify-a-win (D1 point 11): re-grade the beating / best members from a fresh process, re-running every
grader control first, and cross-check G1 against RGT1's kernel (MASTER_SCREEN's G1 kernel, template term) for
gamma = 0 body-keyed members.  Also prints, as information, how far each continuous line sits from its edge and
the G2 sensitivity to the high-field screen's constants (+-10 %).  usage: python3 mut1_regrade.py [json]
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, copy
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut1_core as M
P = M.P
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "mut1_main.json")
R = json.load(open(SRC))
P(f"MUT1 regrade from a fresh process; source {os.path.basename(SRC)}; kappa = 1/2 and 5.41 FITTED; adopts nothing")
P("\n== grader controls, re-run")
for f in M.FOOT:
    fb = M.evaluate(M.FORM_B, f); M.check(f"RG_K0_formB_{f}", fb["stage"] == "card" and fb["row"] == M.FRZ_ROW, f"form B {fb.get('tally')}")
    a4 = M.single(M.factor("Tf", "pow", Ts=10 ** (-203 / 8), m=0.7))
    c = M.g2_grade(a4, f, M.A0[f], full=False)["chi2"]; ref = {"canonical": 8.186896, "alt": 9.1168}[f]
    M.check(f"RG_bins_{f}", abs(c / ref - 1) <= 1e-4, f"TSS1 A4 bins chi2 {c:.6f} (ref {ref})")
    k = M.tf_sprime(a4, f, M.A0[f]); ref = {"canonical": (0.6567, 0.7717), "alt": (0.7448, 0.8573)}[f]
    M.check(f"RG_g1kernel_{f}", abs(k["template_park"] / ref[0] - 1) <= 2e-3 and abs(k["sp_park"] / ref[1] - 1) <= 2e-3,
            f"RGT1 kernel A4 template {k['template_park']:.4f} (ref {ref[0]}), S' {k['sp_park']:.4f} (ref {ref[1]})")
OUT = {}
for f, S in R["footings"].items():
    mems = [b["member"] for b in S.get("beats", [])] or [S["best"]["member"]]
    seen = set(); OUT[f] = []
    for g in mems:
        if g["scr"] is not None and g["scr"]["mode"] == "single": g["scr"].setdefault("lo", [])
        k = M.canon(g)
        if k in seen: continue
        seen.add(k)
        r = M.evaluate(g, f)
        P(f"\n== [{f}] {M.lagrangian(g)['screen']} | X {g['X']} | C {g['C']} W {g['W']}")
        P(f"   fresh: {r['stage']} {r.get('tally')} (stored {S['beats'][0]['result']['tally'] if S.get('beats') else S['best']['result']['tally']})")
        if r["stage"] != "card": OUT[f].append(dict(member=g, stage=r["stage"], why=r["why"])); continue
        P(f"   card: {r['row']}")
        P(f"   numbers: G1 {r['dist']['G1']:.4f} x Park; bins chi2 {r['num']['G2']['chi2']:.4f} (line 14.067), zmax {r['num']['G2']['zmax']:.3f}; "
          f"S4 {r['num']['G2']['S4']} EXT {r['num']['G2']['EXT']} (band {M.BAND[f]}); planets worst {r['dist']['G3']:.3g}; Pal 4 max S {r['num']['pal4_maxS']:.3g}; "
          f"lengths {r['num']['lengths_pc']}")
        # G1 cross-check (gamma = 0 body keys: S(r) = S(T(r)) exactly for the Sun)
        xc = None
        if all(fc["key"] == "B" and fc.get("gamma", 0.0) == 0.0 for fc in M.all_factors(g["scr"])):
            K = M.harness("g1k"); rr = K.r
            ctx = dict(r=rr, M=1.0, T=K.T, g=np.sqrt((M.G * M.MSUN / rr ** 2) ** 2 + M.GE_SUN ** 2), rho=0.0 * rr)
            Sx = M.S_member(g["scr"], ctx, M.A0[f], M.GE_SUN)
            tA = float(K.TR(Sx * K.Wt[f], K.u)); xc = 1.5 * abs(tA) / M.PARK
            P(f"   G1 cross-check, RGT1 kernel template term: {xc:.4f} x Park (Solver {r['dist']['G1']:.4f}); body key has no S' term")
        # sensitivity of G2 to the high-field constants (information)
        sens = []
        hi = g["scr"]["hi"] if g["scr"] else []
        for i, fc in enumerate(hi):
            for par in [p_ for p_ in ("L", "w", "m", "x0") if p_ in fc]:
                for fac in (0.9, 1.1):
                    g2 = copy.deepcopy(g); g2["scr"]["hi"][i][par] *= fac
                    rr2 = M.evaluate(g2, f)
                    sens.append(dict(par=par, fac=fac, stage=rr2["stage"], tally=rr2.get("tally"),
                                     chi2=rr2.get("num", {}).get("G2", {}).get("chi2"), S4=rr2.get("num", {}).get("G2", {}).get("S4"),
                                     EXT=rr2.get("num", {}).get("G2", {}).get("EXT"), G1=rr2.get("dist", {}).get("G1")))
                    P(f"   {par} x {fac}: {rr2['stage']} {rr2.get('tally')}; chi2 {sens[-1]['chi2']}; S4 {sens[-1]['S4']}; EXT {sens[-1]['EXT']}; G1 {sens[-1]['G1']}")
        OUT[f].append(dict(member=g, lagrangian=M.lagrangian(g), tally=r["tally"], row=r["row"], dist=r["dist"],
                           num={k_: v for k_, v in r["num"].items() if k_ != "charge"}, g1_kernel_template=xc, sensitivity=sens,
                           carried=r["carried"], nfit=M.n_fit(g)))
fails = [k for k, v in M.CHECKS.items() if not v["ok"]]
P(f"\nfailed checks: {fails}")
json.dump(dict(source=os.path.basename(SRC), members=OUT, checks=M.CHECKS), open(os.path.join(HERE, "mut1_regrade.json"), "w"), indent=1,
          default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
open(os.path.join(HERE, "mut1_regrade.out"), "w").write("\n".join(M.LOG) + "\n")
sys.exit(1 if fails else 0)
