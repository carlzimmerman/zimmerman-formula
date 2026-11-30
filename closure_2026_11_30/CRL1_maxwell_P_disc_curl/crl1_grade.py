#!/usr/bin/env python3
"""CRL1 grader: reads parts/*.json written by crl1.py and applies the frozen words (FROZEN_CRITERIA.md).
Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing.  usage: python3 -I -B crl1_grade.py > crl1_grade.out"""
import os, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PARTS = os.path.join(HERE, "parts")
CELLS = [9.4, 10.45, 11.5]
RREAD = np.exp(np.linspace(np.log(1.0), np.log(30.0), 30))
SPARC = {"canonical": 0.0560, "alt": 0.0558}
SHOW = [1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0]


def L(n): return json.load(open(os.path.join(PARTS, n + ".json")))


def dl(a, b): return 0.5 * np.log10(np.abs(np.array(a["v2"])) / np.abs(np.array(b["v2"])))


def at(d, R): return float(np.interp(np.log(R), np.log(RREAD), d))


def word(D): return "DISC UNCHANGED" if D < 0.01 else "DISC CHANGED"


out, res = [], {}
P = lambda *a: out.append(" ".join(str(x) for x in a))
P("CRL1 grade. Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing.")
for foot in ("canonical", "alt"):
    r = res[foot] = {}
    ka1 = L(f"ka1_{foot}"); r["KA1"] = dict(pass_=ka1["pass"], d_esc=ka1["d_esc"], d_prop=ka1["d_prop"], d_law=ka1["d_law"])
    P(f"\n=== {foot} ===")
    P(f"KA1 spherical Plummer: max|dlogv| esc {ka1['d_esc']:.2e}, prop {ka1['d_prop']:.2e} (<= 1e-7); lam=0 vs law {ka1['d_law']:.2e} (<= 0.005) -> {'PASS' if ka1['pass'] else 'FAIL'}")
    ka2 = []; ka3 = []; mt2 = []; conv_all = True; tabs = {}
    for c in CELLS:
        g0, ge, gp = L(f"{foot}_G_{c}_lam0"), L(f"{foot}_G_{c}_esc"), L(f"{foot}_G_{c}_prop")
        q4, cf, qm = L(f"{foot}_G_{c}_qx4"), L(f"{foot}_G_{c}_curlfree"), L(f"{foot}_G_{c}_qumond")
        e10, e100 = L(f"{foot}_G_{c}_esc10"), L(f"{foot}_G_{c}_esc100")
        c0, ce, cp = L(f"{foot}_C_{c}_lam0"), L(f"{foot}_C_{c}_esc"), L(f"{foot}_C_{c}_prop")
        for x in (g0, ge, gp, cf, c0, ce, cp, q4):
            conv_all &= bool(x["conv"])
        ka2.append(float(np.max(np.abs(dl(g0, q4))))); ka3.append(float(np.max(np.abs(dl(gp, cf))))); mt2.append(float(np.max(np.abs(dl(gp, qm)))))
        tabs[c] = dict(esc=dl(ge, g0), prop=dl(gp, g0), esc10=dl(e10, g0), esc100=dl(e100, g0), escC=dl(ce, c0), propC=dl(cp, c0),
                       qumond=dl(qm, g0), Rd=g0["Rd"], hz=g0["hz"], it=dict(lam0=g0["it"], esc=ge["it"], prop=gp["it"], curlfree=cf["it"]))
    r["KA2"] = dict(max=max(ka2), per_cell=ka2, pass_=max(ka2) <= 0.005)
    r["KA3"] = dict(max=max(ka3), per_cell=ka3, pass_=max(ka3) <= 1e-4)
    r["MT2"] = dict(per_cell=mt2, bites=max(mt2) > 1e-4)
    r["all_converged"] = conv_all
    P(f"KA2 lam=0 vs QX4 aqual.solve: max |dlogv| per cell {['%.2e' % x for x in ka2]} (<= 0.005) -> {'PASS' if r['KA2']['pass_'] else 'FAIL'}")
    P(f"KA3 lam_prop vs curl-free solver: per cell {['%.2e' % x for x in ka3]} (<= 1e-4) -> {'PASS' if r['KA3']['pass_'] else 'FAIL'}")
    P(f"MT2 QUMOND vs lam_prop: per cell {['%.2e' % x for x in mt2]} (bites if > 1e-4 in a cell) -> {'BITES' if r['MT2']['bites'] else 'NO TEETH'}")
    P(f"all graded and check-rung solves converged: {conv_all}")
    kas = ka1["pass"] and r["KA2"]["pass_"] and r["KA3"]["pass_"]
    for end, kG, kC in (("escape (lambda = 0.3373 kpc)", "esc", "escC"), ("propagation (lambda = 306.6 Mpc)", "prop", "propC")):
        DG = max(float(np.max(np.abs(tabs[c][kG]))) for c in CELLS); DC = max(float(np.max(np.abs(tabs[c][kC]))) for c in CELLS)
        cmax = max(CELLS, key=lambda c: np.max(np.abs(tabs[c][kG]))); imax = int(np.argmax(np.abs(tabs[cmax][kG])))
        w = word(DG)
        if not conv_all or not kas or word(DC) != w: w = "NOT EVALUABLE"
        r[kG] = dict(word=w, D=DG, D_check=DC, cell=cmax, R=float(RREAD[imax]), signed=float(tabs[cmax][kG][imax]), over_sparc=DG / SPARC[foot])
        P(f"\n{end}: D = {DG:.3e} dex (check rung {DC:.3e}); max at log M_b {cmax}, R = {RREAD[imax]:.2f} kpc, signed {tabs[cmax][kG][imax]:+.3e}; D / SPARC line {SPARC[foot]} = {DG / SPARC[foot]:.3f}  -> {w}")
        for c in CELLS:
            P(f"  log M_b {c} (R_d {tabs[c]['Rd']:.3f}, h_z {tabs[c]['hz']:.3f} kpc): " + "  ".join(f"{R:g}:{at(tabs[c][kG], R):+.2e}" for R in SHOW))
    P("\nladder (reported, not graded): max|dlogv| over 1-30 kpc at lambda_esc x 1 / 10 / 100 / prop, and QUMOND - AQUAL")
    for c in CELLS:
        t = tabs[c]
        P(f"  log M_b {c}: " + " / ".join(f"{np.max(np.abs(t[k])):.3e}" for k in ("esc", "esc10", "esc100", "prop")) + f"   QUMOND: {np.max(np.abs(t['qumond'])):.3e}   iterations {t['it']}")
    tm = L(f"{foot}_G_10.45_esc")["trial_mode"]; mt1 = L(f"{foot}_G_10.45_mt1")
    bites = tm["form_true"] > 0 and tm["form_flipped"] < 0
    r["MT1"] = dict(trial=tm, bites=bites, twin_conv=mt1["conv"], twin_it=mt1["it"])
    mt1d = []
    for c in CELLS:
        t1 = L(f"{foot}_G_{c}_mt1"); g0 = L(f"{foot}_G_{c}_lam0")
        mt1d.append((c, t1["conv"], t1["it"], float(np.nanmax(np.abs(dl(t1, g0)))) if t1["v2"] is not None else None))
    r["MT1"]["picard"] = mt1d
    P(f"\nMT1 (zeta_P flipped) trial transverse mode (10.45 cell, R 5 z 0.1 kpc, width 0.05): W part {tm['W_transverse']:.3e}, curl part {tm['curl']:.3e};"
      f" true form {tm['form_true']:+.3e}, flipped {tm['form_flipped']:+.3e} (with 1/(1-s)^2: {tm['form_flipped_upper']:+.3e}); rel div {tm['rel_div']:.1e} -> {'BITES' if bites else 'DOES NOT BITE'}")
    P("MT1 Picard (reported): " + "; ".join(f"{c}: conv {cv}, it {it}, max|dlogv| {d}" for c, cv, it, d in mt1d))

json.dump(res, open(os.path.join(HERE, "crl1_grade.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
print("\n".join(out))
