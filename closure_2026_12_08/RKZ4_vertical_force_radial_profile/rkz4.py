#!/usr/bin/env python3
"""RKZ4: the radial profile of K_z(R, 1.1 kpc) over the 43 published rows (criteria RKZ4_CRITERIA.md).

  python3 -I -B rkz4.py <repo root> stage1 [--mutate]   controls K1-K4, model scale lengths (no chi2 on the real rows)
  python3 -I -B rkz4.py <repo root> stage2              the words (run once)

Reads RKZ3's tables and constructions through rkz3.py, unchanged. kappa = 1/2 FITTED. Adopts nothing.
"""
import importlib.util, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as CHI2

ROOT = os.path.abspath(sys.argv[1]); MODE = sys.argv[2]; MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv; sys.argv = [_argv[0], ROOT, "stage1"]
_sp = importlib.util.spec_from_file_location("rkz3", os.path.join(ROOT, "closure_2026_12_07", "RKZ3_vertical_bracket_settled_census", "rkz3.py"))
r3 = importlib.util.module_from_spec(_sp); sys.dont_write_bytecode = True; _sp.loader.exec_module(r3); sys.argv = _argv
R0, G, ACC, KZ_UNIT, FOOT, MASSES, VARIANTS, CORNERS = r3.R0, r3.G, r3.ACC, r3.KZ_UNIT, r3.FOOT, r3.MASSES, r3.VARIANTS, r3.CORNERS
Z = 1.1; PLINE = 0.0027; DLINE = 9.0
READ = ["RMv", "RMphi", "EF"]
LOG = []


def say(s=""):
    print(s); LOG.append(s)


def KR(model, var, foot, R, z=Z, kernel=None):
    """K_z(R, z)/(2 pi G), Msun/pc^2; R array. model: N, EF, RMv, RMphi, H_Mxxx (RKZ3's constructions at any R)."""
    kernel = kernel or r3.law_g; R = np.atleast_1d(np.asarray(R, float))
    name = {"EF": f"L_{foot}__{var}"}.get(model, f"N__{var}" if model in ("N", "RMv", "RMphi") else f"{model}__{var}")
    gz = r3.tab(name)["iz"](np.column_stack([R, np.full_like(R, z)]))
    if model in ("RMv", "RMphi"):
        r = np.hypot(R, z); assert r.min() >= r3.RS[0] and r.max() <= r3.RS[-1]
        m = r3.masses(var, foot, kernel)
        gz = gz - G * np.interp(r, r3.RS, m["Mc_v" if model == "RMv" else "Mc_phi"]) / r ** 2 * ACC * z / r
    return -gz / KZ_UNIT


def load():
    a = np.loadtxt(os.path.join(ROOT, "real_research", "data", "mw_kz11_bovyrix2013_table3.tsv"), comments="#", dtype=str)
    a = a[a[:, 0] != "FeH"].astype(float)
    d, K, e = a[:, 5].copy(), a[:, 6].copy(), a[:, 7].copy()
    if MUTATE:
        o = np.argsort(d); d[o] = d[o][::-1]
    return d, K, e


def expfit(d, y_lnK, w):
    """DA1's weighted log-linear fit: ln K = b0 + b1 d, d = R0 - R, weights w. Returns K(R0), its error, h, its error."""
    X = np.vstack([np.ones_like(d), d]).T; W = np.diag(w); C = np.linalg.inv(X.T @ W @ X); b = C @ X.T @ W @ y_lnK
    h = 1 / b[1]; chi = float((w * (y_lnK - (b[0] + b[1] * d)) ** 2).sum())
    return float(np.exp(b[0])), float(np.exp(b[0]) * math.sqrt(C[0, 0])), float(h), float(h * h * math.sqrt(C[1, 1])), chi


def errsets(K, e):
    return {"E1": e, "E2": np.hypot(e, 0.05 * K)}


_C = {}


def curves(foot, R):
    """All model curves at the rows' radii: dict name -> {variant: array}; halo -> {(variant, mass): array}."""
    key = (foot, R.tobytes())
    if key not in _C:
        c = {x: {v: KR(x, v, foot, R) for v in VARIANTS} for x in READ + ["N"]}
        c["H"] = {(v, m): KR(m, v, foot, R) for v in VARIANTS for m in MASSES}
        _C[key] = c
    return _C[key]


def chi(Km, K, s):
    return float((((Km - K) / s) ** 2).sum())


def lfl(chF, chL, N):
    pF, pL = CHI2.sf(chF, N), CHI2.sf(chL, N); D = chL - chF
    if pF < PLINE and pL < PLINE: return "BOTH EXCLUDED"
    if D >= DLINE: return "FORM B PREFERRED"
    if D <= -DLINE: return "PREDICTED HALO PREFERRED"
    return "LEVEL"


def grade(foot, R, K, s, reads):
    """chi2 tables and the words for one footing and one error set."""
    c = curves(foot, R); N = len(K)
    cx = {x: {v: chi(c[x][v], K, s) for v in VARIANTS} for x in reads + ["N"]}
    ch = {k: chi(c["H"][k], K, s) for k in c["H"]}
    best = {x: min(cx[x].items(), key=lambda t: t[1]) for x in reads}
    bL = min(ch.items(), key=lambda t: t[1])
    p = {x: float(CHI2.sf(best[x][1], N)) for x in reads}; pL = float(CHI2.sf(bL[1], N))
    w1 = "EXCLUDED (vertical)" if all(p[x] < PLINE for x in reads) else "NO VERDICT for form B"
    F = min(reads, key=lambda x: best[x][1])
    w2 = lfl(best[F][1], bL[1], N)
    pv = {}
    for v in VARIANTS:
        f = min(cx[x][v] for x in reads); l = min(ch[(v, m)] for m in MASSES); pv[v] = (lfl(f, l, N), l - f)
    w3 = {x: ("EXCLUDED" if p[x] < PLINE else "not excluded", lfl(best[x][1], bL[1], N)) for x in reads}
    return dict(N=N, chi2={x: cx[x] for x in cx}, chi2_H={f"{k[0]}|{k[1]}": v for k, v in ch.items()},
                best={x: [best[x][0], best[x][1], p[x]] for x in reads}, best_H=[f"{bL[0][0]}|{bL[0][1]}", bL[1], pL],
                W1=w1, F=F, W2=w2, Delta=bL[1] - best[F][1], per_variant={v: [pv[v][0], pv[v][1]] for v in VARIANTS},
                census_dependent=len({pv[v][0] for v in VARIANTS}) > 1, W3={x: list(w3[x]) for x in reads})


def shape(foot, d, R, K, s, reads):
    """W4: model scale lengths with the data's weights, and amplitude-free chi2. W5: the hand mix."""
    c = curves(foot, R); w = (K / s) ** 2; out = {}
    for x in reads + ["N"]:
        out[x] = {}
        for v in VARIANTS:
            Km = c[x][v]; K0, _, h, _, _ = expfit(d, np.log(Km), w)
            A = float((Km * K / s ** 2).sum() / (Km ** 2 / s ** 2).sum())
            out[x][v] = dict(K0=K0, h=h, A=A, chi2_shape=chi(A * Km, K, s))
    out["H"] = {}
    for v in VARIANTS:
        for m in ("H_M085", "H_M138"):
            Km = c["H"][(v, m)]; K0, _, h, _, _ = expfit(d, np.log(Km), w)
            A = float((Km * K / s ** 2).sum() / (Km ** 2 / s ** 2).sum())
            out["H"][f"{v}|{m}"] = dict(K0=K0, h=h, A=A, chi2_shape=chi(A * Km, K, s))
    lam = {}
    for v in VARIANTS:
        D = c["EF"][v] - c["RMv"][v]; S = float((D ** 2 / s ** 2).sum()); l = float(((K - c["RMv"][v]) * D / s ** 2).sum() / S)
        ch = chi(c["RMv"][v] + l * D, K, s); f = max(1.0, math.sqrt(ch / (len(K) - 1)))
        lam[v] = dict(lam=l, err=f / math.sqrt(S), chi2=ch, scale=f)
    return out, lam


def stage1():
    say(f"RKZ4 stage 1{'  *** MUTATE: rows radii reversed ***' if MUTATE else ''}  (controls; no chi-squared on the real rows; kappa = 1/2 FITTED)")
    d, K, e = load(); R = R0 - d; N = len(K); ok = True
    say(f"rows {N}; R0 - R from {d.min():.2f} to {d.max():.2f}; model radii {R.min():.3f} to {R.max():.3f} kpc; sphere radii {np.hypot(R, Z).min():.3f} to {np.hypot(R, Z).max():.3f} (tables' spheres {r3.RS[0]:.0f} to {r3.RS[-1]:.0f})")
    assert N >= 40
    # K1
    want = {"E1": (67.55, 2.04, 2.69, 0.14, 30.1), "E2": (67.36, 2.26, 2.71, 0.16, 25.3)}; k1 = True
    for lab, s in errsets(K, e).items():
        K0, eK, h, eh, ch = expfit(d, np.log(K), (K / s) ** 2)
        good = all(abs(a - b) < t for a, b, t in zip((K0, eK, h, eh, ch), want[lab], (0.006, 0.006, 0.006, 0.006, 0.06)))
        k1 = k1 and good
        say(f"  K1 {lab}: K(R0) {K0:.2f} +- {eK:.2f}, h {h:.2f} +- {eh:.2f}, chi2 {ch:.1f}  (DA1: {want[lab][0]} +- {want[lab][1]}, {want[lab][2]} +- {want[lab][3]}, {want[lab][4]})")
    say(f"  [{'PASS' if k1 else 'FAIL'}] K1 the rows' fit reproduces DA1's two refits")
    if MUTATE:
        say(f"\nMUTATE {'BITES (K1 fails)' if not k1 else 'DOES NOT BITE'}"); return 0 if not k1 else 1
    ok = ok and k1
    # K2
    s1 = json.load(open(os.path.join(os.path.dirname(_sp.origin), "rkz3_stage1.json")))["rows"]; worst = 0.0
    for v in VARIANTS:
        worst = max(worst, abs(KR("N", v, "canonical", R0)[0] - s1[v]["N"]))
        for i, m in enumerate(MASSES): worst = max(worst, abs(KR(m, v, "canonical", R0)[0] - s1[v]["H"][i]))
        for f in FOOT:
            for x in READ: worst = max(worst, abs(KR(x, v, f, R0)[0] - s1[v][f][x]))
    k2 = worst < 1e-9; ok = ok and k2
    say(f"  [{'PASS' if k2 else 'FAIL'}] K2 at R0 every model number equals RKZ3's stage-1 number: max |diff| {worst:.1e}")
    # K3
    pred = json.load(open(os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built", "kzd1_predictions.json")))
    assert pred["P1_z"][1] == 1.1 and pred["R0_model"] == R0
    Rg = np.array([5.0, 6.0, 7.0, 8.0, 9.0]); iR = [pred["P1_R"].index(x) for x in Rg]; k3v = k3p = True
    for f in FOOT:
        sv = np.array([pred["predictions"][f]["RMv"]["B1_s1"]["Kz_grid"][i][1] for i in iR])
        sp = np.array([pred["predictions"][f]["RMphi"]["B1_s1"]["Kz_grid"][i][1] for i in iR])
        mv = KR("RMv", "mcm", f, Rg, kernel=r3.exp_g); mp = KR("RMphi", "mcm", f, Rg)
        k3v = k3v and np.abs(mv / sv - 1).max() <= 0.03; k3p = k3p and np.abs(mp / sp - 1).max() <= 0.03
        say(f"  K3 {f:<9} R 5..9: RM-v (CFG553 kernel) / sealed - 1: " + " ".join(f"{x:+.2%}" for x in mv / sv - 1) + "   RM-phi / sealed - 1: " + " ".join(f"{x:+.2%}" for x in mp / sp - 1))
    ok = ok and k3v
    say(f"  [{'PASS' if k3v else 'FAIL'}] K3 RM-v against KZD1's sealed grid within 3 % at each radius")
    say(f"  [{'PASS' if k3p else 'FAIL'}] K3 RM-phi against the sealed grid as it is, within 3 %{'' if k3p else ': RM-phi is NOT BUILT for the profile; bracket = RM-v with the exact field'}")
    reads = READ if k3p else ["RMv", "EF"]
    # K4
    k4 = True; small = True
    for f in FOOT:
        c = curves(f, R)
        for lab, s in errsets(K, e).items():
            gF = grade(f, R, c["RMv"]["H2_s0"], s, reads); gL = grade(f, R, c["H"][("H2_s0", "H_M117")], s, reads)
            a = gF["chi2"]["RMv"]["H2_s0"] == 0 and gF["W2"] != "PREDICTED HALO PREFERRED" and gF["W1"].startswith("NO VERDICT")
            b = gL["best_H"][1] == 0 and gL["W2"] != "FORM B PREFERRED"
            k4 = k4 and a and b; small = small and abs(gF["Delta"]) < DLINE and abs(gL["Delta"]) < DLINE
            say(f"  K4 {f:<9} {lab}: truth RM-v H2 s0 -> Delta {gF['Delta']:+.1f}, {gF['W2']}; truth halo M117 H2 s0 -> Delta {gL['Delta']:+.1f}, {gL['W2']}")
    ok = ok and k4
    say(f"  [{'PASS' if k4 else 'FAIL'}] K4 synthetic truths recover themselves and never prefer the other side{'; BOTH Delta under 9 somewhere: W2 carries CANNOT PREFER' if small else ''}")
    say(f"\nControls: {'READY' if ok else 'NOT READY'}{'' if k3p else ' (RM-phi NOT BUILT)'}")
    # model scale lengths (information; the data enter only through the fit's weights)
    say("\nModel scale length h (kpc) of K_z(R, 1.1) at the rows' radii, DA1's fit with the rows' weights (E1); canonical / alt")
    sh = {f: shape(f, d, R, K, e, reads)[0] for f in FOOT}
    for v in VARIANTS:
        say(f"  {v:<6} Newton {sh['canonical']['N'][v]['h']:.2f} | " + " | ".join(f"{x} {sh['canonical'][x][v]['h']:.2f} / {sh['alt'][x][v]['h']:.2f}" for x in reads)
            + f" | halo M085 {sh['canonical']['H'][v + '|H_M085']['h']:.2f}, M138 {sh['canonical']['H'][v + '|H_M138']['h']:.2f}")
    json.dump(dict(ready=bool(ok), reads=reads, cannot_prefer=bool(small)), open(os.path.join(HERE, "rkz4_stage1.json"), "w"), indent=1)
    return 0 if ok else 1


def stage2():
    s1 = json.load(open(os.path.join(HERE, "rkz4_stage1.json"))); reads = s1["reads"]
    say("RKZ4 stage 2 (run once). kappa = 1/2 FITTED; canonical / alt never pooled; E1 / E2 never pooled.")
    if not s1["ready"]: say("NOT READY: a control failed; the numbers below are diagnostics only")
    d, K, e = load(); R = R0 - d; N = len(K); res = {}
    for lab, s in errsets(K, e).items():
        K0, eK, h, eh, ch0 = expfit(d, np.log(K), (K / s) ** 2)
        say(f"\n##### {lab}: {N} rows; the rows' own fit K(R0) {K0:.2f} +- {eK:.2f}, h {h:.2f} +- {eh:.2f} kpc, chi2 {ch0:.1f}; p line {PLINE}: chi2 > {CHI2.isf(PLINE, N):.1f}")
        for f in FOOT:
            g = grade(f, R, K, s, reads); sh, lam = shape(f, d, R, K, s, reads)
            say(f"  {f}")
            for x in reads:
                cx = g["chi2"][x]
                say(f"    {x:<6} chi2 by variant (H1 s-,s0,s+ | H2 | H3): " + " | ".join(" ".join(f"{cx[f'{c}_{t}']:.0f}" for t in ("sm", "s0", "sp")) for c in CORNERS)
                    + f"   best {g['best'][x][0]} {g['best'][x][1]:.1f}, p {g['best'][x][2]:.2e}")
            say("    Newton chi2 by variant: " + " | ".join(" ".join(f"{g['chi2']['N'][f'{c}_{t}']:.0f}" for t in ("sm", "s0", "sp")) for c in CORNERS))
            say(f"    halo   best {g['best_H'][0]} chi2 {g['best_H'][1]:.1f}, p {g['best_H'][2]:.2e}; by variant (smallest over masses): "
                + " | ".join(" ".join(f"{min(g['chi2_H'][f'{c}_{t}|{m}'] for m in MASSES):.0f}" for t in ("sm", "s0", "sp")) for c in CORNERS))
            say(f"    W1 kill-only, vector rule: {g['W1']}")
            say(f"    W2 like for like: F = {g['F']}, Delta = chi2_L - chi2_F = {g['Delta']:+.1f} -> {g['W2']}{' (census dependent)' if g['census_dependent'] else ''}{'  CANNOT PREFER' if s1['cannot_prefer'] else ''}")
            say("       per variant: " + " | ".join(f"{v} {g['per_variant'][v][0]} ({g['per_variant'][v][1]:+.0f})" for v in VARIANTS))
            for x in reads: say(f"    W3 {x} alone: {g['W3'][x][0]}; like for like {g['W3'][x][1]}")
            say(f"    W4 scale length h, z against the rows' {h:.2f} +- {eh:.2f} (by corner at s = 1: H1, H2, H3) and amplitude-free chi2 ({N - 1} dof):")
            for x in ["N"] + reads:
                say(f"       {x:<6} h " + " ".join(f"{sh[x][f'{c}_s0']['h']:.2f} ({(sh[x][f'{c}_s0']['h'] - h) / eh:+.1f})" for c in CORNERS)
                    + f" | range over variants {min(q['h'] for q in sh[x].values()):.2f}-{max(q['h'] for q in sh[x].values()):.2f}"
                    + " | chi2_shape " + " ".join(f"{sh[x][f'{c}_s0']['chi2_shape']:.0f}" for c in CORNERS) + " | factor A " + " ".join(f"{sh[x][f'{c}_s0']['A']:.2f}" for c in CORNERS))
            say("       halo   h " + " ".join(f"{sh['H'][f'{c}_s0|H_M085']['h']:.2f}..{sh['H'][f'{c}_s0|H_M138']['h']:.2f}" for c in CORNERS)
                + " | chi2_shape " + " ".join(f"{sh['H'][f'{c}_s0|H_M085']['chi2_shape']:.0f}..{sh['H'][f'{c}_s0|H_M138']['chi2_shape']:.0f}" for c in CORNERS))
            say("    W5 hand mix lambda (0 = RM-v, 1 = exact field), by corner at s = 1: "
                + " | ".join(f"{c} {lam[f'{c}_s0']['lam']:+.2f} +- {lam[f'{c}_s0']['err']:.2f} (chi2 {lam[f'{c}_s0']['chi2']:.0f})" for c in CORNERS))
            res[f"{lab}|{f}"] = dict(grade=g, shape=sh, lam=lam, data_fit=[K0, eK, h, eh, ch0])
    say("")
    for f in FOOT:
        w = {lab: res[f"{lab}|{f}"]["grade"]["W1"] for lab in ("E1", "E2")}; w2 = {lab: res[f"{lab}|{f}"]["grade"]["W2"] for lab in ("E1", "E2")}
        say(f"Lane's first line, {f}: W1 E1 {w['E1']} ; E2 {w['E2']}{'  -> DEPENDS ON THE ERROR ADOPTED' if len(set(w.values())) > 1 else ''} | W2 E1 {w2['E1']} ; E2 {w2['E2']}{'  -> DEPENDS ON THE ERROR ADOPTED' if len(set(w2.values())) > 1 else ''}")
    json.dump(res, open(os.path.join(HERE, "rkz4_stage2.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    rc = dict(stage1=stage1, stage2=stage2)[MODE]()
    open(os.path.join(HERE, {"stage1": "rkz4_stage1_MUTATE.out" if MUTATE else "rkz4_stage1.out", "stage2": "rkz4_stage2.out"}[MODE]), "w").write("\n".join(LOG) + "\n")
    sys.exit(rc)
