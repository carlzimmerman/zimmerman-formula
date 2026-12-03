#!/usr/bin/env python3
"""CRL1 (FROZEN_CRITERIA.md, 49eed76502): G11a's CENTRAL corner with form B's own correlated component added,
S = s_P9 (1 - f_cnt) a2, on ISO1's harness (iso1_g11a.py's definitions exec'd read-only; isolated W10 lenses, W 230
recount, rule 6's layout, counted-once fix, variant c). Readings U (f_cnt = 0) and M (mass-matched overlap). Checks:
KA-off, Hankel second route, cylinder second grid, planted twin, r_ex bite.
  nice -n 17 python3 -I -B crl1.py   -> crl1.json / crl1.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.special import jv

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="CRL1", criteria="49eed76502", checks={}, readings={}, budget={}, info={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "crl1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "crl1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool))
P(f"CRL1. ISO1 harness built; KRR1 KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]: P("KRR1's known answers failed: NO VERDICT."); finish(1)
FOOTS, GROUPS, BINS = NS["FOOTS"], list(NS["GROUPS"]), NS["BINS"]
SUP = "R6cX"; CF = 0.013; S8P9 = 0.8271
SIG8 = NS["SIG8"]; sP9 = {f: (S8P9 / SIG8[f]) ** 2 for f in FOOTS}
P("sigma8 of KRR1's EH spectrum (form B's QX15 fit): " + ", ".join(f"{f} {SIG8[f]:.4f}" for f in FOOTS) + f"; P9 pinned {S8P9} -> s_P9 " + ", ".join(f"{f} {sP9[f]:.4f}" for f in FOOTS))
IJ = json.load(open(os.path.join(ISOD, "iso1_g11a.json")))
def model(comp, S_list, cmode_cF=CF):
    return np.concatenate([c["base"] + c["a1"] + S + cmode_cF * c["host"] for c, S in zip(comp, S_list)])
def gshow(tag, g):
    return (f"{tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
            + f" | chi2 {g['chi2']:.2f}/{g['n']} p {g['p']:.2g} -> {'PASSES' if g['pass_'] else 'FAILS'}")

# ---------------- the cylinder two-halo mass and the counted-neighbour mass, per bin
def M2h_cyl(f, z, bias, r_ex, Rh, s, nR=240, nL=400):
    key = (f, round(z, 3))
    if key not in NS["XI"]: NS["XI"][key] = NS["xi_tab"](f, z)
    r_c, xi = NS["XI"][key]; rho_m = NS["OM"] * NS["rhoc"](0.0) * (1 + z) ** 3
    Lmax = 230.0 / (1 + z); R = np.linspace(0, Rh, nR + 1)[1:] - Rh / (2 * nR); L = np.geomspace(1e-4, Lmax, nL)
    rr = np.sqrt(R[:, None] ** 2 + L[None, :] ** 2)
    xx = np.interp(np.log(rr * (1 + z)), np.log(r_c), xi, left=xi[0], right=0.0) * (rr > r_ex)
    lin = 2 * np.trapz(xx, L, axis=1)                                    # both sides of the lens
    return float(s * bias * rho_m * np.sum(lin * 2 * math.pi * R * (Rh / nR)))
def Ma1(f, ib, b, cmp, dnb, r_ex, Rh, rta):
    """DEPARTURES D3: shells inside rule 6's r_ta carry baryons only, as the counted-once fix does in a1."""
    n = NS["NCNT"][ib]; SC = NS["SC"]; MJ = NS["MJ"]; sel = (SC >= r_ex) & (SC <= Rh); tot = 0.0
    for j, mj in enumerate(MJ):
        if not np.any(n[sel, j]): continue
        Mg = mj * 10 ** dnb; Mt = float(NS["M3_formB"](f, Mg, 0.3, 3, SUP)(np.array([100.0]))[0])
        w = np.where(SC[sel] < rta, Mg, Mt); tot += float((n[sel, j] * w).sum())
    return tot

dall, dimf = 0.095, NS["FIMF"]["central"]; dnb = dall + 0.5 * dimf
ok_all = True
for f in FOOTS:
    comp = NS["components"]("B", f, 3, "central", SUP)
    ref = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]
    g0 = NS["grade"](model(comp, [np.zeros_like(c["a2"]) for c in comp])); rel = abs(g0["chi2"] / ref - 1); ok = rel <= 1e-9; ok_all &= ok
    RES["checks"][f"KA_off|{f}"] = dict(chi2=g0["chi2"], iso1=ref, rel=rel, pass_=ok)
    P(f"\n[{f}] KA-off S = 0: CENTRAL chi2 {g0['chi2']:.10f} vs ISO1 {ref:.10f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}")
    # Hankel second route for a2 (no exclusion), per bin, 0.5-2.7 Mpc
    RR = NS["RR"]; sel = (RR >= 0.5) & (RR <= 2.7); dev = 0.0
    for c, b in zip(comp, BINS):
        z = b["z"]; e = NS["EH"][f]; k = e["k"]; D = e["Dg"](1 / (1 + z)); Pk = e["Pk0"] * D ** 2 * np.exp(-(k / 50.0) ** 2)
        rho_c = NS["OM"] * NS["rhoc"](0.0)                                # comoving
        Rc = RR[sel] * (1 + z)
        dsc = np.array([np.trapz(k * k * Pk * jv(2, k * R_) / (2 * math.pi), np.log(k)) for R_ in Rc]) * c["bias"] * rho_c
        dsp = dsc * (1 + z) ** 2 / 1e12                                    # physical, Msun/pc^2
        ref2 = NS["esd_2h"](f, z, c["bias"], 1e-4)[sel]
        dev = max(dev, float(np.max(np.abs(dsp / ref2 - 1))))
    ok = dev <= 0.03; ok_all &= ok; RES["checks"][f"hankel|{f}"] = dict(max_rel=dev, pass_=ok)
    P(f"  second route: Hankel J2 two-halo ESD vs KRR1 esd_2h (r_ex -> 1e-4), 0.5-2.7 Mpc, all bins: max rel {dev:.2e} -> {'PASS' if ok else 'FAIL'}")
    # overlap fraction and budget per bin
    S_U, S_M, bud = [], [], []
    for ib, (c, b) in enumerate(zip(comp, BINS)):
        lgm = b["lmG_med"] + dall + b["fe"] * dimf; Mg = 10 ** lgm; Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"])
        m2 = M2h_cyl(f, b["z"], c["bias"], c["rex"], Rh, sP9[f]); m2b = M2h_cyl(f, b["z"], c["bias"], c["rex"], Rh, sP9[f], 480, 800)
        okc = abs(m2b / m2 - 1) <= 0.01; ok_all &= okc
        ma1 = Ma1(f, ib, b, c, dnb, c["rex"], Rh, NS["r_ta"](f, lgm)); fc = min(1.0, max(0.0, ma1 / m2)); own = float(NS["M3_formB"](f, Mg, 0.3, 3, SUP)(np.array([100.0]))[0])
        S_U.append(sP9[f] * c["a2"]); S_M.append(sP9[f] * (1 - fc) * c["a2"])
        bud.append(dict(bin=ib + 1, Rh=Rh, r_ex=c["rex"], bias=c["bias"], M_own=own, M_a1=ma1, M_2h=m2, f_cnt=fc, M_S=(1 - fc) * m2,
                        counted_M=own + max(ma1, 0.0) + (1 - fc) * m2, available=own + m2, counted_U=own + max(ma1, 0.0) + m2, neighbour_deficit=bool(ma1 < 0), cyl_second_grid_rel=abs(m2b / m2 - 1)))
        P(f"  bin {ib + 1}: r_ex {c['rex']:.3f} R_h {Rh:.2f} Mpc, bias {c['bias']:.3f}; M_own {own:.3e}, M_a1 {ma1:.3e}, M_2h {m2:.3e} (second grid {abs(m2b / m2 - 1):.1e}) -> f_cnt {fc:.3f};"
          f" budget M: counted {own + max(ma1, 0.0) + (1 - fc) * m2:.3e} vs available {own + m2:.3e}; U overcounts by {max(ma1, 0.0):.3e}"
          + (" (counted neighbours show a DEFICIT here: isolated lenses)" if ma1 < 0 else ""))
    RES["budget"][f] = bud; RES["checks"][f"cyl_second_grid|{f}"] = all(x["cyl_second_grid_rel"] <= 0.01 for x in bud)
    # readings
    gU = NS["grade"](model(comp, S_U)); gM = NS["grade"](model(comp, S_M))
    RES["readings"][f] = dict(U={gg: gU[gg] for gg in GROUPS} | dict(chi2=gU["chi2"], p=gU["p"], pass_=gU["pass_"]),
                              M={gg: gM[gg] for gg in GROUPS} | dict(chi2=gM["chi2"], p=gM["p"], pass_=gM["pass_"]),
                              ISO1={gg: g0[gg] for gg in GROUPS} | dict(chi2=g0["chi2"]))
    P("  " + gshow("ISO1 (S = 0)", g0)); P("  " + gshow("U  (f_cnt 0)", gU)); P("  " + gshow("M  (primary)", gM))
    scan = []
    for q in np.linspace(0, 1, 11):
        gq = NS["grade"](model(comp, [q * x for x in S_U])); scan.append(dict(q=float(q), G1M=gq["G1M"]["logA"], G1M_s=gq["G1M"]["nsig"], G3M=gq["G3M"]["logA"], G3M_s=gq["G3M"]["nsig"], chi2=gq["chi2"], pass_=gq["pass_"]))
    RES["readings"][f]["scan_fraction"] = scan; any_pass = any(x["pass_"] for x in scan)
    P("  scan of the S fraction 0..1 (DEPARTURES D5): " + "; ".join(f"{x['q']:.1f}: G1M {x['G1M']:+.3f} G3M {x['G3M']:+.3f} chi2 {x['chi2']:.0f}" for x in scan[::2]) + f" -> any fraction passes: {any_pass}")
    # planted twin
    dpl = model(comp, S_U); m0 = model(comp, [np.zeros_like(c["a2"]) for c in comp]); t = dpl - m0
    ix = NS["ALLIDX"]; C = NS["COV"][np.ix_(ix, ix)]; Ci = np.linalg.inv(C); A = float(t[ix] @ Ci @ (dpl - m0)[ix] / (t[ix] @ Ci @ t[ix]))
    gp = NS["grade"](dpl, data=dpl); okp = abs(A - 1) <= 1e-6 and gp["pass_"]; ok_all &= okp
    RES["checks"][f"plant|{f}"] = dict(A=A, U_on_plant_pass=gp["pass_"], pass_=okp, note="identity check (DEPARTURES D1)")
    rng = np.random.default_rng(20261203); dn = dpl.copy(); dn[ix] = dpl[ix] + rng.multivariate_normal(np.zeros(len(ix)), C)
    An = float(t[ix] @ Ci @ (dn - m0)[ix] / (t[ix] @ Ci @ t[ix])); sA = float(1 / math.sqrt(t[ix] @ Ci @ t[ix])); okn = abs(An - 1) <= 3 * sA; ok_all &= okn
    RES["checks"][f"plant_noise|{f}"] = dict(A=An, sigma_A=sA, pass_=okn)
    P(f"  twin T-plant with a noise draw from COV (seed 20261203): amplitude {An:.3f} +- {sA:.3f} (recovered within 3 sigma: {'PASS' if okn else 'FAIL'})")
    P(f"  twin T-plant: amplitude of s_P9 a2 recovered {A:.9f}; U on the planted data {'PASSES' if gp['pass_'] else 'FAILS'} -> {'PASS' if okp else 'FAIL'}")
    # bite: halve r_ex under U
    S_h = [sP9[f] * NS["esd_2h"](f, b["z"], c["bias"], c["rex"] / 2) for c, b in zip(comp, BINS)]
    gh = NS["grade"](model(comp, S_h)); dg = abs(gh["G1M"]["logA"] - gU["G1M"]["logA"]); okb = dg > 0.005; ok_all &= okb
    RES["checks"][f"bite|{f}"] = dict(d_logA_G1M=dg, pass_=okb)
    P(f"  twin T-bite: halving r_ex moves G1M under U by {dg:.4f} dex -> {'PASS' if okb else 'FAIL'}")
    # information
    info = {}
    S_un = [(1 - min(1.0, max(0.0, x["M_a1"] / (x["M_2h"] / sP9[f])))) * c["a2"] for c, x in zip(comp, bud)]; info["M_sigma8_unpinned"] = NS["grade"](model(comp, S_un))
    for bf in (0.8, 1.2):
        Sb = []
        for c, b, x in zip(comp, BINS, bud):
            fc = min(1.0, max(0.0, x["M_a1"] / (bf * x["M_2h"]))); Sb.append(bf * sP9[f] * (1 - fc) * c["a2"])
        info[f"M_bias_x{bf}"] = NS["grade"](model(comp, Sb))
    compT = NS["components"]("B", f, 3, "top", SUP); info["FAVOURABLE_like_top_cF0.024_M"] = NS["grade"](
        np.concatenate([c["base"] + c["a1"] + S + 0.024 * c["host"] for c, S in zip(compT, S_M)]))
    RES["info"][f] = {k: {gg: v[gg]["logA"] for gg in GROUPS} | dict(chi2=v["chi2"], pass_=v["pass_"]) for k, v in info.items()}
    for k, v in info.items(): P("  info " + gshow(k, v))
    # word
    def over(g): return [gg for gg in ("G1M", "G3M") if g[gg]["nsig"] < -2]
    w = ("THE CORRELATED COMPONENT CLOSES G11a" if gM["pass_"] else ("G11a FAILS WITH THE CORRELATED COMPONENT" if gU["pass_"] else "G11a FAILS EVEN AT THE UPPER BOUND"))
    w += " (every fraction of S in [0, 1] FAILS)" if not any_pass else " (some fraction of S passes: see the scan)"
    ov = over(gM) if gM["pass_"] or gU["pass_"] else over(gU) + over(gM)
    if ov: w += f" (OVERSHOOTS at {', '.join(sorted(set(ov)))})"
    RES["words"][f] = w; P(f"WORD [{f}]: {w}  [{time.time() - T0:.0f} s]")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    P("A check failed: NO VERDICT on the words above."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
