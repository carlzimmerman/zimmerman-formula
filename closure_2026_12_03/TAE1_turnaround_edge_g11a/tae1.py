#!/usr/bin/env python3
"""TAE1 (FROZEN_CRITERIA.md, origin b45294a39c): is the hard edge at turnaround what keeps KiDS G11a short beyond 0.5 Mpc?
On ISO1's harness (iso1_g11a.py's definitions exec'd read-only, as CRL1 does), the lens's own rule 6 layout and CRL1's
correlated term are recombined per lens mass with the edge moved (E(lambda)), removed (SOFT = max of the two densities,
Hayashi & White 2008) or summed (SUM). H = CRL1's reading M as recorded.
  nice -n 17 python3 -I -B tae1.py   -> tae1.json / tae1.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
CRLD = os.path.join(REPO, "closure_2026_12_03", "CRL1_correlated_component_g11a")
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="TAE1", criteria="b45294a39c", checks={}, readings={}, budget={}, info={}, shifts={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "tae1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "tae1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool)); E = G["E"]; node = G["node"]
P(f"TAE1. ISO1 harness built; KRR1 KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]: P("KRR1's known answers failed: NO VERDICT."); finish(1)
FOOTS, GROUPS, BINS, RR = NS["FOOTS"], list(NS["GROUPS"]), NS["BINS"], NS["RR"]
SUP = "R6cX"; CF = 0.013; S8P9 = 0.8271; SIG8 = NS["SIG8"]; sP9 = {f: (S8P9 / SIG8[f]) ** 2 for f in FOOTS}
IJ = json.load(open(os.path.join(ISOD, "iso1_g11a.json"))); CJ = json.load(open(os.path.join(CRLD, "crl1.json")))
FC = {f: [x["f_cnt"] for x in CJ["budget"][f]] for f in FOOTS}
P("s_P9 " + ", ".join(f"{f} {sP9[f]:.4f}" for f in FOOTS) + "; f_cnt from crl1.json " + "; ".join(f"{f} {[round(v, 3) for v in FC[f]]}" for f in FOOTS))
LAMS = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0)

# ---------------- fine radial grid for the densities (physical Mpc)
RF = np.geomspace(1e-5, 100.0, 8001); RFM = np.sqrt(RF[1:] * RF[:-1]); DV = 4.0 / 3.0 * math.pi * (RF[1:] ** 3 - RF[:-1] ** 3)
LRF = np.log(RF)
def cum(rho):
    return np.concatenate([[0.0], np.cumsum(rho * DV)])
def M_from_cum(c):
    return lambda r: np.interp(np.log(np.asarray(r, float)), LRF, c, left=0.0, right=c[-1])
def lens_layout(f, Mg):
    """the harness's own layout (M3_rule6 verbatim), its continuation past r_ta, and r_ta."""
    p = node(f, "c", math.log10(Mg)); rM = NS["rM_Mpc"](Mg, NS["A0"][f]); pc = dict(p); pc["xta"] = 1e30
    Mo = lambda r: Mg * (1.0 + E.M3(p, np.asarray(r, float) / rM))
    Mc = lambda r: Mg * (1.0 + E.M3(pc, np.asarray(r, float) / rM))
    return p, pc, rM, p["xta"] * rM, Mo, Mc
def xi_of(f, z):
    key = (f, round(z, 3))
    if key not in NS["XI"]: NS["XI"][key] = NS["xi_tab"](f, z)
    return NS["XI"][key]
def rho2h(f, ib, z, bias, r, scale=1.0):
    r_c, xi = xi_of(f, z); rho_m = NS["OM"] * NS["rhoc"](0.0) * (1 + z) ** 3
    return scale * sP9[f] * (1 - FC[f][ib]) * bias * rho_m * np.interp(np.log(np.asarray(r, float) * (1 + z)), np.log(r_c), xi, left=xi[0], right=0.0)

def M3_reading(rd, f, ib, z, bias, Mg, bscale=1.0):
    """enclosed mass of the reading rd for one lens of baryonic mass Mg in bin ib."""
    p, pc, rM, rta, Mo, Mc = lens_layout(f, Mg)
    if rd == "OFF":                                                     # check 2: added density exactly zero
        add = np.zeros(len(RFM)); c = cum(add); Mx = M_from_cum(c); return lambda r: Mo(r) + Mx(r)
    r2 = rho2h(f, ib, z, bias, RFM, bscale)
    if rd.startswith("E"):
        lam = float(rd[1:]); edge = lam * rta
        c = cum(np.where(RFM > edge, r2, 0.0)); Mx = M_from_cum(c)
        return lambda r: Mg * (1.0 + E.M3(pc, np.minimum(np.asarray(r, float), edge) / rM)) + Mx(r)
    ro = np.diff(Mo(RF)) / DV; rc = np.diff(Mc(RF)) / DV
    new = np.maximum(rc, r2) if rd == "SOFT" else rc + r2               # SOFT / SUM
    c = cum(new - ro); Mx = M_from_cum(c); return lambda r: Mo(r) + Mx(r)

_cache = {}
def base_stack(rd, f, ib, b, dall, dimf, bias, bscale=1.0):
    def fun(lg):
        key = (rd, f, ib, round(dall, 4), round(dimf, 4), round(bscale, 3), round(lg, 4))
        if key not in _cache: _cache[key] = NS["esd_at"](M3_reading(rd, f, ib, b["z"], bias, 10 ** lg, bscale))
        return _cache[key]
    return NS["lens_stack"](fun, b, dall, dimf)
def gshow(tag, g):
    return (f"{tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
            + f" | chi2 {g['chi2']:.2f}/{g['n']} p {g['p']:.2g} -> {'PASSES' if g['pass_'] else 'FAILS'}")
def gsum(g): return {gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"], pass_=g[gg]["pass_"]) for gg in GROUPS} | dict(chi2=g["chi2"], p=g["p"], pass_=g["pass_"])
def cylfrac(r, Rh, L):
    """fraction of a sphere of radius r inside the cylinder R <= Rh, |l| <= L (uniform in l on the sphere)."""
    lo = np.sqrt(np.maximum(r * r - Rh * Rh, 0.0)); hi = np.minimum(r, L); return np.clip(hi - lo, 0.0, None) / r

dall, dimf = 0.095, NS["FIMF"]["central"]; ok_all = True
for f in FOOTS:
    P(f"\n================ [{f}]"); RES["readings"][f] = {}; RES["budget"][f] = {}
    comp = NS["components"]("B", f, 3, "central", SUP)
    def model(bases, cc=comp, cF=CF): return np.concatenate([bb + c["a1"] + cF * c["host"] for bb, c in zip(bases, cc)])
    # check 1: KA-H, CRL1's route
    SM = [sP9[f] * (1 - FC[f][ib]) * c["a2"] for ib, c in enumerate(comp)]
    gH = NS["grade"](np.concatenate([c["base"] + c["a1"] + S + CF * c["host"] for c, S in zip(comp, SM)])); refH = CJ["readings"][f]["M"]["chi2"]
    rel = abs(gH["chi2"] / refH - 1); ok = rel <= 1e-9; ok_all &= ok; RES["checks"][f"KA_H|{f}"] = dict(chi2=gH["chi2"], crl1=refH, rel=rel, pass_=ok)
    P(f"check 1 KA-H: CRL1 reading M chi2 {gH['chi2']:.10f} vs crl1.json {refH:.10f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}")
    # check 2: KA-off
    bOFF = [base_stack("OFF", f, ib, b, dall, dimf, c["bias"]) for ib, (b, c) in enumerate(zip(BINS, comp))]
    g0 = NS["grade"](model(bOFF)); ref0 = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(g0["chi2"] / ref0 - 1)
    same = all(np.array_equal(x, c["base"]) for x, c in zip(bOFF, comp)); ok = rel <= 1e-9; ok_all &= ok
    RES["checks"][f"KA_off|{f}"] = dict(chi2=g0["chi2"], iso1=ref0, rel=rel, bases_bit_identical=same, pass_=ok)
    P(f"check 2 KA-off: density route, added density 0: chi2 {g0['chi2']:.10f} vs ISO1 {ref0:.10f} (rel {rel:.1e}; bases bit-identical {same}) -> {'PASS' if ok else 'FAIL'}")
    # check 3: continuation identity, every lens node in the stacks (central inputs)
    worst = 0.0; nn = 0
    for b in BINS:
        for t in (0, 1):
            wg, _ = b["h"][t]; sh = dall + (dimf if t == 1 else 0.0)
            for j in np.where(wg > 0)[0]:
                Mg = 10 ** (NS["HC"][j] + sh); p, pc, rM, rta, Mo, Mc = lens_layout(f, Mg); rr = RF[RF <= rta]
                worst = max(worst, float(np.max(np.abs(Mc(rr) / Mo(rr) - 1)))); nn += 1
    ok = worst <= 1e-12; ok_all &= ok; RES["checks"][f"continuation|{f}"] = dict(max_rel=worst, lenses=nn, pass_=ok)
    P(f"check 3 continuation identity: M_own,c / M_own - 1 for r <= r_ta over {nn} lens nodes: max {worst:.1e} -> {'PASS' if ok else 'FAIL'}")
    # check 4: density-route two-halo vs KRR1 esd_2h (per-bin r_ex), 0.5-2.7 Mpc
    sel = (RR >= 0.5) & (RR <= 2.7); d4 = []; d4n = []; d4x = []
    for ib, (b, c) in enumerate(zip(BINS, comp)):
        r2 = rho2h(f, ib, b["z"], c["bias"], RFM); ref = sP9[f] * (1 - FC[f][ib]) * NS["esd_2h"](f, b["z"], c["bias"], c["rex"])
        e = NS["esd_at"](M_from_cum(cum(np.where(RFM > c["rex"], r2, 0.0))))
        d4.append(float(np.max(np.abs(e[sel] / ref[sel] - 1)))); d4n.append(float(np.max(np.abs(e[sel] - ref[sel])) / np.max(np.abs(ref[sel]))))
        refx = sP9[f] * (1 - FC[f][ib]) * NS["esd_2h"](f, b["z"], c["bias"], 1e-4); ex = NS["esd_at"](M_from_cum(cum(r2)))
        d4x.append(float(np.max(np.abs(ex[sel] / refx[sel] - 1))))
    ok = max(d4) <= 0.03; ok_all &= ok
    RES["checks"][f"second_route_2h|{f}"] = dict(max_rel_per_bin=d4, max_abs_over_peak_per_bin=d4n, no_exclusion_max_rel_per_bin=d4x, pass_=ok)
    P(f"check 4 density-route two-halo vs esd_2h at r_ex, 0.5-2.7 Mpc: max rel per bin {[f'{x:.1e}' for x in d4]} -> {'PASS' if ok else 'FAIL'}"
      f" (information: |diff| / peak {[f'{x:.1e}' for x in d4n]}; no exclusion {[f'{x:.1e}' for x in d4x]})")
    # check 5: untruncated reference-shape NFW vs Wright & Brainerd
    b = BINS[1]; Mg = 10 ** (b["lmG_med"] + dall + b["fe"] * dimf); p, pc, rM, rta, Mo, Mc = lens_layout(f, Mg)
    rs = p["xs"] * rM; rhos = Mg * p["X"] / (p["mt"] * 4 * math.pi * rs ** 3)
    rhoN = rhos / ((RFM / rs) * (1 + RFM / rs) ** 2); eN = NS["esd_at"](M_from_cum(cum(rhoN))); wbv = NS["wb"](RR, rs, rhos)
    s5 = (RR >= 0.1) & (RR <= 2.7); d5 = float(np.max(np.abs(eN[s5] / wbv[s5] - 1))); ok = d5 <= 0.01; ok_all &= ok
    RES["checks"][f"wright_brainerd|{f}"] = dict(r_s=rs, max_rel=d5, pass_=ok)
    P(f"check 5 untruncated NFW (bin 2's reference shape, r_s {rs:.3f} Mpc) vs Wright & Brainerd, 0.1-2.7 Mpc: max rel {d5:.1e} -> {'PASS' if ok else 'FAIL'}")
    P(f"  checks done [{time.time() - T0:.0f} s]")
    # ---------------- readings
    gr = {"H": gH}
    for lam in LAMS:
        bs = [base_stack(f"E{lam}", f, ib, b, dall, dimf, c["bias"]) for ib, (b, c) in enumerate(zip(BINS, comp))]; gr[f"E({lam})"] = NS["grade"](model(bs))
        if lam == 1.0: bE1 = bs
        if lam == 3.0: bE3 = bs
        P(f"  {gshow(f'E({lam})', gr[f'E({lam})'])}  [{time.time() - T0:.0f} s]")
    bSOFT = [base_stack("SOFT", f, ib, b, dall, dimf, c["bias"]) for ib, (b, c) in enumerate(zip(BINS, comp))]; gr["SOFT"] = NS["grade"](model(bSOFT))
    bSUM = [base_stack("SUM", f, ib, b, dall, dimf, c["bias"]) for ib, (b, c) in enumerate(zip(BINS, comp))]; gr["SUM"] = NS["grade"](model(bSUM))
    P("  " + gshow("H (CRL1 M)", gH)); P("  " + gshow("SOFT (primary)", gr["SOFT"])); P("  " + gshow("SUM (ceiling)", gr["SUM"]))
    RES["readings"][f] = {k: gsum(v) for k, v in gr.items()}
    sh = {gg: gr["SOFT"][gg]["logA"] - gr["E(1.0)"][gg]["logA"] for gg in ("G1M", "G3M")}; RES["shifts"][f] = dict(SOFT_minus_E1=sh)
    P(f"  shift SOFT - E(1): G1M {sh['G1M']:+.4f}, G3M {sh['G3M']:+.4f} dex (data minus model in log A; negative = model raised)")
    # check 6: bite
    d6 = abs(gr["E(3.0)"]["G3M"]["logA"] - gr["E(1.0)"]["G3M"]["logA"]); ok = d6 > 0.005; ok_all &= ok
    RES["checks"][f"bite|{f}"] = dict(d_logA_G3M=d6, pass_=ok); P(f"check 6 T-bite: E(3) moves G3M from E(1) by {d6:.4f} dex -> {'PASS' if ok else 'FAIL'}")
    # check 7: noisy plant
    dS = model(bSOFT); m1 = model(bE1); t = dS - m1; ix = NS["ALLIDX"]; C = NS["COV"][np.ix_(ix, ix)]; Ci = np.linalg.inv(C)
    rng = np.random.default_rng(20261203); dn = dS.copy(); dn[ix] = dS[ix] + rng.multivariate_normal(np.zeros(len(ix)), C)
    w = float(t[ix] @ Ci @ t[ix]); An = float(t[ix] @ Ci @ (dn - m1)[ix] / w); sA = float(1 / math.sqrt(w)); ok = abs(An - 1) <= 3 * sA; ok_all &= ok
    RES["checks"][f"plant_noise|{f}"] = dict(A=An, sigma_A=sA, pass_=ok)
    P(f"check 7 T-plant (SOFT + one covariance draw, seed 20261203): amplitude of SOFT - E(1) {An:.3f} +- {sA:.3f} -> {'PASS' if ok else 'FAIL'}")
    # ---------------- budget per bin at the bin's CENTRAL median mass
    bud = []
    for ib, (b, c) in enumerate(zip(BINS, comp)):
        lgm = b["lmG_med"] + dall + b["fe"] * dimf; Mg = 10 ** lgm; p, pc, rM, rta, Mo, Mc = lens_layout(f, Mg)
        Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); L = 230.0 / (1 + b["z"]); fr = cylfrac(RFM, Rh, L)
        ro = np.diff(Mo(RF)) / DV; rc = np.diff(Mc(RF)) / DV; r2 = rho2h(f, ib, b["z"], c["bias"], RFM); out = RFM > rta
        M2lin = float(np.sum(np.where(out, r2, 0.0) * DV * fr)); own = float(Mo(np.array([rta]))[0]); row = dict(bin=ib + 1, r_ta=rta, R_h=Rh, M_own=own, M_2h_lin_beyond=M2lin)
        dens = {"SOFT": np.maximum(rc, r2), "SUM": rc + r2}
        for lam in LAMS: dens[f"E({lam})"] = np.where(RFM <= lam * rta, rc, 0.0) + np.where(RFM > lam * rta, r2, 0.0)
        for k, dn_ in dens.items():
            add = dn_ - ro; Mb_ = float(np.sum(np.where(out, add, 0.0) * DV * fr)); Mi = float(np.sum(np.where(~out, add, 0.0) * DV))
            row[k] = dict(beyond=Mb_, beyond_over_lin=Mb_ / M2lin, inside=Mi, inside_over_own=Mi / own)
        bud.append(row)
        P(f"  budget bin {ib + 1}: r_ta {rta:.3f} Mpc, R_h {Rh:.2f}; own {own:.3e}; linear two-halo beyond r_ta in the cylinder {M2lin:.3e}; added beyond / linear: "
          + ", ".join(f"{k} {row[k]['beyond_over_lin']:.3f}" for k in ("SOFT", "SUM", "E(0.5)", "E(1.0)", "E(2.0)", "E(5.0)"))
          + "; added inside / own: " + ", ".join(f"{k} {row[k]['inside_over_own']:+.3f}" for k in ("SOFT", "SUM", "E(0.5)")))
    RES["budget"][f] = bud
    # ---------------- information
    info = {}
    for bf in (0.8, 1.2):
        bs = [base_stack("SOFT", f, ib, b, dall, dimf, c["bias"], bf) for ib, (b, c) in enumerate(zip(BINS, comp))]; info[f"SOFT_bias_x{bf}"] = NS["grade"](model(bs))
    compT = NS["components"]("B", f, 3, "top", SUP); dT = NS["FIMF"]["top"]
    for rd in ("SOFT", "SUM"):
        bs = [base_stack(rd, f, ib, b, dall, dT, c["bias"]) for ib, (b, c) in enumerate(zip(BINS, compT))]; info[f"{rd}_top_cF0.024"] = NS["grade"](model(bs, compT, 0.024))
    RES["info"][f] = {k: gsum(v) for k, v in info.items()}
    for k, v in info.items(): P("  info " + gshow(k, v))
    # ---------------- word
    others = [k for k in ["SUM"] + [f"E({l})" for l in LAMS] if gr[k]["pass_"]]
    if gr["SOFT"]["pass_"]: wd = "THE HARD EDGE WAS THE GAP: G11a PASSES WITH A SOFT EDGE"; passing = ["SOFT"]
    elif others: wd = "A SOFT EDGE IS NOT ENOUGH (passing: " + ", ".join(others) + ")"; passing = others
    else: wd = "G11a FAILS WITH ANY EDGE"; passing = []
    for k in passing:
        mx = max(r[k]["beyond_over_lin"] for r in bud)
        if mx > 1: wd += f" ({k} ABOVE THE LINEAR CORRELATED MASS by {100 * (mx - 1):.0f} %)"
        ov = [gg for gg in ("G1M", "G3M") if gr[k][gg]["nsig"] < -2]
        if ov: wd += f" ({k} OVERSHOOTS at {', '.join(ov)})"
    if abs(sh["G1M"]) < 0.005 and abs(sh["G3M"]) < 0.005: wd += "; the edge does not reach the data"
    RES["words"][f] = wd; P(f"WORD [{f}]: {wd}  [{time.time() - T0:.0f} s]")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    P("A check failed: NO VERDICT on the words above."); RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
