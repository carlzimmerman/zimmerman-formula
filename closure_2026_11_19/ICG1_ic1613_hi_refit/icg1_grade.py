#!/usr/bin/env python3
"""ICG1 stage 4 (FROZEN_CRITERIA.md sections 5-8; amendments A1-A4): asymmetric drift, the graded curve, brackets,
Delta_gas(i), known answers KA1-KA4, mutations MU1 / MU3, the Oh i-48 vs i-35 check and the stars comparison.

    OMP_NUM_THREADS=1 python3 -I -B icg1_grade.py   -> icg1.json, icg1.out   (needs icg1_2d.json, icg1_3d.json)
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Form B: no external field."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.argv = sys.argv[:1]
import numpy as np
import icg1_tr as T
import icg1_model as MD
import icg1_law as L

OUT = []; T0 = time.time()
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
D2 = json.load(open(os.path.join(T.HERE, "icg1_2d.json")))
D3 = json.load(open(os.path.join(T.HERE, "icg1_3d.json"))) if os.path.exists(os.path.join(T.HERE, "icg1_3d.json")) else None
KA3OK = bool(D3 and D3["ka3"]["ok"])
VF = T.load_vf()
LAWS = (("B", "canonical", "B canonical"), ("B", "alt", "B alt"), ("N", "canonical", "Newton"), ("M", "canonical", "MOND 1.2e-10"))

def sigma_profile(R, g, source="3d"):
    if source == "3d" and D3 is not None and KA3OK:
        ig = min(D3["igrid"], key=lambda x: abs(x - g["inc"]))
        return np.interp(R, D3["nodes"], D3["free"][str(ig)]["S"])
    # observed single-Gaussian dispersion map, ring median
    Rp, c, s = T.geom_coords(VF["ex"], VF["ny"], g); sg = VF["sg"]; ok = VF["okg"]
    edges = np.r_[R - 10, R[-1] + 10]; out = np.full(len(R), np.nan)
    for k in range(len(R)):
        m = ok & (Rp >= edges[k]) & (Rp < edges[k + 1])
        if m.sum() > 3: out[k] = np.median(sg[m])
    good = np.isfinite(out); return np.interp(R, R[good], out[good])

def build_curve(cv, ad_mode="full", sig_src="3d", use_anc=True):
    R = np.array(cv["R"]); V = np.array(cv["V"]); g = dict(cv["geom"])
    if np.median(V) < 0:                       # PA and PA + 180 are the same fit with Vrot -> -Vrot (orientation only)
        V = -V; g["pa"] = (g["pa"] + 180.0) % 360
    eV = np.array(cv["eV"]); half = 0.5 * np.abs(np.array(cv["Vrec"]) - np.array(cv["Vapp"]))
    Anc = np.nan_to_num(np.array(cv["Anc"]), nan=0.0)
    et = np.sqrt(eV ** 2 + (Anc ** 2 if use_anc else 0) + half ** 2)
    if ad_mode == "none":
        Vc2 = V ** 2 * np.sign(V)
    else:
        edges = np.r_[R - 10, R[-1] + 10]
        prof, _ = T.mom0_profile(edges, g)
        sig = sigma_profile(R, g, sig_src)
        if ad_mode == "const_sigma": sig = np.full_like(sig, np.median(sig))
        ad = T.ad_term(R, prof, sig)
        Vc2 = V ** 2 * np.sign(V) + ad
    keep = Vc2 > 0.25
    Vc = np.sqrt(np.where(keep, Vc2, 1.0))
    eVc = np.abs(V) / Vc * et
    eVc = np.maximum(eVc, 0.1)
    return R[keep], Vc[keep], eVc[keep], g, dict(dropped=int((~keep).sum()), V=V.tolist(), Vc=Vc[keep].tolist())

def run_grade(curve, law, foot, c=None, fixed48=False):
    R, Vc, E, g, _ = curve
    return MD.grade(R, Vc, E, g, law, foot, c=c, fixed48=fixed48)

def main():
    res = {"brackets": {}, "laws": {}, "scan": {}, "ka": {}, "mut": {}}
    P("ICG1 grade: IC 1613 HI re-derived from the LITTLE THINGS NA cube; LGJ1 statistic; form B (canonical / alt), Newton, MOND.")
    P("kappa = 1/2 FITTED; not theory closed. TEST lane; relabels nothing. Form B: no external field.")
    gh = D2["GH"]; pr = gh["profile"]; bt = gh["bootstrap"]
    # ---------------------------------------------------------------- permitted inclination
    lo_u = min(pr["lo2"], bt["p2_5"]); hi_u = max(pr["hi2"], bt["p97_5"])
    P(f"\nInclination from the GH velocity field: best {gh['best']['geom']['inc']:.1f}; chi2 profile 2-sigma {pr['lo2']:.0f}-{pr['hi2']:.0f}; "
      f"bootstrap 95 % {bt['p2_5']:.1f}-{bt['p97_5']:.1f}")
    for nm in ("Gauss", "NA", "R", "LGLBS"):
        p2 = D2[nm]["profile"]
        P(f"   VF {nm:6s}: best {D2[nm]['best']['geom']['inc']:.1f}, 2-sigma {p2['lo2']:.0f}-{p2['hi2']:.0f}")
    lgl = D2["LGLBS"]["profile"]
    lo_u = min(lo_u, lgl["lo2"]); hi_u = max(hi_u, lgl["hi2"])
    if D3 is not None and KA3OK:
        fs = D3["free_summary"]; lo_u = min(lo_u, fs["lo2"]); hi_u = max(hi_u, fs["hi2"])
        P(f"   3D cube : best {fs['best']}, 2-sigma grid {fs['lo2']}-{fs['hi2']}")
    for hn, hv in gh["halves"].items():
        P(f"   half {hn:12s}: best {hv['i']:.1f}, 2-sigma {hv['lo2']:.0f}-{hv['hi2']:.0f} (reported)")
    P(f"   HI morphology i {D2['morph']['inc_HI']:.1f} (LT), {D2['morph']['inc_HI_LGLBS']:.1f} (LGLBS); optical 37.8")
    P(f"=> inclination permitted at 2 sigma (union): {lo_u:.0f}-{hi_u:.0f} deg; reaches 18-25: {'YES' if lo_u <= 25 else 'NO'}")
    res["permitted"] = dict(lo=lo_u, hi=hi_u, reaches_18_25=bool(lo_u <= 25))
    # ---------------------------------------------------------------- KA
    KA = {}
    KA["KA1"] = all(v["ok"] for v in D2["KA1"].values())
    for k, v in D2["KA1"].items():
        P(f"KA1 {k}: best {v['best']:.1f} 2-sigma {v['lo2']:.0f}-{v['hi2']:.0f} V ratio {v['Vratio']:.3f} -> {'PASS' if v['ok'] else 'FAIL'}")
    # KA2 Oh reproduction
    Ro, Vo, Eo = L.oh_curve()
    def ka2(cv, mode):
        R, Vc, E, g, _ = build_curve(cv, ad_mode=mode)
        Rk = R * MD.AS2KPC07
        m = (Ro >= 0.25) & (Ro <= min(2.7, Rk.max()))
        mine = np.interp(Ro[m], Rk, Vc); em = np.interp(Ro[m], Rk, E)
        e2 = em ** 2 + Eo[m] ** 2; w = 1 / e2
        off = float(np.sum(w * (mine - Vo[m])) / np.sum(w)); chi = float(np.sum((mine - Vo[m]) ** 2 / e2) / m.sum())
        return off, chi, int(m.sum())
    ka2r = {}
    for lab in ("O", "O35"):
        for mode in ("none", "full"):
            off, chi, n = ka2(gh[lab], mode); ok = abs(off) <= 3 and chi <= 3
            ka2r[f"{lab}:{mode}"] = dict(offset=off, chi2N=chi, n=n, ok=bool(ok))
            P(f"KA2 Oh geometry {'i 48' if lab == 'O' else 'i 35'} {'raw' if mode == 'none' else 'AD-corrected'}: mean offset (mine - Oh) {off:+.2f} km/s, chi2/N {chi:.2f} over {n} Oh radii <= {min(2.7, max(gh[lab]['R'])*MD.AS2KPC07):.2f} kpc -> {'PASS' if ok else 'fail'}")
    KA["KA2"] = ka2r["O:none"]["ok"] or ka2r["O:full"]["ok"]
    best35 = min(ka2r["O35:none"]["chi2N"], ka2r["O35:full"]["chi2N"]); best48 = min(ka2r["O:none"]["chi2N"], ka2r["O:full"]["chi2N"])
    P(f"   Oh's VizieR curve is reproduced better at i {'35' if best35 < best48 else '48'} (chi2/N {best35:.2f} at 35 vs {best48:.2f} at 48)")
    KA["KA3"] = KA3OK
    if D3: P(f"KA3 3D mock: best {D3['ka3']['best']} V ratio {D3['ka3']['Vratio']:.3f} -> {'PASS' if KA3OK else 'FAIL'}")
    L.HI = L.ic1613_hi(); L.OH = L.oh_curve(); c0 = L.base_cfg("IC 1613")
    k4 = max(abs(L.gas_eval(c0, "B", "canonical")["Delta"] + 0.764), abs(L.gas_eval(c0, "B", "alt")["Delta"] + 0.800))
    KA["KA4"] = k4 <= 2e-3
    P(f"KA4 LGJ1 law copy on Oh's curve: max |Delta - LGJ1| {k4:.2e} -> {'PASS' if KA['KA4'] else 'FAIL'}")
    KAOK = KA["KA1"] and KA["KA2"] and KA["KA4"]
    res["ka"] = dict(KA=KA, KA2=ka2r, ok=KAOK)
    P(f"Known answers for the words: {'ALL PASS' if KAOK else 'FAIL -> NO VERDICT'} (KA3 governs only the 3D numbers)")
    # ---------------------------------------------------------------- primary
    prim = build_curve(gh["F"])
    P(f"\n=== PRIMARY curve: GH velocity field, fit F (i {gh['F']['geom']['inc']:.1f}, PA {gh['F']['geom']['pa']:.1f}), AD from "
      f"{'3D sigma' if KA3OK else 'observed sigma'}; {len(prim[0])} rings ({prim[4]['dropped']} dropped, V_c^2 <= 0.25)")
    preds = {lab: MD.vpred(prim[0], prim[3], law, foot) for law, foot, lab in LAWS}
    P("   R(\")  R(kpc)  V_rot  V_c  e   | B can / B alt / Newton / MOND")
    Vr = np.array(prim[4]["V"])
    for k in range(0, len(prim[0]), 3):
        P(f"   {prim[0][k]:5.0f}  {prim[0][k]*731.14/206265:5.2f}  {np.interp(prim[0][k], gh['F']['R'], Vr):5.1f} {prim[1][k]:5.1f} {prim[2][k]:4.1f} | "
          + " / ".join(f"{preds[l][k]:5.1f}" for l in preds))
    words = {}
    for law, foot, lab in LAWS:
        ev = run_grade(prim, law, foot); w0 = MD.word(ev, KAOK)
        ev["word"] = w0
        P(f"  {lab:14s} Delta_gas {ev['Delta']:+.3f}  s {ev['s']:.3f}  D+2s {ev['Delta']+2*ev['s']:+.3f}  shape chi2 {ev['chi_shape']:.1f} (n_eff {ev['neff']:.0f}) p {ev['p_shape']:.3g} -> {w0}")
        res["laws"][lab] = ev; words[lab] = w0
    # ---------------------------------------------------------------- brackets (form B both footings)
    def curve_at_i(src, inc):
        cvs = D2[src]["curves_i"]; k = min(cvs, key=lambda x: abs(float(x) - inc)); return cvs[k]
    BR = {
        "i = 2-sigma low edge": lambda: build_curve(curve_at_i("GH", lo_u)),
        "i = 2-sigma high edge": lambda: build_curve(curve_at_i("GH", hi_u)),
        "i 48 (Oh geometry fit O)": lambda: build_curve(gh["O"]),
        "i 35 (Oh Fig. A.56 line)": lambda: build_curve(gh["O35"]),
        "morphological i (HI)": lambda: build_curve(gh["M_HI"]),
        "morphological i (optical 37.8)": lambda: build_curve(gh["M_opt"]),
        "VF single Gaussian": lambda: build_curve(D2["Gauss"]["F"]),
        "VF release NA moment-1": lambda: build_curve(D2["NA"]["F"]),
        "VF release robust moment-1": lambda: build_curve(D2["R"]["F"]),
        "VF LGLBS 30\" moment-1": lambda: build_curve(D2["LGLBS"]["F"]),
        "AD none": lambda: build_curve(gh["F"], ad_mode="none"),
        "AD sigma constant": lambda: build_curve(gh["F"], ad_mode="const_sigma"),
        "AD observed sigma": lambda: build_curve(gh["F"], sig_src="obs"),
        "no A_nc in error": lambda: build_curve(gh["F"], use_anc=False),
    }
    if D3 is not None and KA3OK:
        def c3(inc):
            ig = min(D3["igrid"], key=lambda x: abs(x - inc)); f = D3["free"][str(ig)]
            g = dict(D3["geom"]); g["inc"] = float(ig)
            Rn = np.array(D3["nodes"]); Vn = np.array(f["V"]); Sn = np.array(f["S"])
            edges = np.r_[Rn - 30, Rn[-1] + 30]; prof, _ = T.mom0_profile(edges, g)
            ad = T.ad_term(Rn, prof, Sn); Vc2 = Vn ** 2 + ad; keep = Vc2 > 0.25
            # error: 2D ring scatter terms at the same radii (3D formal errors not used)
            et = np.interp(Rn, gh["F"]["R"], np.sqrt(np.array(gh["F"]["eV"]) ** 2 + np.nan_to_num(np.array(gh["F"]["Anc"])) ** 2
                                                       + 0.25 * (np.array(gh["F"]["Vrec"]) - np.array(gh["F"]["Vapp"])) ** 2))
            Vc = np.sqrt(np.where(keep, Vc2, 1)); return Rn[keep], Vc[keep], np.maximum(np.abs(Vn) / Vc * et, 0.1)[keep], g, {}
        BR["3D curve at the 2D best i"] = lambda: c3(gh["F"]["geom"]["inc"])
        BR["3D curve at the 3D best i"] = lambda: c3(D3["free_summary"]["best"])
    CB = {"[M/H] -1.71": dict(Z=-1.71), "[M/H] -0.71": dict(Z=-0.71), "gas: Oh 2015 M_gas": dict(gas="oh"), "D 759": dict(D=759.0)}
    for law, foot, lab in LAWS[:2]:
        w0 = words[lab]; flips = []; br = {}
        P(f"\n  brackets, {lab} (primary {w0}):")
        items = [(k, f, None, False) for k, f in BR.items()] + [(k, lambda: prim, v, False) for k, v in CB.items()] + [("gas profile fixed at i 48 (LGJ1's)", lambda: prim, None, True)]
        for bn, fn, cfgmod, f48 in items:
            cv = fn(); cc = MD.cfg(**cfgmod) if cfgmod else None
            e2 = run_grade(cv, law, foot, c=cc, fixed48=f48); w2 = MD.word(e2, KAOK)
            br[bn] = dict(Delta=e2["Delta"], s=e2["s"], p=e2["p_shape"], word=w2, inc=cv[3]["inc"])
            if w2 != w0: flips.append(bn)
            P(f"      {bn:34s} i {cv[3]['inc']:5.1f}  Delta {e2['Delta']:+.3f} s {e2['s']:.3f} D+2s {e2['Delta']+2*e2['s']:+.3f} p {e2['p_shape']:.3g} -> {w2}")
        final = w0 + (", FRAGILE" if flips else "")
        res["brackets"][lab] = dict(br=br, flips=flips, final=final)
        P(f"   => IC 1613 gas (re-derived) [{lab}]: {final} (flipped by: {flips})")
    # ---------------------------------------------------------------- Delta_gas(i) scan
    P("\nDelta_gas(i) with the ring curve refitted at each fixed i (GH VF, AD), and Delta chi2 of the velocity field:")
    scan = {lab: [] for _, _, lab in LAWS}; ii = []
    for k in sorted(D2["GH"]["curves_i"], key=float):
        inc = float(k); cv = build_curve(D2["GH"]["curves_i"][k]); ii.append(inc)
        for law, foot, lab in LAWS:
            scan[lab].append(run_grade(cv, law, foot)["Delta"])
    ii = np.array(ii); dchi = np.array(D2["GH"]["profile"]["dchi"])
    for inc in (12, 15, 18, 20, 22, 25, 28, 30, 35, 40, 48, 55, 65):
        j = int(np.argmin(np.abs(ii - inc)))
        P(f"   i {inc:3d}: Delta chi2 {dchi[j]:7.1f} | B can {scan['B canonical'][j]:+.3f}  B alt {scan['B alt'][j]:+.3f}  Newton {scan['Newton'][j]:+.3f}  MOND {scan['MOND 1.2e-10'][j]:+.3f}")
    for lab in ("B canonical", "B alt", "Newton", "MOND 1.2e-10"):
        s = np.array(scan[lab]); cross = [float(np.interp(0, [s[j], s[j + 1]], [ii[j], ii[j + 1]]) if s[j] > s[j + 1] else np.interp(0, [s[j + 1], s[j]], [ii[j + 1], ii[j]]))
                                          for j in range(len(s) - 1) if (s[j] - 0) * (s[j + 1] - 0) <= 0]
        res["scan"][lab] = dict(i=ii.tolist(), Delta=s.tolist(), i_zero=cross)
        P(f"   {lab}: Delta_gas = 0 at i = {[round(x, 1) for x in cross]}; Delta chi2 there {[round(float(np.interp(x, ii, dchi)), 1) for x in cross]}")
    # law-constrained fits (2D reported; 3D reported)
    if D3 is not None:
        for lab, v in D3["law"].items():
            P(f"   3D law-constrained {lab}: best i {v['best']}, Delta chi2 vs free {v['dchi_best']:.1f} (line {res.get('line', 0) or 0:.0f})")
    # ---------------------------------------------------------------- stars (A2c)
    R14 = 1.4 / (759.0 / 206265); R20 = 2.0 / (731.14 / 206265)
    Vc14 = float(np.interp(R14, prim[0], prim[1])); e14 = float(np.interp(R14, prim[0], prim[2]))
    Vc20 = float(np.interp(R20, prim[0], prim[1])) if R20 <= prim[0][-1] else float("nan")
    e20 = float(np.interp(R20, prim[0], prim[2])) if R20 <= prim[0][-1] else float("nan")
    c14 = abs(Vc14 - 18.7) <= 2 * math.hypot(e14, 1.65); c20 = abs(Vc20 - 15.0) <= 2 * math.hypot(e20, 2.0) if np.isfinite(Vc20) else False
    res["stars"] = dict(Vc14=Vc14, e14=e14, Vc20=Vc20, e20=e20, c14=bool(c14), c20=bool(c20))
    P(f"\nStars (A2c): gas V_c(1.4 kpc @759) {Vc14:.1f} +- {e14:.1f} vs Kirby-based 18.7 +1.7 -1.6 -> {'consistent' if c14 else 'NOT consistent'}; "
      f"V_c(2.0 kpc @731) {Vc20:.1f} +- {e20:.1f} vs MUSE 15 +- 2 -> {'consistent' if c20 else 'NOT consistent'}")
    # ---------------------------------------------------------------- mutations MU1 / MU3
    import icg1 as I
    v, ev, ok = I.pick_vf("GH")
    g48 = dict(I.REF); Rr = np.array(gh["F"]["R"])
    edges = np.r_[Rr - 10, Rr[-1] + 10]; prof, _ = T.mom0_profile(edges, g48)
    sig = sigma_profile(Rr, g48); ad = T.ad_term(Rr, prof, sig)
    Vc = MD.vpred(Rr, g48, "B", "canonical"); Vrot = np.sqrt(np.maximum(Vc ** 2 - ad, 0))
    vm = I.mock_vf(ok, ev, 48.0, lambda R: np.interp(R, Rr, Vrot), seed=11, g=dict(g48, pa=gh["O"]["geom"]["pa"]))
    rm, trm, _ = I.run_vf("MU1 law mock", vm, ev, ok & np.isfinite(vm), do_profile=False)
    cvm = build_curve(rm["F"]); em = run_grade(cvm, "B", "canonical"); wm = MD.word(em, True)
    bites1 = not (abs(em["Delta"]) < 2 * em["s"])
    P(f"MU1 law mock (B canonical V_c minus AD at i 48): fit i {rm['F']['geom']['inc']:.1f}, Delta_gas {em['Delta']:+.3f} s {em['s']:.3f} -> {wm}  "
      f"({'pipeline NOT biased low' if not bites1 else 'BITES: pipeline biased'})")
    e15 = run_grade((prim[0], prim[1] * 1.5, prim[2], prim[3], {}), "B", "canonical")
    d15 = e15["Delta"] - res["laws"]["B canonical"]["Delta"]
    P(f"MU3 V x 1.5: Delta shift {d15:+.4f} (expect +0.3522) -> {'BITES' if abs(d15 - 0.35218) < 1e-3 else 'FAIL'}")
    res["mut"] = dict(MU1=dict(Delta=em["Delta"], s=em["s"], word=wm, inc=rm["F"]["geom"]["inc"]), MU3=d15)
    mfn = os.path.join(T.HERE, "icg1_MUTATE_2d.json")
    if os.path.exists(mfn):
        m2 = json.load(open(mfn))
        P(f"MU2 receding half reflected: median Vrot {m2['MU2']['medV']:.2f} km/s (primary median {np.median(gh['F']['V']):.2f}) -> "
          f"{'BITES' if m2['MU2']['medV'] < 5 else 'check chi2'}")
        res["mut"]["MU2"] = m2["MU2"]
    json.dump(res, open(os.path.join(T.HERE, "icg1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    P(f"done {time.time()-T0:.0f} s")
    open(os.path.join(T.HERE, "icg1.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
