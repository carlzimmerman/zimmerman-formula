"""QAC2 power forecast and twins (criteria sections 5, 6, 10; commit ae09cad302). POST HOC, information only.

Mock skies only: no subsample of the data is fitted here and no split value of the data is formed. The truth is the full
baseline at l_max 6 (QAC1's ladder already printed g_R there). Writes qac2_forecast.out / .json in the lane folder.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import qac2_common as C
P = C.P
NMOCK = 500; SEED = 20261204; NTW = 10


def comp_stats(names, V, VF):
    """Null mean / sd of D for each of the 17 comparisons; returns list of dicts."""
    ix = {n: i for i, n in enumerate(names)}
    out = []
    for n in names:
        if n.endswith("::part"):
            f, part, _ = n.split("::")
            D = V[ix[n]] - V[ix[f"{f}::{part}::comp"]]
            out.append(dict(family=f, part=part, mean=float(D.mean()), sd=float(D.std(ddof=1)),
                            sd_part=float(V[ix[n]].std(ddof=1)), sd_comp=float(V[ix[f"{f}::{part}::comp"]].std(ddof=1))))
    D = VF[0] - V[ix["FULL::l3"]]
    out.append(dict(family="U", part="unreliable_astrometry flagged", mean=float(D.mean()), sd=float(D.std(ddof=1)),
                    sd_part=float(VF[0].std(ddof=1)), sd_comp=float(V[ix["FULL::l3"]].std(ddof=1))))
    return out


def comp_D(names, V, VF):
    ix = {n: i for i, n in enumerate(names)}
    rows = []
    for n in names:
        if n.endswith("::part"):
            f, part, _ = n.split("::")
            rows.append(V[ix[n]] - V[ix[f"{f}::{part}::comp"]])
    rows.append(VF[0] - V[ix["FULL::l3"]])
    return np.array(rows)


def twin_read(Dt, stats, powered):
    """z of each comparison in each twin mock; flagged = powered and |z| >= z_K."""
    mu = np.array([s["mean"] for s in stats])[:, None]; sd = np.array([s["sd"] for s in stats])[:, None]
    z = (Dt - mu) / sd
    flagged = (np.abs(z) >= C.ZK) & powered[:, None]
    return z, flagged


if __name__ == "__main__":
    P("QAC2 forecast and twins (criteria ae09cad302). POST HOC, information only. Mocks only; no subsample of data fitted.")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    B = C.build_baseline()
    S, F = B["S"], B["F"]
    P("split meta:", json.dumps(B["meta"]))
    for f, parts in B["fam"].items():
        P(f"  {f}: " + "; ".join(f"{n} N {int(m.sum())}" for n, m in parts))
    names, Wr, WF, raws, cid = C.build_weights(B)
    P(f"weight rows {len(names)}; flagged row 1")
    V = C.mock_values(Wr, B["truth"], B["res"], NMOCK, SEED)
    VF = C.mock_values(WF, B["truthF"], B["resF"], NMOCK, SEED + 1)
    ix = {n: i for i, n in enumerate(names)}
    stats = comp_stats(names, V, VF)
    f_full = B["tr"]["chi2_dof"]
    uni = B["uni"]
    P(f"\n== Calibration and power (500 Rademacher mocks; z_K = {C.ZK}; difference 0.5e-10) ==")
    P("  full-sample chi2/dof at l_max 6 (truth) = %.3f; formal sigma below is uninflated x sqrt(that)" % f_full)
    comps = C.comparisons(B["fam"])
    for s, (f, part, m, mc) in zip(stats, comps + [("U", None, None, None)]):
        if f != "U":
            sfp = C.formal_sigma(S, 3, np.nonzero(m & uni)[0], f_full); sfc = C.formal_sigma(S, 3, np.nonzero(mc & uni)[0], f_full)
        else:
            sfp = C.formal_sigma(F, 3, np.nonzero(B["uniF"])[0], f_full); sfc = C.formal_sigma(S, 3, np.nonzero(uni)[0], f_full)
        s["sf_part"], s["sf_comp"] = sfp, sfc
        s["sf_D"] = float(np.hypot(sfp, sfc))
        s["power"] = C.power(s["sd"])
        s["powered"] = s["power"] >= 0.80
        P(f"  {s['family']:3s} {s['part']:28s} mock offset {s['mean']:+.4f}; sd_mock(D) {s['sd']:.4f} (formal {s['sf_D']:.4f}, "
          f"ratio {s['sd']/s['sf_D']:.3f}); part sd {s['sd_part']:.4f} / formal {sfp:.4f}; power {s['power']:.3f} -> "
          f"{'POWERED' if s['powered'] else 'NO POWER (no word)'}")
    powered = np.array([s["powered"] for s in stats])
    # ladder sds
    lad = {}
    for key, pre in (("FULL", "FULL::"), ("|b|<30", "Hside::|b|<30::"), ("|b|>=30", "Hside::|b|>=30::")):
        lad[key] = {}
        for lm in (1, 2, 4, 5, 6):
            d = V[ix[pre + f"l{lm}"]] - V[ix[pre + "l3"]]
            lad[key][lm] = dict(mean=float(d.mean()), sd=float(d.std(ddof=1)))
        P(f"  ladder {key}: sd_mock[g_R(l) - g_R(3)] " + ", ".join(f"l{lm} {lad[key][lm]['sd']:.4f} (offset {lad[key][lm]['mean']:+.4f})"
                                                                   for lm in (1, 2, 4, 5, 6)))
    # path 2
    D1 = V[ix["H::|b|<30::part"]] - V[ix["H::|b|<30::comp"]]
    D2 = V[ix["P2::|b|<30"]] - V[ix["P2::|b|>=30"]]
    p2 = dict(mean_D2=float(D2.mean()), sd_D2=float(D2.std(ddof=1)), sd_D2_D1=float((D2 - D1).std(ddof=1)),
              mean_D2_D1=float((D2 - D1).mean()), corr=float(np.corrcoef(D1, D2)[0, 1]))
    P(f"  path 2 (cells + polynomial basis) on H: offset {p2['mean_D2']:+.4f}, sd {p2['sd_D2']:.4f}; "
      f"sd(D2 - D1) {p2['sd_D2_D1']:.4f} -> agreement tolerance 3 x = {3*p2['sd_D2_D1']:.4f}; corr(D1, D2) {p2['corr']:.3f}; "
      f"path-2 power {C.power(p2['sd_D2']):.3f}")

    # ------------------------------------------------ twins
    P("\n== Twins (10 fresh mock skies each, seed %d) ==" % (SEED + 7))
    tw = {}
    # TW1 uniform +0.5e-10 along Galactic x on every source (baseline and flagged)
    injS = C.glide_inj(S, [0.5, 0, 0]); injF = C.glide_inj(F, [0.5, 0, 0])
    Vt = C.mock_values(Wr, B["truth"], B["res"], NTW, SEED + 7, inj=injS)
    VFt = C.mock_values(WF, B["truthF"], B["resF"], NTW, SEED + 8, inj=injF)
    z, fl = twin_read(comp_D(names, Vt, VFt), stats, powered)
    n_uniform = int((~fl.any(0)).sum())
    tw["TW1"] = dict(n_uniform=n_uniform, pass_=n_uniform >= 9, full_shift=float((Vt[ix["FULL::l3"]]).mean() - V[ix["FULL::l3"]].mean()))
    P(f"  TW1 uniform +0.5e-10: full-sample shift {tw['TW1']['full_shift']:+.3f}; reads uniform in {n_uniform} of 10 "
      f"(pass >= 9) -> {'PASS' if tw['TW1']['pass_'] else 'FAIL'}")
    # TW2 low latitude only, amplitude so that the full estimator rises by 0.5
    band = np.abs(S.b) < 20
    unit = C.glide_inj(S, [1.0, 0, 0], band)
    resp = float(Wr[ix["FULL::l3"]] @ unit.astype(np.float32).reshape(-1))
    amp = 0.5 / resp
    Vt = C.mock_values(Wr, B["truth"], B["res"], NTW, SEED + 7, inj=unit * amp)
    VFt = C.mock_values(WF, B["truthF"], B["resF"], NTW, SEED + 8)
    z, fl = twin_read(comp_D(names, Vt, VFt), stats, powered)
    j = [i for i, s in enumerate(stats) if s["family"] == "G1" and s["part"] == "|b|<20"][0]
    n_hit = int(((z[j] >= C.ZK) & powered[j]).sum())
    tw["TW2"] = dict(band_amp=amp, response_per_unit=resp, n_flagged=n_hit, pass_=n_hit >= 8, z=z[j].tolist())
    P(f"  TW2 |b| < 20 only: in-band amplitude {amp:.3f}e-10 (full-sample response {resp:.3f} per unit); G1 |b|<20 "
      f"z = {np.round(z[j], 2).tolist()}; flagged {n_hit} of 10 (pass >= 8) -> {'PASS' if tw['TW2']['pass_'] else 'FAIL'}")
    # TW3b: g_R reversed on b < 0 (inject -2 x truth's Galactic x glide there)
    gx = float(C.proj(C.P6)[0] @ B["tr"]["x"])
    inj = C.glide_inj(S, [-2 * gx, 0, 0], S.b <= 0)
    Vt = C.mock_values(Wr, B["truth"], B["res"], NTW, SEED + 7, inj=inj)
    z, fl = twin_read(comp_D(names, Vt, VFt), stats, powered)
    j = [i for i, s in enumerate(stats) if s["family"] == "G2"][0]
    n_hit = int(((np.abs(z[j]) >= C.ZK) & powered[j]).sum())
    tw["TW3b"] = dict(n_flagged=n_hit, pass_=n_hit >= 9, z=z[j].tolist())
    P(f"  TW3b g_R reversed on b < 0: G2 z = {np.round(z[j], 1).tolist()}; flagged {n_hit} of 10 (pass >= 9) -> "
      f"{'PASS' if tw['TW3b']['pass_'] else 'FAIL'}")
    # TW3a: QAC1's own mutate switch on the conversion of the full-sample frozen fit
    D = C.Q.Data(S.ra_deg, S.dec_deg, S.mu[:, 0] / 1e3, S.mu[:, 1] / 1e3, S.sa / 1e3, S.sd / 1e3, S.corr, S.G, lmax=3)
    r = C.Q.fit(D, 3)
    C.Q.MUT = "3"; cm = C.Q.convert(r); C.Q.MUT = "0"; C.Q.M_GAL = None
    c0 = C.Q.convert(r)
    caught = (cm["gR"] <= 0) or abs(cm["gR"] * 1e10 - 2.668) > 0.001
    r1_unmut = abs(c0["gR"] * 1e10 - 2.668) <= 0.001 and abs(c0["n_kept"] - 2150225) <= 2
    tw["TW3a"] = dict(gR_mutated=cm["gR"] * 1e10, caught=bool(caught), pass_=bool(caught and r1_unmut))
    P(f"  TW3a conversion mutated (Galactic x row negated): g_R {cm['gR']*1e10:+.3f} -> R1 would "
      f"{'FAIL (CAUGHT)' if caught else 'PASS (NOT CAUGHT)'}; unmutated R1 path g_R {c0['gR']*1e10:.4f}, kept {c0['n_kept']} -> "
      f"{'PASS' if tw['TW3a']['pass_'] else 'FAIL'} (the full-sample value is QAC1's, already known)")
    keepQ = r["keep"]
    del D

    # ------------------------------------------------ paired release test: power and TWP (no paired fit here)
    PS, idx4, c3, c4 = C.build_pair(B, keepQ)
    PS.basis("pair")
    P(f"\n== Paired release test forecast: {PS.N} common sources (baseline kept by the frozen full-sample fit and in DR3) ==")
    allp = np.arange(PS.N)
    Wp = C.weights(PS, 3, allp, ("gR", "gphi", "az"))
    Wp = np.moveaxis(Wp, 2, 0).reshape(3, -1).astype(np.float32)
    zero = np.zeros_like(PS.y)
    Vp = C.mock_values(Wp, zero, PS.y, NMOCK, SEED + 3)   # residual about zero (no fit): slightly conservative
    sdp = Vp.std(1, ddof=1); covp = np.cov(Vp)
    powp = C.power(sdp[0], 0.5, 3.0)
    P(f"  sd_mock of g_R(Delta) {sdp[0]:.4f} (g_phi {sdp[1]:.4f}, a_z {sdp[2]:.4f}); power at 0.5e-10 with |z| >= 3: "
      f"{powp:.3f} -> {'POWERED' if powp >= 0.8 else 'NOT DECIDABLE'}")
    injP = C.glide_inj(PS, [0.5, 0, 0])
    Vt = C.mock_values(Wp, zero, PS.y, NTW, SEED + 9, inj=injP)
    zt = Vt[0] / sdp[0]
    Vn = C.mock_values(Wp, zero, PS.y, NTW, SEED + 10)
    ci = np.linalg.inv(covp)
    chi_n = np.einsum("in,ij,jn->n", Vn, ci, Vn)
    null_ok = int(((np.abs(Vn[0] / sdp[0]) < 3) & (chi_n < 14.16)).sum())
    tw["TWP"] = dict(n_detect=int((np.abs(zt) >= 3).sum()), n_null_ok=null_ok, z_inj=zt.tolist(),
                     pass_=bool((np.abs(zt) >= 3).sum() >= 8 and null_ok >= 9))
    P(f"  TWP +0.5e-10 injected: z = {np.round(zt, 2).tolist()}; detected {tw['TWP']['n_detect']} of 10 (pass >= 8); "
      f"null quiet {null_ok} of 10 (pass >= 9) -> {'PASS' if tw['TWP']['pass_'] else 'FAIL'}")
    allpass = all(t["pass_"] for t in tw.values())
    P(f"\nTWINS: {'ALL PASS' if allpass else 'A TWIN FAILED -> the lane word will be NO WORD'}")
    P("Powered comparisons: " + ", ".join(f"{s['family']} {s['part']}" for s in stats if s["powered"]))
    P("Unpowered (no word): " + (", ".join(f"{s['family']} {s['part']}" for s in stats if not s["powered"]) or "none"))
    out = dict(meta=B["meta"], stats=stats, ladder=lad, path2=p2, twins=tw, paired=dict(N=PS.N, sd=sdp.tolist(),
               power=powp), z_K=C.ZK, K=C.K, nmock=NMOCK, seed=SEED, truth_gR=gx, universe=int(uni.sum()),
               universe_flag=int(B["uniF"].sum()))
    json.dump(C.clean(out), open(os.path.join(C.HERE, "qac2_forecast.json"), "w"), indent=1)
    open(os.path.join(C.HERE, "qac2_forecast.out"), "w").write("\n".join(C.LOG) + "\n")
