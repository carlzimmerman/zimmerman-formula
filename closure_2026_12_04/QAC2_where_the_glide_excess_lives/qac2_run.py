"""QAC2 run (criteria ae09cad302; forecast and twins committed before this run). POST HOC, information only.

Checks R1 / R2, the 17 split comparisons with mock-calibrated z, the second path on H, the l_max ladder, the paired
DR4 - DR3 release test, the contamination forward model, the words. One run. Writes qac2_run.out / .json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import qac2_common as C
from qac2_forecast import comp_stats, NMOCK, SEED
P = C.P
Q = C.Q


def qfit(Dobj, mask=None):
    return Q.convert(Q.fit(Dobj, 3, mask=mask))


def gal3(x):
    return C.proj(len(x)) @ x


def sample_d(kind, sinb, rng):
    n = len(sinb)
    if kind == "halo":
        a, b = 5.0 ** -0.5, 100.0 ** -0.5
        return (a + rng.uniform(0, 1, n) * (b - a)) ** -2.0
    h, lo, hi = (0.9, 0.5, 20.0) if kind == "thick" else (0.3, 0.1, 10.0)
    grid = np.linspace(lo, hi, 4000)
    out = np.empty(n)
    sb = np.abs(sinb); bins = np.minimum((sb * 20).astype(int), 19)
    for k in range(20):
        m = bins == k
        if not m.any():
            continue
        s = (k + 0.5) / 20
        pdf = grid ** 2 * np.exp(-grid * s / h); cdf = np.cumsum(pdf); cdf /= cdf[-1]
        out[m] = np.interp(rng.uniform(0, 1, m.sum()), cdf, grid)
    return out


if __name__ == "__main__":
    P("QAC2 run (criteria ae09cad302). POST HOC, information only. One run.")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    P("The glide does not depend on the footing; QAC1's frozen labels stand and are not re-scored here.")
    B = C.build_baseline()
    S, F, uni = B["S"], B["F"], B["uni"]
    names, Wr, WF, raws, cid = C.build_weights(B)
    ix = {n: i for i, n in enumerate(names)}
    V = C.mock_values(Wr, B["truth"], B["res"], NMOCK, SEED)
    del Wr
    VF = C.mock_values(WF, B["truthF"], B["resF"], NMOCK, SEED + 1)
    stats = comp_stats(names, V, VF)
    fc = json.load(open(os.path.join(C.HERE, "qac2_forecast.json")))
    for s, f0 in zip(stats, fc["stats"]):
        assert abs(s["sd"] - f0["sd"]) < 1e-6 and s["part"] == f0["part"], "mocks differ from the committed forecast"
        s["power"], s["powered"] = f0["power"], f0["powered"]
    twins_pass = all(t["pass_"] for t in fc["twins"].values())
    P(f"mocks reproduce the committed forecast exactly; twins from the forecast: {'ALL PASS' if twins_pass else 'A TWIN FAILED'}")

    # ---------------- R1 / R2
    D = Q.Data(S.ra_deg, S.dec_deg, S.mu[:, 0] / 1e3, S.mu[:, 1] / 1e3, S.sa / 1e3, S.sd / 1e3, S.corr, S.G, lmax=3)
    rfull = Q.fit(D, 3); cfull = Q.convert(rfull)
    R1 = abs(cfull["gR"] * 1e10 - 2.668) <= 0.001 and abs(cfull["n_kept"] - 2150225) <= 2
    P(f"\nR1: full baseline through QAC1's code: g_R {cfull['gR']*1e10:.4f} +- {cfull['s_gR']*1e10:.4f}, kept {cfull['n_kept']}, "
      f"g_phi {cfull['gphi']*1e10:.3f} +- {cfull['s_gphi']*1e10:.3f}, a_z {cfull['az']*1e10:.3f} +- {cfull['s_az']*1e10:.3f} -> "
      f"{'PASS' if R1 else 'FAIL'}")
    lad_full = {3: cfull["gR"] * 1e10}
    ref = {4: 2.692, 5: 2.692, 6: 2.660}
    R2 = True
    rep3 = C.fit_replica(S, 3, np.ones(S.N, bool)); g3 = float(gal3(rep3["x"])[0])
    R2 &= abs(g3 - cfull["gR"] * 1e10) <= 0.001
    P(f"R2: replica l_max 3 g_R {g3:.4f} vs QAC1 code {cfull['gR']*1e10:.4f}")
    for lm in (1, 2, 4, 5, 6):
        r = C.fit_replica(S, lm, np.ones(S.N, bool)); lad_full[lm] = float(gal3(r["x"])[0])
        if lm in ref:
            R2 &= abs(lad_full[lm] - ref[lm]) <= 0.002
            P(f"R2: replica l_max {lm} g_R {lad_full[lm]:.4f} vs QAC1 {ref[lm]:.3f}")
    P(f"R2 -> {'PASS' if R2 else 'FAIL'}")

    # ---------------- split comparisons
    P(f"\n== Split comparisons (frozen fit, l_max 3; z calibrated on {NMOCK} mocks; z_K = {C.ZK}) ==")
    comps = C.comparisons(B["fam"])
    rows = []
    for s, (f, part, m, mc) in zip(stats[:-1], comps):
        cp, cc = qfit(D, m), qfit(D, mc)
        rows.append((s, cp, cc))
    cU = qfit(Q.Data(F.ra_deg, F.dec_deg, F.mu[:, 0] / 1e3, F.mu[:, 1] / 1e3, F.sa / 1e3, F.sd / 1e3, F.corr, F.G, lmax=3))
    rows.append((stats[-1], cU, cfull))
    table = []
    for s, cp, cc in rows:
        Dv = (cp["gR"] - cc["gR"]) * 1e10
        z = (Dv - s["mean"]) / s["sd"]; zr = Dv / s["sd"]
        flagged = s["powered"] and abs(z) >= C.ZK
        r = dict(family=s["family"], part=s["part"], gR_part=cp["gR"] * 1e10, gR_comp=cc["gR"] * 1e10,
                 sf_part=cp["s_gR"] * 1e10, sf_comp=cc["s_gR"] * 1e10, gphi_part=cp["gphi"] * 1e10, az_part=cp["az"] * 1e10,
                 gphi_comp=cc["gphi"] * 1e10, az_comp=cc["az"] * 1e10,
                 N_part=cp["n_of"], kept_part=cp["n_kept"], N_comp=cc["n_of"], D=Dv, offset=s["mean"], sd=s["sd"], z=z, z_raw=zr,
                 z_after=C.z_after(z), power=s["power"], powered=s["powered"], flagged=bool(flagged))
        table.append(r)
        P(f"  {r['family']:3s} {r['part']:28s} g_R {r['gR_part']:.3f} (N {r['N_part']}) vs {r['gR_comp']:.3f} (N {r['N_comp']}); "
          f"D {Dv:+.3f}, offset {s['mean']:+.3f}, sd {s['sd']:.3f}: z {z:+.2f} (raw {zr:+.2f}; after allowance {r['z_after']:.2f}); "
          f"power {s['power']:.2f}{'' if s['powered'] else ' NO POWER'}{'  <-- FLAGGED' if flagged else ''}")
        P(f"        part g_phi {r['gphi_part']:+.3f}, a_z {r['az_part']:+.3f}; complement g_phi {r['gphi_comp']:+.3f}, a_z {r['az_comp']:+.3f}")

    # ---------------- second path on H
    fH = B["fam"]["H"]
    v2 = {side: C.path2_value(S, np.nonzero(m & uni)[0], raws[side]) for side, m in fH}
    D2 = v2["|b|<30"] - v2["|b|>=30"]
    D2m = V[ix["P2::|b|<30"]] - V[ix["P2::|b|>=30"]]
    D1m = V[ix["H::|b|<30::part"]] - V[ix["H::|b|<30::comp"]]
    z2 = (D2 - D2m.mean()) / D2m.std(ddof=1)
    hrow = table[0]; tol = 3 * (D2m - D1m).std(ddof=1)
    same = (abs(z2) >= C.ZK) == (abs(hrow["z"]) >= C.ZK)
    agree = abs(D2 - hrow["D"]) <= tol and same
    P(f"\nPath 2 (cells + polynomial basis, universe per D1): g_R |b|<30 {v2['|b|<30']:.3f}, |b|>=30 {v2['|b|>=30']:.3f}; "
      f"D2 {D2:+.3f} (z {z2:+.2f}) vs D1 {hrow['D']:+.3f} (z {hrow['z']:+.2f}); |D2 - D1| {abs(D2-hrow['D']):.3f} vs tolerance "
      f"{tol:.3f}; same threshold decision {same} -> {'AGREE' if agree else 'DISAGREE (H carries no word)'}")

    # ---------------- supplementary joint fit J (DEPARTURES D3; information only, never the lane's word)
    P("\n== Supplementary joint fit J (DEPARTURES D3; information only) ==")
    uidx = np.nonzero(uni)[0]
    jcomps = comps
    Wj = np.zeros((len(jcomps), 2 * S.N), np.float32)
    cJ = np.zeros(33); cJ[30:33] = C.M_GAL[0] * C.TO_SI * 1e10
    for k, (f, part, m, mc) in enumerate(jcomps):
        ind = m.astype(np.float64)
        Nm = np.zeros((33, 33))
        for ii in C._chunks(uidx):
            A_ = np.asarray(S.B[ii, :, :30], dtype=np.float64)
            Aa = np.concatenate([A_, A_[:, :, :3] * ind[ii][:, None, None]], 2).reshape(-1, 33); Nm += Aa.T @ Aa
        vJ = np.linalg.solve(Nm, cJ)
        Wk = np.zeros((S.N, 2), np.float32)
        for ii in C._chunks(uidx):
            A_ = np.asarray(S.B[ii, :, :30], dtype=np.float64)
            Aa = np.concatenate([A_, A_[:, :, :3] * ind[ii][:, None, None]], 2)
            Wk[ii] = np.einsum("nkp,p->nk", Aa, vJ)
        Wj[k] = Wk.reshape(-1)
    VJ = C.mock_values(Wj, B["truth"], B["res"], NMOCK, SEED)
    muJ, sdJ = VJ.mean(1), VJ.std(1, ddof=1)
    powJ = np.array([C.power(x) for x in sdJ]); pwJ = powJ >= 0.80
    for (f, part, m, mc), a, b_, pw in zip(jcomps, muJ, sdJ, powJ):
        P(f"  J {f:3s} {part:28s} mock offset {a:+.4f}, sd {b_:.4f}, power {pw:.3f} -> {'POWERED' if pw >= 0.8 else 'NO POWER'}")
    def jread(Vt):
        z = (Vt - muJ[:, None]) / sdJ[:, None]
        return z, (np.abs(z) >= C.ZK) & pwJ[:, None]
    twJ = {}
    Vt = C.mock_values(Wj, B["truth"], B["res"], 10, SEED + 7, inj=C.glide_inj(S, [0.5, 0, 0]))
    z, fl = jread(Vt); n = int((~fl.any(0)).sum()); twJ["TW1"] = dict(n=n, pass_=n >= 9)
    amp = fc["twins"]["TW2"]["band_amp"]
    Vt = C.mock_values(Wj, B["truth"], B["res"], 10, SEED + 7, inj=C.glide_inj(S, [amp, 0, 0], np.abs(S.b) < 20))
    z, fl = jread(Vt); j = [i for i, c in enumerate(jcomps) if c[0] == "G1" and c[1] == "|b|<20"][0]
    n = int(((z[j] >= C.ZK) & pwJ[j]).sum()); twJ["TW2"] = dict(n=n, z=z[j].tolist(), pass_=n >= 8)
    gx = fc["truth_gR"]
    Vt = C.mock_values(Wj, B["truth"], B["res"], 10, SEED + 7, inj=C.glide_inj(S, [-2 * gx, 0, 0], S.b <= 0))
    z, fl = jread(Vt); j = [i for i, c in enumerate(jcomps) if c[0] == "G2"][0]
    n = int(((np.abs(z[j]) >= C.ZK) & pwJ[j]).sum()); twJ["TW3b"] = dict(n=n, z=z[j].tolist(), pass_=n >= 9)
    twJ_pass = all(t["pass_"] for t in twJ.values())
    P(f"  J twins: TW1 uniform {twJ['TW1']['n']} of 10 (>= 9); TW2 |b|<20 flagged {twJ['TW2']['n']} of 10 (>= 8), z "
      f"{np.round(twJ['TW2']['z'], 1).tolist()}; TW3b N/S flagged {twJ['TW3b']['n']} of 10 (>= 9), z {np.round(twJ['TW3b']['z'], 1).tolist()} -> "
      f"{'ALL PASS' if twJ_pass else 'A J TWIN FAILED'}")
    jtab = []
    for k, (f, part, m, mc) in enumerate(jcomps):
        Dv = float(Wj[k] @ S.y.astype(np.float32).reshape(-1))
        z = (Dv - muJ[k]) / sdJ[k]
        r = dict(family=f, part=part, D=Dv, offset=float(muJ[k]), sd=float(sdJ[k]), z=float(z), z_after=C.z_after(z),
                 power=float(powJ[k]), powered=bool(pwJ[k]), flagged=bool(pwJ[k] and abs(z) >= C.ZK))
        jtab.append(r)
        P(f"  J {f:3s} {part:28s} D {Dv:+.3f}, offset {muJ[k]:+.3f}, sd {sdJ[k]:.3f}: z {z:+.2f} (after allowance {r['z_after']:.2f}); "
          f"power {powJ[k]:.2f}{'' if pwJ[k] else ' NO POWER'}{'  <-- FLAGGED' if r['flagged'] else ''}")
    pJ = [t for t in jtab if t["powered"]]
    fJ = [t for t in pJ if abs(t["z"]) >= C.ZK]
    gJ = (any(t["family"] in ("H", "G1", "G2") for t in pJ), any(t["family"] in ("E1", "E2") for t in pJ),
          any(t["family"] == "M" for t in pJ))
    if not (R1 and R2 and twJ_pass):
        jword = "NO WORD"
    elif fJ:
        jword = "THE EXCESS LIVES IN A PART OF THE SAMPLE: " + "; ".join(
            f"{t['part'] if t['D'] > 0 else 'complement of ' + t['part']} ({t['family']}, z {t['z']:+.2f}, {t['z_after']:.2f} after the allowance)"
            for t in fJ)
    elif all(gJ):
        jword = "THE EXCESS IS UNIFORM"
    else:
        jword = "NOT DECIDABLE (no power)"
    P(f"  supplementary J word (information only): {jword}")
    del Wj

    # ---------------- ladder
    P("\n== l_max ladder ==")
    lad = {"FULL": lad_full}
    for side, m in fH:
        lad[side] = {}
        for lm in range(1, 7):
            if lm == 3:
                lad[side][3] = [t for t in table if t["family"] == "H"][0]["gR_part" if side == "|b|<30" else "gR_comp"]
            else:
                r = C.fit_replica(S, lm, m); lad[side][lm] = float(gal3(r["x"])[0])
    moves = False
    for key in ("FULL", "|b|<30", "|b|>=30"):
        fl = fc["ladder"][key]
        dev = {lm: lad[key][lm] - lad[key][3] for lm in (1, 2, 4, 5, 6)}
        zz = {lm: (dev[lm] - fl[str(lm)]["mean"]) / fl[str(lm)]["sd"] for lm in (1, 2, 4, 5, 6)}
        mv = max(abs(dev[lm]) / fl[str(lm)]["sd"] for lm in (4, 5, 6)) > 3
        moves |= mv
        P(f"  {key:8s} " + ", ".join(f"l{lm} {lad[key][lm]:.3f}" for lm in range(1, 7)) +
          f"; |g(l) - g(3)| / sd for l 4..6: " + ", ".join(f"{abs(dev[lm])/fl[str(lm)]['sd']:.2f}" for lm in (4, 5, 6)) +
          f" (offset-corrected z l1..6: " + ", ".join(f"{zz[lm]:+.2f}" for lm in (1, 2, 4, 5, 6)) + f") -> {'MOVES' if mv else 'steady'}")
    DH = {lm: lad["|b|<30"][lm] - lad["|b|>=30"][lm] for lm in range(1, 7)}
    P("  D_H by l_max: " + ", ".join(f"l{lm} {DH[lm]:+.3f}" for lm in range(1, 7)))
    P(f"  ladder word: the radial component {'MOVES with l_max' if moves else 'does not move with l_max (within 3 sd)'}")

    # ---------------- paired release test
    P("\n== Paired release test (DR4 - DR3, same sources) ==")
    PS, idx4, c3, c4 = C.build_pair(B, rfull["keep"]); PS.basis("pair")
    DP = Q.Data(PS.ra_deg, PS.dec_deg, PS.mu[:, 0] / 1e3, PS.mu[:, 1] / 1e3, PS.sa / 1e3, PS.sd / 1e3, PS.corr, PS.G, lmax=3)
    rP = Q.fit(DP, 3); cP = Q.convert(rP)
    xP = rP["x"]; x0 = xP.copy(); x0[:3] = 0
    A = DP.A
    # chunked model to keep memory low
    def amodel(x):
        out = np.empty((PS.N, 2))
        for s in range(0, PS.N, 200000):
            out[s:s + 200000] = np.einsum("nkp,p->nk", A[s:s + 200000].astype(np.float64), x)
        return out
    truthP = amodel(x0); resP = PS.y - amodel(xP)
    keepP = rP["keep"]; kidx = np.nonzero(keepP)[0]
    Wp = C.weights(PS, 3, kidx, ("gR", "gphi", "az"))
    Wpr = np.moveaxis(Wp, 2, 0).reshape(3, -1).astype(np.float32)
    resPk = resP.copy(); resPk[~keepP] = 0
    Vp = C.mock_values(Wpr, truthP, resPk, NMOCK, SEED + 3)
    sdp = Vp.std(1, ddof=1); covp = np.cov(Vp)
    gP = np.array([cP["gR"], cP["gphi"], cP["az"]]) * 1e10
    lin = np.array([float((Wp[:, :, k] * PS.y).sum()) for k in range(3)])
    zP = gP[0] / sdp[0]; chi3 = float(gP @ np.linalg.solve(covp, gP))
    powP = C.power(sdp[0], 0.5, 3.0)
    P(f"  common sources {PS.N}; Delta fit kept {cP['n_kept']}; chi2/dof (DR3 weights) {cP['chi2_dof']:.3f}")
    P(f"  Delta glide: g_R {gP[0]:+.3f}, g_phi {gP[1]:+.3f}, a_z {gP[2]:+.3f} (linear estimator check {np.round(lin, 3).tolist()}); "
      f"formal sd g_R {cP['s_gR']*1e10:.3f}; mock sd {np.round(sdp, 3).tolist()}")
    P(f"  z_P = {zP:+.2f}; chi2_3 = {chi3:.2f} (threshold 14.16); power at 0.5e-10 {powP:.3f}")
    # analytic expectation
    w = Wp[:, :, 0].astype(np.float64)
    v1 = w[:, 1] / PS.l22; v0 = (w[:, 0] - PS.l21 * v1) / PS.l11            # coefficients on Delta mu (uas/yr)
    def cmat(ea, ed, r):
        a, d = ea * 1e3, ed * 1e3
        return np.stack([np.stack([a * a, r * a * d], 1), np.stack([r * a * d, d * d], 1)], 1)
    C3 = cmat(c3["ea"], c3["ed"], c3["corr"]); C4 = cmat(c4["ea"], c4["ed"], c4["corr"])
    ev, evec = np.linalg.eigh(C3 - C4)
    Cn = np.einsum("nij,nj,nkj->nik", evec, np.maximum(ev, 0), evec)
    vv = np.stack([v0, v1], 1)
    var_n = float(np.einsum("ni,nij,nj->", vv[kidx], Cn[kidx], vv[kidx]))
    var_i = float(np.einsum("ni,nij,nj->", vv[kidx], (C3 + C4)[kidx], vv[kidx]))
    var_3 = float(np.einsum("ni,nij,nj->", vv[kidx], C3[kidx], vv[kidx]))
    rmu = np.stack([PS.l11 * resP[:, 0], PS.l21 * resP[:, 0] + PS.l22 * resP[:, 1]], 1)
    pd = (ev.min(1) > 0) & keepP
    chi_n = float(np.einsum("ni,nij,nj->", rmu[pd], np.linalg.inv(Cn[pd]), rmu[pd])) / (2 * pd.sum())
    chi_i = float(np.einsum("ni,nij,nj->", rmu[keepP], np.linalg.inv((C3 + C4)[keepP]), rmu[keepP])) / (2 * keepP.sum())
    chi_3 = float(np.einsum("ni,nij,nj->", rmu[keepP], np.linalg.inv(C3[keepP]), rmu[keepP])) / (2 * keepP.sum())
    ratio = np.median(np.sqrt(C4[:, 0, 0] / C3[:, 0, 0]))
    P(f"  analytic sd of g_R(Delta): nested (C3 - C4) {np.sqrt(var_n):.4f}; DR3 alone {np.sqrt(var_3):.4f}; independent "
      f"(C3 + C4) {np.sqrt(var_i):.4f}; mock {sdp[0]:.4f}. Median sigma4/sigma3 (pmra) {ratio:.3f}; C3 - C4 positive definite "
      f"for {int(pd.sum())} of {int(keepP.sum())} kept")
    P(f"  chi2/dof of the Delta residual: nested {chi_n:.3f} (PD sources), DR3 alone {chi_3:.3f}, independent {chi_i:.3f}")
    c3s = Q.Data(c3["ra"], c3["dec"], c3["pmra"], c3["pmdec"], c3["ea"], c3["ed"], c3["corr"], c3["G"], lmax=3)
    g3c = qfit(c3s); del c3s
    c4s = Q.Data(PS.ra_deg, PS.dec_deg, c4["pmra"], c4["pmdec"], c4["ea"], c4["ed"], c4["corr"], PS.G, lmax=3)
    g4c = qfit(c4s); del c4s
    P(f"  same sources, each release alone: DR3 g_R {g3c['gR']*1e10:.3f} +- {g3c['s_gR']*1e10:.3f} (A {g3c['A']:.3f}); "
      f"DR4 g_R {g4c['gR']*1e10:.3f} +- {g4c['s_gR']*1e10:.3f} (A {g4c['A']:.3f}); difference {(g4c['gR']-g3c['gR'])*1e10:+.3f}")
    ladP = {}
    for lm in range(1, 7):
        r = C.fit_replica(PS, lm, np.ones(PS.N, bool)); ladP[lm] = float(gal3(r["x"])[0])
    P("  paired ladder g_R(Delta): " + ", ".join(f"l{lm} {ladP[lm]:+.3f}" for lm in range(1, 7)))
    del DP, A

    # ---------------- contamination forward model
    P("\n== Contamination forward model (information; criteria 9) ==")
    Wc = C.weights(S, 3, np.nonzero(uni)[0], ("gR", "gphi", "az"))
    X = np.sqrt((B["res"] ** 2).sum(1)); thr = Q.KAPPA_CLIP * np.median(X)
    rng = np.random.default_rng(SEED + 11)
    pops = {"halo": [11.1, 247.24, 7.25], "thick": [11.1, 62.24, 7.25], "thin": [11.1, 12.24, 7.25]}
    gobs = dict(gphi=cfull["gphi"] * 1e10, s_gphi=cfull["s_gphi"] * 1e10, az=cfull["az"] * 1e10, s_az=cfull["s_az"] * 1e10)
    nclip_obs = S.N - cfull["n_kept"]
    contam = []
    uidx = np.nonzero(uni)[0]
    for pop, vg in pops.items():
        v = C.M_GAL.T @ np.array(vg)
        for place in ("all", "|b|<30"):
            pool = uidx if place == "all" else uidx[np.abs(S.b[uidx]) < 30]
            n = int(round(0.01 * len(uidx)))
            ch = rng.choice(pool, n, replace=False)
            d = sample_d(pop, np.sin(np.radians(S.b[ch])), rng)
            u = S.u[ch]
            vt = v[None, :] - (u @ v)[:, None] * u
            muv = -vt / (4.74047 * d[:, None]) * 1e3                      # microarcsec/yr
            mu2 = np.stack([(S.ea[ch] * muv).sum(1), (S.ed[ch] * muv).sum(1)], 1)
            inj = S.whiten(mu2, ch)
            Xn = np.sqrt(((B["res"][ch] + inj) ** 2).sum(1)); surv = Xn <= thr
            dg = np.array([float((Wc[ch][surv, :, k] * inj[surv]).sum()) for k in range(3)])
            nclip = int((~surv).sum())
            row = dict(pop=pop, place=place, n=n, n_clip=nclip, dgR=dg[0], dgphi=dg[1], daz=dg[2],
                       med_mu=float(np.median(np.linalg.norm(mu2, axis=1))))
            if dg[0] > 0:
                fn = 0.01 * 0.5 / dg[0]; sc = fn / 0.01
                row.update(f_needed=fn, nclip_pred=nclip * sc, gphi_clean=gobs["gphi"] - dg[1] * sc,
                           az_clean=gobs["az"] - dg[2] * sc)
                ok = (fn <= 1.0 and nclip * sc <= nclip_obs and abs(row["gphi_clean"] - 0) <= 3 * gobs["s_gphi"]
                      and abs(row["az_clean"] + 0.04) <= 3 * gobs["s_az"])
                row["word"] = "CAN" if ok else "CANNOT"
            else:
                row.update(f_needed=None, word="CANNOT (lowers g_R)")
            contam.append(row)
            P(f"  {pop:5s} on {place:6s}: 1 % = {n} stars, median |mu| {row['med_mu']:.0f} uas/yr, clipped {nclip}; per 1 %: "
              f"dg_R {dg[0]:+.4f}, dg_phi {dg[1]:+.4f}, da_z {dg[2]:+.4f}e-10"
              + (f"; f_needed {row['f_needed']*100:.2f} %, predicted clipped {row['nclip_pred']:.0f} (observed {nclip_obs}), "
                 f"cleaned g_phi {row['gphi_clean']:+.3f}, a_z {row['az_clean']:+.3f}" if row.get("f_needed") else "")
              + f" -> {row['word']}")
    del Wc

    # ---------------- words
    P("\n== Words ==")
    powered_rows = [t for t in table if t["powered"] and not (t["family"] == "H" and not agree)]
    flagged = [t for t in powered_rows if abs(t["z"]) >= C.ZK]
    groups = dict(lat=any(t["family"] in ("H", "G1", "G2") for t in powered_rows),
                  ecl=any(t["family"] in ("E1", "E2") for t in powered_rows),
                  mag=any(t["family"] == "M" for t in powered_rows))
    if not (R1 and R2 and twins_pass):
        split_word = "NO WORD"
    elif flagged:
        names_ = []
        for t in flagged:
            hi = t["part"] if t["D"] > 0 else f"complement of {t['part']}"
            names_.append(f"{hi} ({t['family']}, z {t['z']:+.2f}, {t['z_after']:.2f} after the allowance)")
        split_word = "THE EXCESS LIVES IN A PART OF THE SAMPLE: " + "; ".join(names_)
    elif all(groups.values()):
        split_word = "THE EXCESS IS UNIFORM"
    else:
        split_word = "NOT DECIDABLE (no power)"
    if not (R1 and R2 and twins_pass):
        rel_word = "NO WORD"
    elif abs(zP) >= 3 or chi3 >= 14.16:
        rel_word = "THE TWO RELEASES DISAGREE ON THE SAME SOURCES"
    elif powP >= 0.8:
        rel_word = "THE TWO RELEASES AGREE ON THE SAME SOURCES"
    else:
        rel_word = "NOT DECIDABLE (no power)"
    word = "NO WORD" if not (R1 and R2 and twins_pass) else f"{split_word}; {rel_word}"
    big = max(table, key=lambda t: abs(t["z"]))
    P(f"  largest |z|: {big['family']} {big['part']}: D {big['D']:+.3f}, z {big['z']:+.2f}, {big['z_after']:.2f} after the allowance "
      f"(power {big['power']:.2f})")
    P(f"  WORD: {word}")
    P(f"  supplementary J word (information only, DEPARTURES D3): {jword}")
    out = dict(R1=R1, R2=R2, twins_pass=twins_pass, full=cfull, ladder=lad, D_H=DH, ladder_moves=moves, table=table,
               path2=dict(values=v2, D2=D2, z2=z2, tol=tol, agree=agree), paired=dict(N=PS.N, g=gP.tolist(), sd=sdp.tolist(),
               z=zP, chi3=chi3, power=powP, sd_nested=np.sqrt(var_n), sd_dr3=np.sqrt(var_3), sd_indep=np.sqrt(var_i),
               chi_nested=chi_n, chi_dr3=chi_3, chi_indep=chi_i, dr3_alone=g3c, dr4_alone=g4c, ladder=ladP,
               kept=cP["n_kept"]), contamination=contam, split_word=split_word, release_word=rel_word, word=word,
               largest=big, J=dict(table=jtab, twins=twJ, word=jword))
    json.dump(C.clean(out), open(os.path.join(C.HERE, "qac2_run.json"), "w"), indent=1)
    open(os.path.join(C.HERE, "qac2_run.out"), "w").write("\n".join(C.LOG) + "\n")
