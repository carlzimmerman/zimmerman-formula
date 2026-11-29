"""HSD2 stage O: windows, outcome, kill tests K1-K5, labels, LCDM comparison (FROZEN_CRITERIA.md sections 2-4, 6).
Usage: python3 hsd2_stageO.py [--mutate]. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."""
import sys, json, math
import numpy as np
from scipy.special import erfc
import hsd2_lib as L

MUT = "--mutate" in sys.argv
SUF = "_MUTATE" if MUT else ""
log = L.Log(L.HERE / f"hsd2_stageO{SUF}.out")
log(L.NOTE); log("HSD2 stage O" + (" MUTATE" if MUT else ""))
W = json.load(open(L.HERE / "hsd2_stageW.json"))
Q = L.Q
EPS = 10 ** np.arange(-6.0, 0.0001, 0.05)
LEVELS = ["RATE", "ENERGY", "FAV1e6", "FAV1e5", "FAV1e4"]
LEVEL_TEXT = {"RATE": "heat at a constant rate over the halo's settling time, shared by all its gas (primary)",
              "ENERGY": "the whole halo's E1 settling energy timed exactly to the central collapse",
              "FAV1e6": "the whole halo's deep-well settling energy lands only on the central 1e6 Msun of gas, timed to its collapse",
              "FAV1e5": "the whole halo's deep-well settling energy lands only on the central 1e5 Msun of gas, timed to its collapse",
              "FAV1e4": "the whole halo's deep-well settling energy lands only on the central 1e4 Msun of gas, timed to its collapse"}
NHS_L = (1e-10, 1e-4); RHO_BH_MAX = 6.5e5; Q_IGM_MAX_EV = 18.8
K3A_KEV, K3B_KEV, KT_KEV = 0.41, 4.4, 4.0
LRD = (5.1e-5, 7.5e-5)
res = {"header": L.NOTE, "mutate": MUT, "footings": {}}


def abundance(name):
    cz = Q.cosmo(name); s = Q.camb_spectra(name); rho = Q.RHO_CRIT_H2 * float(s["omega_cb"])
    sig = Q.sigma_tophat(Q.P_on_grid(s), rho)
    ncum = Q.n_cum_fine(sig, list(s["z"]), rho)
    return dict(s=s, h=cz["h"], Om=float(s["omega_m_tot"]), OL=float(s["OL"]), rho=rho, sig=sig, ncum=ncum)


def n_between(ab, z, lo, hi):
    a = Q.n_above(ab["ncum"], z, lo); b = Q.n_above(ab["ncum"], z, hi) if hi < 1e14 else 0.0
    return max(a - b, 0.0)


AB = {n: abundance(n) for n in ("canonical", "alt", "lcdm")}
n_at10 = {n: Q.n_above(AB[n]["ncum"], 10.0, Q.M_of_T(1e4, 10.0, AB[n]["h"], AB[n]["Om"], AB[n]["OL"])) for n in AB}
log(f"atomic-halo abundance n(>M(1e4 K), z 10): canonical {n_at10['canonical']:.4e}, alt {n_at10['alt']:.4e}, LCDM {n_at10['lcdm']:.4e} cMpc^-3")

for foot in L.FOOTS:
    cz = L.Cos(foot); ab = AB[foot]; R = {"cells": []}
    pf = 1.0
    if MUT:
        prim = json.load(open(L.HERE / "hsd2_results.json"))["footings"][foot]
        pf = 1e4 if not prim["levels"]["RATE"]["E_allow_nonempty"] else 1e-4
        log(f"\n[MUTATE] {foot}: planted P_1 x {pf:g} in the primary path")
    log(f"\n=================== {foot} (R_c {cz.Rc:.4f}, a0 {L.A0[foot]:.4e} m/s^2)")
    cells = []
    for c in W["cells"][foot]:
        if not c["atomic"]: continue
        hp = cz.halo(c["M"], c["z"]); P1 = hp["P1"] * pf
        p = c["primary"]
        eu, _, _ = L.eps_unbind(hp, P1)
        emax = min(1.0, eu)
        E1 = P1 * hp["t_set"]
        emin = {"RATE": p["A_min"] / P1, "ENERGY": p["E_need_erg"] / E1}
        for Md in (1e6, 1e5, 1e4):
            emin[f"FAV{Md:.0e}".replace("+0", "")] = p["E_need_erg"] / (E1 * L.DEEP * max(1.0, cz.fb * c["M"] / Md))
        # growth from this cell's z
        grow = {f"{Ms:.0e}_D{D}": Q.log_M_reached(Ms, c["z"], ab["s"], D) for Ms in (1e4, 1e5, 1e6) for D in (1.0, 0.5)}
        GQ = grow["1e+06_D1.0"] >= 6.9
        # bin
        lg = math.log10(c["M"]); lo = max(10 ** (lg - 0.25), Q.M_of_T(1e4, c["z"], ab["h"], ab["Om"], ab["OL"]))
        hi = 10 ** (lg + 0.25) if c["M"] < 9e8 else 1e14
        nb = n_between(ab, c["z"], lo, hi)
        cells.append(dict(M=c["M"], z=c["z"], emin=emin, emax=emax, eps_unbind=eu, GQ=GQ, n_bin=nb, grow=grow, hp=hp))
        log(f"z {c['z']:5.1f} logM {lg:4.2f} G_Q {GQ} n_bin {nb:.3e} | eps_max {emax:.3f} | eps_min " +
            " ".join(f"{k} {v:.3e}" for k, v in emin.items()) + " | logM(z_obs) 1e5 D1/D0.5 "
            f"{grow['1e+05_D1.0']:.2f}/{grow['1e+05_D0.5']:.2f}")
    zs = sorted(set(c["z"] for c in cells))
    n_atomic_z = {z: sum(c["n_bin"] for c in cells if c["z"] == z) for z in zs}

    # ---------------- K2a and K4 inputs (level-independent)
    sig10 = None
    lnM = np.linspace(math.log(Q.M_of_T(2e3, 10.0, ab["h"], ab["Om"], ab["OL"])), math.log(1e13), 400)
    i10 = int(np.argmin(np.abs(Q.Z_FINE - 10.0)))
    ncum10 = np.interp(lnM, Q.LNM, ab["ncum"][i10])
    dndlnM = -np.gradient(ncum10, lnM)
    Ms = np.exp(lnM)
    fcoll_w = Ms * dndlnM / ab["rho"]                                   # mass fraction per ln M
    e_perH, ebind_perH, eu10 = [], [], []
    for M in Ms:
        hp = cz.halo(M, 10.0)
        e_perH.append(cz.Rc * hp["e1"] * L.MH / L.X_H)
        ebind_perH.append(1.5 * L.KB * hp["Tvir"] * (1 + L.Y_HE))
        eu10.append(L.eps_unbind(hp, hp["P1"] * pf)[0])
    e_perH = np.array(e_perH); ebind_perH = np.array(ebind_perH); eu10 = np.array(eu10)
    Q1 = float(np.trapz(fcoll_w * e_perH, lnM)) / L.EV               # eV per H at eps 1 (all escapes)
    fcoll10 = float(np.trapz(fcoll_w, lnM))
    def q_refined(e):
        net = np.where(e > eu10, np.maximum(e * e_perH - ebind_perH, 0.0), 0.0)
        return float(np.trapz(fcoll_w * net, lnM)) / L.EV
    log(f"K2a: f_coll(T_vir >= 2e3 K, z 10) = {fcoll10:.4f}; q_max = {Q1:.3f} x eps eV per H (line {Q_IGM_MAX_EV} eV)")
    # K4: collapsed fraction at z 1100
    zn = np.asarray(ab["s"]["z"]); i80 = int(np.argmax(zn)); sig80 = float(ab["sig"][i80, 0])
    c0 = Q.cosmo(foot); Or = Q.OMR_H2 / c0["h"] ** 2; Omc = (c0["ob"] + c0["oc"]) / c0["h"] ** 2; aeq = Or / Omc
    D = lambda zz: 1 + 1.5 / (1 + zz) / aeq
    sig1100 = sig80 * D(1100.0) / D(float(zn[i80]))
    fc1100 = float(erfc(Q.DELTA_C / (math.sqrt(2) * sig1100)))
    K4_fires = fc1100 > 1e-6
    log(f"K4: sigma(1e3 Msun) z {zn[i80]:.0f} = {sig80:.3f}; growth ratio {D(1100.0)/D(float(zn[i80])):.4f}; sigma(z 1100) = "
        f"{sig1100:.4f}; f_coll(z 1100) = {fc1100:.3e} (line 1e-6) -> {'FIRES' if K4_fires else 'does not fire'}")
    # K2b ceilings (reported)
    vfm = lambda v: 0.5 * L.MP * (v * 1e5) ** 2 / L.EV                # eV per m_p
    k2b_strict = 0.578 / (cz.Rc * vfm(30.0) * 0.76); k2b_len = 0.578 / (cz.Rc * vfm(10.0) * 0.23)
    log(f"K2b (reported): forest-fold ceiling eps <= {k2b_strict:.4f} (v_f 30, f_fold 0.76) to {k2b_len:.3f} (v_f 10, f_fold 0.23)")
    K3a = K3A_KEV / (cz.Rc * 1.5 * KT_KEV); K3b = K3B_KEV / (cz.Rc * L.DEEP * 1.5 * KT_KEV)
    log(f"K3 ceilings: K3a (r500-r200, E1, kT 4 keV) eps <= {K3a:.5f} [kT 6: {K3A_KEV/(cz.Rc*9):.5f}]; "
        f"K3b (< r500, deep well) eps <= {K3b:.5f} [kT 6: {K3B_KEV/(cz.Rc*L.DEEP*9):.5f}]")

    R["K4"] = dict(sigma80=sig80, sigma1100=sig1100, fcoll1100=fc1100, fires=bool(K4_fires))
    R["K2a"] = dict(fcoll10=fcoll10, q_max_per_eps_eV=Q1)
    R["K2b"] = dict(ceiling_strict=k2b_strict, ceiling_lenient=k2b_len)
    R["K3"] = dict(K3a=K3a, K3b=K3b)
    R["levels"] = {}
    for lev in LEVELS:
        inwin = np.array([[c["emin"][lev] <= e <= c["emax"] for e in EPS] for c in cells])     # (ncell, neps)
        gq = np.array([c["GQ"] for c in cells])
        E_allow = inwin[gq].any(axis=0) if gq.any() else np.zeros(len(EPS), bool)
        # n_seed(eps): max over z of summed n of in-window cells
        nz = np.array([[sum(c["n_bin"] for j, c in enumerate(cells) if c["z"] == z and inwin[j, k]) for k in range(len(EPS))] for z in zs])
        n_seed = nz.max(axis=0)
        F10 = nz[zs.index(10.0)] / n_atomic_z[10.0] if 10.0 in zs else np.zeros(len(EPS))
        ex1 = (1e4 * n_seed > RHO_BH_MAX) | (F10 >= 0.5)
        qmax = EPS * Q1
        qref = np.array([q_refined(e) if qm >= Q_IGM_MAX_EV else 0.0 for e, qm in zip(EPS, qmax)])
        ex2 = (qmax >= Q_IGM_MAX_EV) & (qref >= Q_IGM_MAX_EV)
        ceil3 = K3a if lev in ("RATE", "ENERGY") else K3b
        ex3 = EPS > ceil3
        ex4 = np.ones(len(EPS), bool) if K4_fires else np.zeros(len(EPS), bool)
        surv = E_allow & ~ex1 & ~ex2 & ~ex3 & ~ex4
        fires = {k: bool(E_allow.any() and not (E_allow & ~ex).any()) for k, ex in (("K1", ex1), ("K2a", ex2), ("K3", ex3), ("K4", ex4))}
        joint = bool(E_allow.any() and not surv.any())
        lo_i = max(c["emin"][lev] for c, g in zip(cells, gq) if g); hi_i = min(c["emax"] for c, g in zip(cells, gq) if g)
        inter_empty = lo_i > hi_i
        K5_fires = inter_empty and not E_allow.any()
        k5_partial = inter_empty and E_allow.any()
        k2b_cond = bool(surv.any() and (EPS[surv] > k2b_len).all())
        d = dict(E_allow_nonempty=bool(E_allow.any()), E_allow_range=[float(EPS[E_allow].min()), float(EPS[E_allow].max())] if E_allow.any() else None,
                 n_open_cells=int(sum(inwin[j].any() for j in range(len(cells)) if gq[j])),
                 open_cells=[(cells[j]["z"], round(math.log10(cells[j]["M"]), 2)) for j in range(len(cells)) if gq[j] and inwin[j].any()],
                 fires=fires, joint=joint, K5=dict(intersection=[lo_i, hi_i], empty=bool(inter_empty), fires=bool(K5_fires), partial=bool(k5_partial)),
                 surv_range=[float(EPS[surv].min()), float(EPS[surv].max())] if surv.any() else None, K2b_condition=k2b_cond,
                 ceiling_K3=ceil3)
        if surv.any():
            es = EPS[surv]; ns = n_seed[surv]
            d["n_seed_at_surv_min"] = float(ns[0]); d["n_seed_at_surv_max"] = float(ns[-1])
            d["F10_surv"] = [float(F10[surv].min()), float(F10[surv].max())]
            d["rho_seed_1e4_surv_max"] = float(1e4 * ns.max())
            d["seed_cells_at_surv_min"] = [(c["z"], round(math.log10(c["M"]), 2)) for j, c in enumerate(cells) if inwin[j, np.where(surv)[0][0]]]
            d["seed_cells_at_surv_max"] = [(c["z"], round(math.log10(c["M"]), 2)) for j, c in enumerate(cells) if inwin[j, np.where(surv)[0][-1]]]
        R["levels"][lev] = d
        log(f"\n-- level {lev}: E_allow {'empty' if not E_allow.any() else f'{EPS[E_allow].min():.3e}..{EPS[E_allow].max():.3e}'}"
            f" ({d['n_open_cells']} open G_Q cells: {d['open_cells']})")
        log(f"   fires: {fires}; JOINT {joint}; K5 intersection [{lo_i:.3e}, {hi_i:.3e}] empty {inter_empty} -> K5 fires {K5_fires}, partial {k5_partial}")
        log(f"   K3 ceiling {ceil3:.5f}; surviving eps: {d['surv_range']}; K2b condition {k2b_cond}")
        if surv.any():
            log(f"   n_seed at smallest / largest surviving eps: {d['n_seed_at_surv_min']:.3e} / {d['n_seed_at_surv_max']:.3e} cMpc^-3 "
                f"(LRD {LRD[0]:.1e}-{LRD[1]:.1e}); F(z 10) {d['F10_surv'][0]:.3f}-{d['F10_surv'][1]:.3f}; rho_seed(1e4) max "
                f"{d['rho_seed_1e4_surv_max']:.3e} (line {RHO_BH_MAX:.1e})")
            log(f"   seeding cells at smallest surviving eps: {d['seed_cells_at_surv_min']}; at largest: {d['seed_cells_at_surv_max']}")
        # reported: the K1 numbers over E_allow
        if E_allow.any():
            j0 = np.where(E_allow)[0]
            log("   E_allow scan (eps: n_seed, F10, qmax eV, K1/K2a/K3 excl): " + "; ".join(
                f"{EPS[k]:.2e}: {n_seed[k]:.2e}, {F10[k]:.2f}, {qmax[k]:.2f}, {int(ex1[k])}{int(ex2[k])}{int(ex3[k])}" for k in j0[::4]))

    # ---------------- label
    lv = R["levels"]; label = None; conds = []
    for lev in LEVELS:
        d = lv[lev]
        if d["surv_range"] is not None:
            if lev == "RATE" and not d["K2b_condition"] and not d["K5"]["partial"]:
                label = "H-SETTLEHEAT SURVIVES"; break
            if lev != "RATE": conds.append(LEVEL_TEXT[lev])
            if d["K2b_condition"]: conds.append("the clock does not stand in the forest's folded filaments")
            if d["K5"]["partial"]: conds.append("seeds form only in the cells whose window contains eps_h")
            label = "ALLOWED ONLY IF " + "; ".join(conds); used = lev; break
    if label is None:
        parts = []
        if not lv["RATE"]["E_allow_nonempty"]: parts.append("W")
        for lev in LEVELS:
            d = lv[lev]
            if d["E_allow_nonempty"]:
                fs = [k for k, v in d["fires"].items() if v] + (["K5"] if d["K5"]["fires"] else []) + (["JOINT"] if d["joint"] and not any(d["fires"].values()) else [])
                parts.append(f"{lev}: {'+'.join(fs)}")
        label = "FAILS AT " + "; ".join(parts); used = None
    label += " (NOT ADOPTED)"
    # vs LCDM
    r_h = n_at10[foot] / n_at10["lcdm"]
    n_settle = lv[used]["n_seed_at_surv_min"] if used else 0.0
    if label.startswith("H-SETTLEHEAT SURVIVES"): n_settle = lv["RATE"]["n_seed_at_surv_min"]
    Rhi = r_h + n_settle / NHS_L[1]; Rlo = r_h + n_settle / NHS_L[0]
    cmp_ = "MORE" if Rhi > 10 else ("FEWER" if Rlo < 0.1 else "SAME")
    R.update(label=label, level_used=used, r_h=r_h, n_settle=n_settle, R_hi=Rhi, R_lo=Rlo, vs_lcdm=cmp_)
    log(f"\nLABEL {foot}: {label}")
    log(f"vs LCDM: r_h {r_h:.4f}; n_settle {n_settle:.3e}; n_HS,B/n_HS,L = {Rhi:.3g} (upper LCDM end) / {Rlo:.3g} (lower) -> {cmp_} heavy seeds")
    if used and lv[used].get("n_seed_at_surv_max"):
        nmx = lv[used]["n_seed_at_surv_max"]
        log(f"   (reported) at the largest surviving eps n_settle {nmx:.3e}: ratio {r_h + nmx/NHS_L[1]:.3g} (upper end)")
    if MUT:
        log(f"[MUTATE] eps_h = 0: n_settle = 0 -> ratio {r_h:.4f} -> {'SAME' if 0.1 <= r_h <= 10 else 'NOT SAME'}")
        R["eps0_vs_lcdm"] = "SAME" if 0.1 <= r_h <= 10 else "NOT SAME"

    # ---------------- outcome (reported)
    cs = math.sqrt(L.KB * 8000.0 / (L.MU_N * L.MP)); mdot_cs = cs ** 3 / L.G / L.MSUN * L.YR
    out_rows = []
    for c in cells:
        hp = c["hp"]; a0 = L.A0[foot] * 100
        mdot_v = cz.fb * hp["Vvir2"] ** 1.5 / L.G / L.MSUN * L.YR; mdot_f = cz.fb * hp["Vflat"][foot] ** 3 / L.G / L.MSUN * L.YR
        ga = []
        for n in (hp["nH0"], 1e4):
            rho = n * L.MH / L.X_H; RJ = cs * math.sqrt(math.pi / (L.G * rho)) / 2; MJ = 4 / 3 * math.pi * RJ ** 3 * rho
            ga.append(L.G * MJ / RJ ** 2 / a0)
        out_rows.append(dict(z=c["z"], logM=round(math.log10(c["M"]), 2), mdot_cs=mdot_cs, mdot_vir=mdot_v, mdot_flat=mdot_f,
                             gN_over_a0_n0=ga[0], gN_over_a0_1e4=ga[1], grow=c["grow"]))
    R["outcome"] = out_rows
    log(f"\nOutcome (reported): c_s^3/G(8000 K) = {mdot_cs:.4f} Msun/yr (DC line 0.04; IVH20 0.01-0.1; Hosokawa 0.1)")
    for o in out_rows[::3]:
        log(f"  z {o['z']:5.1f} logM {o['logM']}: f_b V_vir^3/G {o['mdot_vir']:.3f}, f_b V_flat^3/G {o['mdot_flat']:.3f} Msun/yr; "
            f"g_N/a0 at the 8000 K Jeans radius: n0 {o['gN_over_a0_n0']:.3f}, 1e4 {o['gN_over_a0_1e4']:.2f}; "
            f"logM(7.045) 1e4/1e5/1e6 D1: {o['grow']['1e+04_D1.0']:.2f}/{o['grow']['1e+05_D1.0']:.2f}/{o['grow']['1e+06_D1.0']:.2f}"
            f" D0.5: {o['grow']['1e+04_D0.5']:.2f}/{o['grow']['1e+05_D0.5']:.2f}/{o['grow']['1e+06_D0.5']:.2f}")
    for c in cells: c.pop("hp")
    R["cells"] = cells
    res["footings"][foot] = R

json.dump(res, open(L.HERE / f"hsd2_results{SUF}.json", "w"), indent=1, default=float)
log.close()
