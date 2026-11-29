"""HSD1 main: steps 1-3, kill tests K1-K4, labels (FROZEN_CRITERIA.md, sealed). kappa = 1/2 FITTED; not theory closed.
Adopts nothing. NOT ADOPTED candidate.
Usage: nice -n 15 python3 -B hsd1_main.py        (HSD1_MUTATE=1: a0 -> 1e-30 in brackets a, b; =2: a0 -> 100 a0)"""
import json, math, time
import numpy as np
import hsd1_lib as L

log = L.Log(L.HERE / f"hsd1_main{L.SUF}.out")
log(f"HSD1 main{L.SUF}. {L.NOTE}")
KA = json.load(open(L.HERE / "hsd1_ka.json"))
log(f"KA gate (hsd1_ka.json): {'PASS' if KA['all_pass'] else 'FAIL'}")
BRS = ("N", "a", "b"); TF = (8000.0, 1e4); TH2 = (200.0, 700.0, 1300.0); XE0 = (2e-4, 1e-2)
N_LOITER = 1e4; RHO_LOITER = N_LOITER * 1e6 * L.MH / L.XH
NLRD_G = (5e-5, 7.5e-5); NLRD_R = (1e-5, 1e-4); RHO_BH0 = 4.6e5; M33 = 1500.0
ZG = (10.0, 15.0, 20.0, 25.0); KM = (1.0, 3.0, 10.0)
OUT = {"note": L.NOTE, "mutate": L.MUT, "a0_law": {}, "footings": {}}
T0 = time.time()


def tcoll_at(M_kg, rho, h, br, a0, kern):
    R = (3 * M_kg / (4 * math.pi * rho)) ** (1 / 3)
    gNg = G_ * M_kg / R ** 2; gNd = G_ * float(h.Md_enc(np.array([R]))[0]) / R ** 2
    g = float(L.g_on_gas(np.array([gNg]), np.array([gNd]), br, a0, kern)[0])
    return math.sqrt(3 * math.pi / (32 * G_ * 3 * g / (4 * math.pi * G_ * R)))


G_ = L.G


def full_unit(h, T, br, a0, kern, chem_on=True):
    u = L.unit(h, T, br, a0, kern)
    if not chem_on: return u
    tc = u["t_coll_Myr"] * 1e6 * L.YR
    hits = []; chem = {}
    for xe in XE0:
        r = L.chem(u["n_H_on"], h.z, xe, 20 * tc)
        t3 = r["times_s"][3000]
        chem[str(xe)] = dict(t_to_Myr={k: (v / (1e6 * L.YR) if v is not None else None) for k, v in r["times_s"].items()},
                             T_end=r["T_end"], ok=r["ok"])
        hits.append(t3 is not None and t3 < tc)
    status = "acts" if all(hits) else ("bracketed" if any(hits) else "no")
    u["chem"] = chem; u["H2"] = status
    # H2-floor units at the loitering density
    h2u = {}
    for Th in TH2:
        Mm = L.M_min(RHO_LOITER, Th, br, a0, kern, h)
        tl = tcoll_at(Mm, RHO_LOITER, h, br, a0, kern)
        h2u[str(int(Th))] = dict(M_min=Mm / L.MSUN, M_L=(L.M_L(Th, a0) / L.MSUN if br != "N" else None),
                                 Mdot=Mm / L.MSUN / (tl / L.YR), dc=bool(Mm / L.MSUN >= 1e5 and Mm / L.MSUN / (tl / L.YR) >= 0.1))
    u["H2_floor_units"] = h2u
    dc_sup = bool(u["Mdot"] >= 0.1 and u["M_U"] >= 1e5)
    dcs = [v["dc"] for v in h2u.values()]
    dc_h2floor = "met" if all(dcs) else ("bracketed" if any(dcs) else "not")
    if status == "no":
        dc_on = "met" if dc_sup else "not"
    elif status == "acts":
        dc_on = dc_h2floor
    else:
        sup_word = "met" if dc_sup else "not"
        dc_on = sup_word if sup_word == dc_h2floor else "bracketed"
    u["DC_suppressed"] = "met" if dc_sup else "not"; u["DC_H2on"] = dc_on
    return u


def fmt(u):
    return (f"M_U {u['M_U']:.2e} (N_J,whole {u['NJ_whole']:.2f}) R_on {u['R_on_pc']:.1f} pc n_H {u['n_H_on']:.2e} "
            f"y_arg {u['y_arg']:.2f} t_coll {u['t_coll_Myr']:.2f} Myr Mdot {u['Mdot']:.3f}")


for foot in ("canonical", "alt"):
    a0 = L.a0_law(foot); OUT["a0_law"][foot] = a0
    F = OUT["footings"][foot] = {}
    log(f"\n================ {foot}: a0 (law brackets) {a0:.4e} m/s^2; cosmology F1A cold reference")
    ML8 = L.M_L(8000.0, a0) / L.MSUN; ML4 = L.M_L(1e4, a0) / L.MSUN
    F["M_L"] = {"8000": ML8, "1e4": ML4, **{str(int(t)): L.M_L(t, a0) / L.MSUN for t in TH2}}
    F["identity"] = {str(T): L.M_jeans_vir(L.rho_cross(L.M_L(T, a0), a0), T) / L.M_L(T, a0) for T in TF} if a0 > 1e-20 else None
    nc8 = L.rho_cross(L.M_L(8000.0, a0), a0) * L.XH / L.MH * 1e-6 if a0 > 1e-20 else None
    log(f"(i) M_L = 81 sigma^4/(4 G a0): 8000 K {ML8:.3e}, 1e4 K {ML4:.3e}; H2 floor 200/700/1300 K "
        + " / ".join(f"{F['M_L'][str(int(t))]:.2e}" for t in TH2))
    if F["identity"]:
        log(f"(ii) M_J,vir at rho_cross(M_L) / M_L = {F['identity'][str(8000.0)]:.4f} (n_H,cross {nc8:.1f} cm^-3 at 8000 K)")

    # ---------------- graded halos: steps 1-2
    G_rows = []
    for z in ZG:
        MN = L.M_atom(z, foot, "N", a0, "a0kit")
        for k in KM:
            h = L.Halo(k * MN, z, foot, 4.0)
            row = dict(z=z, Mh=k * MN, k=k, rvir_kpc=h.rvir / L.KPC, Tvir_N=h.Tvir_N, regime=L.regime(h, a0),
                       chi={br: L.chi(h, br, a0, "a0kit") for br in ("a", "b")}, units={})
            for T in TF:
                row["units"][str(T)] = {br: full_unit(h, T, br, a0, "a0kit") for br in BRS}
            G_rows.append(row)
            rg = row["regime"]
            log(f"[z {z:g} M_h {k*MN:.2e} (x{k:g}) r_vir {row['rvir_kpc']:.3f} kpc] y_a / y_b at r_vir {rg['rvir']['y_a']:.3f} / "
                f"{rg['rvir']['y_b']:.3f}, r_s {rg['rs']['y_a']:.3f} / {rg['rs']['y_b']:.3f}; g_d(0)/a0 {rg['gd0_over_a0']:.2f}; gas with "
                f"y<1: a {rg['frac_gas_y_lt_1_a']:.2f} b {rg['frac_gas_y_lt_1_b']:.2f}; chi a {row['chi']['a']:.3f} b {row['chi']['b']:.3f}")
            for T in TF:
                for br in BRS:
                    u = row["units"][str(T)][br]
                    log(f"   T {T:.0f} {br}: {fmt(u)} | H2 {u['H2']} (t3000 "
                        + "/".join(f"{(u['chem'][str(x)]['t_to_Myr'][3000] or float('nan')):.3g}" for x in XE0)
                        + f" Myr) | DC sup {u['DC_suppressed']} H2on {u['DC_H2on']} | H2-floor M_min "
                        + "/".join(f"{u['H2_floor_units'][str(int(t))]['M_min']:.1e}" for t in TH2))
    F["graded"] = G_rows

    # ---------------- K3 and K4
    K3 = {}; K4 = {}
    for br in ("a", "b"):
        ys = [r["units"][str(8000.0)][br]["y_arg"] for r in G_rows]
        nN = int(sum(y >= 1 for y in ys))
        K3[br] = dict(n_newtonian_onset=nN, of=len(ys), y=ys, bites=bool(nN >= 6))
        dl = [abs(math.log10(r["units"][str(T)][br]["M_U"] / r["units"][str(T)]["N"]["M_U"])) for r in G_rows for T in TF]
        same_dc = all(r["units"][str(T)][br]["DC_suppressed"] == r["units"][str(T)]["N"]["DC_suppressed"]
                      and r["units"][str(T)][br]["DC_H2on"] == r["units"][str(T)]["N"]["DC_H2on"] for r in G_rows for T in TF)
        med = float(np.median(dl))
        K4[br] = dict(median_abs_dlog_MU=med, max_abs_dlog_MU=float(max(dl)), same_DC=same_dc,
                      ratio_MU=[r["units"][str(T)][br]["M_U"] / r["units"][str(T)]["N"]["M_U"] for r in G_rows for T in TF],
                      bites=bool(med <= math.log10(3) and same_dc))
        log(f"K3 [{br}]: Newtonian onset (y >= 1) in {nN}/{len(ys)} graded halos -> {'BITES' if K3[br]['bites'] else 'law regime present'}")
        log(f"K4 [{br}]: median |dlog M_U| {med:.3f} (max {max(dl):.3f}), DC outcomes same as N: {same_dc} -> "
            f"{'BITES' if K4[br]['bites'] else 'path differs'}")
    F["K3"] = K3; F["K4"] = K4

    # ---------------- reported grids
    rep = []
    for z in ZG:
        for M in (1e7, 3e7, 1e8, 3e8, 1e9):
            h = L.Halo(M, z, foot, 4.0)
            rr = dict(z=z, Mh=M, Tvir_N=h.Tvir_N, regime=L.regime(h, a0), chi={br: L.chi(h, br, a0, "a0kit") for br in ("a", "b")},
                      units={br: L.unit(h, 8000.0, br, a0, "a0kit") for br in BRS})
            rep.append(rr)
            log(f"  rep z {z:g} M {M:.0e}: T_vir {h.Tvir_N:.0f} K; y_b(r_s) {rr['regime']['rs']['y_b']:.2f}; M_U N/a/b "
                + " / ".join(f"{rr['units'][b]['M_U']:.2e}" for b in BRS) + "; y_arg a/b "
                + f"{rr['units']['a']['y_arg']:.2f} / {rr['units']['b']['y_arg']:.2f}")
    F["reported_grid"] = rep
    mini = []
    for z in (20.0, 25.0, 30.0):
        for M in (1e5, 3e5, 1e6):
            h = L.Halo(M, z, foot, 4.0)
            mr = dict(z=z, Mh=M, Tvir_N=h.Tvir_N, regime=L.regime(h, a0),
                      Tvir_br={br: h.Tvir_N * L.chi(h, br, a0, "a0kit") for br in ("a", "b")},
                      units={str(int(T)): {br: L.unit(h, T, br, a0, "a0kit") for br in BRS} for T in TH2})
            mini.append(mr)
            log(f"  mini z {z:g} M {M:.0e}: T_vir N {h.Tvir_N:.0f} a {mr['Tvir_br']['a']:.0f} b {mr['Tvir_br']['b']:.0f} K; "
                f"g_d(0)/a0 {mr['regime']['gd0_over_a0']:.2f}; M_U(200/700/1300 K) N "
                + "/".join(f"{mr['units'][str(int(T))]['N']['M_U']:.1e}" for T in TH2) + " a "
                + "/".join(f"{mr['units'][str(int(T))]['a']['M_U']:.1e}" for T in TH2) + " b "
                + "/".join(f"{mr['units'][str(int(T))]['b']['M_U']:.1e}" for T in TH2))
    F["minihalos"] = mini

    # ---------------- abundance (H2 suppressed, f_seed = 1)
    ab = {}
    for br in BRS:
        n, tab = L.n_DC_curve(foot, br, a0, "a0kit")
        ab[br] = dict(n=n, tab=tab)
    if "lcdm_N" not in OUT:
        n, tab = L.n_DC_curve("lcdm", "N", 1.0, "a0kit")
        OUT["lcdm_N"] = dict(n=n, tab=tab)
    lc = OUT["lcdm_N"]["n"]
    AB = {}
    for nm, n in [(f"{foot}_{b}", ab[b]["n"]) for b in BRS] + [("lcdm_N", lc)]:
        AB[nm] = dict(n_z10=L.n_at(n, 10.0), n_z15=L.n_at(n, 15.0), n_z20=L.n_at(n, 20.0),
                      z_first={str(x): L.z_first(n, x) for x in NLRD_G + NLRD_R})
        log(f"abundance {nm}: n(>M_atom) z10/15/20 = {AB[nm]['n_z10']:.3e} / {AB[nm]['n_z15']:.3e} / {AB[nm]['n_z20']:.3e} cMpc^-3; "
            f"z_first(5e-5 / 7.5e-5) {AB[nm]['z_first'][str(5e-5)]} / {AB[nm]['z_first'][str(7.5e-5)]}; (1e-5 / 1e-4) "
            f"{AB[nm]['z_first'][str(1e-5)]} / {AB[nm]['z_first'][str(1e-4)]}")
    F["abundance"] = AB
    F["M_atom_tables"] = {b: ab[b]["tab"] for b in BRS}

    # ---------------- vs LCDM
    VS = {}
    for br in BRS:
        d = math.log10(AB[f"{foot}_{br}"]["n_z15"] / AB["lcdm_N"]["n_z15"])
        dz = [math.log(1 + AB[f"{foot}_{br}"]["z_first"][str(x)]) - math.log(1 + AB["lcdm_N"]["z_first"][str(x)]) for x in NLRD_G]
        up = d > 0.5 or any(v > 0.05 for v in dz); dn = d < -0.5 or any(v < -0.05 for v in dz)
        lab = "MORE" if (up and not dn) else ("FEWER" if (dn and not up) else ("SAME" if not (up or dn) else "MIXED"))
        VS[br] = dict(dlog_n_z15=d, dln1pz=dz, label=lab)
        log(f"vs LCDM [{br} on cold ref vs N on LCDM]: dlog n(z15) {d:+.3f}, d ln(1+z_first) " + " / ".join(f"{v:+.4f}" for v in dz) + f" -> {lab}")
    F["vs_lcdm"] = VS

    # ---------------- step 3: seeds at z_first, growth, K1, K2
    S3 = {}
    for br in BRS:
        rec = {}
        zf = AB[f"{foot}_{br}"]["z_first"][str(7.5e-5)]
        Mth = L.M_atom(zf, foot, br, a0, "a0kit"); h = L.Halo(Mth, zf, foot, 4.0)
        u = full_unit(h, 8000.0, br, a0, "a0kit")
        Ms = min(max(0.1 * u["M_U"], 1e4), 1e6)
        sp = L.spec(foot)
        gro = {}
        for Mseed in (Ms, 1e4, 1e6):
            for D in (1.0, 0.5):
                lm = L.Q.log_M_reached(Mseed, zf, sp, D)
                gro[f"{Mseed:.3e}|D{D}"] = dict(logM=lm, met={str(t): bool(lm is not None and lm >= t) for t in L.Q.TARGETS})
        zl = {f"D{D}": L.z_latest(Ms, 7.3, D, foot) for D in (1.0, 0.5)}
        # K1
        h10 = L.Halo(L.M_atom(10.0, foot, br, a0, "a0kit"), 10.0, foot, 4.0)
        u10 = L.unit(h10, 8000.0, br, a0, "a0kit"); Ms10 = min(max(0.1 * u10["M_U"], 1e4), 1e6)
        rho_bh = RHO_BH0 * (L.Q.cosmo(foot)["h"] / 0.7) ** 2
        n10 = AB[f"{foot}_{br}"]["n_z10"]
        fmax = rho_bh / (n10 * Ms10)
        zlat = zl["D1.0"]
        fmin = (7.5e-5 / L.n_at(ab[br]["n"], zlat)) if zlat is not None else float("inf")
        rec = dict(z_first=zf, M_halo=Mth, unit=u, M_seed=Ms, growth=gro, z_latest_7p3=zl,
                   K1=dict(n_z10=n10, M_seed_z10=Ms10, rho_seed=n10 * Ms10, rho_BH=rho_bh, f_max=fmax, f_min=fmin,
                           bites_every=bool(fmax < 1 or 1e4 > M33), window=bool(fmin <= fmax)),
                   K2=dict(M_U_median=float(np.median([r["units"][str(8000.0)][br]["M_U"] for r in G_rows])),
                           ))
        rec["K2"]["bites_every"] = bool(1e5 <= rec["K2"]["M_U_median"] <= 1e8 and Ms >= 1e4)
        S3[br] = rec
        g1 = gro[f"{Ms:.3e}|D1.0"]; g5 = gro[f"{Ms:.3e}|D0.5"]
        log(f"step 3 [{br}]: z_first(7.5e-5) {zf}, threshold halo {Mth:.2e}, M_U {u['M_U']:.2e}, H2 {u['H2']}, DC sup {u['DC_suppressed']} "
            f"/ H2on {u['DC_H2on']}, Mdot {u['Mdot']:.3f}; M_seed {Ms:.2e}: log M(z_obs) D1 {g1['logM']:.2f} D0.5 {g5['logM']:.2f} "
            f"(7.3 MET {g1['met']['7.3']} / {g5['met']['7.3']}); latest seed z for 7.3: D1 {zl['D1.0']} D0.5 {zl['D0.5']}")
        log(f"   K1: n(z10) {n10:.3e} x M_seed {Ms10:.2e} = {n10*Ms10:.3e} vs rho_BH {rho_bh:.3e} -> f_max {fmax:.3e}; f_min (n_LRD 7.5e-5 at z_latest) "
            f"{fmin:.3e}; window {'OPEN' if fmin <= fmax else 'EMPTY'}; K2 median M_U {rec['K2']['M_U_median']:.2e} -> bites 'every': {rec['K2']['bites_every']}")
    F["step3"] = S3

    # ---------------- label
    surv = [b for b in ("a", "b") if not K3[b]["bites"]]
    if not surv:
        lab = "FAILS AT K3"
    else:
        alive = [b for b in surv if not K4[b]["bites"]]
        if not alive:
            lab = "FAILS AT K4"
        else:
            ok3 = [b for b in alive if (any(r["units"][str(T)][b]["DC_suppressed"] == "met" or r["units"][str(T)][b]["DC_H2on"] == "met"
                                            for r in G_rows for T in TF)
                                        and S3[b]["growth"][f"{S3[b]['M_seed']:.3e}|D1.0"]["met"]["7.3"])]
            if not ok3:
                lab = "FAILS AT STEP 3"
            else:
                b = ok3[0]
                if not S3[b]["K1"]["window"]:
                    lab = "FAILS AT K1"
                elif S3[b]["K1"]["bites_every"] or S3[b]["K2"]["bites_every"]:
                    lab = (f"ALLOWED ONLY IF the seed-making fraction lies in [{S3[b]['K1']['f_min']:.1e}, {S3[b]['K1']['f_max']:.1e}] "
                           f"and the seed-making units are not the GC-forming units (bracket {b})")
                else:
                    lab = "H-LAWSEED SURVIVES"
    if not KA["all_pass"]:
        lab = "NO VERDICT (known answers failed)"
    F["label"] = lab + "; NOT ADOPTED"
    log(f"\nLABEL [{foot}]: {F['label']}")
    log(f"vs LCDM [{foot}]: a {VS['a']['label']}, b {VS['b']['label']} (counted-once N on cold ref: {VS['N']['label']})")


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return None if o.size > 50 else o.tolist()
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o


OUT["lcdm_N"] = {"tab": OUT["lcdm_N"]["tab"]}
OUT["seconds"] = time.time() - T0
json.dump(clean(OUT), open(L.HERE / f"hsd1_results{L.SUF}.json", "w"), indent=1)
log.close()
