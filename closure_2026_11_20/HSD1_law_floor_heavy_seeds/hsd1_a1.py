"""HSD1 AMENDMENT A1 readings (post hoc, AMENDMENT_A1.md) and the frozen REPORTED sensitivities (c 3 / 6, nu_e).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. Nothing here replaces a frozen label.
Usage: nice -n 15 python3 -B hsd1_a1.py"""
import json, math, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import hsd1_lib as L

log = L.Log(L.HERE / f"hsd1_a1{L.SUF}.out")
log(f"HSD1 A1 (post hoc) + frozen reported sensitivities. {L.NOTE}")
BRS = ("N", "a", "b"); TF = (8000.0, 1e4); TH2 = (200.0, 700.0, 1300.0); XE0 = (2e-4, 1e-2)
RHO_LOITER = 1e4 * 1e6 * L.MH / L.XH; ZG = (10.0, 15.0, 20.0, 25.0); KM = (1.0, 3.0, 10.0)
NLRD_G = (5e-5, 7.5e-5)
OUT = {"note": L.NOTE, "amendment": "A1 (post hoc)"}


def chem_collapse(n_on, z, xe0, tcoll, T0=8000.0, xh20=2e-6):
    Tc = L.Q.TCMB * (1 + z)
    bmax = brentq(lambda b: (b + math.sin(b) * math.cos(b)) / (math.pi / 2) - 0.99, 0.0, math.pi / 2)
    def rhs(beta, y):
        xe, xh2, T = y; T = max(T, Tc); xe = max(xe, 0.0)
        cb = math.cos(beta); nH = n_on / cb ** 6
        dtdb = tcoll * 2 * cb ** 2 / (math.pi / 2)
        dlnn_dt = 6 * math.tan(beta) / dtdb
        k1, k2, kmn, aB, kci = L.rates(T)
        form = k1 * xe * nH * k2 / (k2 + kmn * xe); neut = k1 * xe * nH * kmn * xe / (k2 + kmn * xe)
        dxe = kci * nH * xe * (1 - xe) - aB * nH * xe ** 2 - neut
        LH2 = nH * (xh2 * nH) * max(L._Llow(T) - L._Llow(Tc), 0.0) / (1 + nH / 1e4)
        Lly = 7.5e-19 * math.exp(-118348.0 / T) / (1 + math.sqrt(T / 1e5)) * (xe * nH) * nH * (1 - xe)
        LC = 5.65e-36 * (1 + z) ** 4 * (T - Tc) * xe * nH
        ntot = nH * (1 + xe - xh2 + L.HE_PER_H)
        dT = -(LH2 + Lly + LC) / (1.5 * ntot * L.KB_CGS) + (2 / 3) * T * dlnn_dt
        return [dxe * dtdb, form * dtdb, dT * dtdb]
    ev = lambda b, y: y[2] - 3000.0; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (0.0, bmax), [xe0, xh20, T0], method="LSODA", rtol=1e-6, atol=[1e-14, 1e-14, 1e-3], events=[ev])
    hit = len(sol.t_events[0]) > 0
    tb = float(sol.t_events[0][0]) if hit else None
    t_hit = tcoll * (tb + math.sin(tb) * math.cos(tb)) / (math.pi / 2) if hit else None
    return dict(hit=hit, t_frac=(t_hit / tcoll if hit else None), n_at_hit=(n_on / math.cos(tb) ** 6 if hit else None),
                T_end=float(sol.y[2, -1]), ok=bool(sol.success))


def tcoll_at(M_kg, rho, h, br, a0, kern):
    R = (3 * M_kg / (4 * math.pi * rho)) ** (1 / 3)
    gNg = L.G * M_kg / R ** 2; gNd = L.G * float(h.Md_enc(np.array([R]))[0]) / R ** 2
    g = float(L.g_on_gas(np.array([gNg]), np.array([gNd]), br, a0, kern)[0])
    return math.sqrt(3 * math.pi / (32 * L.G * 3 * g / (4 * math.pi * L.G * R)))


def dc_words(u, h, br, a0, kern, hits):
    """frozen DC logic given the list of 'H2 acts' booleans (one per x_e,0)."""
    status = "acts" if all(hits) else ("bracketed" if any(hits) else "no")
    dcs = []
    for Th in TH2:
        Mm = L.M_min(RHO_LOITER, Th, br, a0, kern, h); tl = tcoll_at(Mm, RHO_LOITER, h, br, a0, kern)
        dcs.append(bool(Mm / L.MSUN >= 1e5 and Mm / L.MSUN / (tl / L.YR) >= 0.1))
    dc_h2floor = "met" if all(dcs) else ("bracketed" if any(dcs) else "not")
    dc_sup = bool(u["Mdot"] >= 0.1 and u["M_U"] >= 1e5)
    if status == "no":
        on = "met" if dc_sup else "not"
    elif status == "acts":
        on = dc_h2floor
    else:
        w = "met" if dc_sup else "not"; on = w if w == dc_h2floor else "bracketed"
    return status, ("met" if dc_sup else "not"), on


def graded(foot, a0, kern, c, chem_mode):
    rows = []
    for z in ZG:
        MN = L.M_atom(z, foot, "N", a0, kern, c)
        for k in KM:
            h = L.Halo(k * MN, z, foot, c); row = dict(z=z, k=k, units={})
            for T in TF:
                row["units"][str(T)] = {}
                for br in BRS:
                    u = L.unit(h, T, br, a0, kern); tc = u["t_coll_Myr"] * 1e6 * L.YR
                    if chem_mode == "isochoric":
                        hits = []
                        for xe in XE0:
                            t3 = L.chem(u["n_H_on"], z, xe, 20 * tc)["times_s"][3000]
                            hits.append(t3 is not None and t3 < tc)
                    else:
                        hits = [chem_collapse(u["n_H_on"], z, xe, tc)["hit"] for xe in XE0]
                    st, sup, on = dc_words(u, h, br, a0, kern, hits)
                    row["units"][str(T)][br] = dict(M_U=u["M_U"], y_arg=u["y_arg"], n_H_on=u["n_H_on"], Mdot=u["Mdot"],
                                                    H2=st, DC_suppressed=sup, DC_H2on=on)
            rows.append(row)
    K = {}
    for br in ("a", "b"):
        ys = [r["units"][str(8000.0)][br]["y_arg"] for r in rows]; nN = int(sum(y >= 1 for y in ys))
        dl = [abs(math.log10(r["units"][str(T)][br]["M_U"] / r["units"][str(T)]["N"]["M_U"])) for r in rows for T in TF]
        diff = [(r["z"], r["k"], T, r["units"][str(T)][br]["DC_suppressed"] + "/" + r["units"][str(T)][br]["DC_H2on"],
                 r["units"][str(T)]["N"]["DC_suppressed"] + "/" + r["units"][str(T)]["N"]["DC_H2on"])
                for r in rows for T in TF
                if (r["units"][str(T)][br]["DC_suppressed"], r["units"][str(T)][br]["DC_H2on"])
                != (r["units"][str(T)]["N"]["DC_suppressed"], r["units"][str(T)]["N"]["DC_H2on"])]
        med = float(np.median(dl))
        K[br] = dict(K3_newtonian=nN, K3_bites=bool(nN >= 6), K4_median=med, K4_same_DC=(len(diff) == 0),
                     K4_bites=bool(med <= math.log10(3) and len(diff) == 0), DC_differences=diff)
    h2 = {br: sorted(set(r["units"][str(T)][br]["H2"] for r in rows for T in TF)) for br in BRS}
    return rows, K, h2


def vs_lcdm(nd, nl):
    d = math.log10(L.n_at(nd, 15.0) / L.n_at(nl, 15.0))
    zf = [(L.z_first(nd, x), L.z_first(nl, x)) for x in NLRD_G]
    dz = [math.log(1 + a) - math.log(1 + b) for a, b in zf]
    up = d > 0.5 or any(v > 0.05 for v in dz); dn = d < -0.5 or any(v < -0.05 for v in dz)
    lab = "MORE" if (up and not dn) else ("FEWER" if (dn and not up) else ("SAME" if not (up or dn) else "MIXED"))
    return dict(dlog_n_z15=d, dln1pz=dz, z_first=zf, label=lab)


def M_DC(z, cosmo, br, a0, kern, c=4.0):
    M0 = L.M_atom(z, cosmo, br, a0, kern, c)
    def met(M):
        u = L.unit(L.Halo(M, z, cosmo, c), 8000.0, br, a0, kern)
        return bool(u["Mdot"] >= 0.1 and u["M_U"] >= 1e5)
    if met(M0): return M0
    prev = M0
    for k in range(1, 26):
        M = M0 * 10 ** (0.1 * k)
        if met(M):
            lo, hi = math.log(prev), math.log(M)
            for _ in range(7):
                mid = 0.5 * (lo + hi)
                if met(math.exp(mid)): hi = mid
                else: lo = mid
            return math.exp(hi)
        prev = M
    return float("nan")


def n_curve_from_nodes(cosmo, zn, lM):
    lMf = np.interp(L.Q.Z_FINE, zn, lM); nc = L.ncum(cosmo)
    return np.array([math.exp(np.interp(lMf[i], L.Q.LNM, np.log(np.maximum(nc[i], 1e-300)))) for i in range(len(L.Q.Z_FINE))])


t0 = time.time()
zn = np.arange(6.0, 61.0, 2.0)
lc_nodes = [math.log(M_DC(float(z), "lcdm", "N", 1.0, "a0kit")) for z in zn]
n_lc_dc = n_curve_from_nodes("lcdm", zn, lc_nodes)
n_lc_frozen, _ = L.n_DC_curve("lcdm", "N", 1.0, "a0kit")
for foot in ("canonical", "alt"):
    a0 = L.a0_law(foot); F = OUT[foot] = {}
    log(f"\n================ {foot}")
    # A1-2: chemistry along the collapse, c 4, a0kit
    rows, K, h2 = graded(foot, a0, "a0kit", 4.0, "collapse")
    F["A1_2"] = dict(K=K, H2_words=h2)
    for br in ("a", "b"):
        log(f"A1-2 [{br}] collapse chemistry: H2 words {h2[br]} (N {h2['N']}); K3 {K[br]['K3_newtonian']}/12 Newtonian -> "
            f"{'BITES' if K[br]['K3_bites'] else 'present'}; K4 median |dlog M_U| {K[br]['K4_median']:.3f}, DC same as N "
            f"{K[br]['K4_same_DC']} -> {'BITES' if K[br]['K4_bites'] else 'path differs'}")
        for d in K[br]["DC_differences"]:
            log(f"     DC differs: z {d[0]:g} x{d[1]:g} T {d[2]:.0f}: {br} {d[3]} vs N {d[4]}")
    # A1-1: DC-consistent abundance
    A = {}
    for br in BRS:
        nodes = [math.log(M_DC(float(z), foot, br, a0, "a0kit")) for z in zn]
        n_dc = n_curve_from_nodes(foot, zn, nodes)
        n_fr, _ = L.n_DC_curve(foot, br, a0, "a0kit")
        A[br] = dict(M_DC_over_M_atom={f"{z:g}": math.exp(nodes[i]) / L.M_atom(float(z), foot, br, a0, "a0kit") for i, z in enumerate(zn) if z in (10, 16, 20, 30, 40)},
                     n_z15_dc=L.n_at(n_dc, 15.0), n_z15_frozen=L.n_at(n_fr, 15.0), vs_lcdm_dc=vs_lcdm(n_dc, n_lc_dc),
                     vs_lcdm_frozen_check=vs_lcdm(n_fr, n_lc_frozen))
        v = A[br]["vs_lcdm_dc"]
        log(f"A1-1 [{br}] DC-consistent: M_DC/M_atom at z 10/16/20/30/40 = " + " / ".join(f"{x:.2f}" for x in A[br]["M_DC_over_M_atom"].values())
            + f"; n(z15) {A[br]['n_z15_dc']:.3e} (frozen count {A[br]['n_z15_frozen']:.3e}); vs LCDM (DC-consistent both sides): dlog n(z15) "
            f"{v['dlog_n_z15']:+.3f}, d ln(1+z_first) " + " / ".join(f"{x:+.4f}" for x in v["dln1pz"]) + f" -> {v['label']} "
            f"(frozen-rule recheck {A[br]['vs_lcdm_frozen_check']['label']})")
    F["A1_1"] = A
    # A1-3: frozen reported sensitivities (isochoric chemistry as frozen)
    S = {}
    for nm, kern, c in (("c3", "a0kit", 3.0), ("c6", "a0kit", 6.0), ("nu_e", "nu_e", 4.0)):
        rows, K, h2 = graded(foot, a0, kern, c, "isochoric")
        lab = {}
        n_l, _ = L.n_DC_curve("lcdm", "N", 1.0, kern, c)
        for br in BRS:
            n_b, _ = L.n_DC_curve(foot, br, a0, kern, c)
            lab[br] = vs_lcdm(n_b, n_l)
        S[nm] = dict(K=K, vs_lcdm=lab)
        log(f"A1-3 [{nm}]: K3 a {K['a']['K3_newtonian']}/12 b {K['b']['K3_newtonian']}/12; K4 a median {K['a']['K4_median']:.3f} "
            f"sameDC {K['a']['K4_same_DC']} -> {'BITES' if K['a']['K4_bites'] else 'differs'}; b {K['b']['K4_median']:.3f} sameDC "
            f"{K['b']['K4_same_DC']} -> {'BITES' if K['b']['K4_bites'] else 'differs'}; vs LCDM a {lab['a']['label']} "
            f"({lab['a']['dlog_n_z15']:+.2f} dex) b {lab['b']['label']} ({lab['b']['dlog_n_z15']:+.2f}) N {lab['N']['label']}")
    F["A1_3"] = S


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, np.floating): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return o


OUT["seconds"] = time.time() - t0
json.dump(clean(OUT), open(L.HERE / f"hsd1_a1{L.SUF}.json", "w"), indent=1)
log.close()
