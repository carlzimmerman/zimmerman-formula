#!/usr/bin/env python3
"""XF2 cells (FROZEN_CRITERIA.md e301144cbb, section 2): the SPARC scale-length relation, the frozen grid of (M_b, w)
cells with 0.02 <= gpar <= 2, and every dimensionless number of the moving-disc problem per cell and footing.

  python3 -B xf2_cells.py      -> xf2_cells.json, xf2_cells.out

POST HOC, information only; adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Code units: L0 = R_A = 2 G M_b / w^2, velocity w, density rho_h (the host's charge). Host ambient = XF1's group cell B3.
"""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G, MSUN, PC = 6.67430e-11, 1.989e30, 3.0856775814913673e16                 # XF1 constants
KPC = 1e3 * PC
FOOTS = ("canonical", "alt")
XF1C = json.load(open(os.path.join(HERE, "xf1_cells.json")))                # copy of XF1's cells (B3 = the group ambient)
A0 = {f: float(XF1C["a0"][f]) for f in FOOTS}
LSTAR = {f: float(XF1C["L_floor_pc"][f]) for f in FOOTS}
HOST = {f: dict(x_e=float(XF1C["cells"][f]["B3"]["rows"][0]["x_e"]), rho_h=float(XF1C["cells"][f]["B3"]["rows"][0]["rho_h_Msun_pc3"]),
                g_ext=float(XF1C["cells"][f]["B3"]["rows"][0]["g_ext"])) for f in FOOTS}
MASSES = (1e8, 1e9, 1e10, 1e11, 2e11); SPEEDS = (90.0, 150.0, 250.0, 430.0)
Z0 = 0.15; NRAT = 200.0; OUTF = 3.0; TF = 10.0; RSF = 1.5; T2_GPAR = 0.005; L_CROSS_KPC = 500.0


def sparc_fit():
    keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")
    lm, lr = [], []
    for line in open(os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
        tok = line.split()
        if len(tok) != 19:
            continue
        try:
            m = dict(zip(keys, [float(t) for t in tok[1:18]]))
        except ValueError:
            continue
        Mb = (0.5 * m["L36"] + 1.33 * m["MHI"]) * 1e9
        if m["Rdisk"] > 0 and Mb > 0:
            lm.append(math.log10(Mb)); lr.append(math.log10(m["Rdisk"]))
    lm, lr = np.array(lm), np.array(lr)
    b, a = np.polyfit(lm, lr, 1)
    res = lr - (a + b * lm)
    return dict(n=int(len(lm)), slope=float(b), intercept=float(a), rms_dex=float(res.std(ddof=2)), logM_range=[float(lm.min()), float(lm.max())])


def cell(Mb, w_kms, f, Rd_kpc, point=False, tag=None):
    w = w_kms * 1e3; M = Mb * MSUN; RA = 2 * G * M / w ** 2; Rd = Rd_kpc * KPC
    rho = HOST[f]["rho_h"] * MSUN / PC ** 3; Ls = LSTAR[f] * PC
    gpar = G * M / (Rd * w ** 2)
    rmax = max(30.0, 5 * Rd / RA)                                           # code units (R_A)
    cs = math.sqrt(2 * math.pi * G * Ls ** 2 * rho)                         # XF1's stiffness sound speed
    Vlaw = (G * M * A0[f]) ** 0.25
    return dict(tag=tag, foot=f, M_b=Mb, w_kms=w_kms, R_d_kpc=Rd_kpc, point=point, gpar=gpar, R_A_kpc=RA / KPC, Rd_over_RA=Rd / RA, z0_over_Rd=Z0,
                x_e=HOST[f]["x_e"], rho_h_Msun_pc3=HOST[f]["rho_h"], a0=A0[f], a0_code=A0[f] * RA / w ** 2, kappa_q=4 * math.pi * G * rho * RA ** 2 / w ** 2,
                M_inf=w / cs, V_law_kms=Vlaw / 1e3, gN_over_gext_at_5Rd=(G * M / (5 * Rd) ** 2) / HOST[f]["g_ext"],
                r_read={"1RA": 1.0, "3RA": 3.0, "10RA": 10.0, "30RA": 30.0, "5Rd": 5 * Rd / RA}, r_max=rmax, r_in=rmax / NRAT, r_out=OUTF * rmax,
                r_s=RSF * rmax, t_end=TF * rmax, t_cross=L_CROSS_KPC * KPC / RA, t_cross_Gyr=L_CROSS_KPC * KPC / w / 3.15576e16)


def build():
    fit = sparc_fit()
    Rd = {Mb: 10 ** (fit["intercept"] + fit["slope"] * math.log10(Mb)) for Mb in MASSES}
    C = dict(lane="XF2_moving_disc_own_clock", criteria="e301144cbb", departures="D1", note="POST HOC, information only; adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.",
             sparc_fit=fit, R_d_kpc={f"{Mb:g}": Rd[Mb] for Mb in MASSES}, host=HOST, a0=A0, L_star_pc=LSTAR,
             grid_rule="0.02 <= gpar = G M_b/(R_d w^2) <= 2", cells={f: {} for f in FOOTS}, excluded=[], special={f: {} for f in FOOTS})
    for Mb in MASSES:
        for w in SPEEDS:
            gp = 4.30091e-6 * Mb / (Rd[Mb] * w * w)
            if 0.02 <= gp <= 2.0:
                for f in FOOTS:
                    C["cells"][f][f"M{Mb:.0e}_w{w:.0f}"] = cell(Mb, w, f, Rd[Mb], tag=f"M{Mb:.0e}_w{w:.0f}")
            else:
                C["excluded"].append(dict(M_b=Mb, w=w, gpar=gp))
    # cell nearest gpar 0.25 per mass (C1 at-rest domain, point-mass comparison, HM / T3 cells)
    near = {}
    for Mb in MASSES:
        cs_ = [k for k, v in C["cells"]["canonical"].items() if v["M_b"] == Mb]
        if cs_:
            near[f"{Mb:g}"] = min(cs_, key=lambda k: abs(math.log10(C["cells"]["canonical"][k]["gpar"] / 0.25)))
    C["nearest_025"] = near
    # T2 planted XF1-regime disc: M_b 1e8 at the w giving gpar 0.005
    wT2 = math.sqrt(4.30091e-6 * 1e8 / (Rd[1e8] * T2_GPAR))
    for f in FOOTS:
        C["special"][f]["T2"] = cell(1e8, wT2, f, Rd[1e8], tag="T2_gpar0.005")
        for Mb in MASSES:
            if f"{Mb:g}" in near:
                k = near[f"{Mb:g}"]; v = C["cells"][f][k]
                C["special"][f][f"PM_{k}"] = cell(Mb, v["w_kms"], f, Rd[Mb], point=True, tag=f"PM_{k}")
    return C


def table(C):
    L = [f"SPARC fit: log10 R_d = {C['sparc_fit']['intercept']:.4f} + {C['sparc_fit']['slope']:.4f} log10 M_b (n {C['sparc_fit']['n']}, rms {C['sparc_fit']['rms_dex']:.3f} dex)",
         "R_d per mass (kpc): " + ", ".join(f"{k} {v:.3f}" for k, v in C["R_d_kpc"].items()),
         "excluded (gpar outside 0.02-2): " + ", ".join(f"M {e['M_b']:.0e} w {e['w']:.0f} gpar {e['gpar']:.4f}" for e in C["excluded"]),
         f"cells nearest gpar 0.25 per mass: {C['nearest_025']}"]
    for f in FOOTS:
        L.append(f"[{f}] a0 {C['a0'][f]:.4e}  host x_e {C['host'][f]['x_e']:.5f} rho_h {C['host'][f]['rho_h']:.4e} Msun/pc^3 (XF1 B3)")
        for k, v in list(C["cells"][f].items()) + list(C["special"][f].items()):
            L.append(f"  {k:22s} M_b {v['M_b']:.1e} w {v['w_kms']:6.1f} R_d {v['R_d_kpc']:.3f} kpc gpar {v['gpar']:.4f} R_A {v['R_A_kpc']:.3f} kpc 5R_d/R_A {v['r_read']['5Rd']:.2f} "
                     f"a0c {v['a0_code']:.3e} kq {v['kappa_q']:.3e} M_inf {v['M_inf']:.0f} V_law {v['V_law_kms']:.0f} gN/gext@5Rd {v['gN_over_gext_at_5Rd']:.3f} "
                     f"r_in {v['r_in']:.3f} r_out {v['r_out']:.0f} t_end {v['t_end']:.0f} t_cross {v['t_cross']:.0f} ({v['t_cross_Gyr']:.2f} Gyr)")
    return "\n".join(L)


if __name__ == "__main__":
    C = build()
    json.dump(C, open(os.path.join(HERE, "xf2_cells.json"), "w"), indent=1, default=float)
    t = table(C); print(t)
    open(os.path.join(HERE, "xf2_cells.out"), "w").write(t + "\nPOST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.\n")
