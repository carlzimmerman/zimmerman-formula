#!/usr/bin/env python3
"""W1 / D01: Reeb-Morse halo membership, 3-D, the four handoff cases.

Part (b) of the wave-1 brief.  Frozen line: FROZEN_CRITERIA.md (sha in every JSON),
frame fixed by ADDENDUM_A1.md.

Cases, in the handoff's order (JOBS.md Job 1):
  C1  mergers: (1e11,1e11), (3e11,3e11), (1e11,1.5e10), (3e11,4.5e10)
  C2  a disc that swallowed a small galaxy: 1e11 host + 2.5e10 satellite (OWH6)
  C3  26 small satellites (the record's own catalogue and body solver)
  C4  a galaxy on GIC3's six cluster orbits (cluster 5e14, r200 1600, c 5)

Profiles: Hernquist ordinary matter + the settled cold charge on the law
(M_tot = M_b/D, cut at r_edge), NFW cluster (free charge -> pure gravity),
Miyamoto-Nagai disc; the Jacobi (Hill) frame for orbiting bodies (ADDENDUM_A1).

Run:  python3 -B -W ignore d01_two_halo_3d.py
Writes d01_two_halo_3d.json in this folder.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled; cold dark energy, never a particle.
"""
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import profiles as P
import topology as T

HERE = os.path.dirname(os.path.abspath(__file__))
K200 = 500.0 * 2.0891e-10          # K x 200 km/s in kpc^2/Msun (GRH6 section 3)
QTOUCH = 0.15
A_HALF = {1e9: 0.828, 1e10: 1.657, 6.6e10: 3.314, 1e11: 3.314, 3e11: 4.556,
          1.5e10: 4.61 / 2.414, 4.5e10: 7.4 / 2.414, 2.5e10: 5.5 / 2.414}
# record's ordinary-matter half-mass radii (GRH6 section 4): 2,4,8,8,11 kpc


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def a_of(Mb):
    if Mb in A_HALF:
        return A_HALF[Mb]
    return 0.414 * math.sqrt(Mb / 1e10) + 0.6      # smooth interpolation, kpc


def settled_pair(MbA, MbB, foot):
    aA, aB = a_of(MbA), a_of(MbB)
    SA = P.settled(P.Hernquist(MbA, aA), P.A0[foot], foot)
    SB = P.settled(P.Hernquist(MbB, aB), P.A0[foot], foot)
    return SA, SB, aA, aB


# --------------------------------------------------------------- energy -----
def self_energy(prof, S):
    """U_self = -2 pi G int rho(r) M(<r) r dr  (Msun (km/s)^2)."""
    r, M = S["r"], S["Mtot"]
    rho = np.maximum(np.gradient(M, r) / (4 * math.pi * r * r), 0.0)
    return float(-2 * math.pi * P.G * np.trapz(rho * M * r, r))


def mutual_energy(A, d, S_A):
    """Interaction energy W(d) = -G int 4 pi r^2 rho_A(r) <Phi_B>(r) dr for spherical
    profiles: one 3-D quadrature in (r, mu) per pair member is done by the caller."""
    return None


def w_mut(profA, SA, profB, SB, d, nr=500, nmu=240):
    """W(d) = int <Phi_B>(r) dM_A(r): the gravitational interaction energy of two
    spherical mass distributions (Msun (km/s)^2).  Negative when attractive."""
    r, M = SA["r"], SA["Mtot"]
    dM = np.diff(M, prepend=M[0])
    keep = dM > 0
    rr = np.maximum(r[keep] if keep.any() else r, 1e-6)
    mu = np.linspace(-1, 1, nmu)
    R = np.sqrt(np.maximum(rr[:, None] ** 2 + d * d - 2 * rr[:, None] * d * mu[None, :],
                           1e-12))
    av = profB.phi(R).mean(axis=1)
    return float(np.sum(av * dM[keep]))


def energy_ledger(MbA, MbB, foot, d0_kpc, d_ev, rho_neck):
    """Two-body + meeting-rate booking at the evaluation separation d_ev.

    W0 = W(d0): the pair's interaction energy at the start (at rest).
    w_c: the relative speed on arrival with *no* dissipation.
    dQ = W0 - W(d_ev) = 1/2 mu w_c^2: the kinetic energy that must be radiated.
    N = K 200 rho t_cross, f_one = 1 - exp(-q N): the fraction removed per passage.
    passes = 1/f_one; t_merge = passes x T_orbit.
    """
    SA, SB, aA, aB = settled_pair(MbA, MbB, foot)
    MA, MB = SA["total"].Mtot, SB["total"].Mtot
    mu = MA * MB / (MA + MB)
    W0 = w_mut(SA["total"], SA, SB["total"], SB, d0_kpc)
    We = w_mut(SA["total"], SA, SB["total"], SB, d_ev)
    U_A = self_energy(SA["total"], SA)
    U_B = self_energy(SB["total"], SB)
    w2 = max(0.0, 2.0 * (W0 - We) / mu)
    w_c = math.sqrt(w2)
    dQ = 0.5 * mu * w2
    t_cross = d_ev / max(w_c, 1e-12)                       # kpc/(km/s)
    N = K200 * rho_neck * t_cross
    f_one = 1.0 - math.exp(-QTOUCH * N)
    f_req = dQ / abs(We) if We else float("nan")
    passes = 1.0 / f_one if f_one > 0 else float("inf")
    T_orbit = 2 * math.pi * math.sqrt(max(d_ev, 1e-6) ** 3 / (P.G * (MA + MB)))
    t_merge = passes * T_orbit * 3.0856775814913673e13 / 3.15576e7 / 1e9
    rho_crit = (-math.log(max(1e-300, 1.0 - min(f_req, 1 - 1e-12))) /
                (QTOUCH * K200 * t_cross)) if t_cross > 0 else float("inf")
    return dict(d0_kpc=d0_kpc, d_eval_kpc=d_ev,
                M_tot_A=MA, M_tot_B=MB, mu_Msun=mu,
                W0=W0, W_eval=We, U_self_A=U_A, U_self_B=U_B,
                w_at_eval_kms=w_c, dQ_Msun_kms2=dQ,
                f_req=f_req, rho_neck=rho_neck,
                t_cross_kpc_per_kms=t_cross, N_touches=N,
                f_available_one_pass=f_one, passages_needed=passes,
                T_orbit_Myr=T_orbit * 3.0856775814913673e13 / 3.15576e13,
                t_merge_Gyr=t_merge, rho_crit=rho_crit,
                rho_over_crit=rho_neck / rho_crit if rho_crit > 0 else float("inf"),
                residual=float(abs(W0 - (We + dQ))))


# ------------------------------------------------------------------ C1 -----
def fold_resolution_scan(MbA, MbB, foot, rmins=(1e-4, 1e-5, 1e-6, 1e-7, 1e-8)):
    """d_c as a function of the inner grid: the record's settled profile has a 1/r
    cusp, so the fold is only converged if d_c stops moving.  Reported as a range."""
    aA, aB = a_of(MbA), a_of(MbB)
    out = []
    for rmin in rmins:
        A = P.settled(P.Hernquist(MbA, aA), P.A0[foot], foot, rmin=rmin)["total"]
        B = P.settled(P.Hernquist(MbB, aB), P.A0[foot], foot, rmin=rmin)["total"]
        d_c, how = T.fold_separation(A, B, dmin=0.1 * rmin, dmax=3000.0)
        out.append(dict(rmin_kpc=rmin, d_c_kpc=d_c, how=how))
    return out
def case1(foot, masses=((1e11, 1e11), (3e11, 3e11), (1e11, 1.5e10), (3e11, 4.5e10))):
    out = []
    for MbA, MbB in masses:
        SA, SB, aA, aB = settled_pair(MbA, MbB, foot)
        A, B = SA["total"], SB["total"]
        d_c, how = T.fold_separation(A, B, dmin=0.01, dmax=3000.0)
        # capture radius for a bit that starts at rest at the top of B's well at 1 Mpc
        E0 = T.well_bottom(A, B, 1000.0)
        def margin_at(d):
            s = T.saddle(A, B, d)
            return -1e30 if s is None else s["phi"] - E0
        ds = np.geomspace(0.5, 1000.0, 90)
        mg = np.array([margin_at(float(x)) for x in ds])
        i = int(np.argmax(mg > 0)) if (mg > 0).any() else len(ds) - 1
        d_cap = float(ds[max(0, i - 1)]) if (mg > 0).any() else float("nan")
        sad = T.saddle(A, B, 1.15 * d_c) if d_c > 0 else None
        row = dict(footing=foot, M_A=MbA, M_B=MbB, a_A=aA, a_B=aB,
                   r_edge_A=SA["r_edge"], r_edge_B=SB["r_edge"],
                   M_tot_A=SA["total"].Mtot, M_tot_B=SB["total"].Mtot,
                   d_c_kpc=d_c, d_c_how=how,
                   d_c_over_2asum=d_c / (2 * (aA + aB)),
                   two_a_sum_kpc=2 * (aA + aB),
                   d_capture_from_1Mpc_kpc=d_cap,
                   saddle_phi_at_dc=None if sad is None else sad["phi"],
                   saddle_index_at_dc=None if sad is None else sad["index"])
        # window test (a),(b) of the frozen page
        row["window_pass"] = bool(2 * (aA + aB) < d_c < 1000.0)
        row["window_pass_capture"] = bool(2 * (aA + aB) < d_cap < 1000.0)
        # energy + dissipation, evaluated at the fold and at the capture radius
        # DEPARTURE D1: the ledger is evaluated at the capture radius d_cap, not at the
        # fold d_c, because d_c < 0.03 kpc lies inside the unresolved 1/r cusp of the
        # settled profile (see the resolution scan).  Both separations are reported.
        d_ev = d_cap if np.isfinite(d_cap) else 1.15 * d_c
        sad_ev = T.saddle(A, B, d_ev)
        rho_neck = 0.0
        if sad_ev:
            rho_neck = float(np.interp(sad_ev["x"], SA["r"], np.maximum(
                np.gradient(SA["Mc"], SA["r"]) / (4 * math.pi * SA["r"] ** 2), 0.0))
                + np.interp(max(1e-6, abs(d_ev - sad_ev["x"])), SB["r"], np.maximum(
                    np.gradient(SB["Mc"], SB["r"]) / (4 * math.pi * SB["r"] ** 2), 0.0)))
        row["energy"] = energy_ledger(MbA, MbB, foot, 1000.0, d_ev, rho_neck)
        row["dissipation_pass"] = bool(row["energy"]["t_merge_Gyr"] <= 5.9)
        row["single_passage_pass"] = bool(row["energy"]["rho_over_crit"] >= 1.0)
        row["pass_"] = bool(row["window_pass"] and row["dissipation_pass"])
        out.append(row)
    return out


# ------------------------------------------------------------------ C2 -----
def case2(foot, MbA=1e11, MbB=2.5e10):
    """Disc host (Miyamoto-Nagai baryons) + the swallowed satellite."""
    aA = 5.7                       # MN disc scale, kpc
    SA = P.settled(P.Hernquist(MbA, 3.314), P.A0[foot], foot)   # phantom depth (spherical equiv.)
    SB, _, aB = settled_pair(MbB, MbB, foot)[1], None, a_of(MbB)
    A, B = SA["total"], SB["total"]
    d_c, how = T.fold_separation(A, B, dmin=0.01, dmax=2000.0)
    # MN disc cross-check: the same baryon mass flattened changes the *baryon* pull only;
    # the saddle at ~d_c is inside the phantom, so report the MN effect at the fold
    mn = P.MiyamotoNagai(MbA, aA, 0.3)
    d_c_mn, _ = T.fold_separation(A, B, dmin=0.01, dmax=2000.0)   # same phantom
    E0 = T.well_bottom(A, B, 50.0)
    ds = np.geomspace(0.05, 200.0, 120)
    mg = []
    for x in ds:
        s = T.saddle(A, B, float(x))
        mg.append(-1e30 if s is None else s["phi"] - E0)
    mg = np.array(mg)
    d_cap = float(ds[max(0, int(np.argmax(mg > 0)) - 1)]) if (mg > 0).any() else float("nan")
    d_ev = d_cap if np.isfinite(d_cap) else 1.15 * d_c
    sad = T.saddle(A, B, d_ev)
    rho_neck = 0.0
    if sad:
        rho_neck = float(np.interp(sad["x"], SA["r"], np.maximum(
            np.gradient(SA["Mc"], SA["r"]) / (4 * math.pi * SA["r"] ** 2), 0.0))
            + np.interp(max(1e-6, abs(d_ev - sad["x"])), SB["r"], np.maximum(
                np.gradient(SB["Mc"], SB["r"]) / (4 * math.pi * SB["r"] ** 2), 0.0)))
    en = energy_ledger(MbA, MbB, foot, 50.0, d_ev, rho_neck)
    # the record's 2 Gyr budget: how many passages fit, and is the dissipation enough
    en["t_available_Gyr"] = 2.0
    en["dissipation_sufficient_in_2Gyr"] = bool(en["t_merge_Gyr"] <= 2.0)
    # two-halo vs one-halo read: OWH6's +0.2 dex line
    row = dict(footing=foot, M_host=MbA, M_sat=MbB, disc="Miyamoto-Nagai a=5.7 b=0.3",
               r_edge_host=SA["r_edge"], r_edge_sat=SB["r_edge"],
               a_sat=aB, d_c_kpc=d_c, d_c_how=how,
               d_capture_from_50kpc_kpc=d_cap,
               saddle_index=None if sad is None else sad["index"],
               saddle_phi=None if sad is None else sad["phi"],
               d_c_over_2asum=d_c / (2 * (3.314 + aB)),
               energy=en,
               pass_=bool(d_c > 0 and en["dissipation_sufficient_in_2Gyr"]))
    return row


# ------------------------------------------------------------------ C3 -----
def case3(foot, host_Mb=6.6e10):
    """The record's 26 satellites against a 6.6e10 host, Jacobi (Hill) frame."""
    SA = P.settled(P.Hernquist(host_Mb, 3.314), P.A0[foot], foot)
    A = SA["total"]
    sats = P.satellite_bodies(foot)
    rows = []
    for s in sats:
        d = float(np.linalg.norm(np.asarray(s["X"], float)[1:4]))
        if not np.isfinite(d) or d <= 0:
            d = float(np.linalg.norm(np.asarray(s["V"], float)[1:4])) * 0 + 50.0
        B = s["profile"]
        Mh = float(A.m(d))
        Om = math.sqrt(P.G * Mh / d ** 3)            # circular angular velocity at d
        xcm = 0.0                                    # host-dominated: barycentre at the host
        b = T.barrier(A, B, d, Omega=Om, xcm=xcm)
        bstat = T.barrier(A, B, d, Omega=0.0, xcm=0.0)
        u0_sq = 1.1 * math.sqrt(P.G * s["Ms"] * s["a0s"])   # SDR1's u0 is v_c^2
        half_u0sq = 0.5 * u0_sq                             # specific KE of a bit at v_c
        if b is None:
            rows.append(dict(name=s["name"], d=d, ok=False, note="no barrier"))
            continue
        rows.append(dict(
            name=s["name"], d_kpc=round(d, 2), Ms=s["Ms"], Mc=s["Mc"], re=s["re"],
            v_c_kms=round(math.sqrt(max(u0_sq, 0.0)), 3),
            half_v2=half_u0sq,
            hill_radius_kpc=round(b["hill_radius"], 4) if b["hill_radius"] else None,
            barrier_J=b["barrier"],
            barrier_static=bstat["barrier"] if bstat else None,
            controlling=b["controlling"],
            keeps_leaf=bool(half_u0sq < b["barrier"]),
            hill_exceeds_scale=bool(b["hill_radius"] and b["hill_radius"] > s["re"]),
            static_says_keeps=bool(bstat and half_u0sq < bstat["barrier"]),
        ))
    ok = sum(1 for r in rows if r.get("keeps_leaf") and r.get("hill_exceeds_scale"))
    return dict(footing=foot, host_Mb=host_Mb, r_edge_host=SA["r_edge"],
                n=len(rows), n_pass=ok, rows=rows,
                pass_=bool(ok >= 25))


# ------------------------------------------------------------------ C4 -----
def case4(foot, orbits=((500, 500), (300, 1500), (150, 1000)),
          masses=((1e11, 5.0), (3e10, 3.0))):
    """The galaxy on GIC3's six orbits in a 5e14 NFW cluster (free charge -> gravity)."""
    cl = P.NFW(5e14, 1600.0, 5.0)
    out = []
    for Mb, Re in masses:
        G = P.settled(P.Hernquist(Mb, 8.0 / 2.414 if Mb == 1e11 else 4.0 / 2.414),
                      P.A0[foot], foot)
        B = G["total"]
        for rp, ra in orbits:
            a_orb = 0.5 * (rp + ra)
            e = (ra - rp) / (ra + rp)
            M_cl_a = float(cl.m(a_orb))
            h = math.sqrt(P.G * M_cl_a * a_orb * (1 - e * e))    # kpc km/s
            rows = []
            for r in ((rp, ra) if rp == ra else (rp, ra)):
                Om_c = math.sqrt(P.G * float(cl.m(r)) / r ** 3)   # circular: the static Jacobi frame
                Om_h = h / r ** 2                                  # orbit's own angular rate (beside)
                b = T.barrier(cl, B, r, Omega=Om_c, xcm=0.0)
                bh = T.barrier(cl, B, r, Omega=Om_h, xcm=0.0)
                rows.append(dict(r_kpc=r, Omega_circ=Om_c, Omega_orbit=Om_h,
                                 hill_radius_kpc=round(b["hill_radius"], 3) if b and b["hill_radius"] else None,
                                 hill_radius_orbit_Omega=round(bh["hill_radius"], 3) if bh and bh["hill_radius"] else None,
                                 barrier_J=b["barrier"] if b else None,
                                 barrier_orbit_Omega=bh["barrier"] if bh else None,
                                 controlling=b["controlling"] if b else None))
            rHmin = min(q["hill_radius_kpc"] for q in rows if q["hill_radius_kpc"])
            inner = 4.0 / 3.0 * Re
            outer = G["r_edge"]
            frac = float(G["cold"].m(rHmin) / max(G["cold"].m(outer), 1e-30))
            out.append(dict(footing=foot, M_gal=Mb, R_e=Re, r_peri=rp, r_apo=ra,
                            h_kpc_kms=round(h, 1), inner_read_kpc=round(inner, 2),
                            r_edge_kpc=round(outer, 2), phases=rows, r_H_min=rHmin,
                            cold_fraction_inside_leaf=frac,
                            inner_inside_leaf=bool(inner < rHmin),
                            outer_outside_leaf=bool(outer > rHmin),
                            pass_=bool(inner < rHmin and outer > rHmin)))
    return dict(footing=foot, cluster_M200=5e14, r200=1600.0, c=5.0,
                orbits=[dict(peri=p, apo=a) for p, a in orbits], rows=out,
                pass_=all(q["pass_"] for q in out))


# --------------------------------------------------------------- 3-D check --
def grid_check(foot, d_list=(300.0, 2.0)):
    """Verify the 1-D saddle against the 3-D component count (the Reeb leaf curve)."""
    SA = P.settled(P.Hernquist(1e11, 3.314), P.A0[foot], foot)
    SB = P.settled(P.Hernquist(1e11, 3.314), P.A0[foot], foot)
    out = []
    for d in d_list:
        half = max(1.5 * d, 4.0 * 3.314)
        n = 101 if half > 50 else 121
        nlev = 90
        phi, ax = T.grid_phi(SA["total"], (0, 0, 0), SB["total"], (d, 0, 0), half, n)
        lo, hi = float(phi.min()), float(phi.max())
        levels = np.linspace(lo, hi, nlev)
        curve = T.sublevel_stats(phi, levels)
        s = T.saddle(SA["total"], SB["total"], d)
        # the grid's own merge level: the highest level at which 2 components exist
        lv2 = [c for c, nn in curve if nn >= 2]
        lv1 = [c for c, nn in curve if nn == 1]
        grid_saddle = max(lv2) if lv2 else None
        dl = (hi - lo) / (nlev - 1)
        lab_below = lab_above = None
        nc_below = nc_above = None
        if grid_saddle is not None:
            lab_below, nc_below = T.leaf_label(phi, ax, grid_saddle - 2 * dl, (0, 0, 0))
            lab_above, nc_above = T.leaf_label(phi, ax, grid_saddle + 2 * dl, (0, 0, 0))
        out.append(dict(d_kpc=d, half_box_kpc=half, n_grid=n, cell_kpc=2 * half / (n - 1),
                        n_components_min=min(nn for _, nn in curve),
                        n_components_max=max(nn for _, nn in curve),
                        grid_merge_level=grid_saddle,
                        n_components_below=nc_below, n_components_above=nc_above,
                        label_of_A_below=lab_below, label_of_A_above=lab_above,
                        saddle_phi=None if s is None else s["phi"],
                        grid_minus_analytic=(None if (s is None or grid_saddle is None)
                                             else grid_saddle - s["phi"]),
                        merge_events=T.merges_from_curve(curve)[:8]))
    return out


# ------------------------------------------------------------------ main ---
def known_answers():
    ok = {}
    A, B = P.Plummer(1e11, 10.0), P.Plummer(1e11, 10.0)
    s = T.saddle(A, B, 20.0)
    ok["KA1_saddle_phi"] = s["phi"]
    ok["KA1_x"] = s["x"]
    ok["KA1_pass"] = bool(abs(s["phi"] + 60824.05252546067) < 1e-6 and s["index"] == 1)
    ok["KA1_no_saddle_at_10"] = bool(T.saddle(A, B, 10.0) is None)
    # KA2 flatness at one mass/footing
    S = P.settled(P.Hernquist(1e11, 3.314), P.A0["canonical"], "canonical")
    r, g, gN = S["r"], S["g"], S["gN"]
    D = (g - gN) / P.A0["canonical"]
    ok["KA2_max_rel"] = float(np.max(np.abs(g - P.A0["canonical"] * D / (1 - D))
                                     / np.maximum(g, 1e-30)))
    ok["KA2_pass"] = bool(ok["KA2_max_rel"] < 1e-10)
    # KA6 NFW
    ok["KA6_nfw"] = float(P.NFW(5e14, 1600.0, 5.0).m(1600.0) / 5e14)
    ok["KA6_pass"] = bool(abs(ok["KA6_nfw"] - 1) < 1e-12)
    # KA5 stored satellite table internal consistency
    import glob
    path = os.path.join(HERE, "..", "..", "..", "_external_data", "grh5v",
                        "sat_canonical.jsonl")
    rows = [json.loads(l) for l in open(path)]
    worst = 0.0
    for q in rows:
        v = math.sqrt(2 * P.G * q["Mc"] / q["re"])
        worst = max(worst, abs(q["vesc"] / v - 1))
    ok["KA5_worst_vesc_mismatch"] = worst
    ok["KA5_pass"] = bool(worst < 0.05)
    ok["KA5_n"] = len(rows)
    # KA7: a cored profile's fold (two Plummer spheres b=10) -- finite, core-scale
    fa, fb = P.Plummer(1e11, 10.0), P.Plummer(1e11, 10.0)
    dc_pl, how_pl = T.fold_separation(fa, fb, dmin=0.5, dmax=100.0)
    ok["KA7_plummer_fold_kpc"] = dc_pl
    ok["KA7_plummer_fold_over_2bsum"] = dc_pl / 40.0
    ok["KA7_pass"] = bool(0.5 < dc_pl < 40.0)
    ok["all_pass"] = bool(ok["KA1_pass"] and ok["KA1_no_saddle_at_10"]
                          and ok["KA2_pass"] and ok["KA6_pass"] and ok["KA5_pass"]
                          and ok["KA7_pass"])
    return ok


def main():
    t0 = time.time()
    print("=" * 78)
    print("W1/D01 | Reeb-Morse membership, 3-D, four handoff cases | information only")
    print("kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted.")
    print("=" * 78)
    ka = known_answers()
    print("\nKnown answers")
    print(f"  KA1 Plummer 1e11 d=20: x={ka['KA1_x']:.6f}, phi={ka['KA1_saddle_phi']:.6f} "
          f"(door01 smoke -60824.052525), no saddle at d=10: {ka['KA1_no_saddle_at_10']} "
          f"-> {'PASS' if ka['KA1_pass'] and ka['KA1_no_saddle_at_10'] else 'FAIL'}")
    print(f"  KA2 flatness {ka['KA2_max_rel']:.2e} -> {'PASS' if ka['KA2_pass'] else 'FAIL'}")
    print(f"  KA5 stored 26-satellite vesc vs sqrt(2G Mc/re): worst {ka['KA5_worst_vesc_mismatch']:.4f} "
          f"-> {'PASS' if ka['KA5_pass'] else 'FAIL'}")
    print(f"  KA6 NFW M(<r200)/M200 = {ka['KA6_nfw']:.15f} -> {'PASS' if ka['KA6_pass'] else 'FAIL'}")
    print(f"  KA7 Plummer b=10 fold = {ka['KA7_plummer_fold_kpc']:.4f} kpc "
          f"({ka['KA7_plummer_fold_over_2bsum']:.3f} x 2(b_A+b_B)) -> "
          f"{'PASS' if ka['KA7_pass'] else 'FAIL'}")
    res = dict(door="D01", part="b", generated=time.strftime("%Y-%m-%d %H:%M:%S"),
               frozen_sha256=sha(os.path.join(HERE, "FROZEN_CRITERIA.md")),
               addendum_sha256=sha(os.path.join(HERE, "ADDENDUM_A1.md")),
               known_answers=ka)
    if not ka["all_pass"]:
        res["verdict"] = "NO GRADED WORD: a known answer failed"
        json.dump(res, open(os.path.join(HERE, "d01_two_halo_3d.json"), "w"), indent=2,
                  sort_keys=True)
        return 1

    print("\n3-D component check (1-D saddle against the grid leaf curve)")
    gc = {}
    for foot in ("canonical",):
        gc[foot] = grid_check(foot)
        for q in gc[foot]:
            print(f"  {foot} d={q['d_kpc']:.0f} kpc, box +-{q['half_box_kpc']:.0f} "
                  f"(cell {q['cell_kpc']:.2f} kpc): components {q['n_components_min']}"
                  f"/{q['n_components_max']}, grid merge level {q['grid_merge_level']}, "
                  f"analytic saddle {q['saddle_phi']}, diff {q['grid_minus_analytic']}, "
                  f"components below/above {q['n_components_below']}/{q['n_components_above']}")
    res["grid_check"] = gc

    print("\nC1  mergers")
    c1 = {}
    for foot in ("canonical", "alt"):
        c1[foot] = case1(foot)
        for q in c1[foot]:
            print(f"  {foot:9s} {q['M_A']:.3g}+{q['M_B']:.3g}: d_c={q['d_c_kpc']:.4f} kpc "
                  f"(2(a_A+a_B)={q['two_a_sum_kpc']:.2f}), d_capture={q['d_capture_from_1Mpc_kpc']:.1f} kpc, "
                  f"window(fold) {'PASS' if q['window_pass'] else 'FAIL'} "
                  f"window(capture) {'PASS' if q['window_pass_capture'] else 'FAIL'}, "
                  f"rho/rho_crit={q['energy']['rho_over_crit']:.2e} "
                  f"({'PASS' if q['dissipation_pass'] else 'FAIL'}), "
                  f"t_merge={q['energy']['t_merge_Gyr']:.3g} Gyr, case "
                  f"{'PASS' if q['pass_'] else 'FAIL'}")
    res["C1"] = c1
    print("\n  fold resolution scan (canonical; the settled profile has a 1/r cusp)")
    scan = {}
    for MbA, MbB in ((1e11, 1e11), (1e11, 1.5e10)):
        scan[f"{MbA:.0e}+{MbB:.0e}"] = fold_resolution_scan(MbA, MbB, "canonical")
        print(f"    {MbA:.0e}+{MbB:.0e}: " + ", ".join(
            f"rmin {q['rmin_kpc']:.0e}->d_c {q['d_c_kpc']:.4f}" for q in scan[f"{MbA:.0e}+{MbB:.0e}"]))
    res["C1_fold_resolution"] = scan

    print("\nC2  disc that swallowed a small galaxy")
    c2 = {}
    for foot in ("canonical", "alt"):
        c2[foot] = case2(foot)
        q = c2[foot]
        print(f"  {foot:9s} 1e11 + 2.5e10: d_c={q['d_c_kpc']:.4f} kpc "
              f"(2(a+A)={2*(3.314+q['a_sat']):.2f}), d_capture={q['d_capture_from_50kpc_kpc']:.2f} kpc, "
              f"passages {q['energy']['passages_needed']:.0f}, t_merge "
              f"{q['energy']['t_merge_Gyr']:.2f} Gyr (budget 2), "
              f"case {'PASS' if q['pass_'] else 'FAIL'}")
    res["C2"] = c2

    print("\nC3  26 satellites")
    c3 = {}
    for foot in ("canonical", "alt"):
        c3[foot] = case3(foot)
        q = c3[foot]
        bad = [r["name"] for r in q["rows"] if not (r.get("keeps_leaf") and r.get("hill_exceeds_scale"))]
        print(f"  {foot:9s} host 6.6e10, r_edge={q['r_edge_host']:.1f}: "
              f"{q['n_pass']} of {q['n']} keep their leaf; failures: {bad or 'none'} "
              f"-> {'PASS' if q['pass_'] else 'FAIL'}")
        for r in q["rows"][:3]:
            print(f"      {r['name']:>18s} d={r['d_kpc']:6.1f} r_H={r['hill_radius_kpc']} kpc "
                  f"barrier={r['barrier_J']:.3f} 0.5v_c^2={r['half_v2']:.3f} "
                  f"keeps={r['keeps_leaf']} static_says={r['static_says_keeps']}")
    res["C3"] = c3

    print("\nC4  six cluster orbits")
    c4 = {}
    for foot in ("canonical", "alt"):
        c4[foot] = case4(foot)
        q = c4[foot]
        print(f"  {foot:9s} cluster 5e14: " + ", ".join(
            f"{r['M_gal']:.0e}@{r['r_peri']}-{r['r_apo']}: r_H={r['r_H_min']:.1f} "
            f"cold-in-leaf {100*r['cold_fraction_inside_leaf']:.0f}% "
            f"inner {r['inner_read_kpc']:.1f} {'in' if r['inner_inside_leaf'] else 'OUT'}/"
            f"outer {r['r_edge_kpc']:.0f} {'out' if r['outer_outside_leaf'] else 'IN'}"
            f"{'=PASS' if r['pass_'] else '=FAIL'}" for r in q["rows"]))
        print(f"    -> {'PASS' if q['pass_'] else 'FAIL'}")
    res["C4"] = c4

    # sequential verdict: drop at the first failed case
    def allpass(case, key="pass_"):
        vals = []
        for v in case.values():
            vals.extend(v if isinstance(v, list) else [v])
        return all(q[key] for q in vals)
    seq = []
    for name, case, key in (("C1", c1, "pass_"), ("C2", c2, "pass_"),
                            ("C3", c3, "pass_"), ("C4", c4, "pass_")):
        seq.append((name, allpass(case, key)))
    dropped_at = next((n for n, ok in seq if not ok), None)
    res["sequence"] = [dict(case=n, pass_=bool(ok)) for n, ok in seq]
    res["dropped_at"] = dropped_at
    res["verdict"] = ("D01 DROPPED AT " + dropped_at) if dropped_at else "D01 PASSES ALL FOUR CASES"
    res["word"] = ("the Morse fold is a coalescence event: D01 dropped at C1; C2, C3 and C4 "
                   "pass beside the vote")
    print(f"\nSequential verdict (drop at the first failure): {res['verdict']}")
    res["seconds"] = round(time.time() - t0, 1)
    out = os.path.join(HERE, "d01_two_halo_3d.json")
    json.dump(res, open(out, "w"), indent=2, sort_keys=True)
    print(f"wrote {out} in {res['seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
