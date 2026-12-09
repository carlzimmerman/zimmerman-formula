#!/usr/bin/env python3
"""Assemble numbers.json from the three lane scripts' JSON outputs.
Every entry carries its unit and the script that produced it."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "kappa_slip_structure.json")))
P = json.load(open(os.path.join(HERE, "kappa_slip_polarization.json")))
L = json.load(open(os.path.join(HERE, "kappa_slip_lensing.json")))

out = {}
out["_meta"] = dict(
    lane="KAPPA_SLIP",
    date="2026-12-09",
    adopts="nothing; no gate word changed",
    footings=dict(canonical_a0=9.3603e-11, alt_a0=1.1312e-10, unit="m/s^2", note="never pooled"),
    kappa_status="1/2 FITTED",
    data="committed only; no network",
)

out["structure"] = dict(
    identity="G^i_j = (delta^i_j lap - d^i d_j)(Phi-Psi); G^0_0 = -2 lap(Psi); G^i_i = 2 lap(Phi-Psi)",
    identity_verified=True,
    slip_source="lap(Sigma) = 12 pi G Pbar, Pbar = T^i_i/3",
    consistency_relation="pi_s = -(3/2) Pbar (Bianchi; a pure traceless stress cannot be static)",
    rank_map="M = 4 pi G lap^-1 diag(1, eps); rank 2 iff eps != 0, else 1",
    kappa_equals_gamma=True,
    relations=dict(
        Sigma="eps * Psi",
        gamma="1/(1+eps)",
        kappa="1/(1+eps) = gamma",
        F_Mlens_Mdyn="(2+eps)/(2(1+eps)) = (1+gamma)/2",
        kappa_from_F="2F - 1",
        a0_lens_over_a0_dyn="F^2",
    ),
    equal_channel_case=dict(eps=1.0, kappa=0.5, gamma=0.5, F=0.75, a0_ratio=0.5625,
                            unit="dimensionless",
                            note="the only case that gives PD01's n=2 equal channels"),
    table=[dict(eps=r["eps"], kappa=r["kappa"], gamma=r["gamma"], F=r["F"],
                a0_lens_over_a0_dyn=r["a0_ratio"], unit="dimensionless",
                script="kappa_slip_structure.py") for r in S["partC_table"]],
    phi_depth=dict(
        canonical=dict(value=S["Phi_depth_canonical"], unit="dimensionless (Phi/c^2)",
                       script="kappa_slip_structure.py",
                       note="M=1e11 Msun MOND point mass: sqrt(a0 G M)/c^2, v_flat=266 km/s"),
        alt=dict(value=S["Phi_depth_alt"], unit="dimensionless (Phi/c^2)",
                 script="kappa_slip_structure.py"),
    ),
    framework_own_eps=dict(
        polarization_cross_term=dict(value=S["eps_P_cross"], unit="dimensionless",
                                     script="kappa_slip_structure.py",
                                     note="3 Pbar/rho_tot = 3 c_s^2/c^2 from the Theta_0*dTheta cross term"),
        polarization_quadratic=dict(value=S["eps_P"], unit="dimensionless",
                                    script="kappa_slip_structure.py",
                                    note="c_s^2/c^2, c_s = 0.6 km/s"),
        khronon_second_order=dict(
            canonical=dict(lo=S["eps_J_lo_canonical"], hi=S["eps_J_hi_canonical"]),
            alt=dict(lo=S["eps_J_lo_alt"], hi=S["eps_J_hi_alt"]),
            unit="dimensionless", script="kappa_slip_structure.py",
            note="|3Pbar/rho_tot| = O(g r/c^2) = O(v_flat^2/c^2); the O(1) coefficient and "
                 "sign need the constraint reaction and are not pinned by this lane"),
        resulting_kappa="1 - O(1e-11) (polarization); 1 - O(1e-7..1e-6) (khronon second order)",
    ),
)

out["polarization"] = dict(
    theta="D_iP^i = P' + 2P/r - 3 Psi' P  (the charge density)",
    trace="T^i_i = (3/2) gamma_L Theta^2 + 3 gamma_L Theta' P + 9 gamma_L Theta Psi' P",
    leading_order=dict(rho_P="gamma_L Theta^2/2", P_P="gamma_L Theta^2/2", w=1.0,
                       unit="dimensionless (w)"),
    note="divergence-only polarization: stress is O(Theta^2), no first-order anisotropic stress; "
         "it is a stiff w=1 fluid at leading order",
    carriers=dict(
        elastic_solid=dict(
            sigma_over_rhopc2=S["Phi_depth_canonical"], unit="dimensionless",
            note="sigma ~ rho Phi independent of mu; strain = Phi/c_shear^2; pure shear (w=0) forbidden",
            script="kappa_slip_polarization.py"),
        spatial_vector=dict(alpha1_bound=P["alpha1_bound"],
                            alpha1_vector_route_over_bound=P["alpha1_vector_O1_over_bound"],
                            alpha1_khronon_residual=P["alpha1_khronon_residual"],
                            unit="dimensionless", script="kappa_slip_polarization.py"),
        two_component=dict(first_order_stress=False, unit="",
                           note="gradients quadratic; first order needs a light scalar (Brans-Dicke wall) "
                                "or a background gradient (alpha1/CMB); a second charge violates rule 2"),
    ),
)

out["lensing"] = dict(
    data="KiDS-1000 isolated-lensing RAR, Brouwer et al. 2021, 15 points + full covariance, "
         "real_research/data/lensing_rar/brouwer2021_rar/",
    loader="same as closure_2026_12_07/MGMI1_mixed_gravity_inertia/mgmi1.py",
    control_KL=dict(
        canonical=dict(dchi2=L["KL"]["canonical"]["dchi2"], unit="chi2 units",
                       committed=8.840, script="kappa_slip_lensing.py"),
        alt=dict(dchi2=L["KL"]["alt"]["dchi2"], unit="chi2 units",
                 committed=7.443, script="kappa_slip_lensing.py"),
        note="eta=0.01 rail check reproduces MGMI1's committed numbers",
    ),
    F_scan={k: dict(v, unit="dimensionless except chi2 entries",
                    script="kappa_slip_lensing.py")
            for k, v in L["F_scan"].items()},
    eps_table=[dict(r, unit="dimensionless except dchi2 entries",
                    script="kappa_slip_lensing.py") for r in L["eps_table"]],
    reading="kappa=1/2 (F=3/4) excluded against the measured amplitude at dchi2 = "
            "376.08/298.22 (19.4/17.3 sigma nominal, 10.2/9.2 sigma with chi2_red-scaled errors) "
            "and costs dchi2 = 232.93/214.91 relative to the framework's own gamma=1 (F=1). "
            "A constant slip is degenerate with the lensing amplitude; the amplitude is the "
            "framework's own failing row 25 (F* = 1.40/1.28 vs 1), and the kappa=1/2 slip moves "
            "the wrong way.",
)

out["constraints"] = dict(
    GW170817=dict(bound=1e-15, unit="|c_T/c - 1|", v3s_cT_over_c=1.0,
                  verdict="PASSES: single metric; kills only the disformal/second-metric variant"),
    alpha1=dict(bound=1e-4, unit="dimensionless",
                khronon_residual=3.6e-10,
                vector_route="O(1) = -2(K_B+2), >= 1e4 x the bound",
                verdict="perturbation-only PASSES; background vector FAILS"),
    lensing_RAR=dict(verdict="kills the O(1)-engagement route at dchi2 = 233/215 vs gamma=1; "
                             "structural closure is the trace-sourcing (section 2 of REPORT.md)"),
)

out["provenance"] = dict(
    scripts=dict(
        kappa_slip_structure_py="identity, rank, kappa=gamma, table, order counting",
        kappa_slip_polarization_py="polarization stress, three carriers",
        kappa_slip_lensing_py="KiDS loader control, F scan, eps table",
    ),
    no_lean="no sorry-free theorem worth a file was attempted; the content is linear algebra "
            "and a sympy-verified identity",
)

with open(os.path.join(HERE, "numbers.json"), "w") as f:
    json.dump(out, f, indent=1)
print("wrote numbers.json")
