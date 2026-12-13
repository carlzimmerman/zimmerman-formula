"""QW5_FORMATION_NORM core: constants, exact identities, split-family witness,
published-ledger reproduction, and the declared candidate arithmetic.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM, wave 2026-12-12.
Information only; adopts nothing; changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), never pooled.

Frozen criteria: FROZEN_CRITERIA.md (committed alone at 3f1c202104).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import resource
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent.parent
QW4 = REPO / "qwen_4_push" / "AGENTS_2026_12_11" / "QW4_FORMATION"
CONT_RESULTS = REPO / "qwen_4_push" / "AGENTS_2026_12_12" / "QW5_FORMATION_CONT" / "QW5_FORMATION_CONT_results.json"
ENERGY_REPORT = REPO / "qwen_4_push" / "AGENTS_2026_12_12" / "QW5_FORMATION_ENERGY" / "REPORT.md"

# ------------------------------------------------------------------ constants (record inputs)
C_LIGHT = 2.99792458e8          # m/s
G_NEWTON = 6.674e-11            # record's G (SI)
MPC = 3.0857e22                 # m, the record's rgk1 convention (QW4_FORMATION, unheld.py)
PC = 3.0857e16                  # m, same convention
MSUN = 1.989e30                 # kg
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LMG = 10.75                     # RGK1 node, log10 M_b
MU_PER_MPC = 198.0              # MKV1 conditional constant-stiffness benchmark

BENCH = {
    "canonical": dict(r_M=2.824006e20, x_ta=112.124742, R_Mpc=1.026156,
                      b=203.179, eta=1.812079),
    "alt": dict(r_M=2.568862e20, x_ta=123.272717, R_Mpc=1.026252,
                b=203.198, eta=1.648361),
}

# record inputs used only in the comparison section (frozen D5)
SHARE = 5.41                    # record's CMB-fitted share (3 s.f.)
LS_TAR_PC = 25.0                # LSM1 fitted screen length
LS_WINDOW_FLOOR = {"canonical": 21.8, "alt": 22.9}       # LSM1/HFX1 window floor, pc
G6_FLOOR = {"canonical": 21.682, "alt": 22.849}          # VNT1 FROZEN_CRITERIA L* floor, pc
OMEGA_D = 0.1209
OMEGA_B = {"canonical": 0.02236, "alt": 0.02234}
H_HUBBLE = 0.674
CLAW_OVER_MB = {"canonical": 8.9683, "alt": 9.8998}      # QW4_G0B_FLUX at R_3
D3 = {"canonical": 0.08570, "alt": 0.07770}              # QW4_G0B_FLUX benchmark
ASTAR = 11.3                    # CSD1 S-cos tuning (law-off turnaround 59.5 M_b)
CS2_CRIT = {"canonical": 6.494e-07, "alt": 6.043e-07}    # QW5_FORMATION_CONT
DV = {"canonical": -8.08423527324198e-03, "alt": -7.710065412999456e-03}  # QW5_FORMATION_CONT R1/R2


def rel(path: Path) -> str:
    """Repo-relative path for committed outputs (no absolute paths)."""
    try:
        return str(Path(path).resolve().relative_to(REPO))
    except Exception:
        return str(path)


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rss_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)


# ------------------------------------------------------------------ section recorder
class Section:
    def __init__(self, name: str):
        self.name = name
        self.checks = []
        self.twins = []
        self.data = {}

    def check(self, name, ok, measured, threshold, reading):
        self.checks.append(dict(name=name, ok=bool(ok), measured=measured,
                                threshold=threshold, reading=reading))
        print(f"[{self.name}] {name}: {'PASS' if ok else 'FAIL'}")
        print(f"    measured: {measured}")
        print(f"    threshold: {threshold}")
        print(f"    reading: {reading}")
        return ok

    def note(self, text):
        print(f"[{self.name}] {text}")

    def finish(self):
        n_ok = sum(1 for c in self.checks if c["ok"])
        return dict(section=self.name, checks=self.checks,
                    tw=len(self.twins), ok=n_ok, n=len(self.checks), data=self.data)


# ------------------------------------------------------------------ held family
def held_residuals():
    """Exact sympy residuals of the held-branch family (THEORY.md held limit)."""
    import sympy as sp
    T, x = sp.symbols("T x", positive=True)
    p = T / (T + x ** 2)
    residuals = {}
    residuals["p_over_1mp_eq_T_over_x2"] = sp.simplify(p / (1 - p) - T / x ** 2)
    C = T ** 2 / (T + x ** 2) - 1
    residuals["C_eq_Q_minus_x2p"] = sp.simplify(C - ((T - 1) - x ** 2 * p))
    residuals["one_minus_p_eq_x2_over_T_plus_x2"] = sp.simplify((1 - p) - x ** 2 / (T + x ** 2))
    return residuals


def held_monotone_residual():
    """Exact factorisation of C(T2)-C(T1): positive for T2 > T1 >= 0, x != 0."""
    import sympy as sp
    a, b, x = sp.symbols("a b x", positive=True)
    diff = (b ** 2 / (b + x ** 2) - 1) - (a ** 2 / (a + x ** 2) - 1)
    target = (b - a) * (a * b + x ** 2 * (a + b)) / ((b + x ** 2) * (a + x ** 2))
    return sp.simplify(diff - target), sp.factor(diff)


def held_witness(T, x):
    p = T / (T + x ** 2)
    C = T ** 2 / (T + x ** 2) - 1
    return dict(T=T, x=x, p=p, C=C, one_minus_p=1 - p,
                p_over_1mp=p / (1 - p), T_over_x2=T / x ** 2)


# ------------------------------------------------------------------ transport identity
def transport_residuals():
    """Exact sympy residuals: the label density is transported (no source)."""
    import sympy as sp
    tau, lam = sp.symbols("tau lambda", real=True)
    X = sp.Function("X")(tau, lam)
    c = sp.Function("c")(lam)
    Xt = sp.diff(X, tau)
    Xl = sp.diff(X, lam)
    rho = c / (4 * sp.pi * X ** 2 * Xl)
    lagrangian = sp.simplify(sp.diff(rho, tau) + rho * (2 * Xt / X + sp.diff(Xl, tau) / Xl))
    comoving = sp.simplify(sp.diff(rho * 4 * sp.pi * X ** 2 * Xl, tau))
    return {"lagrangian_continuity": lagrangian, "comoving_mass_per_label": comoving}


def synthetic_ledger(n=240, seeds=(20261212, 20261213, 20261214)):
    """Finite ledger identity: enclosed-charge change = net charge crossed."""
    import numpy as np
    rng_worst = 0.0
    rows = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        c = rng.random(n)
        X0 = rng.uniform(0.0, 10.0, n)
        X1 = rng.uniform(0.0, 10.0, n)
        r = 5.0
        enc0 = float(sum(c[i] for i in range(n) if X0[i] <= r))
        enc1 = float(sum(c[i] for i in range(n) if X1[i] <= r))
        n_in = float(sum(c[i] for i in range(n) if X0[i] > r and X1[i] <= r))
        n_out = float(sum(c[i] for i in range(n) if X0[i] <= r and X1[i] > r))
        resid = (enc1 - enc0) - (n_in - n_out)
        total_drift = float(sum(c[i] for i in range(n)) - sum(c[i] for i in range(n)))
        rng_worst = max(rng_worst, abs(resid))
        rows.append(dict(seed=seed, enclosed_change=enc1 - enc0, net_crossed=n_in - n_out,
                         residual=resid, total_charge_drift=total_drift))
    return dict(rows=rows, worst_residual=rng_worst, n=n)


# ------------------------------------------------------------------ published ledger
def published_ledger():
    """Reproduce the stored signed-delivery ledger numbers (read-only)."""
    d = json.loads(CONT_RESULTS.read_text())
    out = {"source": rel(CONT_RESULTS), "sha256": sha256(CONT_RESULTS), "runs": {}}
    for key in ("R1", "R2"):
        led = d["g0b"]["local_ledger"][key]
        lam_max = led["lam_max"]
        net = led["ledger_dQ_net"]
        out["runs"][key] = dict(
            footing=led["footing"], lam_max=lam_max, dQ_net=net,
            residual_exact=net + lam_max,
            ledger_resid_max=led["ledger_resid_max"],
            n_out=led["ledger_n_out"], n_in=led["ledger_n_in"],
            x_surface=led["x_surface"], crossings=led["crossings"])
    txt = ENERGY_REPORT.read_text()
    out["energy_report"] = rel(ENERGY_REPORT)
    out["energy_report_has_239_0"] = ("239 out / 0 in" in txt)
    out["energy_report_has_2p4e14"] = ("2.4e-14" in txt)
    return out


# ------------------------------------------------------------------ S-cos comoving density
def scos_density():
    """Closed form lambda = u^3, dlambda/dV = 3/(4 pi XM^3) exactly."""
    import numpy as np
    import sympy as sp
    u, XM = sp.symbols("u XM", positive=True)
    lam = u ** 3
    X = u * XM
    Xl = sp.diff(X, u) / sp.diff(lam, u)
    dens = 1 / (4 * sp.pi * X ** 2 * Xl)
    residual = sp.simplify(dens - 3 / (4 * sp.pi * XM ** 3))
    ug = np.logspace(math.log10(0.03), math.log10(15.0), 2400)
    lamg = ug ** 3
    Xg = ug  # XM = 1
    Xlg = 1.0 / (3 * lamg ** (2.0 / 3.0))
    densg = 1.0 / (4 * np.pi * Xg ** 2 * Xlg)
    target = 3.0 / (4 * np.pi)
    maxdev = float(np.max(np.abs(densg / target - 1.0)))
    return dict(symbolic_residual=residual, n=len(ug), max_rel_dev=maxdev,
                closed_form="3/(4 pi XM^3)")


# ------------------------------------------------------------------ split family
def split_family(amplitudes=(0.0541, 0.5, 1.0, 2.0),
                 ladder=(1.0, 4.0, 8.0, 16.0), n_x=481):
    """Solve the frozen split BVP at several charge amplitudes (same shape).

    Imports the read-only QW4_FORMATION core; its sha256 is pinned before and
    after. Q_s(x) = s * 100 (x/x_ta)^3 on [x_ta/25, x_ta], BC1/BC2, eta per
    footing. Admissibility: solver ok, residual, max|p|, monotone carrier.
    """
    sys.path.insert(0, str(QW4))
    import numpy as np
    import formation_core as fc
    anchor_before = sha256(QW4 / "formation_core.py")
    runs = {}
    for foot, b in BENCH.items():
        xin = b["x_ta"] / 25.0
        xout = b["x_ta"]
        xg = fc.geo_grid(xin, xout, n_x)
        rows = {}
        for amp_set, tag in ((amplitudes, "declared"), (ladder, "ladder")):
            for s in amp_set:
                Q = s * 100.0 * (xg / xout) ** 3
                sol = fc.SplitSolver().solve(xg, Q, eta=b["eta"], C0=None, homotopy=True)
                C = sol["C"]
                p = sol["p"]
                scale = max(1.0, b["eta"] ** 2 * float(np.max(np.abs(Q))))
                rows[f"{tag}:{s}"] = dict(
                    footing=foot, s=s, ok=bool(sol["ok"]),
                    residual=float(sol["resid_inf"]),
                    solver_tol_rel=1e-9, solver_scale=float(scale),
                    at_solver_tolerance=bool(sol["ok"] and sol["resid_inf"] <= 1e-9 * scale),
                    abs_gate_1e9=bool(sol["resid_inf"] <= 1e-9),
                    pmax=float(np.max(np.abs(p))),
                    C_outer=float(C[-1]), min_dC=float(np.min(np.diff(C))),
                    reason=sol.get("reason", ""))
        runs[foot] = rows
    anchor_after = sha256(QW4 / "formation_core.py")
    return dict(runs=runs, anchor_before=anchor_before, anchor_after=anchor_after,
                anchor_ok=anchor_before == anchor_after,
                qw4_core=rel(QW4 / "formation_core.py"))


# ------------------------------------------------------------------ candidate arithmetic
def share_candidates():
    """Declared Q-A candidates A2-A5 with exact arithmetic (no fitting)."""
    out = {}
    out["A1"] = dict(formula="delivered per unit comoving volume = brought (transport identity)",
                     value=None, predicts="no value (modulus)")
    a2 = {}
    for foot, ob in OMEGA_B.items():
        ratio = OMEGA_D / ob
        a2[foot] = dict(omega_d=OMEGA_D, omega_b=ob, ratio=ratio,
                        rel_to_share=ratio / SHARE - 1.0)
    out["A2"] = dict(formula="omega_d/omega_b", footings=a2)
    a3 = {}
    for foot in ("canonical", "alt"):
        frac_share = D3[foot] * CLAW_OVER_MB[foot] / SHARE
        a3[foot] = dict(astar=ASTAR, astar_over_share=ASTAR / SHARE,
                        D3=D3[foot], claw_over_mb=CLAW_OVER_MB[foot],
                        delivered_share_fraction=frac_share,
                        delivered_Mb=D3[foot] * CLAW_OVER_MB[foot],
                        rel_to_share=frac_share - 1.0)
    out["A3"] = dict(formula="S-cos device amplitude A* and delivered fraction D_3",
                     footings=a3)
    out["A4"] = dict(formula="local evolution amplitudes lam_max", values=[100.0, 50.0],
                     over_share=[100.0 / SHARE, 50.0 / SHARE])
    a5 = {}
    for foot in ("canonical", "alt"):
        dmax = SHARE / CLAW_OVER_MB[foot]
        a5[foot] = dict(claw_over_mb=CLAW_OVER_MB[foot], dmax=dmax,
                        deficit=1.0 - dmax, shortfall_factor=CLAW_OVER_MB[foot] / SHARE)
    out["A5"] = dict(formula="5.41 / (C_law/M_b) at R_3", footings=a5)
    return out


def length_candidates():
    """Declared Q-B candidates B1-B4 with exact arithmetic (no fitting)."""
    out = {}
    out["B1"] = dict(formula="1/mu at mu = 198/Mpc (input)",
                     value_pc=MPC / MU_PER_MPC / PC,
                     hypothesis="MKV1 conditional constant-stiffness benchmark")
    b2 = {}
    for foot, b in BENCH.items():
        val_pc = CS2_CRIT[foot] * b["r_M"] / PC
        b2[foot] = dict(c_s2_crit=CS2_CRIT[foot], r_M_m=b["r_M"],
                        value_pc=val_pc,
                        value_over_Lstar=val_pc / LS_TAR_PC,
                        value_over_G6_floor=val_pc / G6_FLOOR[foot],
                        sigma_needed_25pc_m_s=math.sqrt(A0[foot] * LS_TAR_PC * PC))
    out["B2"] = dict(formula="c_s2_crit * r_M = (sigma_c^2/a0) with sigma_c = fold-curing c_s",
                     footings=b2,
                     hypothesis="sigma_c = the pressure-continuation critical sound speed")
    b3 = {}
    for foot, b in BENCH.items():
        val_pc = DV[foot] ** 2 * b["r_M"] / PC
        b3[foot] = dict(dV=DV[foot], value_pc=val_pc,
                        value_over_Lstar=val_pc / LS_TAR_PC,
                        value_over_G6_floor=val_pc / G6_FLOOR[foot])
    out["B3"] = dict(formula="dV^2 * r_M = (v_close^2/a0)", footings=b3,
                     hypothesis="sigma_c = the fold's closing speed")
    b4 = {}
    for foot, b in BENCH.items():
        val_pc = b["r_M"] / PC
        b4[foot] = dict(value_pc=val_pc, value_over_Lstar=val_pc / LS_TAR_PC,
                        value_over_G6_floor=val_pc / G6_FLOOR[foot])
    out["B4"] = dict(formula="r_M (the action velocity unit v^2 = a0 r_M)", footings=b4)
    return out


def benchmark_reproduction():
    """C1: rebuild the benchmark chain from the constants (rel <= 1e-6)."""
    M = (10.0 ** LMG) * MSUN
    mu = MU_PER_MPC / MPC
    out = {}
    for foot, b in BENCH.items():
        rM = math.sqrt(G_NEWTON * M / A0[foot])
        R = b["x_ta"] * rM
        eta = mu * rM
        bb = mu * R
        out[foot] = dict(
            r_M_computed=rM, r_M_record=b["r_M"], r_M_rel=abs(rM / b["r_M"] - 1),
            eta_computed=eta, eta_record=b["eta"], eta_rel=abs(eta / b["eta"] - 1),
            b_computed=bb, b_record=b["b"], b_rel=abs(bb / b["b"] - 1),
            R_computed_Mpc=R / MPC, R_record_Mpc=b["R_Mpc"],
            R_rel=abs((R / MPC) / b["R_Mpc"] - 1))
    return out


def target_tracking(fn, targets=(SHARE, SHARE * 1.1)):
    """A derived number must not move when the fitted comparison value moves."""
    vals = [fn(t) for t in targets]
    return dict(targets=list(targets), values=vals, max_move=abs(vals[1] - vals[0]),
                independent_of_target=abs(vals[1] - vals[0]) <= 1e-15)


TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never\npooled; adopts nothing; changes no gate word.")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
