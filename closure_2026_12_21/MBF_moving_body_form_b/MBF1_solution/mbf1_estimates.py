"""MBF1 analytic estimates: share f(r, w) of the static law's extra pull kept by a body moving at constant w through form B's
clock field, per footing and per mu_K, from the two starting states (boosted held halo; unheld body in a clock at rest).

Formulas (derived in mbf1_equations.py and RESULT.md section D; ESTIMATES, not solves):
  static reference: law S with the record's aligned scalar EFE ansatz x^2 + (e - b) x - b (1 + e) = 0 (TP01), b = g_N/a0
  phantom (held charge) density rho_ph = (1/(4 pi G r^2)) d[r^2 (g - g_N)]/dr, enclosed M_ph = r^2 (g - g_N)/G
  boosted held halo (exact by C4 without ambient charge, mu_K = 0); loss bounded by
     eps_stream = rho_amb/rho_ph(r)
     eps_sweep  = rho_amb w t pi r^2 / M_ph(<r)        (all ambient charge crossing the disc of radius r in time t piled inside r)
     eps_Bern   = G (4 pi/3) r^3 [mu_K^2 w^2/(8 pi G)] / r^2 * dg/dg_N / (g - g_N)
     f_bh = 1 - (eps_stream + eps_sweep + eps_Bern)   (a lower estimate; |1 - f| <= the sum)
  unheld body (charge conserved, cannot be created): f_un = rho_amb (4 pi/3) r^3 (1 + r_cap/r) / M_ph(<r), r_cap = 2 G M/w^2
  linear WKB threshold inside the held halo (case iii): c_s^2 = 4 pi G rho_ph (M - 1 + L*^2 k^2/2)/k^2 at k = 1/r,
     M - 1 = x (across) to (1 + x)^2 - 1 (along)
  mu_K = 1e9 per Mpc: the Helmholtz term of line 47 over the Laplacian term ~ (mu_K r)^2
MUTATE=1 plants wrong terms, writes *_MUTATE files, exits 1.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, sys

MUT = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__)); TAG = "_MUTATE" if MUT else ""
OUT, CHK, FAILS = [], {}, []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, msg):
    CHK[n] = {"pass": bool(ok), "msg": msg}; P(f"[{'PASS' if ok else 'FAIL'}] {n}: {msg}")
    if not ok: FAILS.append(n)

G = 6.67430e-11; MS = 1.98847e30; KPC = 3.085677581e19; PC = KPC / 1e3; AU = 1.495978707e11; MPC = 1e3 * KPC
GYR = 3.15576e16; KMS = 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LSTAR = {"canonical": 21.7 * PC, "alt": 22.9 * PC}           # L* >= 21.7 / 22.9 pc (FITTED floors)
RHO_CRIT_H2 = 1.87847e-26                                    # kg/m^3 per h^2
OMBH2 = 0.02237
RHO_AMB_COSMIC = 5.41 * OMBH2 * RHO_CRIT_H2                  # form B: X = 5.41 units of charge per baryon
if MUT: RHO_AMB_COSMIC *= 1e4                                # M1: ambient charge 1e4 too dense
G_EXT_SUN = 1.778e-10                                        # Galactic field at the Sun, as on record
SPEEDS = [0, 10, 46, 100, 150, 230, 300, 370, 450, 600, 1000]
MUKS = {"0": 0.0, "0.1": 0.1 / MPC, "1e9": 1e9 / MPC}


def x_of(b, e):
    """internal field / a0 for g_N/a0 = b in an aligned external field e (a0 units), law S (TP01 scalar ansatz)"""
    if MUT: return (b - e + math.sqrt((e - b) ** 2 + 4 * b * (1 + e))) / 2 * 0.8   # M2: wrong root
    return (b - e + math.sqrt((e - b) ** 2 + 4 * b * (1 + e))) / 2


def profile(M, r, a0, e=0.0):
    gN = G * M / r ** 2; x = x_of(gN / a0, e); g = x * a0
    return gN, g


def phantom(M, r, a0, e=0.0, h=1e-4):
    f = lambda rr: rr ** 2 * (profile(M, rr, a0, e)[1] - profile(M, rr, a0, e)[0])
    d = (f(r * (1 + h)) - f(r * (1 - h))) / (2 * r * h)
    return d / (4 * math.pi * G * r ** 2), f(r) / G     # density, enclosed charge


def dg_dgN(gN, g, a0):
    return (a0 + g) / (2 * g - gN)                      # law S: g^2 = gN (a0 + g)


def eps_terms(M, r, a0, w, muK, rho_amb, t, e=0.0):
    gN, g = profile(M, r, a0, e); rph, Mph = phantom(M, r, a0, e)
    es = rho_amb / rph
    ew = rho_amb * w * t * math.pi * r ** 2 / Mph
    drho = muK ** 2 * w ** 2 / (8 * math.pi * G)
    eb = G * (4 * math.pi / 3) * r * drho * dg_dgN(gN, g, a0) / (g - gN)
    return es, ew, eb, rph, Mph, gN, g


def f_unheld(M, r, a0, w, rho_amb, e=0.0):
    if w == 0: return None
    rcap = 2 * G * M / w ** 2
    rph, Mph = phantom(M, r, a0, e)
    return rho_amb * (4 * math.pi / 3) * r ** 3 * (1 + rcap / r) / Mph


def cs_lin(M, r, a0, Lst=None, e=0.0):
    gN, g = profile(M, r, a0, e); rph, _ = phantom(M, r, a0, e); x = g / a0
    stiff = (Lst ** 2 / (2 * r ** 2)) if Lst else 0.0
    across = math.sqrt(max(4 * math.pi * G * rph * (x + stiff), 0)) * r
    along = math.sqrt(max(4 * math.pi * G * rph * ((1 + x) ** 2 - 1 + stiff), 0)) * r
    return across, along


def r_eq(M, a0, rho_amb, e=0.0):
    lo, hi = 1 * KPC, 1e5 * KPC
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if phantom(M, mid, a0, e)[0] > rho_amb: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)


P("== Controls")
for f_, a0 in A0.items():
    worst = 0
    for M in (1.0, 1e10, 1e11):
        for r in (1e3 * AU, 1 * KPC, 100 * KPC):
            gN, g = profile(M * MS, r, a0)
            worst = max(worst, abs(g * g / (a0 + g) - gN) / gN)
    check(f"C1_static_{f_}", worst < 1e-10, f"w = 0, isolated: g^2/(a0 + g) = g_N to {worst:.1e} (the boosted held halo at w = 0 is the static solution itself)")
check("ambient_cosmic", abs(RHO_AMB_COSMIC / 2.273e-27 - 1) < 0.01, f"cosmic ambient charge 5.41 x Omega_b rho_crit = {RHO_AMB_COSMIC:.3e} kg/m^3")
for f_, a0 in A0.items():
    M = 1e11 * MS; r = 1000 * KPC; vf2 = math.sqrt(G * M * a0)
    rph, _ = phantom(M, r, a0)
    check(f"deep_phantom_{f_}", abs(rph / (vf2 / (4 * math.pi * G * r ** 2)) - 1) < 0.02, f"deep regime: rho_ph -> (G M a0)^(1/2)/(4 pi G r^2) (ratio {rph / (vf2 / (4 * math.pi * G * r ** 2)):.4f} at 1 Mpc, 1e11 Msun)")

RESULT = {"galaxies": [], "sun": [], "thresholds": [], "hosts": [], "muK_1e9": []}
P("\n== D. Galaxies (point mass), isolated (e = 0) and in an external field 0.01 a0; ambient = cosmic charge at rest; t = 10 Gyr")
P("   f_bh = boosted held halo (lower estimate), f_un = unheld body; eps = stream / sweep / Bernoulli")
TSV = []
for f_, a0 in A0.items():
    for M in (1e10, 1e11):
        Mk = M * MS; vf = (G * Mk * a0) ** 0.25
        Req = r_eq(Mk, a0, RHO_AMB_COSMIC); Req01 = r_eq(Mk, a0, RHO_AMB_COSMIC, 0.01)
        csR = cs_lin(Mk, Req, a0)
        RESULT["thresholds"].append({"footing": f_, "M": M, "R_h_Mpc": Req / MPC, "cs_at_Rh_kms": [csR[0] / KMS, csR[1] / KMS]})
        P(f"[{f_}] M = {M:.0e} Msun: v_f = (G M a0)^(1/4) = {vf / KMS:.1f} km/s; R_h (rho_ph = cosmic charge) = {Req / MPC:.2f} Mpc isolated, {Req01 / MPC:.2f} Mpc at e = 0.01; c_s at R_h {csR[0] / KMS:.1f}-{csR[1] / KMS:.1f} km/s (a smooth steady single-stream inflow needs w below this)")
        for e in (0.0, 0.01):
            for mk, muK in MUKS.items():
                for rk in (1, 3, 10, 30, 100):
                    r = rk * KPC
                    row = []
                    for w in SPEEDS:
                        es, ew, eb, rph, Mph, gN, g = eps_terms(Mk, r, a0, w * KMS, muK, RHO_AMB_COSMIC, 10 * GYR, e)
                        na = (muK * r) ** 2 > 0.1   # Helmholtz term not small: line 47 is not law S there
                        fbh = None if na else 1 - (es + ew + eb)
                        fun = None if (na or w == 0) else f_unheld(Mk, r, a0, w * KMS, RHO_AMB_COSMIC, e)
                        row.append((w, fbh, fun, es, ew, eb))
                        RESULT["galaxies"].append({"footing": f_, "M": M, "e": e, "muK_perMpc": mk, "r_kpc": rk, "w": w, "f_boosted_held": fbh,
                                                   "f_unheld": fun, "eps_stream": es, "eps_sweep": ew, "eps_bern": eb, "extra_over_newton": (g - gN) / gN})
                        if e == 0.0 and w in (0, 46, 230, 370, 600):
                            for st, fv in (("boosted_held", fbh), ("unheld", fun)):
                                if na: note = "NA: (mu_K r)^2 = %.1e, line 47 is not law S here (Helmholtz term dominates)" % ((muK * r) ** 2)
                                elif st == "unheld" and w == 0: note = "NA: halo assembly by infall, not motion"
                                elif st == "boosted_held": note = "exact boost (C4) minus ambient stream/sweep/Bernoulli bound; single-stream fold of the ambient stream possible (X10/X14)"
                                else: note = "charge conserved, cannot be created; ambient + focused charge only"
                                TSV.append([f"{M:.0e}", rk, w, "avg", f_, mk, st, "NA" if fv is None else f"{fv:.6f}", note])
                    if mk != "1e9" and rk in (1, 10, 100):
                        sel = [q for q in row if q[0] in (0, 230, 600, 1000)]
                        P(f"   e={e:<4} muK={mk:<4} r={rk:>3} kpc: " + "; ".join(
                            f"w {q[0]}: f_bh {q[1]:.5f}" + ("" if q[2] is None else f", f_un {q[2]:.1e}") for q in sel)
                          + f"  [eps at 1000: {sel[-1][3]:.1e}/{sel[-1][4]:.1e}/{sel[-1][5]:.1e}]")
        # thresholds
        for rk in (1, 10, 100):
            r = rk * KPC; acr, alo = cs_lin(Mk, r, a0); gN, g = profile(Mk, r, a0)
            th = {"footing": f_, "M": M, "r_kpc": rk, "cs_across_kms": acr / KMS, "cs_along_kms": alo / KMS, "v_c_kms": math.sqrt(g * r) / KMS,
                  "v_esc_newton_kms": math.sqrt(2 * G * Mk / r) / KMS, "v_f_kms": vf / KMS, "r_cap_kpc_at_230": 2 * G * Mk / (230 * KMS) ** 2 / KPC,
                  "relax_time_Myr": r / acr / GYR * 1e3}
            RESULT["thresholds"].append(th)
            P(f"   linear (iii) r={rk:>3} kpc: c_s {acr / KMS:.1f} (across) - {alo / KMS:.1f} (along) km/s; v_c {th['v_c_kms']:.1f}, sqrt(2GM/r) {th['v_esc_newton_kms']:.1f}, v_f {vf / KMS:.1f}; r_cap(230) {th['r_cap_kpc_at_230']:.2f} kpc; r/c_s {th['relax_time_Myr']:.0f} Myr")

P("\n== B (ii). Uniform cosmic charge at rest, x = 0 (M = 1): threshold w_t = sqrt(4 pi G rho/2) L* (stiffness), 0 without it")
for f_ in A0:
    wt = math.sqrt(4 * math.pi * G * RHO_AMB_COSMIC / 2) * LSTAR[f_]
    RESULT["thresholds"].append({"footing": f_, "case": "ii cosmic", "w_t_m_per_s": wt})
    P(f"   [{f_}] w_t = {wt:.3f} m/s: every astrophysical speed is far above it; linear response there is the bare G (the law is not linearisable at x = 0 anyway)")

P("\n== D. One solar mass, 1-100 kAU; ambient = Galactic charge at R0 (spherical flat-curve estimate), w relative to it; t = 10 orbital times")
R0, V0 = 8.2 * KPC, 233 * KMS
for f_, a0 in A0.items():
    gG = V0 ** 2 / R0; gNG = gG ** 2 / (a0 + gG)
    # flat curve: g ~ 1/R; gN from the law at each R
    def exG(R):
        gg = V0 ** 2 / R; return R ** 2 * (gg - gg ** 2 / (a0 + gg))
    h = 1e-4; rho_gal = (exG(R0 * (1 + h)) - exG(R0 * (1 - h))) / (2 * R0 * h) / (4 * math.pi * G * R0 ** 2)
    Lst = LSTAR[f_]; M = MS; e = G_EXT_SUN / a0
    P(f"[{f_}] Galactic charge at the Sun ~ {rho_gal:.2e} kg/m^3 ({rho_gal / MS * PC ** 3:.4f} Msun/pc^3); e = g_ext/a0 = {e:.3f}; L* = {Lst / PC:.1f} pc")
    for rk in (1, 3, 10, 30, 100):
        r = rk * 1e3 * AU; gN = G * M / r ** 2
        # with the stiffness: hedgehog inside L*
        ext_st = G * M / Lst ** 2; rho_st = M / (2 * math.pi * Lst ** 2 * r)
        # stiffness off, information: aligned EFE ansatz
        gN_, g_ = profile(M, r, a0, e); rho_off, Mph_off = phantom(M, r, a0, e)
        Torb = 2 * math.pi * r / math.sqrt(g_ * r)
        rec = {"footing": f_, "r_kAU": rk, "extra_over_newton_stiff": ext_st / gN, "extra_over_newton_off": (g_ - gN_) / gN_,
               "amb_over_own_stiff": rho_gal / rho_st, "amb_over_own_off": rho_gal / rho_off}
        for w in (0, 10, 46, 100, 230, 370):
            ew = rho_gal * w * KMS * 10 * Torb * math.pi * r ** 2 / Mph_off
            rec[f"eps_sweep_off_w{w}"] = ew
        rec["f_bh_off_230"] = 1 - rho_gal / rho_off - rec["eps_sweep_off_w230"]
        rec["r_tidal_kAU"] = math.sqrt(G * M / G_EXT_SUN) / AU / 1e3
        RESULT["sun"].append(rec)
        P(f"   r = {rk:>3} kAU: static extra/Newton {ext_st / gN:.1e} (stiffness, hedgehog) | {(g_ - gN_) / gN_:.3f} (stiffness off); "
          f"Galactic/own charge {rho_gal / rho_st:.1e} (stiff) | {rho_gal / rho_off:.1e} (off); off: f_bh(230) " + (f"{rec['f_bh_off_230']:.4f}" if rec['f_bh_off_230'] > 0 else "< 0 (sweep bound void)") + f"; T3 tidal radius {rec['r_tidal_kAU']:.1f} kAU")

P("\n== D. mu_K = 1e9 per Mpc (1/mu_K = %.0f AU): is line 47's static law a solution?" % (1 / (1e9 / MPC) / AU))
for f_, a0 in A0.items():
    for M, rr, unit, nm in ((1.0, [1, 10, 100], 1e3 * AU, "kAU"), (1e10, [1, 10, 100], KPC, "kpc"), (1e11, [1, 10, 100], KPC, "kpc")):
        Mk = M * MS; rM = math.sqrt(G * Mk / a0); rC = (3 * rM / (1e9 / MPC) ** 2) ** (1 / 3)
        vals = [((1e9 / MPC) * q * unit) ** 2 for q in rr]
        RESULT["muK_1e9"].append({"footing": f_, "M": M, "radii": rr, "unit": nm, "muK_r_sq": vals, "r_onset_AU": rC / AU})
        P(f"   [{f_}] M = {M:.0e}: (mu_K r)^2 at " + ", ".join(f"{q} {nm}: {v:.1e}" for q, v in zip(rr, vals)) + f"; S4-type onset (3 r_M/mu_K^2)^(1/3) = {rC / AU:.0f} AU")
P("   (mu_K r)^2 >> 1 at every graded radius: the Helmholtz term mu_K^2 psi dominates line 47, whose point-mass solution oscillates")
P("   on the scale 2 pi/mu_K ~ 1300 AU; law S is not its solution there. A moving-body share f relative to law S is NOT EVALUABLE.")
P("   The Bernoulli offset at this mu_K: mu_K^2 w^2/(8 pi G) = %.1e kg/m^3 at 230 km/s (vs cosmic charge %.1e)" % ((1e9 / MPC) ** 2 * (230 * KMS) ** 2 / (8 * math.pi * G), RHO_AMB_COSMIC))

P("\n== E. Hosted constant-velocity cases (ambient = the host's held charge); single-stream reading folds, see RESULT")
hosts = [("satellite 1e9 in 1e11 host at 50 kpc, 300 km/s", 1e9, 1e11, 50, 300, [1, 3, 10]),
         ("LMC-like 2.5e9 in 1e11 host at 50 kpc, 320 km/s", 2.5e9, 1e11, 50, 320, [1, 3, 10]),
         ("dwarf 1e7 in 1e11 host at 100 kpc, 200 km/s", 1e7, 1e11, 100, 200, [0.1, 0.3, 1]),
         ("globular 1e5 in 1e11 host at 30 kpc, 250 km/s", 1e5, 1e11, 30, 250, [0.01, 0.03, 0.1]),
         ("globular 1e5 in 1e11 host at 100 kpc, 150 km/s", 1e5, 1e11, 100, 150, [0.01, 0.03, 0.1]),
         ("cluster member 1e11 in 1e14 cluster at 500 kpc, 1000 km/s", 1e11, 1e14, 500, 1000, [3, 10, 30]),
         ("cluster member 1e10 in 1e14 cluster at 300 kpc, 1500 km/s", 1e10, 1e14, 300, 1500, [1, 3, 10])]
for f_, a0 in A0.items():
    for nm, m, Mh, D, w, rr in hosts:
        rho_h = phantom(Mh * MS, D * KPC, a0)[0]
        eH = profile(Mh * MS, D * KPC, a0)[1] / a0
        parts = []
        for rk in rr:
            r = rk * KPC; rph, Mph = phantom(m * MS, r, a0, eH)
            gyr = rho_h * w * KMS * GYR * math.pi * r ** 2 / Mph
            parts.append((rk, rho_h / rph, gyr))
            RESULT["hosts"].append({"footing": f_, "case": nm, "r_kpc": rk, "amb_over_own": rho_h / rph, "sweep_per_Gyr": gyr, "e_host": eH})
        P(f"   [{f_}] {nm} (e = {eH:.2f}): " + "; ".join(f"r {q[0]} kpc: host/own charge {q[1]:.2f}, swept/own per Gyr {q[2]:.2f}" for q in parts))

P("\n== E. Cluster scale (the cluster's own carried halo in the cosmic frame), t = 10 Gyr, mu_K = 0")
for f_, a0 in A0.items():
    Mk = 1e14 * MS; vf = (G * Mk * a0) ** 0.25; Req = r_eq(Mk, a0, RHO_AMB_COSMIC)
    parts = []
    for rk in (300, 1000, 3000):
        for w in (300, 600):
            es, ew, eb, rph, Mph, gN, g = eps_terms(Mk, rk * KPC, a0, w * KMS, 0.0, RHO_AMB_COSMIC, 10 * GYR)
            parts.append(f"r {rk} kpc w {w}: f_bh {1 - es - ew - eb:.4f}")
            RESULT["hosts"].append({"footing": f_, "case": "cluster 1e14 own halo, cosmic frame", "r_kpc": rk, "w": w, "f_bh": 1 - es - ew - eb})
    P(f"   [{f_}] 1e14 Msun baryons: v_f {vf / KMS:.0f} km/s, R_h {Req / MPC:.1f} Mpc; " + "; ".join(parts))

P("\n== D. Unheld start at w = 0: how much cosmic charge can fall in within 10 Gyr (Newtonian upper estimate R_inf = (G M t^2)^(1/3))")
for f_, a0 in A0.items():
    for M in (1e10, 1e11):
        Mk = M * MS; Rinf = (G * Mk * (10 * GYR) ** 2) ** (1 / 3); Minf = RHO_AMB_COSMIC * 4 * math.pi / 3 * Rinf ** 3
        need = phantom(Mk, 100 * KPC, a0)[1]
        RESULT.setdefault("unheld_w0", []).append({"footing": f_, "M": M, "R_inf_kpc": Rinf / KPC, "M_infall_msun": Minf / MS, "M_ph_100kpc_msun": need / MS})
        P(f"   [{f_}] M = {M:.0e}: R_inf {Rinf / KPC:.0f} kpc, charge available {Minf / MS:.1e} Msun, held charge needed inside 100 kpc {need / MS:.1e} Msun (ratio {Minf / need:.3f})")
P("   The unheld start cannot reach the static law even at w = 0 within 10 Gyr: it tests halo assembly (rules 3, 5, 6), not motion.")

P("\n== D. Acceleration by a held host (X-D5 / U1's T3; not constant velocity): radius inside which the body's pull can drag its charge, r_t = sqrt(G M/g_ext)")
for f_, a0 in A0.items():
    for nm, M, e in (("1e11, e 0.01", 1e11, 0.01), ("1e10, e 0.01", 1e10, 0.01), ("satellite 1e9, e 0.28", 1e9, 0.28), ("LMC-like 2.5e9, e 0.28", 2.5e9, 0.28),
                     ("dwarf 1e7, e 0.13", 1e7, 0.13), ("globular 1e5, e 0.5", 1e5, 0.5), ("Sun, g_ext 1.778e-10", 1.0, G_EXT_SUN / a0)):
        rt = math.sqrt(G * M * MS / (e * a0))
        RESULT.setdefault("tidal_T3", []).append({"footing": f_, "case": nm, "r_t_kpc": rt / KPC})
        P(f"   [{f_}] {nm}: r_t = {rt / KPC:.3g} kpc ({rt / AU / 1e3:.3g} kAU)")

P("\n== C. C2 term by term at one point: static extra pull W = 1 (q = 1/2), v = 230 km/s, k = 1/(10 kpc), canonical cosmic charge")
W_, v, kk = 1.0, 230 * KMS, 1 / (10 * KPC); qq = W_ / (1 + W_); CL = 299792458.0
s_cos = qq * (kk * v) ** 2 / (4 * math.pi * G * RHO_AMB_COSMIC)
GB_lin = (1 - s_cos) / (1 - s_cos - qq)
c2 = [("form B PN, non-linear, boosted held halo (C4 exact, no ambient)", 1 + W_),
      ("form B PN linearised about a charge-free clock at rest (X15, beta = 0): charge frozen", 1.0),
      ("form B linearised about the cosmic charge at rest (case ii), s = %.2e" % s_cos, GB_lin)]
for lam in (1e-2, 1e-4, 1e-6, 1e-8):
    rS = (2 + 3 * lam) * (v / CL) ** 2 / lam
    c2.append((f"SHO30 / HSX2 quadratic model, lambda = {lam:g} (r = {rS:.3g})", (1 + W_) / (1 - W_ * rS)))
c2.append(("SHO30 / HSX2, lambda -> 0+", 0.0))
for nm, gv in c2:
    RESULT.setdefault("C2", []).append({"model": nm, "G_eff_over_G": gv, "share_f": (gv - 1) / W_})
    P(f"   {nm}: G_eff/G = {gv:.6g}, share f = (G_eff/G - 1)/W = {(gv - 1) / W_:.6g}")

# answer checks (bite in MUTATE)
iso = [q for q in RESULT["galaxies"] if q["e"] == 0.0 and q["muK_perMpc"] in ("0", "0.1") and q["w"] <= 600]
mn = min(q["f_boosted_held"] for q in iso)
check("D_isolated_bound", mn > 0.95, f"isolated galaxies, mu_K in {{0, 0.1}}, w <= 600 km/s, r 1-100 kpc, 10 Gyr: smallest boosted-held f = {mn:.5f}")
un = [q["f_unheld"] for q in iso if q["f_unheld"] is not None]
check("D_unheld_small", max(un) < 0.05, f"unheld start, same cells: largest f = {max(un):.2e}")

with open(os.path.join(HERE, f"mbf1_estimates{TAG}.out"), "w") as fh: fh.write("\n".join(OUT) + "\n")
with open(os.path.join(HERE, f"mbf1_estimates{TAG}.json"), "w") as fh: json.dump({"checks": CHK, "fails": FAILS, **RESULT}, fh, indent=0)
with open(os.path.join(HERE, f"F_TABLE_ANALYTIC{TAG}.tsv"), "w") as fh:
    fh.write("M_msun\tr_kpc\tw_kms\tdir\tfooting\tmuK_perMpc\tstart\tf\tnote\n")
    for row in TSV: fh.write("\t".join(str(q) for q in row) + "\n")
P(f"\n{len(CHK) - len(FAILS)}/{len(CHK)} checks pass; F_TABLE rows {len(TSV)}")
sys.exit(1 if FAILS else 0)
