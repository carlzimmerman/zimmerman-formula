"""V4K1 item 1 and the growth half of item 3: the proposal's cold sector on the forest (R2), R7 and DBI1's wells.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Usage: python3 -B v4k1.py [mutate]      (mutate: q_max x 1e-6 for the own parameters; separate output names)
Frozen: FROZEN_CRITERIA.md item 1. Growth integrator: sub-horizon Newtonian two-component linear growth from z_i = 1000
on the proposal's own linear equations about x0 = 0. Footings never pooled.
"""
import json, math, sys, time, hashlib, resource
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

T0 = time.time()
MUT = len(sys.argv) > 1 and sys.argv[1] == "mutate"
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
TAG = "_num_MUTATE" if MUT else ""
LOG = []
def out(s=""):
    print(s, flush=True); LOG.append(str(s))

G = 6.67430e-11; C = 2.99792458e8; MPC = 3.0856775814913673e22; KMS = 1e3; K4 = 4 * math.pi * G
KD1P = REPO / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"; DBIP = REPO / "closure_2026_12_10/DBI1_saturating_cold_wall/dbi1.json"
KD1 = json.load(open(KD1P))["footings"]; DBI = json.load(open(DBIP))
SHA = {str(p.relative_to(REPO)): hashlib.sha256(p.read_bytes()).hexdigest() for p in (KD1P, DBIP, HERE / "FROZEN_CRITERIA.md")}
HDR = "Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
out(f"# V4K1 v4k1.py{' MUTATE (q_max x 1e-6 for the own parameters)' if MUT else ''}. {HDR}")

EPS0 = 2e-3; QMAX0 = 1e-5 * (1e-6 if MUT else 1.0); RSTAR0 = 10.0       # proposal's own (rho_* in units of rhobar_c0)
Z_I = 1000.0; KHM = 2 * math.pi / 0.42; KR7 = 1.0; KREF = 1e-4            # h/Mpc
ORH2 = 2.469e-5 * (1 + 0.2271 * 3.046)

def bg(f):
    s = KD1[f]["setting"]; h = s["h"]; rc = 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G)
    return dict(h=h, H0=100 * h * KMS / MPC, rb0=s["omega_b"] * rc, rc0=s["omega_d"] * rc,
                Om=(s["omega_b"] + s["omega_d"]) / h ** 2, Or=ORH2 / h ** 2)

def H_of(B, a):
    OL = 1 - B["Om"] - B["Or"]
    return B["H0"] * math.sqrt(B["Om"] / a ** 3 + B["Or"] / a ** 4 + OL)

def cs2_of(w, qm):  # c_s^2 = c^2 q_max w/(1+w^2)^(3/2)
    return C ** 2 * qm * w / (1 + w * w) ** 1.5

def growth(B, k_hMpc, qm, rstar, eps, zs=(3.0, 2.0, 0.0), static=None):
    """returns delta_m at the requested z (dict). k in h/Mpc, rstar in units of rhobar_c0."""
    kcom = k_hMpc * B["h"] / MPC
    def rhs(N, y):
        a = math.exp(N); H = H_of(B, a)
        dlnH = (H_of(B, a * (1 + 1e-6)) - H) / (H * 1e-6)
        rb = B["rb0"] / a ** 3; rc = B["rc0"] / a ** 3; w = rc / (rstar * B["rc0"])
        t = (kcom / a) ** 2 * cs2_of(w, qm) / (K4 * rc)                    # k_p^2/mu^2
        r = 1.0 - t / (1.0 + (1.0 - eps) * t)
        fac = K4 / H ** 2
        return [y[1], -(2 + dlnH) * y[1] + fac * (rb * y[0] + rc * y[2]),
                y[3], -(2 + dlnH) * y[3] + fac * (rb * y[0] + r * rc * y[2])]
    Ni = -math.log(1 + Z_I); a_i = 1 / (1 + Z_I)
    Ns = sorted([-math.log(1 + z) for z in zs])
    sol = solve_ivp(rhs, (Ni, 0.0), [a_i, a_i, a_i, a_i], t_eval=Ns, rtol=1e-9, atol=1e-14, method="DOP853")
    res = {}
    for N, yb, yc in zip(sol.t, sol.y[0], sol.y[2]):
        a = math.exp(N); z = round(1 / a - 1, 6)
        rb = B["rb0"] / a ** 3; rc = B["rc0"] / a ** 3
        res[round(z, 3)] = (rb * yb + rc * yc) / (rb + rc)
    return res

def rows(B, qm, rstar, eps):
    ref = growth(B, KREF, qm, rstar, eps); hm = growth(B, KHM, qm, rstar, eps); r7 = growth(B, KR7, qm, rstar, eps)
    T2 = hm[2.0] / ref[2.0]; T3 = hm[3.0] / ref[3.0]; T7 = (r7[0.0] / ref[0.0]) ** 2
    return dict(T_hm_z2=T2, T_hm_z3=T3, T2_R7=T7, R2=bool(T2 >= 0.5 and T3 >= 0.5), R7=bool(T7 >= 0.835))

def s_(w): return w / math.sqrt(1 + w * w)
def held_depth_kms2(qm, rstar, R):
    we = 1.0 / rstar
    return C ** 2 * qm * (s_(R * we) - s_(we)) / KMS ** 2

WELLS = ["EW2 host log M_b 10.45", "EW2 host log M_b 10.7", "EW2 host log M_b 10.9", "v 190 km/s", "v 300 km/s"]
def well_D(f):
    o = {}
    for wl in DBI["footings"][f]["wells"]:
        for tag in WELLS:
            if wl["well"].endswith(tag) or wl["well"] == tag: o[wl["row"] + " " + tag] = wl["D_kms2"]
    return o

RES = dict(lane="V4K1", mutate=MUT, sha256=SHA, header=HDR, own=dict(eps=EPS0, q_max=QMAX0, rho_star_over_rhobar_c0=RSTAR0),
           controls={}, footings={})
ALLOK = True
for f in ("canonical", "alt"):
    B = bg(f); F = RES["footings"][f] = {}
    out(f"\n===== [{f}] h {B['h']:.5f}, rhobar_c0 {B['rc0']:.5e} kg/m^3, rho_b0 {B['rb0']:.5e}, Omega_m {B['Om']:.5f}")
    D = well_D(f); F["wells_D_kms2"] = D
    out("wells (DBI1 dbi1.json): " + ", ".join(f"{k} {v:,.0f}" for k, v in D.items()))
    # ---- controls
    c0 = rows(B, 1e-15, RSTAR0, 0.0)
    ok0 = abs(c0["T_hm_z2"] - 1) <= 1e-3 and abs(c0["T2_R7"] - 1) <= 1e-3 and abs(c0["T_hm_z3"] - 1) <= 1e-3
    RES["controls"][f"K0_dust|{f}"] = dict(c0, pass_=ok0); ALLOK &= ok0
    out(f"K0 dust (eps 0, q_max 1e-15): T_hm(z2) {c0['T_hm_z2']:.6f} T_hm(z3) {c0['T_hm_z3']:.6f} T^2_R7 {c0['T2_R7']:.6f} -> {'PASS' if ok0 else 'FAIL'}")
    # ---- own parameters, eps = 2e-3 and eps = 0
    w2 = 27.0 / RSTAR0; cs2z2 = math.sqrt(cs2_of(w2, QMAX0)) / KMS
    F["own_cs_z2_mean_kms"] = cs2z2
    out(f"own parameters: c_s at the z = 2 mean (w = {w2:g}) = {cs2z2:.2f} km/s vs the record's cap 13 km/s -> "
        f"{'FAILS THE CAP' if cs2z2 > 13 else 'within the cap'} (x{(cs2z2 / 13) ** 2:.0f} in c_s^2)")
    for e in (EPS0, 0.0):
        r = rows(B, QMAX0, RSTAR0, e); F[f"own_eps{e:g}"] = r
        out(f"own, eps {e:g}: T(k_hm {KHM:.2f} h/Mpc) z2 {r['T_hm_z2']:+.4e} z3 {r['T_hm_z3']:+.4e} -> R2 {'PASS' if r['R2'] else 'FAIL'}; "
            f"T^2(1 h/Mpc, z0) {r['T2_R7']:.4f} -> R7 {'PASS' if r['R7'] else 'FAIL'}")
    for R in (27.0, 20.3):
        dd = held_depth_kms2(QMAX0, RSTAR0, R)
        F[f"own_held_depth_R{R:g}"] = dd
        out(f"own held depth before n_F (R {R:g}): {dd:,.0f} (km/s)^2 = ({math.sqrt(dd):.0f} km/s)^2 -> holds: "
            + ", ".join(f"{k} {'HOLDS' if v < dd else 'CROSSES'}" for k, v in D.items()))
    # ---- member scan
    if not MUT:
        qms = np.logspace(-9, -2, 29); rss = np.logspace(-2, 4, 25); SC = []
        for e in (0.0, EPS0):
            for qm in qms:
                for rs in rss:
                    r = rows(B, float(qm), float(rs), e)
                    dep = held_depth_kms2(float(qm), float(rs), 27.0)
                    SC.append(dict(eps=e, q_max=float(qm), rho_star=float(rs), depth27=dep, **r))
            out(f"  scan eps {e:g} done [{time.time() - T0:.0f} s]")
        F["scan_n"] = len(SC)
        P = [m for m in SC if m["R2"]]
        F["scan_forest_pass_n"] = len(P)
        for e in (0.0, EPS0):
            Pe = [m for m in P if m["eps"] == e]
            if Pe:
                best = max(Pe, key=lambda m: m["depth27"])
                F[f"scan_best_eps{e:g}"] = best
                out(f"scan eps {e:g}: {len(Pe)} of {len(qms) * len(rss)} members pass R2 (z 2 and 3); largest held depth "
                    f"{best['depth27']:,.0f} (km/s)^2 = ({math.sqrt(best['depth27']):.0f} km/s)^2 at q_max {best['q_max']:.2e}, "
                    f"rho_* {best['rho_star']:.3g} rhobar_c0 (T_hm z2 {best['T_hm_z2']:.3f}, z3 {best['T_hm_z3']:.3f})")
                out("   wells: " + ", ".join(f"{k} {'HOLDS' if v < best['depth27'] else 'CROSSES'}" for k, v in D.items()))
            else:
                out(f"scan eps {e:g}: no member passes R2")
        # frozen clause (b): forest-passing (R2) members holding every well
        r2hold = [m for m in P if all(v < m["depth27"] for v in D.values())]
        F["scan_R2_members_holding_all_wells"] = len(r2hold)
        out(f"scan (frozen clause b): R2-passing members holding all five wells (R 27): {len(r2hold)}")
        # information (not in the frozen word rule): R7 beside R2
        P7 = [m for m in SC if m["R7"]]; P27 = [m for m in P if m["R7"]]
        F["scan_R7_pass_n"] = len(P7); F["scan_R2_and_R7_pass_n"] = len(P27)
        allhold = [m for m in P27 if all(v < m["depth27"] for v in D.values())]
        F["scan_survivors_R2_R7_wells"] = allhold
        out(f"scan (information): R7 passes {len(P7)} of {len(SC)}; R2 and R7 {len(P27)}; R2, R7 and every well: {len(allhold)}")
        if P27:
            b7 = max(P27, key=lambda m: m["depth27"]); F["scan_best_R2_R7"] = b7
            out(f"   largest held depth among R2 + R7 members: {b7['depth27']:,.0f} (km/s)^2 = ({math.sqrt(b7['depth27']):.0f} km/s)^2 "
                f"(eps {b7['eps']:g}, q_max {b7['q_max']:.2e}, rho_* {b7['rho_star']:.3g}; T^2_R7 {b7['T2_R7']:.3f}) -> "
                + ", ".join(f"{k} {'HOLDS' if v < b7['depth27'] else 'CROSSES'}" for k, v in D.items()))
        # post hoc information (DEPARTURES D2): extend past the grid edge where the R2 + R7 depth maximum sat
        EXT = []
        for qm in np.logspace(-2, 0, 9):
            for rs in np.logspace(-5, -1, 17):
                r = rows(B, float(qm), float(rs), 0.0); dep = held_depth_kms2(float(qm), float(rs), 27.0)
                cs0 = math.sqrt(cs2_of(1.0 / rs, qm)) / KMS
                EXT.append(dict(q_max=float(qm), rho_star=float(rs), depth27=dep, cs0_kms=cs0, **r))
        E27 = [m for m in EXT if m["R2"] and m["R7"]]
        F["ridge_ext_n"] = len(EXT); F["ridge_ext_R2_R7_n"] = len(E27)
        if E27:
            be = max(E27, key=lambda m: m["depth27"]); F["ridge_ext_best"] = be
            out(f"   ridge extension (post hoc, information; eps 0, q_max 1e-2..1, rho_* 1e-5..0.1): {len(E27)} of {len(EXT)} pass R2 + R7; "
                f"largest held depth {be['depth27']:,.0f} (km/s)^2 = ({math.sqrt(be['depth27']):.0f} km/s)^2 at q_max {be['q_max']:.2e}, "
                f"rho_* {be['rho_star']:.3g} (c_s today {be['cs0_kms']:.0f} km/s, T^2_R7 {be['T2_R7']:.3f}) -> "
                + ", ".join(f"{k} {'HOLDS' if v < be['depth27'] else 'CROSSES'}" for k, v in D.items()))
        F["scan_table"] = [[m["eps"], m["q_max"], m["rho_star"], round(m["T_hm_z2"], 5), round(m["T_hm_z3"], 5), round(m["T2_R7"], 5), round(m["depth27"], 1)] for m in SC]
        # paired eps effect on R2/R7 over the grid
        idx = {(m["q_max"], m["rho_star"], m["eps"]): m for m in SC}
        flips = [(k[0], k[1]) for k in idx if k[2] == 0.0 and idx[k]["R2"] and not idx[(k[0], k[1], EPS0)]["R2"]]
        gain = [(k[0], k[1]) for k in idx if k[2] == 0.0 and not idx[k]["R2"] and idx[(k[0], k[1], EPS0)]["R2"]]
        maxd = max(idx[(k[0], k[1], EPS0)]["T_hm_z2"] - idx[k]["T_hm_z2"] for k in idx if k[2] == 0.0)
        F["eps_pairs"] = dict(R2_lost=len(flips), R2_gained=len(gain), max_T_hm_z2_increase=maxd)
        out(f"eps 2e-3 vs 0 over the grid: R2 lost {len(flips)}, gained {len(gain)}; largest increase of T_hm(z2) {maxd:+.2e} (L2: <= 0)")

# K1: static background (H = 0) growth equals the 2x2 eigenvalue
Kr = 1.0; rb, rc, rr = 0.19, 1.0, 0.37
M = Kr * np.array([[rb, rb], [rc, rr * rc]]); smax = max(np.linalg.eigvals(M).real)
sol = solve_ivp(lambda t, y: [y[1], M[0, 0] * y[0] + M[0, 1] * y[2], y[3], M[1, 0] * y[0] + M[1, 1] * y[2]],
                (0, 40), [1, 0, 1, 0], rtol=1e-11, atol=1e-13, dense_output=True)
t1, t2 = 35.0, 40.0; g1 = np.log(abs(sol.sol(t2)[0]) / abs(sol.sol(t1)[0])) / (t2 - t1)
ok1 = bool(abs(g1 / math.sqrt(smax) - 1) <= 1e-4)
RES["controls"]["K1_static_eigen"] = dict(numeric=g1, analytic=math.sqrt(smax), pass_=ok1); ALLOK &= ok1
out(f"\nK1 static background: late rate {g1:.8f} vs sqrt(largest eigenvalue) {math.sqrt(smax):.8f} -> {'PASS' if ok1 else 'FAIL'}")

# words
if not MUT:
    own_fail = {f: [n for n, ok in (("R2", RES["footings"][f][f"own_eps{EPS0:g}"]["R2"]), ("R7", RES["footings"][f][f"own_eps{EPS0:g}"]["R7"])) if not ok] for f in ("canonical", "alt")}
    hold = {f: RES["footings"][f]["scan_R2_members_holding_all_wells"] for f in ("canonical", "alt")}
    own_wells = {f: RES["footings"][f]["own_held_depth_R27"] > max(RES["footings"][f]["wells_D_kms2"].values()) for f in ("canonical", "alt")}
    if not ALLOK: word = "NOT DECIDED (a control failed)"
    elif any(own_fail[f] for f in own_fail) and all(hold[f] == 0 for f in hold): word = "EXCLUDED"
    elif all(not own_fail[f] and own_wells[f] for f in own_fail): word = "SURVIVES"
    else: word = "NOT DECIDED"
    RES["item1_word_frozen_letter"] = word; RES["own_failing_rows"] = own_fail
    out(f"\nITEM 1 cold-sector word, frozen letter (both footings): {word}; own-parameter failing rows {own_fail}; "
        f"R2-passing members holding every well {hold}; own parameters hold every well {own_wells}")
else:
    r = {f: RES["footings"][f][f"own_eps{EPS0:g}"]["R2"] for f in ("canonical", "alt")}
    r7 = {f: RES["footings"][f][f"own_eps{EPS0:g}"]["R7"] for f in ("canonical", "alt")}
    RES["mutate_R2_pass"] = r; RES["mutate_R7_pass"] = r7
    out(f"\nMUTATE: own R2 with q_max x 1e-6 -> {r} (frozen: must be PASS); R7 -> {r7} (unmutated R7 FAILS: see DEPARTURES D1)")
RES["peak_rss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
out(f"peak RSS {RES['peak_rss_MB']:.0f} MB; wall {time.time() - T0:.0f} s")
json.dump(RES, open(HERE / f"v4k1{TAG}.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
open(HERE / f"v4k1{TAG}.out", "w").write("\n".join(LOG) + "\n")
