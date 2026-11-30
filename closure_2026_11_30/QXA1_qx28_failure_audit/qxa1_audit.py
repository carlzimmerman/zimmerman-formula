#!/usr/bin/env python3
"""QXA1 (CRITERIA.md, sha256 in CRITERIA_SHA256.txt): read-only audit of QX28's remaining failures.
Imports QX28's qx28.py as a module (its __main__ block, which writes files, does not run) and uses only its own
functions and constants. Writes qxa1_audit.json / .out here (and the MUTATE twins with --mutate). Builds nothing,
adopts nothing. kappa = 1/2 and 5.41 FITTED; footings never pooled. Units kpc, Msun, km/s. 1 thread.
    python3 qxa1_audit.py            -> qxa1_audit.json / .out
    python3 qxa1_audit.py --mutate   -> qxa1_audit_MUTATE.json / .out  (MT1 planted K-dependence; MT2 gamma = n)"""
import os, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
QX28 = os.path.join(REPO, "closure_2026_11_06", "QX28_superfluid_two_phase")
MUT = "--mutate" in sys.argv; TAG = "qxa1_audit_MUTATE" if MUT else "qxa1_audit"
_argv = sys.argv; sys.argv = [os.path.join(QX28, "qx28.py")]
_s = importlib.util.spec_from_file_location("qx28_lib", os.path.join(QX28, "qx28.py"))
Q = importlib.util.module_from_spec(_s); _s.loader.exec_module(Q)
sys.argv = _argv
Q28 = json.load(open(os.path.join(QX28, "qx28.json")))
FEET = ("canonical", "alt")
KMIN = {f: Q28["per_foot"][f]["K_min"] for f in FEET}
OUT = []; RES = dict(lane="QXA1", mutate=MUT, note="read-only audit of QX28; kappa = 1/2 and 5.41 FITTED; adopts nothing")
def P(s=""): print(s, flush=True); OUT.append(str(s))
HUGE_MC = 1e20                                     # every host condensed (M_c above every host)

P("QXA1: read-only audit of QX28 (two-phase superfluid, BK type). kappa = 1/2 and 5.41 FITTED; footings never pooled.")
P(f"QX28 constants: R {Q.R:.4f}; M_c {Q.MC:.4g}; K_min canonical {KMIN['canonical']:.4g}, alt {KMIN['alt']:.4g}")


class PlantedK(Q.Phase):
    """MT1 twin: normal-phase sector mass scaled by K/K_min (a planted K-dependence D1 must be able to see)."""
    def __init__(self, K, Mc, Kref): super().__init__(K, Mc); self.Kref = Kref
    def host(self, Mb_fn, Mbt, rta, n=900):
        c, mx, s = super().host(Mb_fn, Mbt, rta, n)
        if c: return c, mx, s
        f = self.K / self.Kref
        return False, (lambda x: f * self.Rf * Mb_fn(min(x, rta))), None


# ------------------------------------------------------------------ KA: reproduce QX28's printed gate values
KA = {}
printed = dict(canonical=dict(G3_D=-0.161, X_mean=0.120, X_rms=0.139, G_fst1=0.129, G_fst0=0.430, C2_shift=-0.049),
               alt=dict(G3_D=-0.172, X_mean=0.120, X_rms=0.139, G_fst1=0.129, G_fst0=0.430, C2_shift=-0.049))
for f in FEET:
    a0k = Q.A0K[f]; ph = Q.Phase(KMIN[f], Q.MC)
    o = Q.grade(ph, a0k); o.update(Q.calib(ph, a0k, Q.BASE[f]))
    diffs = {k: o[k] - v for k, v in printed[f].items()}
    ok = all(abs(d) < 5e-4 for d in diffs.values())
    KA[f] = dict(values={k: o[k] for k in printed[f]}, diffs=diffs, ok=bool(ok))
    P(f"KA [{f}] G3 {o['G3_D']:+.4f} | X-COP {o['X_mean']:+.4f}/{o['X_rms']:.4f} | groups [{o['G_fst1']:+.4f},{o['G_fst0']:+.4f}] | "
      f"C2 {o['C2_shift']:+.4f} | max |diff| vs printed {max(abs(d) for d in diffs.values()):.1e} -> {'PASS' if ok else 'FAIL'}")
RES["KA"] = KA
if not all(v["ok"] for v in KA.values()):
    P("KA FAIL: the audit stops here."); json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)

# ------------------------------------------------------------------ D1: does K (the EOS's constant) enter G3/G4/G5?
D1 = {}
for f in FEET:
    a0k = Q.A0K[f]; rows = []
    for K in (1e-8, KMIN[f], 1e-3, 1e4):
        ph = PlantedK(K, Q.MC, KMIN[f]) if MUT else Q.Phase(K, Q.MC)
        o = Q.grade(ph, a0k)
        rows.append(dict(K=K, G3_D=o["G3_D"], X_mean=o["X_mean"], X_rms=o["X_rms"], G_fst0=o["G_fst0"], G_fst1=o["G_fst1"],
                         EL_condensed=o["EL_condensed"], X_condensed=o["X_condensed"], G_condensed=o["G_condensed"]))
    spread = {k: max(r[k] for r in rows) - min(r[k] for r in rows) for k in ("G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1")}
    never = bool(max(spread["X_mean"], spread["X_rms"], spread["G_fst0"], spread["G_fst1"]) < 1e-12)
    D1[f] = dict(rows=rows, spread=spread, EOS_never_enters_G4_G5=never)
    P(f"D1 [{f}]{' (MT1 planted)' if MUT else ''} spread over K in 1e-8..1e4: G3 {spread['G3_D']:.3e}, X-COP mean {spread['X_mean']:.1e} rms {spread['X_rms']:.1e}, "
      f"groups {spread['G_fst1']:.1e}/{spread['G_fst0']:.1e} -> G4/G5 {'EOS NEVER ENTERS' if never else 'K-DEPENDENT'}")
    for r in rows:
        P(f"     K {r['K']:.3g}: G3 {r['G3_D']:+.4f} (cond {r['EL_condensed']}/7) X-COP {r['X_mean']:+.4f}/{r['X_rms']:.4f} groups [{r['G_fst1']:+.4f},{r['G_fst0']:+.4f}] (cond X {r['X_condensed']}, groups {r['G_condensed']}/40)")
RES["D1"] = D1


# ------------------------------------------------------------------ helpers: per-host residuals in each phase reading
def el_rows(f):
    a0k = Q.A0K[f]; Km = KMIN[f]; out = []
    for e in Q.EL:
        Mt = e["Mbar"](1e9); rt = Q.r_ta(Mt)
        s = Q.solve_tf(e["Mbar"], Q.R * Mt, Km, rt); mxK = lambda x: Q.Mat(s, x, rt)
        d = dict(normal=[], cond_Kmin=[], plain_law=[], full_inside=[]); need = []
        for m in (2, 4, 8):
            x = m * e["Re"]; Mb = e["Mbar"](x); Mo = e["Mtot"](x)
            Ml = Q.glaw(Q.GK * Mb / x ** 2, a0k) * x ** 2 / Q.GK
            d["normal"].append(math.log10(Mo / (Mb + Q.R * Mb)))
            d["cond_Kmin"].append(math.log10(Mo / (Ml + mxK(x))))
            d["plain_law"].append(math.log10(Mo / Ml))
            d["full_inside"].append(math.log10(Mo / (Ml + Q.R * Mt)))
            need.append(dict(x_over_Re=m, Mneed_over_Mb_local=(Mo - Ml) / Mb, Mneed_over_Mbtot=(Mo - Ml) / Mt, Mx_Kmin_over_Mb_local=mxK(x) / Mb))
        out.append(dict(Mbtot=Mt, Re=e["Re"], **{k: float(np.mean(v)) for k, v in d.items()}, need=need))
    return sorted(out, key=lambda r: r["Mbtot"])


def xcop_rows(f):
    a0k = Q.A0K[f]; out = []
    for nm, pts in Q.clusters.items():
        Ml_, rl = pts[0]["Mb_last"]; rows = []
        for p_ in pts:
            x = p_["r_kpc"]; Mb = p_["M_b"]; Mo = p_["M_obs"]
            Ml = Q.glaw(Q.GK * Mb / x ** 2, a0k) * x ** 2 / Q.GK
            rows.append(dict(r=x, normal=math.log10(Mo / ((1 + Q.R) * Mb)), plain_law=math.log10(Mo / Ml),
                             full_inside=math.log10(Mo / (Ml + Q.R * Ml_)), need_over_RMbtot=(Mo - Ml) / (Q.R * Ml_)))
        need = [r["need_over_RMbtot"] for r in rows]
        out.append(dict(name=nm, Mbtot=Ml_, points=rows, need_monotone=bool(all(b >= a for a, b in zip(need, need[1:]))),
                        need_min=min(need), need_max=max(need)))
    return out


# ------------------------------------------------------------------ D2: ellipticals
D2 = {}
for f in FEET:
    rows = el_rows(f); n = len(rows); splits = []
    for k in range(3, n + 1):                     # the k lightest condensed; galaxies force k >= 3
        cond = rows[:k]; norm = rows[k:]
        Dk = lambda key: float(np.mean([r[key] for r in cond] + [r["normal"] for r in norm]))
        Dmax, Dmin, DK = Dk("plain_law"), Dk("full_inside"), Dk("cond_Kmin")
        meets = bool(Dmin <= 0.15 and Dmax >= -0.15)
        splits.append(dict(k=k, Mc_band=[rows[k - 1]["Mbtot"], rows[k]["Mbtot"] if k < n else float("inf")],
                           D_Kmin=DK, D_max_any_EOS=Dmax, D_min_any_EOS=Dmin, envelope_meets_line=meets,
                           normal_members_mean=float(np.mean([r["normal"] for r in norm])) if norm else None))
    D2[f] = dict(hosts=rows, splits=splits)
    P(f"D2 [{f}] per elliptical (sorted by M_b,tot), d = mean log(M_obs/M_pred) at 2/4/8 Re:")
    for r in rows:
        nd = r["need"]
        P(f"     M_b {r['Mbtot']:.3e}: normal {r['normal']:+.3f} | condensed@K_min {r['cond_Kmin']:+.3f} | plain law {r['plain_law']:+.3f} | full R M_b inside {r['full_inside']:+.3f}"
          f" | need M_X/M_b(<x) {nd[0]['Mneed_over_Mb_local']:.2f}/{nd[1]['Mneed_over_Mb_local']:.2f}/{nd[2]['Mneed_over_Mb_local']:.2f} vs K_min {nd[0]['Mx_Kmin_over_Mb_local']:.3f}/{nd[1]['Mx_Kmin_over_Mb_local']:.3f}/{nd[2]['Mx_Kmin_over_Mb_local']:.3f}")
    for s in splits:
        P(f"     split k={s['k']} condensed: D@K_min {s['D_Kmin']:+.3f}; any-EOS envelope [{s['D_min_any_EOS']:+.3f}, {s['D_max_any_EOS']:+.3f}] -> "
          f"{'meets |D|<=0.15' if s['envelope_meets_line'] else 'cannot meet |D|<=0.15'}")
RES["D2"] = D2

# ------------------------------------------------------------------ D3: X-COP and groups at every threshold
D3 = {}
for f in FEET:
    a0k = Q.A0K[f]; xr = xcop_rows(f); allp = [p for c in xr for p in c["points"]]
    env = {k: (float(np.mean([p[k] for p in allp])), float(np.sqrt(np.mean([p[k] ** 2 for p in allp])))) for k in ("normal", "plain_law", "full_inside")}
    inner = [p["normal"] for c in xr for p in c["points"][:len(c["points"]) // 2]]
    outer = [p["normal"] for c in xr for p in c["points"][len(c["points"]) // 2:]]
    scan = []
    for K in Q.KGRID:
        if K < KMIN[f] * (1 - 1e-9): continue
        o = Q.grade(Q.Phase(float(K), HUGE_MC), a0k)
        scan.append(dict(K=float(K), X_mean=o["X_mean"], X_rms=o["X_rms"], G4=o["G4"], G_fst1=o["G_fst1"], G_fst0=o["G_fst0"], G5=o["G5"], G3_D=o["G3_D"], G3=o["G3"]))
    passK = [s["K"] for s in scan if s["G4"]]; both = [s["K"] for s in scan if s["G4"] and s["G5"]]; all3 = [s["K"] for s in scan if s["G4"] and s["G5"] and s["G3"]]
    D3[f] = dict(clusters=xr, envelope_mean_rms=env, normal_inner_mean=float(np.mean(inner)), normal_outer_mean=float(np.mean(outer)),
                 all_condensed_K_scan=scan, K_pass_G4=passK, K_pass_G4_and_G5=both, K_pass_G3_G4_G5=all3)
    P(f"D3 [{f}] X-COP (35 points): normal {env['normal'][0]:+.3f}/{env['normal'][1]:.3f} (inner half {np.mean(inner):+.3f}, outer half {np.mean(outer):+.3f}); "
      f"plain law {env['plain_law'][0]:+.3f}/{env['plain_law'][1]:.3f}; full R M_b inside {env['full_inside'][0]:+.3f}/{env['full_inside'][1]:.3f}")
    for c in xr:
        P(f"     {c['name']}: M_b,tot {c['Mbtot']:.3e}; need M_X/(R M_b,tot) {c['need_min']:+.3f}..{c['need_max']:+.3f}, rises with r: {c['need_monotone']}; "
          "normal residuals " + " ".join("%+.2f" % p["normal"] for p in c["points"]))
    P(f"     all condensed, QX28's own EOS, K from K_min to 1e4 ({len(scan)} grid values): X-COP mean {min(s['X_mean'] for s in scan):+.3f}..{max(s['X_mean'] for s in scan):+.3f}; "
      f"K passing G4: {['%.3g' % k for k in passK]}; G4 and G5: {['%.3g' % k for k in both]}; G3, G4 and G5: {['%.3g' % k for k in all3]}")
    for s in scan[::6]:
        P(f"       K {s['K']:.3g}: X-COP {s['X_mean']:+.3f}/{s['X_rms']:.3f} {'P' if s['G4'] else 'F'} | groups [{s['G_fst1']:+.3f},{s['G_fst0']:+.3f}] {'P' if s['G5'] else 'F'} | G3 {s['G3_D']:+.3f} {'P' if s['G3'] else 'F'}")
RES["D3"] = D3

# ------------------------------------------------------------------ D4: G6a and the EOS exponent (scaling check, not a model)
n_, g_ = sp.symbols("n gamma", positive=True); X, K_, a = sp.symbols("X K a", positive=True)
Pn = K_ * X ** n_; rho_n = sp.diff(Pn, X)                       # TF: number density ~ dP/dX
gamma_expr = sp.simplify(sp.log(Pn) .diff(X) / sp.log(rho_n).diff(X))   # dlnP/dlnrho
gamma_of_n = sp.simplify(gamma_expr)
lam_exp = sp.simplify(sp.Rational(-1) + sp.Rational(3, 2) - 3 * (g_ - 1) / 2)   # comoving lambda ~ a^(...) : (1+z) c_s / sqrt(rho)
D4 = dict(gamma_of_n=str(gamma_of_n), gamma_at_3_2=str(gamma_of_n.subs(n_, sp.Rational(3, 2))),
          lambda_comoving_exponent_in_a=str(lam_exp), lambda_grows_to_past_iff=str(sp.solve(sp.Lt(lam_exp, 0), g_)))
P(f"D4 sympy: P ~ X^n with rho ~ dP/dX gives gamma = dlnP/dlnrho = {gamma_of_n} (n = 3/2 -> {D4['gamma_at_3_2']}); comoving Jeans length ~ a^({lam_exp}), "
  f"so it grows into the past iff {D4['lambda_grows_to_past_iff']}")
OB, OD, H0 = 0.0215, 0.11958060485606123, 65.0     # QX28 G6's corner (qx28_growth.out line 2: omega_b 0.0215, omega_d 0.1196, H0 65.0)
h = H0 / 100; Om_d0 = OD / h ** 2; RHO0 = OD * 277.5    # Msun/kpc^3 (QX28 G6's cs())
printed_lam = dict(canonical={3: 0.344, 10: 4.31, 100: 1.1e3, 1089: 4.21e5}, alt={3: 0.273, 10: 3.42, 100: 874, 1089: 3.34e5})
def lam_com(z, K, gamma, rho_g):
    """comoving Jeans length (Mpc) at the cosmic mean; c_s anchored to QX28's gamma = 3 sound speed at rho_g."""
    aa = 1 / (1 + z); rho = RHO0 * aa ** -3
    cs3_g = math.sqrt(3 * K) * rho_g                             # QX28's c_s at rho_g, km/s
    cs = cs3_g * (rho / rho_g) ** ((gamma - 1) / 2)
    kJ = math.sqrt(1.5 * Om_d0 * aa ** -3) * H0 / cs              # physical, Mpc^-1
    return 2 * math.pi * (1 + z) / kJ
D4["rows"] = {}
gmap = (lambda nn: nn) if MUT else (lambda nn: nn / (nn - 1))
for f in FEET:
    Km = KMIN[f]; Mb = 1e11; rt = Q.r_ta(Mb)
    s = Q.solve_tf(Q.expdisc(Mb, 3.2 * Q.rd_of(Mb)), Q.R * Mb, Km, rt); rho_g = float(s["rho"][0])
    g3 = gmap(1.5)
    ka = {z: lam_com(z, Km, g3, rho_g) for z in (3, 10, 100, 1089)}
    kaok = all(abs(ka[z] / printed_lam[f][z] - 1) <= 0.01 or (z == 100 and abs(ka[z] / printed_lam[f][z] - 1) <= 0.05) for z in ka)
    rows = []
    for nn in (1.25, 1.5, 2, 3, 4, 5, 6, 10):
        gm = gmap(nn); r = dict(n=nn, gamma=gm)
        for lab, rg in (("rho_g", rho_g), ("rho_g/10", rho_g / 10), ("rho_g*10", rho_g * 10)):
            lz = {z: lam_com(z, Km, gm, rg) for z in (3, 10, 100, 1089)}
            r[lab] = dict(lam=lz, G6a=bool(all(lz[z] <= 0.646 for z in (10, 100, 1089))), G6c=bool(lz[3] <= 0.646))
        rows.append(r)
    D4["rows"][f] = dict(rho_g=rho_g, KA=dict(lam=ka, ok=bool(kaok)), table=rows)
    P(f"D4 [{f}]{' (MT2: gamma = n)' if MUT else ''} rho_g (central, 1e11 host, K_min) {rho_g:.4g} Msun/kpc^3; KA gamma(3/2) row: "
      + " ".join(f"z{z} {ka[z]:.3g} (printed {printed_lam[f][z]:.3g})" for z in ka) + f" -> {'PASS' if kaok else 'FAIL'}")
    for r in rows:
        P(f"     n {r['n']:<5} gamma {r['gamma']:.3f}: " + " | ".join(
            f"{lab}: lam z3/10/100/1089 {r[lab]['lam'][3]:.2g}/{r[lab]['lam'][10]:.2g}/{r[lab]['lam'][100]:.2g}/{r[lab]['lam'][1089]:.2g} G6a {'P' if r[lab]['G6a'] else 'F'} G6c {'P' if r[lab]['G6c'] else 'F'}"
            for lab in ("rho_g", "rho_g/10", "rho_g*10")))
RES["D4"] = D4

# ------------------------------------------------------------------ D5: G8, read only (where does the EOS enter the force?)
src = open(os.path.join(QX28, "qx28.py")).read()
line_force = [i + 1 for i, ln in enumerate(src.splitlines()) if "def Mpred" in ln]
D5 = dict(Mpred_line=line_force, reading="condensed-phase force on baryons is glaw(G M_b/r^2) + G M_X/r^2 (qx28.py Phase.Mpred): the phonon part is the law on the baryons, with no K and no exponent")
P(f"D5: qx28.py line {line_force}: condensed force = glaw(g_N,b) + G M_X/r^2; the phonon part carries no K or EOS exponent -> AX1's static AQUAL grade is EOS-independent here")
RES["D5"] = D5

json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
