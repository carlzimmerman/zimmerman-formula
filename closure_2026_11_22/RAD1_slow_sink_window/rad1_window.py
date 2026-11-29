"""RAD1 Part 1 numbers (FROZEN_CRITERIA.md section 4-5; AMENDMENTS A1-A2): radiated energy of a scalar psi with wave
speed c_psi from the recorded sources, the bounds, the window, MUTATE MT1/MT4/MT5, KA-R, constraints C1-C7, clusters.
E_rad = (2 beta^2/(cd^4 cpd)) Int dw/2pi |Sum_b X_b(w) J_b(w/cpd)|^2 (run units G = a0 = M_b = 1), X_b the Fourier
transform of the time derivative of bin b's source content (held constant outside the record), J_b the bin-volume
average of j0. Reads rad1_static.json, rad1_pl.json, fluid_runs/*.npz (this folder) and the binned histories in
SCRATCH (pl/, fl/). Usage: nice -n 19 python3 -I -B rad1_window.py SCRATCH OUT.json > rad1_window.out
Cold dark energy is a gravitating field component, never a particle; psi is a field, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.special import erf

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = sys.argv[1]; OUT = sys.argv[2]
C_KMS = 299792.458; GRID = np.geomspace(0.3, C_KMS, 61); TLINE = 2.0
ST = {(c["footing"], c["logMb"], c["k"]): c for c in json.load(open(os.path.join(HERE, "rad1_static.json")))["cells"]}
PL = json.load(open(os.path.join(HERE, "rad1_pl.json")))
res = dict(lane="RAD1", part="P1 numbers", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], grid_kms=GRID.tolist())

def Jbin(k, edges):
    rlo = edges[:-1]; rhi = edges[1:]
    xh = np.outer(k, rhi); xl = np.outer(k, rlo)
    def g(x): return np.where(x < 2e-2, x**3 / 3 - x**5 / 30 + x**7 / 840, np.sin(x) - x * np.cos(x))
    den = (xh**3 - xl**3) / 3
    with np.errstate(invalid="ignore", divide="ignore"):
        J = np.where(den > 1e-30, (g(xh) - g(xl)) / den, 1.0)
    return J
def spectrum(Q, ts):
    dt = ts[1] - ts[0]; D = np.diff(Q, axis=0) / dt
    Npad = 1 << int(math.ceil(math.log2(2 * D.shape[0])))
    X = dt * np.fft.rfft(D, n=Npad, axis=0); om = 2 * np.pi * np.fft.rfftfreq(Npad, dt)
    cw = np.ones(om.size); cw[0] = 0.5; cw[-1] = 0.5
    return X, om, cw, om[1] - om[0]
def Iof(spec, edges, cpd, retard=True, coarse=False):
    X, om, cw, dom = spec
    if coarse:
        X = X[:, 0::2] + X[:, 1::2]; edges = edges[::2]
    F = np.sum(X * Jbin(om / cpd, edges), axis=1) if retard else np.sum(X, axis=1)
    return float(np.sum(cw * np.abs(F)**2) * dom / np.pi)

# ---------------- KA-R: synthetic Gaussian breathing source
a_, w0, eps = 1.0, 1.0, 1e-2
Tsyn = 2 * math.pi * 32 / w0; tsyn = np.linspace(0, Tsyn, 4096); ed = np.geomspace(0.02, 8.0, 321)
Mg = lambda x: erf(x / a_) - 2 / math.sqrt(math.pi) * (x / a_) * np.exp(-(x / a_)**2)
mb = np.diff(Mg(ed)); Qsyn = eps * np.sin(w0 * tsyn)[:, None] * mb[None, :]
sp_ = spectrum(Qsyn, tsyn); kar = []
for x in (0.1, 1.0, 2.0):
    cpd = w0 * a_ / x; got = Iof(sp_, ed, cpd); want = (eps * w0)**2 * Tsyn / 2 * math.exp(-x**2 / 2)
    kar.append(dict(omega_a_over_cpsi=x, got=got, want=want, rel=abs(got / want - 1)))
ka_r = all(k["rel"] <= 2e-2 for k in kar)
P("KA-R (Gaussian breathing source): " + "; ".join(f"w a/c_psi {k['omega_a_over_cpsi']}: {k['got']:.4e} vs {k['want']:.4e} (rel {k['rel']:.1e})" for k in kar) + f" -> {'PASS' if ka_r else 'FAIL'}")
res["KA_R"] = dict(rows=kar, pass_=bool(ka_r))
ka_s = json.load(open(os.path.join(HERE, "rad1_static.json")))["KA_S"]["pass_"]; ka_pl = PL["KA_PL"]["pass_"]
P(f"KA-S {'PASS' if ka_s else 'FAIL'} (rad1_static); KA-PL {'PASS' if ka_pl else 'FAIL'} (rad1_pl, under A2)")

def first_range(mask):
    idx = np.where(mask)[0]
    if idx.size == 0: return None
    return [float(GRID[idx[0]]), float(GRID[idx[-1]])]

# ---------------- coupling (i), S-PL
rows_i = []
for r in PL["rows"]:
    if r["f_osc0"] == 0.0: continue
    st = ST[(r["footing"], r["logMb"], r["k"])]; cd = st["cd"]; vf = st["v_f_kms"]; tu = st["t_unit_Gyr"]
    z = np.load(os.path.join(SCR, "pl", r["tag"] + ".npz")); hist = z["hist"]; edges = z["edges"]; ts = z["ts"]
    spec = spectrum(hist, ts); Eosc = r["E_osc"]
    o = dict(footing=r["footing"], logMb=r["logMb"], k=r["k"], f_osc0=r["f_osc0"], E_osc=Eosc, cd=cd, v_f_kms=vf,
             beta_loc=st["beta_loc"], beta_strict=st["beta_strict"], beta_cos_c=st["beta_cos_c"], beta_H=st["beta_H"], rows=[])
    for ck in GRID:
        cpd = ck / vf
        Ir = Iof(spec, edges, cpd); Ic = Iof(spec, edges, cpd, coarse=True); In = Iof(spec, edges, cpd, retard=False)
        bcos = st["beta_cos_c"] * cd / cpd
        b = min(st["beta_loc"], bcos, st["beta_H"]); bs = min(st["beta_strict"], bcos); bl = min(st["beta_loc"], 15.78 * bcos, st["beta_H"])
        fac = 2 / (cd**4 * cpd) / Eosc
        m = b * b * fac * Ir
        esc = st["x_k"] * tu / cpd <= TLINE
        resolved = (Ir > 0) and (0.5 <= Ic / Ir <= 2.0)
        o["rows"].append(dict(c_kms=float(ck), beta=b, margin=m, margin_strict=bs * bs * fac * Ir, margin_lenient=bl * bl * fac * Ir,
                              margin_noret=b * b * fac * In, eta_loc=st["beta_loc"]**2 * fac * Ir, eta_loc_noret=st["beta_loc"]**2 * fac * In,
                              escape=bool(esc), resolved=bool(resolved), coarse_ratio=(Ic / Ir if Ir > 0 else float("nan")),
                              margin_negbeta=(-b) * (-b) * fac * Ir,
                              passes=bool(m >= 1 and esc and resolved)))
    # MT1: c_psi = c with beta = beta_cos(c)
    Ic_ = Iof(spec, edges, cd); b1 = min(st["beta_cos_c"], st["beta_loc"]); o["MT1_margin_at_c"] = b1 * b1 * 2 / (cd**5) / Eosc * Ic_
    mm = np.array([x["margin"] for x in o["rows"]]); i = int(np.argmax(mm))
    o["best"] = dict(margin=float(mm[i]), c_kms=float(GRID[i]), resolved=o["rows"][i]["resolved"], escape=o["rows"][i]["escape"])
    o["best_strict"] = float(max(x["margin_strict"] for x in o["rows"])); o["best_lenient"] = float(max(x["margin_lenient"] for x in o["rows"]))
    o["best_noret"] = float(max(x["margin_noret"] for x in o["rows"]))
    o["MT4_ratio"] = o["best_noret"] / o["best"]["margin"]
    o["MT5_identical"] = bool(all(x["margin"] == x["margin_negbeta"] for x in o["rows"]))
    o["c_escape_min_kms"] = float(st["x_k"] * tu / TLINE * vf)
    o["resolved_frac"] = float(np.mean([x["resolved"] for x in o["rows"]]))
    eta = np.array([x["eta_loc"] for x in o["rows"]]); ip = int(np.argmax(eta)); o["eta_peak_c_kms"] = float(GRID[ip]); o["eta_peak"] = float(eta[ip])
    Mach = vf / GRID; o["eta_M4_over_M1"] = float(np.exp(np.interp(math.log(4), np.log(Mach[::-1]), np.log(eta[::-1])) - np.interp(0.0, np.log(Mach[::-1]), np.log(eta[::-1]))))
    rows_i.append(o)
    P(f"(i) S-PL [{o['footing']}] log M_b {o['logMb']} k {o['k']} f_osc0 {o['f_osc0']}: best margin {o['best']['margin']:.2e} at c_psi {o['best']['c_kms']:.1f} km/s "
      f"(resolved {o['best']['resolved']}, escape {o['best']['escape']}); strict {o['best_strict']:.2e}; lenient {o['best_lenient']:.2e}; "
      f"MT1 at c {o['MT1_margin_at_c']:.2e}; MT4 no-retardation best {o['best_noret']:.2e} ({o['MT4_ratio']:.1e} x); escape needs c_psi >= {o['c_escape_min_kms']:.1f} km/s; "
      f"coupling-free efficiency peak at {o['eta_peak_c_kms']:.1f} km/s (v_f {vf:.1f}); eta(M=4)/eta(M=1) {o['eta_M4_over_M1']:.2e}; resolved {o['resolved_frac']:.2f} of grid")
res["coupling_i"] = rows_i

# ---------------- S-FL: (ii) BASE graded, (ii') and MAIN reported, (i) MAIN reported
B = 0.3
def Mb(x): return x**3 / (x * x + B * B) ** 1.5
EPS2 = 0.265 * (300.0 / C_KMS)**2; ICOS = 1.6247; BCOS2_C = math.sqrt(1e-3 / (2 * EPS2 * ICOS))
rows_f = []
for arm in ("base", "main"):
    for fo in ("canonical", "alt"):
        for lM in (9.4, 10.45):
            tag = f"{arm}_{fo}_{lM:g}_N400"; st = ST[(fo, lM, 2)]; cd = st["cd"]; vf = st["v_f_kms"]; tu = st["t_unit_Gyr"]
            z = np.load(os.path.join(SCR, "fl", "rec_" + tag + ".npz")); ts = z["ts"]; edges = z["edges"]; t0 = float(z["t0"])
            fz = np.load(os.path.join(HERE, "fluid_runs", tag + ".npz"))
            rN = fz["r"]; eZ = fz["e"]; dMZ = fz["dM"]; QcZ = float(fz["Qc"])
            rl = np.concatenate([[0.0], rN[:-1]]); rc = 0.5 * (rN + rl)
            encl = np.interp(rc, np.concatenate([[0.0], rN]), np.concatenate([[QcZ], np.cumsum(dMZ)]))
            gz = (Mb(rc) + encl) / rc**2; hot = (2.0 / 3.0) * eZ >= 0.05 * rc * gz
            Rhot = float(rc[hot].max()) if hot.any() else float("nan")
            rcb = np.sqrt(edges[:-1] * edges[1:])
            U = z["U"]; n_hot = int(np.argmax(U >= 0.01 * U[-1])); n_last = int(np.argmax(ts >= t0 - TLINE / tu))
            held = z["held"]; n_held = int(np.argmax(held > 0)) if (held > 0).any() else None
            o = dict(arm=arm, footing=fo, logMb=lM, cd=cd, v_f_kms=vf, R_hot=Rhot, R_hot_kpc=Rhot * st["rM_kpc"], U_end=float(U[-1]),
                     t_hot_Gyr=float(ts[n_hot] * tu), sources={})
            for src in ("p3", "kin", "u"):
                if src == "u" and n_held is None: continue
                Q = z[src]
                if src == "u":
                    bloc, bcosc = st["beta_loc"], st["beta_cos_c"]; Eref_series = z["KEheld"] + z["Uheld"]; n0 = n_held; Resc = st["x_k"]
                else:
                    Phi = np.array([np.sum(Q[-1] / np.maximum(rr, rcb)) for rr in rcb]); Phimax = float(np.max(np.abs(Phi)))
                    bloc = math.sqrt(0.124 * cd**4 / (4 * Phimax)); bcosc = BCOS2_C; Eref_series = U; n0 = n_hot; Resc = Rhot
                so = dict(beta_loc=bloc, beta_cos_c=bcosc, windows={})
                for wname, nstart in (("full", n0), ("last2Gyr", max(n_last, n0))):
                    Qw = Q[nstart:]; tw = ts[nstart:]
                    if Qw.shape[0] < 16: continue
                    spec = spectrum(Qw, tw); Twin = float(tw[-1] - tw[0]); Eref = float(np.mean(Eref_series[nstart:]))
                    rowsw = []
                    for ck in GRID:
                        cpd = ck / vf; Ir = Iof(spec, edges, cpd); Ic = Iof(spec, edges, cpd, coarse=True)
                        b = min(bloc, bcosc * cd / cpd, st["beta_H"] if src == "u" else float("inf"))
                        Erad = 2 * b * b / (cd**4 * cpd) * Ir
                        Gam = Erad / (Eref * Twin) if Eref > 0 else 0.0
                        tcool = (1 / Gam) * tu if Gam > 0 else float("inf")
                        margin = TLINE / tcool if tcool > 0 else float("inf")
                        esc = Resc * tu / cpd <= TLINE; resolved = Ir > 0 and 0.5 <= Ic / Ir <= 2.0
                        eta_loc = 2 * bloc * bloc / (cd**4 * cpd) * Ir / (Eref * Twin) * (TLINE / tu) if Eref > 0 else 0.0
                        rowsw.append(dict(c_kms=float(ck), margin=margin, escape=bool(esc), resolved=bool(resolved), eta_loc=eta_loc,
                                          passes=bool(margin >= 1 and esc and resolved)))
                    so["windows"][wname] = dict(T_win_Gyr=Twin * tu, E_ref=Eref, rows=rowsw,
                                                best=max(x["margin"] for x in rowsw), best_c_kms=float(GRID[int(np.argmax([x["margin"] for x in rowsw]))]))
                mg = np.max([[x["margin"] for x in so["windows"][w]["rows"]] for w in so["windows"]], axis=0)
                ps = np.any([[x["passes"] for x in so["windows"][w]["rows"]] for w in so["windows"]], axis=0)
                so["margin_best_window"] = mg.tolist(); so["passes"] = ps.tolist()
                so["best"] = float(mg.max()); so["best_c_kms"] = float(GRID[int(np.argmax(mg))])
                eta = np.array([x["eta_loc"] for x in so["windows"]["full"]["rows"]]) if "full" in so["windows"] else None
                if eta is not None and eta.max() > 0:
                    Mach = vf / GRID; so["eta_peak_c_kms"] = float(GRID[int(np.argmax(eta))])
                    so["eta_M4_over_M1"] = float(np.exp(np.interp(math.log(4), np.log(Mach[::-1]), np.log(np.maximum(eta[::-1], 1e-300))) - np.interp(0.0, np.log(Mach[::-1]), np.log(np.maximum(eta[::-1], 1e-300)))))
                o["sources"][src] = so
                P(f"S-FL {arm} [{fo}] log M_b {lM} source {src}: beta_loc {bloc:.3e} beta_cos(c) {bcosc:.1f} | best margin {so['best']:.2e} at {so['best_c_kms']:.1f} km/s "
                  f"(full {so['windows'].get('full', {}).get('best', float('nan')):.2e} over {so['windows'].get('full', {}).get('T_win_Gyr', float('nan')):.2f} Gyr, "
                  f"last 2 Gyr {so['windows'].get('last2Gyr', {}).get('best', float('nan')):.2e}) | R_esc {Resc * st['rM_kpc']:.1f} kpc | "
                  f"eta peak {so.get('eta_peak_c_kms', float('nan')):.1f} km/s, eta(M=4)/eta(M=1) {so.get('eta_M4_over_M1', float('nan')):.2e} | passes at {int(np.sum(ps))} grid points")
            rows_f.append(o)
res["fluid"] = rows_f

# ---------------- words
def word_for(cells_pass, mass_of):
    allp = np.all(cells_pass, axis=0)
    if allp.any(): return "WINDOW OPENS", first_range(allp)
    for m in sorted(set(mass_of)):
        mp = np.all([cp for cp, mm in zip(cells_pass, mass_of) if mm == m], axis=0)
        if mp.any(): return f"WINDOW AT ONE MASS (log M_b {m})", first_range(mp)
    if np.any(cells_pass): return "PARTIAL", None
    return "NO WINDOW", None
ok_all = ka_r and ka_s
res["words"] = {}
for fo in ("canonical", "alt"):
    ci = [o for o in rows_i if o["footing"] == fo and o["f_osc0"] == 0.3]
    wi, ri = word_for([[x["passes"] for x in o["rows"]] for o in ci], [o["logMb"] for o in ci])
    if not (ok_all and ka_pl): wi, ri = "NOT EVALUABLE", None
    cf = [o for o in rows_f if o["footing"] == fo and o["arm"] == "base"]
    wf, rf = word_for([o["sources"]["p3"]["passes"] for o in cf], [o["logMb"] for o in cf])
    if not ok_all: wf, rf = "NOT EVALUABLE", None
    best_i = max(o["best"]["margin"] for o in ci); best_f = max(o["sources"]["p3"]["best"] for o in cf)
    mt1 = all(o["MT1_margin_at_c"] <= 1e-3 for o in ci); mt4 = all(o["MT4_ratio"] >= 10 for o in ci); mt5 = all(o["MT5_identical"] for o in ci)
    res["words"][fo] = dict(coupling_i=wi, range_i=ri, best_margin_i=best_i, coupling_ii=wf, range_ii=rf, best_margin_ii=best_f,
                            MT1_bites=bool(mt1), MT4_bites=bool(mt4), MT5_invariant=bool(mt5))
    P(f"[{fo}] WORDS: (i) {wi}{'' if ri is None else ' ' + str(ri) + ' km/s'} (best margin {best_i:.2e}); (ii) {wf}{'' if rf is None else ' ' + str(rf) + ' km/s'} "
      f"(best margin {best_f:.2e}) | MT1 {'BITES' if mt1 else 'DOES NOT BITE'}; MT4 {'BITES' if mt4 else 'DOES NOT BITE'}; MT5 invariant {mt5}")

# ---------------- constraints
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; GYR = 3.15576e16; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
cons = {}
for fo, a0 in FOOT.items():
    st = ST[(fo, 10.45, 2)]; Sstar = MSUN * math.sqrt(G * MSUN * a0); rMs = math.sqrt(G * MSUN / a0); v = 230e3
    worst = None
    for ck in GRID[GRID * 1e3 < v]:
        cpd = ck / st["v_f_kms"]; b = min(st["beta_loc"], st["beta_cos_c"] * st["cd"] / cpd)
        Pw = G * b * b * (ck * 1e3)**2 * Sstar**2 / (c**4 * v * rMs**2); tdrag = 0.5 * MSUN * v * v / Pw / GYR
        worst = tdrag if worst is None else min(worst, tdrag)
    bmax = st["beta_loc"]
    dSun = 2 * G * bmax**2 * a0 * MSUN / c**4 * math.log(rMs / 1.496e11)
    eps_i = 9.63e-9 if fo == "canonical" else 9.82e-9
    roll10 = 7.84e-3                                                    # STP1: Delta psi over 10 Gyr at 1 + w = 6.3e-5, c_psi = c
    best_roll = 0.0
    for o in [x for x in rows_i if x["footing"] == fo and x["f_osc0"] == 0.3]:
        for row in o["rows"]:
            broll = 1e-3 / (roll10 * row["c_kms"] / C_KMS)
            best_roll = max(best_roll, row["margin"] * min(1.0, (broll / row["beta"])**2))
    cons[fo] = dict(C1_star_scalar_charge_J=Sstar, C1_rM_sun_AU=rMs / 1.496e11, C1_min_cherenkov_drag_time_Gyr=worst,
                    C2_delta_a0_at_1AU_from_sun=dSun, C4_Omega_exch_max=9.63e-12 if fo == "canonical" else 9.82e-12,
                    C5_Omega_psi_bound=0.265 * (st["v_f_kms"] / C_KMS)**2 * 1.0, C5_w_psi_at_300kms=(300.0 / C_KMS)**2 / 3,
                    C6_refraction=2 * (st["v_f_kms"] / C_KMS)**2 * 3, C7_best_margin_with_roll=best_roll)
    P(f"[{fo}] constraints: C1 Sun's scalar charge {Sstar:.2e} J (r_M {rMs/1.496e11:.0f} AU); min Cherenkov drag time {worst:.2e} Gyr (NO BITE if >> 13.8) | "
      f"C2 delta a0/a0 at 1 AU from the Sun's own charge {dSun:.1e} | C4 Omega_exch <= {cons[fo]['C4_Omega_exch_max']:.1e} | "
      f"C5 Omega_psi <= {cons[fo]['C5_Omega_psi_bound']:.1e}, w_psi(300 km/s) {cons[fo]['C5_w_psi_at_300kms']:.1e} | C6 refraction ~ {cons[fo]['C6_refraction']:.1e} | "
      f"C7 best (i) margin if psi is the rolling DE (1+w = 6.3e-5): {best_roll:.2e}")
res["constraints"] = cons
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUT, "w"), indent=1)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
