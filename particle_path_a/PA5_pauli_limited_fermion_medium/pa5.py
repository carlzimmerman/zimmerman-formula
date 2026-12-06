# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA5 (CRITERIA.md, sha256 in CRITERIA_SHA256.txt): a light fermion dark medium limited only by the Pauli ceiling
rho_max = g m^4 sigma^3 / (2 (2 pi)^(3/2) hbar^3), g = 2, sigma = V_c / sqrt(2). P0-P4 and P6.
    nice -n 17 python3 pa5.py            -> pa5.json / pa5.out
kappa = 1/2 and 5.41 FITTED; footings never pooled; POST HOC. Units kpc, Msun, km/s unless marked SI. 1 thread."""
import os, sys, json, math, hashlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pa2_lib as L                                     # byte-identical copy of PA2's pa2.py (blob 233562a07f...)
Q = L.Q; Q8 = Q.Q8; GK = L.GK; FEET = L.FEET; BANNER = L.BANNER
LINE = 0.0660

# ------------------------------------------------------------------ SI constants
HBAR = 1.054571817e-34; EV = 1.78266192e-36; G_SI = 6.67430e-11
MSUN, KPC = Q.MS, Q.KPC_M; RHO_U = MSUN / KPC ** 3                          # Msun/kpc^3 -> kg/m^3


def coef(m_eV, g=2.0, twin_T0=False):
    """kg m^-3 (m/s)^-3: rho_max = coef * sigma^3."""
    m = m_eV * EV
    return g * m ** 4 / (2 * (2 * math.pi) ** (3.0 if twin_T0 else 1.5) * HBAR ** 3)


def rho_max_kpc(sig_kms, m_eV, g=2.0):
    """Msun/kpc^3 at sigma (km/s)."""
    return coef(m_eV, g) * (np.asarray(sig_kms) * 1e3) ** 3 / RHO_U


F_DEG = 2 * (2 * math.pi) ** 1.5 * 5 ** 1.5 / (6 * math.pi ** 2)      # fully degenerate / frozen
SIGFAC = 1 / math.sqrt(2)                                                # frozen sigma = V_c / sqrt(2)

GRID = np.geomspace(3.0, 30.0, 91); EXT = np.geomspace(0.3, 300.0, 61)


def half(name): return int(hashlib.sha256(name.encode()).hexdigest(), 16) % 2      # 0 = half A, 1 = half B


# ------------------------------------------------------------------ PA3 P5 grader (copied logic from pa3_p56.py)
def fit_mean(q, lgp):
    OK, W = q["OK"], q["W"]
    r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
    wr2 = (Wm * r * r).sum(-2); ws = np.broadcast_to(Wm.sum(-2), wr2.shape); wr = (Wm * r).sum(-2)
    i = np.argmin(wr2 / np.maximum(ws, 1e-300), axis=-1)
    take = lambda a: np.take_along_axis(np.asarray(a), np.asarray(i)[..., None], -1)[..., 0]
    return take(wr2), take(ws), i, take(wr)


def pool(rows):
    wr2 = sum(r[0] for r in rows); ws = sum(r[1] for r in rows); wr = sum(r[3] for r in rows)
    U = float(np.median(Q8.UPS[np.asarray([r[2] for r in rows])])); rms = float(math.sqrt(wr2 / ws))
    return dict(rms=rms, mean=float(wr / ws), U=U, gate=bool(rms <= LINE and 0.50 <= U <= 0.80))


# ------------------------------------------------------------------ SPARC set
def sparc_set(f, sigfac=SIGFAC):
    out = []
    for q, pt in zip(Q.GALS, Q.PARTS[f]):
        lU = np.log(Q8.UPS); lN = np.log(Q8.NODES)
        Tf = np.array([np.interp(lU, lN, pt["T"][:, j]) for j in range(pt["T"].shape[1])])
        R = np.asarray(q["R"], float); sig = np.asarray(q["Vobs"], float) * sigfac
        r = np.linspace(0.0, R[-1], 401); s_r = np.interp(r, R, sig)
        rho1 = rho_max_kpc(s_r, 1.0)                                    # at 1 eV; scales as m^4
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (4 * math.pi * r[1:] ** 2 * rho1[1:] + 4 * math.pi * r[:-1] ** 2 * rho1[:-1]) * np.diff(r))])
        MU1 = np.interp(R, r, cum)
        out.append(dict(q=q, Tf=Tf, R=R, name=q["name"], MU1=MU1, r=r, s_r=s_r, sig_c=float(sig[-1])))
    return out


def MD(it, m):
    """King-core profile at the ceiling, capped by the local ceiling; cumulative at the data radii (Msun)."""
    r, s_r = it["r"], it["s_r"]
    rho0 = float(rho_max_kpc(it["sig_c"], m)); rc = 3 * it["sig_c"] / math.sqrt(4 * math.pi * GK * rho0)
    rho = np.minimum(rho_max_kpc(s_r, m), rho0 * (1 + (r / rc) ** 2) ** -1.5)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (4 * math.pi * r[1:] ** 2 * rho[1:] + 4 * math.pi * r[:-1] ** 2 * rho[:-1]) * np.diff(r))])
    return np.interp(it["R"], r, cum), rc


def sparc_rows(S, f, Mf_list):
    a0 = Q8.FOOT[f]; rows = []
    for it, Mf in zip(S, Mf_list):
        q = it["q"]; GB = q["GB"]; gadd = G_SI * Mf * MSUN / (it["R"] * KPC) ** 2
        lgl = np.log10(np.maximum(Q8.nu(GB / a0) * GB + gadd[:, None], 1e-300))
        rows.append(fit_mean(q, lgl + it["Tf"]))
    return rows


def sparc_scan(S, f, grid, prof, mt1=False):
    """per m: per-galaxy rows (to pool over subsets)."""
    out = []
    for m in grid:
        if prof == "U":
            sc = (11.0 ** 4 if mt1 else m ** 4)
            Ml = [it["MU1"] * sc for it in S]
        else:
            Ml = [MD(it, m)[0] for it in S]
        out.append(sparc_rows(S, f, Ml))
    return out


# ------------------------------------------------------------------ dSphs
def dsph_shift(f, m, names=None, sigfac=SIGFAC):
    a0k = Q.A0K[f]; sh = []
    for nm, Ms, a in Q.DSPH:
        if names is not None and nm not in names: continue
        Mb = Ms * a ** 3 / (a * a + a * a) ** 1.5
        Ml = Q.glaw(GK * Mb / a ** 2, a0k) * a ** 2 / GK; V = math.sqrt(GK * Ml / a)
        Mf = 4 / 3 * math.pi * a ** 3 * float(rho_max_kpc(V * sigfac, m))
        sh.append(math.log10((Ml + Mf) / Ml))
    return float(np.median(sh)), sh


# ------------------------------------------------------------------ hot systems
def hot_hosts(f, sigfac=SIGFAC):
    """dict class -> list of hosts; host = dict(name, r, Mobs, Mb, fst, C1 (shell capacity at 1 eV))."""
    H = {"X": [], "EL": [], "GR": []}
    def mk(name, r, Mobs, Mb, fst=None):
        o = np.argsort(r); r = np.asarray(r, float)[o]; Mobs = np.asarray(Mobs, float)[o]; Mb = np.asarray(Mb, float)[o]
        sig = np.sqrt(GK * Mobs / r) * sigfac; C1 = []; rp = 0.0
        for i in range(len(r)):
            rr = np.linspace(rp, r[i], 201); s = np.interp(rr, r, sig); rh = rho_max_kpc(s, 1.0)
            C1.append(float(np.trapz(4 * math.pi * rr ** 2 * rh, rr))); rp = r[i]
        return dict(name=name, r=r, Mobs=Mobs, Mb=Mb, fst=fst, C1=np.array(C1), sig=sig)
    for nm, pts in Q.clusters.items():
        H["X"].append(mk(nm, [p["r_kpc"] for p in pts], [p["M_obs"] for p in pts], [p["M_b"] for p in pts]))
    for e in Q.EL:
        xs = [k * e["Re"] for k in (2, 4, 8)]
        H["EL"].append(mk(e["name"], xs, [e["Mtot"](x) for x in xs], [e["Mbar"](x) for x in xs]))
    for fst in (0.0, 1.0):
        for j, gp in enumerate(Q.GR):
            H["GR"].append(mk(f"GR{j}", [p["r_kpc"] for p in gp["pts"]], [p["M_obs"] for p in gp["pts"]], [p["M_gas"] * (1 + fst) for p in gp["pts"]], fst))
    return H


def host_d(h, f, m, reading, cap_pow=4, inf=False):
    a0k = Q.A0K[f]; r, Mo, Mb = h["r"], h["Mobs"], h["Mb"]
    Mbase = np.array([Q.glaw(GK * b / x ** 2, a0k) * x ** 2 / GK for b, x in zip(Mb, r)]) if reading == "i" else Mb.copy()
    N = Mo - Mbase; C = h["C1"] * (m ** cap_pow if not inf else np.inf); Mf = []; prev = 0.0
    for i in range(len(r)):
        prev = min(max(N[i], prev), prev + C[i]); Mf.append(prev)
    return np.log10(Mo / (Mbase + np.array(Mf))), N


def hot_gates(H, f, m, reading, names=None, cap_pow=4, inf=False):
    sel = lambda h: names is None or h["name"] in names
    o = {}
    x = np.concatenate([host_d(h, f, m, reading, cap_pow, inf)[0] for h in H["X"] if sel(h)])
    o["X_mean"] = float(x.mean()); o["X_rms"] = float(np.sqrt((x ** 2).mean())); o["G4"] = bool(abs(o["X_mean"]) <= 0.05 and o["X_rms"] <= 0.10)
    e = np.concatenate([host_d(h, f, m, reading, cap_pow, inf)[0] for h in H["EL"] if sel(h)])
    o["G3_D"] = float(e.mean()); o["G3"] = bool(abs(o["G3_D"]) <= 0.15)
    gm = {}
    for fst in (0.0, 1.0):
        gm[fst] = float(np.concatenate([host_d(h, f, m, reading, cap_pow, inf)[0] for h in H["GR"] if sel(h) and h["fst"] == fst]).mean())
    lo, hi = sorted(gm.values()); o["G_fst0"], o["G_fst1"] = gm[0.0], gm[1.0]; o["G5"] = bool(lo <= 0.05 and hi >= -0.05)
    return o


def low_edge(grid, ok):
    """smallest grid m such that ok at every grid m >= it; None if not ok at the top."""
    if not ok[-1]: return None
    k = len(ok) - 1
    while k > 0 and ok[k - 1]: k -= 1
    return float(grid[k])


def high_edge(grid, ok):
    """largest grid m such that ok at every grid m <= it; None if not ok at the bottom."""
    if not ok[0]: return None
    k = 0
    while k < len(ok) - 1 and ok[k + 1]: k += 1
    return float(grid[k])


def fmt(v): return "none" if v is None else f"{v:.3g}"


# ------------------------------------------------------------------ P6 helpers
ZETA3, ZETA5 = 1.2020569031595942, 1.0369277551433699
KB = 1.380649e-23; C_SI = 299792458.0; TCMB = 2.7255; TNU0 = (4 / 11) ** (1 / 3) * TCMB
def sig_thermal_kms(m_eV, z, xi=1.0):
    kT = KB * TNU0 * xi * (1 + z) / 1.602176634e-19                    # eV
    return math.sqrt(15 * ZETA5 / ZETA3 * kT ** 2 / 3) / m_eV * C_SI / 1e3
MPC = 3.0856775814913673e22
def m_abund(omega=0.1196, g=2.0, xi=1.0):
    n0 = 3 * ZETA3 / (4 * math.pi ** 2) * g * (KB * TNU0 * xi / (HBAR * C_SI)) ** 3           # m^-3
    rhoc_h2 = 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G_SI)                                      # kg/m^3
    return omega * rhoc_h2 / n0 * C_SI ** 2 / 1.602176634e-19                                  # eV
MAB = m_abund()
def lam_fs(m_eV, z, xi=1.0, OL=0.6847, h=0.674):
    k = 0.82 * math.sqrt(OL + (1 - OL) * (1 + z) ** 3) / (1 + z) ** 2 * (m_eV / xi) * h      # 1/Mpc
    return 2 * math.pi / k


if __name__ == "__main__":
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER)
    P_("PA5: a light fermion dark medium limited only by the Pauli ceiling. kappa = 1/2 and 5.41 FITTED; footings never pooled; POST HOC.")
    RES = dict(banner=BANNER, lane="PA5", note="kappa = 1/2 and 5.41 FITTED; a Path A result; adopts nothing", per_foot={})
    checks = {}
    # ---- P0
    c11 = coef(11.0); cT0 = coef(11.0, twin_T0=True)
    checks["C1"] = bool(abs(c11 / 8.005e-39 - 1) <= 1e-3); checks["T0_bites"] = bool(abs(cT0 / 8.005e-39 - 1) > 0.01)
    alts = {"g_f 4": 2.0, "g_f 1": 0.5, "fully degenerate (g_f 2)": F_DEG, "sigma = V_c / sqrt(3)": (2 / 3) ** 1.5}
    P_(f"P0 coefficient at 11 eV, g_f 2: {c11:.4e} kg m^-3 (m/s)^-3 (8.005e-39) -> C1 {'PASS' if checks['C1'] else 'FAIL'}; twin T0 (2 pi)^3: {cT0:.3e} -> {'BITES' if checks['T0_bites'] else 'DOES NOT BITE'}")
    for k, F in alts.items(): P_(f"   alternative {k}: rho_max x {F:.4f}; every m_f threshold x {F ** -0.25:.4f}")
    RES["P0"] = dict(coef_11eV=c11, twin_T0=cT0, alternatives={k: dict(F=F, m_shift=F ** -0.25) for k, F in alts.items()})
    # ---- KA2 MW-like
    rhoMW = float(rho_max_kpc(150.0, 11.0)); M30 = 4 / 3 * math.pi * 30.0 ** 3 * rhoMW
    rhoMW_t = coef(11.0) * (150e3) ** 2 / RHO_U; M30t = 4 / 3 * math.pi * 30.0 ** 3 * rhoMW_t
    fn = Q.expdisc(6e10, 3.2 * Q.rd_of(6e10))
    checks["KA2"] = bool(0.5 <= M30 / 6e10 <= 1.0); checks["MT2_bites"] = bool(not (0.5 <= M30t / 6e10 <= 1.0))
    P_(f"KA2 MW-like sigma 150 km/s, 11 eV: rho_max {rhoMW*RHO_U:.3e} kg/m^3 = {rhoMW:.3e} Msun/kpc^3; uniform inside 30 kpc {M30:.3e} Msun = {M30/6e10:.3f} M_b "
       f"({M30/fn(30.0):.3f} M_b(<30)) -> {'PASS' if checks['KA2'] else 'FAIL'}; MT2 (sigma^2): {M30t/6e10:.3e} M_b -> {'BITES' if checks['MT2_bites'] else 'DOES NOT BITE'}")
    RES["KA2"] = dict(rho_kg_m3=rhoMW * RHO_U, M30=M30, M30_over_Mb=M30 / 6e10, M30_over_Mb30=M30 / fn(30.0))
    pa3 = json.load(open(os.path.join(HERE, "..", "PA3_two_phase_day_one_gates", "pa3_p56.json")))
    for f in FEET:
        E = RES["per_foot"][f] = {}
        P_(f"\n===== [{f}] a0 {Q8.FOOT[f]:.5g} m/s^2")
        S = sparc_set(f); names_all = [it["name"] for it in S]
        hA = {n for n in names_all if half(n) == 0}
        # KA1
        r0 = pool(sparc_rows(S, f, [it["MU1"] * 0.0 for it in S])); ref = pa3["per_foot"][f]["P5"]["table"]["TF541"][0]
        ka1 = bool(abs(r0["rms"] - ref["rms"]) <= 1e-9 and abs(r0["mean"] - ref["mean"]) <= 1e-9)
        mt1 = pool(sparc_rows(S, f, [it["MU1"] * 11.0 ** 4 for it in S])); mt1b = bool(abs(mt1["rms"] - ref["rms"]) > 1e-3)
        checks[f"KA1_{f}"] = ka1; checks[f"MT1_bites_{f}"] = mt1b
        P_(f"KA1 m_f = 0: rms {r0['rms']:.6f} mean {r0['mean']:+.6f} U {r0['U']:.2f} vs PA3 f = 0 {ref['rms']:.6f} {ref['mean']:+.6f} -> {'PASS' if ka1 else 'FAIL'}; "
           f"MT1 (ceiling held at 11 eV) at m = 0: rms {mt1['rms']:.4f} -> {'BITES' if mt1b else 'DOES NOT BITE'}")
        # P1 SPARC
        E["P1"] = {}
        for prof in ("U", "D"):
            for gname, grid in (("graded", GRID), ("ext", EXT)):
                rows = sparc_scan(S, f, grid, prof)
                allp = [pool(r) for r in rows]
                hAp = [pool([rr for rr, it in zip(r, S) if it["name"] in hA]) for r in rows]
                hBp = [pool([rr for rr, it in zip(r, S) if it["name"] not in hA]) for r in rows]
                E["P1"][f"{prof}_{gname}"] = dict(m=list(map(float, grid)), all=allp, A=hAp, B=hBp,
                                                  m_high=high_edge(grid, [p["gate"] for p in allp]),
                                                  m_high_A=high_edge(grid, [p["gate"] for p in hAp]), m_high_B=high_edge(grid, [p["gate"] for p in hBp]))
            g = E["P1"][f"{prof}_graded"]; x = E["P1"][f"{prof}_ext"]
            P_(f"P1 SPARC profile {prof}: m_high graded {fmt(g['m_high'])} eV (ext grid {fmt(x['m_high'])}); halves A {fmt(g['m_high_A'])} / B {fmt(g['m_high_B'])}")
            for k in range(0, len(GRID), 10):
                p = g["all"][k]; P_(f"   m {GRID[k]:6.3f} | rms {p['rms']:.4f} | mean {p['mean']:+.4f} | U {p['U']:.2f} | {'P' if p['gate'] else 'F'}")
        # dSph
        dsok = [dsph_shift(f, m)[0] <= 0.05 for m in GRID]; dsokx = [dsph_shift(f, m)[0] <= 0.05 for m in EXT]
        dA = {n for n, _, _ in Q.DSPH if half(n) == 0}; dB = {n for n, _, _ in Q.DSPH if half(n) == 1}
        E["dSph"] = dict(m_high=high_edge(GRID, dsok), m_high_ext=high_edge(EXT, dsokx),
                         m_high_A=high_edge(GRID, [dsph_shift(f, m, dA)[0] <= 0.05 for m in GRID]),
                         m_high_B=high_edge(GRID, [dsph_shift(f, m, dB)[0] <= 0.05 for m in GRID]),
                         shift_at={str(m): dsph_shift(f, m)[0] for m in (3.0, 11.0, 30.0, 300.0)})
        P_(f"P1 dSphs: median shift at 3 / 11 / 30 / 300 eV: " + " / ".join(f"{v:.2e}" for v in E["dSph"]["shift_at"].values()) + f"; m_high graded {fmt(E['dSph']['m_high'])} (ext {fmt(E['dSph']['m_high_ext'])})")
        # P2 / P3 hot systems
        H = hot_hosts(f)
        nfree = {h["name"]: len(h["r"]) for h in H["X"]}
        E["free_numbers_per_cluster"] = nfree
        for reading in ("i", "ii"):
            R_ = E[f"hot_{reading}"] = {}
            for gname, grid in (("graded", GRID), ("ext", EXT)):
                gs = [hot_gates(H, f, m, reading) for m in grid]
                R_[gname] = dict(m=list(map(float, grid)), rows=gs, **{f"m_low_{k}": low_edge(grid, [g[k] for g in gs]) for k in ("G4", "G3", "G5")})
            inf = hot_gates(H, f, 1.0, reading, inf=True); R_["unlimited"] = inf
            g = R_["graded"]; x = R_["ext"]
            best = min(g["rows"], key=lambda o: o["X_rms"])
            R_["best_X_rms_graded"] = best["X_rms"]
            P_(f"P2/P3 reading ({reading}) {'law in hot systems' if reading == 'i' else 'no law in hot systems'}: m_low X-COP {fmt(g['m_low_G4'])} (ext {fmt(x['m_low_G4'])}); "
               f"ellipticals {fmt(g['m_low_G3'])} (ext {fmt(x['m_low_G3'])}); groups {fmt(g['m_low_G5'])} (ext {fmt(x['m_low_G5'])}); "
               f"unlimited ceiling: X-COP {inf['X_mean']:+.3f}/{inf['X_rms']:.3f} {'P' if inf['G4'] else 'F'}, G3 {inf['G3_D']:+.3f} {'P' if inf['G3'] else 'F'}, groups [{inf['G_fst1']:+.3f},{inf['G_fst0']:+.3f}] {'P' if inf['G5'] else 'F'}")
            for k in range(0, len(EXT), 5):
                o = x["rows"][k]; P_(f"   m {EXT[k]:8.3g} | X-COP {o['X_mean']:+.3f}/{o['X_rms']:.3f} {'P' if o['G4'] else 'F'} | G3 {o['G3_D']:+.3f} {'P' if o['G3'] else 'F'} | groups [{o['G_fst1']:+.3f},{o['G_fst0']:+.3f}] {'P' if o['G5'] else 'F'}")
        # KA3
        ok3 = True
        for h in H["X"]:
            d, N = host_d(h, f, 1.0, "ii", inf=True); run = 0.0
            for i in range(len(N)):
                if N[i] >= run: ok3 &= bool(abs(d[i]) <= 1e-12)
                run = max(run, N[i])
        checks[f"KA3_{f}"] = ok3
        mt3 = low_edge(EXT, [hot_gates(H, f, m, "i", cap_pow=2)["G4"] for m in EXT])
        checks[f"MT3_bites_{f}"] = bool(mt3 != E["hot_i"]["ext"]["m_low_G4"])
        P_(f"KA3 unlimited ceiling, reading (ii): d = 0 where N_i >= running max -> {'PASS' if ok3 else 'FAIL'}; MT3 (capacity ~ m^2): X-COP m_low ext {fmt(mt3)} vs {fmt(E['hot_i']['ext']['m_low_G4'])} -> {'BITES' if checks[f'MT3_bites_{f}'] else 'DOES NOT BITE'}")
        # C2: sigma alternative
        Sa = sparc_set(f, sigfac=1 / math.sqrt(3)); Ha = hot_hosts(f, sigfac=1 / math.sqrt(3))
        mhA = high_edge(EXT, [pool(r)["gate"] for r in sparc_scan(Sa, f, EXT, "U")])
        mlA = low_edge(EXT, [hot_gates(Ha, f, m, "ii")["G4"] for m in EXT])
        mh0 = E["P1"]["U_ext"]["m_high"]; ml0 = E["hot_ii"]["ext"]["m_low_G4"]; step = EXT[1] / EXT[0]; want = 1.5 ** 0.375
        okC2 = all(a is not None and b is not None and abs(math.log(a / b / want)) <= math.log(step) + 1e-9 for a, b in ((mhA, mh0), (mlA, ml0)))
        checks[f"C2_{f}"] = okC2
        E["C2"] = dict(m_high_alt=mhA, m_high=mh0, m_low_X_ii_alt=mlA, m_low_X_ii=ml0, expected_ratio=want, step=step)
        P_(f"C2 sigma = V_c/sqrt(3) (ext grid): SPARC m_high {fmt(mhA)} vs {fmt(mh0)}; X-COP (ii) m_low {fmt(mlA)} vs {fmt(ml0)}; expected ratio {want:.3f} within one step {step:.3f} -> {'PASS' if okC2 else 'FAIL'}")
        # ---- P4
        def word(mlow, mhigh, floor_ok, top_ok):
            if not floor_ok: return "NOT DECIDED (a hot gate fails with no ceiling)", None
            if mhigh is None: return "GALAXIES AND CLUSTERS PULL APART (galaxies tolerate no m_f in the grid)", None
            if mlow is None: return f"GALAXIES AND CLUSTERS PULL APART (gap at least {30.0 / mhigh:.3g})", 30.0 / mhigh
            if mlow <= mhigh: return f"A WINDOW EXISTS [{mlow:.3g}, {mhigh:.3g}] eV", None
            return f"GALAXIES AND CLUSTERS PULL APART (gap {mlow / mhigh:.3g})", mlow / mhigh
        P4 = E["P4"] = {}
        for reading in ("i", "ii"):
            for prof in ("U", "D"):
                hr = E[f"hot_{reading}"]; inf = hr["unlimited"]; floor_ok = inf["G4"] and inf["G3"] and inf["G5"]
                lows = [hr["graded"][f"m_low_{k}"] for k in ("G4", "G3", "G5")]
                mlow = None if any(v is None for v in lows) else max(lows)
                highs = [E["P1"][f"{prof}_graded"]["m_high"], E["dSph"]["m_high"]]
                mhigh = None if any(v is None for v in highs) else min(highs)
                w, gap = word(mlow, mhigh, floor_ok, True)
                P4[f"{reading}_{prof}"] = dict(m_low=mlow, m_high=mhigh, word=w, gap=gap, lows=lows, highs=highs)
                P_(f"P4 reading ({reading}) profile {prof}: m_low {fmt(mlow)} (X {fmt(lows[0])}, EL {fmt(lows[1])}, GR {fmt(lows[2])}); m_high {fmt(mhigh)} (SPARC {fmt(highs[0])}, dSph {fmt(highs[1])}) -> {w}")
        # held-out (primary: reading i, profile U)
        xA = {h["name"] for h in H["X"] if half(h["name"]) == 0}; eA = {h["name"] for h in H["EL"] if half(h["name"]) == 0}
        gA = {h["name"] for h in H["GR"] if half(h["name"]) == 0}
        def half_window(sel_hot, sparc_key, ds_names):
            gs = [hot_gates(H, f, m, "i", names=sel_hot) for m in GRID]
            lows = [low_edge(GRID, [g[k] for g in gs]) for k in ("G4", "G3", "G5")]
            mlow = None if any(v is None for v in lows) else max(lows)
            highs = [E["P1"]["U_graded"][sparc_key], high_edge(GRID, [dsph_shift(f, m, ds_names)[0] <= 0.05 for m in GRID])]
            mhigh = None if any(v is None for v in highs) else min(highs)
            return mlow, mhigh, gs
        allX = {h["name"] for h in H["X"]}; allE = {h["name"] for h in H["EL"]}; allG = {h["name"] for h in H["GR"]}
        selA = xA | eA | gA; selB = (allX - xA) | (allE - eA) | (allG - gA)
        lA, hA_, _ = half_window(selA, "m_high_A", dA); lB, hB_, gsB = half_window(selB, "m_high_B", dB)
        if lA is None or hA_ is None or lA > hA_:
            ho = "NOT EVALUABLE (half A has no window)"
        else:
            okB = []
            for k, m in enumerate(GRID):
                if lA <= m <= hA_:
                    g = gsB[k]; sp = E["P1"]["U_graded"]["B"][k]["gate"]; ds = dsph_shift(f, m, dB)[0] <= 0.05
                    okB.append(g["G4"] and g["G3"] and g["G5"] and sp and ds)
            ho = "HELD-OUT HOLDS" if any(okB) else "HELD-OUT FAILS"
        E["heldout"] = dict(A=dict(m_low=lA, m_high=hA_), B=dict(m_low=lB, m_high=hB_), word=ho,
                            halfA=dict(X=sorted(xA), EL=sorted(eA), GR=sorted(gA), dSph=sorted(dA), sparc_n=len(hA)))
        P_(f"P4 held-out: half A m_low {fmt(lA)} m_high {fmt(hA_)}; half B m_low {fmt(lB)} m_high {fmt(hB_)} -> {ho}  (half A X-COP {sorted(xA)})")
        # ---- P6
        p6 = {}
        mh = E["P1"]["U_graded"]["m_high"] or E["P1"]["U_ext"]["m_high"]
        cands = [("m_abund (one thermal species)", MAB, 1.0), ("galaxies' m_high (U)", mh, 1.0),
                 ("Delta N_eff 0.3 relic at fixed abundance (m_eq, xi 0.3^(1/4))", MAB / 0.3 ** 0.75, 0.3 ** 0.25)]
        wp = E["P4"]["i_U"]
        if wp["m_low"] is not None and wp["m_high"] is not None and wp["m_low"] <= wp["m_high"]:
            cands += [("window low edge", wp["m_low"], 1.0), ("window high edge", wp["m_high"], 1.0)]
        for lab, m, xi in cands:
            if m is None: continue
            row = {}
            for z in (10, 1089):
                s = sig_thermal_kms(m, z, xi); row[z] = dict(sigma_kms=s, lamJ=L.lamJ(z, s), lam_fs=lam_fs(m, z, xi))
            ratio = max(row[z]["lamJ"] for z in row) / L.JLINE
            p6[lab] = dict(m=m, xi=xi, rows=row, ratio=ratio, word="PASSES" if ratio <= 1 else f"FAILS BY {ratio:.3g}")
            P_(f"P6 {lab}: m {m:.3g} eV xi {xi:.3f}: z 10 sigma {row[10]['sigma_kms']:.3g} km/s lambda_J {row[10]['lamJ']:.3g} Mpc lambda_fs {row[10]['lam_fs']:.3g} Mpc; "
               f"z 1089 sigma {row[1089]['sigma_kms']:.3g} lambda_J {row[1089]['lamJ']:.3g} lambda_fs {row[1089]['lam_fs']:.3g}; line {L.JLINE:.3f} -> {p6[lab]['word']}")
        E["P6"] = p6
    RES["checks"] = checks; RES["all_checks_ok"] = bool(all(checks.values()))
    P_(f"\nchecks: {checks}\nall known answers pass and all twins bite: {RES['all_checks_ok']}")
    json.dump(RES, open(os.path.join(HERE, "pa5.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    open(os.path.join(HERE, "pa5.out"), "w").write("\n".join(OUT) + "\n")
