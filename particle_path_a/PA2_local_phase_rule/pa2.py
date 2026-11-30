#!/usr/bin/env python3
# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA2 (CRITERIA.md, sha256 in CRITERIA_SHA256.txt): candidate R in the reverse phase order with a LOCAL phase rule.
The dark medium is condensed at r iff T_medium(r) = f_h m sigma(r)^2 < T_c(rho(r)) (ideal Bose gas), i.e. iff
m < m_*(r), m_*^4 = (2 pi)^(3/2) hbar^3 rho / (zeta(3/2) f_h^(3/2) sigma^3). Phases and grading are QX28's, imported
read-only (QX28's folder is not edited). Frozen reading A: rho = QX28's TF condensate density, sigma^2 = V_c^2/2 of the
condensed state. Readings B (rho = R rho_b) and V (host virial sigma) reported.
    nice -n 10 python3 pa2.py            -> pa2.json / pa2.out
kappa = 1/2 and 5.41 FITTED; footings never pooled. Units kpc, Msun, km/s (SI where marked). 1 thread."""
import os, sys, json, math, importlib.util, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np

BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
QX28 = os.path.join(REPO, "closure_2026_11_06", "QX28_superfluid_two_phase")
_argv = sys.argv; sys.argv = [os.path.join(QX28, "qx28.py")]
_s = importlib.util.spec_from_file_location("qx28_lib", os.path.join(QX28, "qx28.py"))
Q = importlib.util.module_from_spec(_s)
with contextlib.redirect_stdout(io.StringIO()): _s.loader.exec_module(Q)
sys.argv = _argv
Q28 = json.load(open(os.path.join(QX28, "qx28.json"))); Q28M = json.load(open(os.path.join(QX28, "qx28_MUTATE.json")))
FEET = ("canonical", "alt"); KMIN = {f: Q28["per_foot"][f]["K_min"] for f in FEET}
GK, R, MC = Q.GK, Q.R, Q.MC

# ------------------------------------------------------------------ constants (SI)
HBAR = 1.054571817e-34; KB = 1.380649e-23; ZETA = 2.612375348685488; EV = 1.78266192e-36   # kg per eV/c^2
MSUN, KPC = Q.MS, Q.KPC_M; RHO_U = MSUN / KPC ** 3                                         # Msun/kpc^3 -> kg/m^3
FH = 1.0
RHO_REF = Q.RHO_D0                                                                          # MT1 twin's reference density (Msun/kpc^3)
TWIN = False                                                                                # set by MT1


def mstar_eV(rho, sig, fh=FH, twin=False):
    """critical mass (eV): condensed iff m < m_*. rho Msun/kpc^3, sig km/s. 0 where rho <= 0."""
    rho = np.asarray(rho, float); sig = np.asarray(sig, float)
    reff = np.where(rho > 0, (RHO_REF ** 2 / np.where(rho > 0, rho, 1.0)) if twin else rho, 0.0) * RHO_U
    m4 = (2 * math.pi) ** 1.5 * HBAR ** 3 * reff / (ZETA * fh ** 1.5 * (sig * 1e3) ** 3)
    return np.where(rho > 0, m4 ** 0.25 / EV, 0.0)


def Tc_K(rho_SI, m_kg, twin=False):
    n = rho_SI / m_kg
    if twin:
        nref = RHO_REF * RHO_U / m_kg; n = nref ** 2 / n
    return 2 * math.pi * HBAR ** 2 / (m_kg * KB) * (n / ZETA) ** (2 / 3)


def Qm_SI(m_eV, fh=FH):                       # threshold phase-space density rho/sigma^3 (kg s^3 / m^6)
    m = m_eV * EV
    return ZETA * m ** 4 * fh ** 1.5 / ((2 * math.pi) ** 1.5 * HBAR ** 3)


def rho_tf(sol, x, rta):
    if sol is None or x > rta or x > sol["R_tf"]: return 0.0
    r, rh = sol["r"], sol["rho"]
    if x <= r[0]: return float(rh[0])
    return float(max(np.interp(math.log(x), np.log(r), rh), 0.0))


def rho_b(Mb_fn, x, rta):
    if x > rta: return 0.0
    e = 1e-3; dM = (Mb_fn(x * (1 + e)) - Mb_fn(x * (1 - e))) / (2 * e * x)
    return max(dM, 0.0) / (4 * math.pi * x * x)


PH = {f: Q.Phase(KMIN[f], MC) for f in FEET}


def rec(cls, host, Mbt, rta, sol, Mb_fn, x, Mb_x, lgobs, a0k, **extra):
    """one graded point: predictions in both phases and the three critical masses."""
    ph = Q.Phase(1.0, MC)
    Mx_c = Q.Mat(sol, x, rta) if sol is not None else 0.0
    Mp_c = ph.Mpred(True, Mb_x, Mx_c, x, a0k); Mp_n = Mb_x + R * Mb_fn(min(x, rta))
    sig = math.sqrt(0.5 * GK * Mp_c / x); Vf = (GK * Mbt * a0k) ** 0.25
    rA = rho_tf(sol, x, rta); rB = R * rho_b(Mb_fn, x, rta)
    return dict(cls=cls, host=host, Mbt=Mbt, x=x, r_ta=rta, R_tf=(sol["R_tf"] if sol is not None else 0.0),
                d_c=lgobs - math.log10(Mp_c), d_n=lgobs - math.log10(Mp_n), sigma=sig, Vf=Vf, rhoA=rA, rhoB=rB,
                mA=float(mstar_eV(rA, sig)), mB=float(mstar_eV(rB, sig)), mV=float(mstar_eV(rA, Vf / math.sqrt(2))),
                mT=float(mstar_eV(rA, sig, twin=True)), **extra)


def build(f):
    a0k = Q.A0K[f]; K = KMIN[f]; P = []
    for i, e in enumerate(Q.EL):
        Mt = e["Mbar"](1e9); rt = Q.r_ta(Mt); s = Q.solve_tf(e["Mbar"], R * Mt, K, rt)
        for m in (2, 4, 8):
            x = m * e["Re"]; P.append(rec("EL", f"EL{i}", Mt, rt, s, e["Mbar"], x, e["Mbar"](x), math.log10(e["Mtot"](x)), a0k))
    for nm, pts in Q.clusters.items():
        Ml, rl = pts[0]["Mb_last"]; host = Q.profile_core([p_["r_kpc"] for p_ in pts], [p_["M_b"] for p_ in pts], Ml, rl)
        rt = Q.r_ta(Ml); s = Q.solve_tf(host, R * Ml, K, rt)
        for p_ in pts:
            P.append(rec("X", nm, Ml, rt, s, host, p_["r_kpc"], p_["M_b"], math.log10(p_["M_obs"]), a0k))
    for fst in (0.0, 1.0):
        for j, gp in enumerate(Q.GR):
            Mbt = gp["g5"] * (1 + fst)
            host = Q.profile_core([q_["r_kpc"] for q_ in gp["pts"]], [q_["M_gas"] * (1 + fst) for q_ in gp["pts"]], Mbt, gp["R5"])
            rt = Q.r_ta(Mbt); s = Q.solve_tf(host, R * Mbt, K, rt)
            for q_ in gp["pts"]:
                P.append(rec("GR", f"GR{j}_f{fst:g}", Mbt, rt, s, host, q_["r_kpc"], q_["M_gas"] * (1 + fst), math.log10(q_["M_obs"]), a0k, fst=fst))
    for nm, Ms, a in Q.DSPH:
        host = (lambda M_, a_: (lambda x: M_ * x ** 3 / (x * x + a_ * a_) ** 1.5))(Ms, a)
        rt = Q.r_ta(Ms); s = Q.solve_tf(host, R * Ms, K, rt); Mb = host(a)
        lg_law = math.log10(Q.glaw(GK * Mb / a ** 2, a0k) * a ** 2 / GK)
        P.append(rec("DS", nm, Ms, rt, s, host, a, Mb, lg_law, a0k))          # d = log(law/Mpred) -> shift = -d
    cache = {}
    for p in Q.LE:
        Mb = p["Mb"] / MSUN; r = math.sqrt(Q.G_SI * p["Mb"] / p["gbar"]) / KPC; key = round(math.log10(Mb), 6)
        if key not in cache:
            fn = Q.expdisc(Mb, 3.2 * Q.rd_of(Mb)); rt = Q.r_ta(Mb); cache[key] = (fn, rt, Q.solve_tf(fn, R * Mb, K, rt))
        fn, rt, s = cache[key]
        gXc = Q.G_SI * Q.Mat(s, r, rt) * MSUN / (r * KPC) ** 2; gXn = Q.G_SI * R * fn(min(r, rt)) * MSUN / (r * KPC) ** 2
        gc = Q.glaw_SI(p["gbar"], a0k * Q.ACC) + gXc; gn = p["gbar"] + gXn
        sig = math.sqrt(0.5 * gc * r * KPC) / 1e3; Vf = (GK * Mb * a0k) ** 0.25
        rA = rho_tf(s, r, rt); rB = R * rho_b(fn, r, rt)
        P.append(dict(cls="LE", host=f"LE{key}", Mbt=Mb, x=r, r_ta=rt, R_tf=s["R_tf"], d_c=math.log10(p["gobs"] / gc), d_n=math.log10(p["gobs"] / gn),
                      sigma=sig, Vf=Vf, rhoA=rA, rhoB=rB, mA=float(mstar_eV(rA, sig)), mB=float(mstar_eV(rB, sig)),
                      mV=float(mstar_eV(rA, Vf / math.sqrt(2))), mT=float(mstar_eV(rA, sig, twin=True))))
    for nm, Mb, Ro in Q.G5SYS:
        fn = Q.expdisc(Mb, Ro); rt = Q.r_ta(Mb); s = Q.solve_tf(fn, R * Mb, K, rt)
        Mxc = Q.Mat(s, Ro, rt); Mp_c = PH[f].Mpred(True, fn(Ro), Mxc, Ro, a0k); sig = math.sqrt(0.5 * GK * Mp_c / Ro)
        rA = rho_tf(s, Ro, rt); rB = R * rho_b(fn, Ro, rt); Vf = (GK * Mb * a0k) ** 0.25
        P.append(dict(cls="C1", host=nm, Mbt=Mb, x=Ro, r_ta=rt, R_tf=s["R_tf"], c1_c=Mxc / Mb, c1_n=R * fn(min(Ro, rt)) / Mb, sigma=sig, Vf=Vf,
                      rhoA=rA, rhoB=rB, mA=float(mstar_eV(rA, sig)), mB=float(mstar_eV(rB, sig)), mV=float(mstar_eV(rA, Vf / math.sqrt(2))),
                      mT=float(mstar_eV(rA, sig, twin=True))))
    return P


# ------------------------------------------------------------------ SPARC (QX28 g1 logic, per-point phase)
def sparc_build(f):
    a0k = Q.A0K[f]; K = KMIN[f]; S = []
    for q, pt in zip(Q.GALS, Q.PARTS[f]):
        mt = q["meta"]; Mb = Q.sparc_Mb(q); rd = mt["Rdisk"] if mt["Rdisk"] > 0 else Q.rd_of(Mb); rt = Q.r_ta(Mb)
        fn = Q.expdisc(Mb, 3.2 * rd); s = Q.solve_tf(fn, R * Mb, K, rt, n=500)
        Mxc = np.array([Q.Mat(s, x, rt) for x in q["R"]]); Mxn = np.array([R * fn(min(x, rt)) for x in q["R"]])
        gc = np.array([Q.glaw(GK * fn(x) / x ** 2, a0k) for x in q["R"]]) + GK * Mxc / q["R"] ** 2
        sig = np.sqrt(0.5 * gc * q["R"]); Vf = (GK * Mb * a0k) ** 0.25
        rA = np.array([rho_tf(s, x, rt) for x in q["R"]]); rB = np.array([R * rho_b(fn, x, rt) for x in q["R"]])
        lU = np.log(Q.Q8.UPS); lN = np.log(Q.Q8.NODES)
        Tf = np.array([np.interp(lU, lN, pt["T"][:, j]) for j in range(pt["T"].shape[1])])
        S.append(dict(q=q, Tf=Tf, gXc=GK * Mxc / q["R"] ** 2 * Q.ACC, gXn=GK * Mxn / q["R"] ** 2 * Q.ACC, mA=mstar_eV(rA, sig), mB=mstar_eV(rB, sig),
                      mV=mstar_eV(rA, np.full_like(sig, Vf / math.sqrt(2))), mT=mstar_eV(rA, sig, twin=True), rA=rA, Mb=Mb, R=q["R"], r_ta=rt, R_tf=s["R_tf"], sig=sig))
    return S


def g1(S, f, cond_of):
    """cond_of(item) -> bool array per radius."""
    a0 = Q.Q8.FOOT[f]; rows = []
    for it in S:
        q = it["q"]; c = cond_of(it); GB = q["GB"]
        lc = np.log10(np.maximum(Q.Q8.nu(GB / a0) * GB + it["gXc"][:, None], 1e-300))
        ln = np.log10(np.maximum(GB + it["gXn"][:, None], 1e-300))
        lgl = np.where(c[:, None], lc, ln)
        rows.append(Q.Q8.fit_one(q, lgl + it["Tf"]))
    st = Q.Q8.pooled(rows); return dict(rms=st["rms"], U=st["U_median"], line=bool(Q.Q8.line(st)))


# ------------------------------------------------------------------ gates from a per-point layout
def gates(P, cond):
    d = np.array([((p["d_c"] if c else p["d_n"]) if "d_c" in p else np.nan) for p, c in zip(P, cond)], float)
    cls = np.array([p["cls"] for p in P]); o = {}
    e = d[cls == "EL"]; o["G3_D"] = float(e.mean()); o["G3"] = bool(abs(o["G3_D"]) <= 0.15)
    x = d[cls == "X"]; o["X_mean"] = float(x.mean()); o["X_rms"] = float(np.sqrt((x ** 2).mean())); o["G4"] = bool(abs(o["X_mean"]) <= 0.05 and o["X_rms"] <= 0.10)
    fs = np.array([p.get("fst", -1) for p in P])
    o["G_fst0"] = float(d[(cls == "GR") & (fs == 0)].mean()); o["G_fst1"] = float(d[(cls == "GR") & (fs == 1)].mean())
    lo, hi = sorted([o["G_fst0"], o["G_fst1"]]); o["G5"] = bool(lo <= 0.05 and hi >= -0.05)
    o["G7_median_shift"] = float(np.median(-d[cls == "DS"])); o["G7"] = bool(o["G7_median_shift"] <= 0.05)
    o["C2_raw"] = float(d[cls == "LE"].mean())
    c1 = [p["c1_c"] if c else p["c1_n"] for p, c in zip(P, cond) if p["cls"] == "C1"]; o["C1_max"] = float(max(c1)); o["C1"] = bool(o["C1_max"] <= 0.3)
    viol = dict(G3=abs(o["G3_D"]) - 0.15, G4=max(abs(o["X_mean"]) - 0.05, o["X_rms"] - 0.10), G5=max(lo - 0.05, -0.05 - hi))
    o["viol"] = {k: float(v) for k, v in viol.items()}
    for k in ("EL", "X", "GR", "LE", "DS"):
        cc = [c for p, c in zip(P, cond) if p["cls"] == k]; o[f"frac_cond_{k}"] = float(np.mean(cc))
    return o


def layout(P, m, key="mA"): return [m < p[key] for p in P]


def scan(P, key="mA", classes=("EL", "X", "GR")):
    v = np.unique([p[key] for p in P if p["cls"] in classes and p[key] > 0])
    edges = np.concatenate([[v[0] / 100], v, [v[-1] * 100]])
    out = []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]; m = math.sqrt(lo * hi)
        g = gates(P, layout(P, m, key)); out.append(dict(m_lo=float(lo), m_hi=float(hi), m=float(m), **{k: g[k] for k in ("G3", "G4", "G5", "G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1", "viol")}))
    return out


def windows(rows, need=("G3", "G4", "G5")):
    w = []; cur = None
    for r in rows:
        ok = all(r[k] for k in need)
        if ok and cur is None: cur = [r["m_lo"], r["m_hi"]]
        elif ok: cur[1] = r["m_hi"]
        elif cur is not None: w.append(cur); cur = None
    if cur is not None: w.append(cur)
    return w


# ------------------------------------------------------------------ KA3: QX28's own grade() through a Phase subclass
class LocalPhase(Q.Phase):
    def __init__(self, K, m, a0k): super().__init__(K, MC); self.m, self.a0k = m, a0k
    class H:
        def __init__(s, sol, fn, rta): s.sol, s.fn, s.rta = sol, fn, rta
        def __radd__(s, o): return o + 1
        def __bool__(s): return True
    def host(self, Mb_fn, Mbt, rta, n=900):
        s = Q.solve_tf(Mb_fn, self.Rf * Mbt, self.K, rta, n=n)
        return LocalPhase.H(s, Mb_fn, rta), (lambda x: Q.Mat(s, x, rta)), s
    def Mpred(self, c, Mb, Mx, x, a0k):
        Mc_ = Q.Phase.Mpred(self, True, Mb, Mx, x, a0k); sig = math.sqrt(0.5 * GK * Mc_ / x)
        if self.m < float(mstar_eV(rho_tf(c.sol, x, c.rta), sig)): return Mc_
        return Mb + self.Rf * c.fn(min(x, c.rta))


# ------------------------------------------------------------------ cosmic (P3)
OD, H0 = 0.1196, 65.0; hh = H0 / 100; OMD0 = OD / hh ** 2; RHOD0 = OD * 277.5; JLINE = 0.42 / hh   # QX28 G6 corner
def lamJ(z, cs):                                  # comoving Jeans length, Mpc (QX28 qx28_growth.py's formula)
    a = 1 / (1 + z); kJ = math.sqrt(1.5 * OMD0 * a ** -3) * H0 / cs; return 2 * math.pi * (1 + z) / kJ
def cs_K(z, K): return math.sqrt(3 * K) * RHOD0 * (1 + z) ** 3


if __name__ == "__main__":
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER)
    P_("PA2: candidate R, reverse phase order, local phase rule T_medium(r) < T_c(rho(r)). kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    P_(f"QX28 inputs: R {R:.4f}; M_c {MC:.4g}; K_min canonical {KMIN['canonical']:.4g}, alt {KMIN['alt']:.4g}; f_h {FH}")
    RES = dict(banner=BANNER, lane="PA2", note="kappa = 1/2 and 5.41 FITTED; a Path A result; adopts nothing", per_foot={})
    # KA4: helium
    mHe = 6.6465e-27; TcHe = Tc_K(145.0, mHe); TcHeT = Tc_K(145.0, mHe, twin=True)
    lam = math.sqrt(2 * math.pi * HBAR ** 2 / (mHe * KB * TcHe)); nl3 = 145.0 / mHe * lam ** 3
    ka4 = bool(abs(TcHe - 3.13) <= 0.01 and abs(nl3 / ZETA - 1) <= 1e-12)
    P_(f"KA4 helium-4 ideal T_c {TcHe:.4f} K (3.13); n lambda^3 / zeta at T_c - 1 = {nl3/ZETA-1:.1e} -> {'PASS' if ka4 else 'FAIL'}; MT1 twin T_c {TcHeT:.3e} K -> {'BITES' if abs(TcHeT-3.13) > 0.01 else 'DOES NOT BITE'}")
    RES["KA4"] = dict(Tc_He=TcHe, nl3_over_zeta=nl3 / ZETA, ok=ka4, MT1_Tc_He=TcHeT)
    # KA6: G6a
    ka6 = {}
    for f in FEET:
        lj = {z: lamJ(z, cs_K(z, KMIN[f])) for z in (3, 10, 100, 1089)}; ka6[f] = lj
    ref6 = dict(canonical={10: 4.31, 100: 1.1e3, 1089: 4.21e5}, alt={10: 3.42, 100: 874, 1089: 3.34e5})
    ok6 = all(abs(ka6[f][z] / ref6[f][z] - 1) <= 0.01 * (5 if z == 100 and f == "canonical" else 1) for f in FEET for z in (10, 100, 1089))
    P_("KA6 G6a lambda_J z 10 / 100 / 1089: " + "; ".join(f"{f} {ka6[f][10]:.3g} / {ka6[f][100]:.3g} / {ka6[f][1089]:.3g} Mpc" for f in FEET) + f" -> {'PASS' if ok6 else 'FAIL'} (canonical z 100 printed to 2 digits, 1.1e3)")
    RES["KA6"] = dict(lambda_J=ka6, ok=ok6)
    allok = ka4 and ok6
    for f in FEET:
        a0k = Q.A0K[f]; E = RES["per_foot"][f] = {}
        P_(f"\n===== [{f}] a0 {Q.Q8.FOOT[f]:.5g} m/s^2, K_min {KMIN[f]:.4g}")
        Pt = build(f); S = sparc_build(f)
        # KA1 host threshold
        cth = [p["Mbt"] <= MC * (1 + 1e-9) for p in Pt]; g = gates(Pt, cth); c2 = g["C2_raw"] - Q.BASE[f][0]
        s1 = g1(S, f, lambda it: np.full(len(it["R"]), it["Mb"] <= MC * (1 + 1e-9)))
        refA = dict(canonical=dict(G3_D=-0.1614, X_mean=0.1204, X_rms=0.1393, G_fst1=0.1292, G_fst0=0.4303, C2=-0.0490, rms=0.0591, U=0.58),
                    alt=dict(G3_D=-0.1721, X_mean=0.1204, X_rms=0.1393, G_fst1=0.1292, G_fst0=0.4303, C2=-0.0486, rms=0.0621, U=0.51))[f]
        dif = dict(G3_D=g["G3_D"] - refA["G3_D"], X_mean=g["X_mean"] - refA["X_mean"], X_rms=g["X_rms"] - refA["X_rms"], G_fst1=g["G_fst1"] - refA["G_fst1"], G_fst0=g["G_fst0"] - refA["G_fst0"], C2=c2 - refA["C2"])
        ka1 = bool(max(abs(v) for v in dif.values()) <= 5e-4 and abs(s1["rms"] - refA["rms"]) <= 1e-4 and abs(s1["U"] - refA["U"]) < 0.005)
        P_(f"KA1 QX28 threshold: G3 {g['G3_D']:+.4f} X-COP {g['X_mean']:+.4f}/{g['X_rms']:.4f} groups [{g['G_fst1']:+.4f},{g['G_fst0']:+.4f}] C2 {c2:+.4f} G1 {s1['rms']:.4f}@{s1['U']:.2f}; max |diff| {max(abs(v) for v in dif.values()):.1e} -> {'PASS' if ka1 else 'FAIL'}")
        # KA2 all condensed, KA5 all normal (QX28 M1 / M2)
        M1, M2 = Q28M["M1"][f], Q28M["M2"][f]
        gA = gates(Pt, [True] * len(Pt)); sA = g1(S, f, lambda it: np.ones(len(it["R"]), bool))
        ka2 = bool(all(abs(gA[k] - M1[k]) <= 1e-3 for k in ("G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1")) and abs(gA["C2_raw"] - Q.BASE[f][0] - M1["C2_shift"]) <= 1e-3 and abs(sA["rms"] - M1["rms"]) <= 1e-3)
        gN = gates(Pt, [False] * len(Pt)); sN = g1(S, f, lambda it: np.zeros(len(it["R"]), bool))
        ka5 = bool(abs(gN["G3_D"] - M2["G3_D"]) <= 1e-3 and abs(gN["C2_raw"] - Q.BASE[f][0] - M2["C2_shift"]) <= 1e-3 and abs(sN["rms"] - M2["rms"]) <= 1e-3)
        P_(f"KA2 all condensed: G3 {gA['G3_D']:+.4f} (M1 {M1['G3_D']:+.4f}) X-COP {gA['X_mean']:+.4f}/{gA['X_rms']:.4f} (M1 {M1['X_mean']:+.4f}/{M1['X_rms']:.4f}) groups [{gA['G_fst1']:+.4f},{gA['G_fst0']:+.4f}] {'P' if gA['G5'] else 'F'} G1 {sA['rms']:.4f} -> {'PASS' if ka2 else 'FAIL'}")
        P_(f"KA5 all normal: G3 {gN['G3_D']:+.4f} (M2 {M2['G3_D']:+.4f}) C2 {gN['C2_raw']-Q.BASE[f][0]:+.4f} (M2 {M2['C2_shift']:+.4f}) G1 {sN['rms']:.4f} (M2 {M2['rms']:.4f}) -> {'PASS' if ka5 else 'FAIL'}")
        E["KA1"] = dict(gates=g, C2=c2, G1=s1, diffs=dif, ok=ka1); E["KA2"] = dict(gates=gA, G1=sA, ok=ka2); E["KA5"] = dict(gates=gN, G1=sN, ok=ka5)
        allok &= ka1 and ka2 and ka5
        # critical-mass summary per class
        for key, lab in (("mA", "A (graded)"), ("mB", "B"), ("mV", "V")):
            row = []
            for k in ("EL", "X", "GR", "LE", "DS", "C1"):
                v = np.array([p[key] for p in Pt if p["cls"] == k]); row.append(f"{k} [{v.min():.3g}, {np.median(v):.3g}, {v.max():.3g}] zero {int((v<=0).sum())}/{len(v)}")
            sv = np.concatenate([it[key] for it in S]); row.append(f"SPARC [{sv.min():.3g}, {np.median(sv):.3g}, {sv.max():.3g}] zero {int((sv<=0).sum())}/{len(sv)}")
            P_(f"m_* (eV) reading {lab} [min, median, max]: " + "; ".join(row))
        E["mstar_summary"] = {key: {k: [float(np.min([p[key] for p in Pt if p["cls"] == k])), float(np.max([p[key] for p in Pt if p["cls"] == k]))] for k in ("EL", "X", "GR", "LE", "DS", "C1")} for key in ("mA", "mB", "mV")}
        for key in ("mA", "mB", "mV"):
            E["mstar_summary"][key]["SPARC_min"] = float(np.concatenate([it[key] for it in S]).min())
        # P1 exact scan
        for key in ("mA", "mB", "mV", "mT"):
            rows = scan(Pt, key); w = windows(rows)
            per = {gk: windows(rows, (gk,)) for gk in ("G3", "G4", "G5")}
            pairs = {"G3+G4": windows(rows, ("G3", "G4")), "G3+G5": windows(rows, ("G3", "G5")), "G4+G5": windows(rows, ("G4", "G5"))}
            best = min(rows, key=lambda r: (sum(not r[k] for k in ("G3", "G4", "G5")), max(max(v, 0) for v in r["viol"].values())))
            E[f"P1_{key}"] = dict(windows=w, per_gate=per, pairs=pairs, best=best, n_intervals=len(rows), rows=rows if key == "mA" else None)
            tag = {"mA": "A (graded)", "mB": "B (reported)", "mV": "V (reported)", "mT": "MT1 twin T_c ~ rho^-2/3"}[key]
            fmt = lambda ws: "none" if not ws else ", ".join(f"[{a:.4g}, {b:.4g})" for a, b in ws)
            P_(f"P1 reading {tag}: window (all three) {fmt(w)} eV")
            P_(f"    alone: G3 {fmt(per['G3'])}; G4 {fmt(per['G4'])}; G5 {fmt(per['G5'])}")
            P_(f"    pairs: G3+G4 {fmt(pairs['G3+G4'])}; G3+G5 {fmt(pairs['G3+G5'])}; G4+G5 {fmt(pairs['G4+G5'])}")
            P_(f"    best interval m [{best['m_lo']:.4g}, {best['m_hi']:.4g}): G3 {best['G3_D']:+.3f} {'P' if best['G3'] else 'F'} | X-COP {best['X_mean']:+.3f}/{best['X_rms']:.3f} {'P' if best['G4'] else 'F'} | groups [{best['G_fst1']:+.3f},{best['G_fst0']:+.3f}] {'P' if best['G5'] else 'F'}")
        wA = E["P1_mA"]["windows"]; p1 = bool(wA)
        E["P1_word"] = "PASSES" if p1 else "FAILS"
        if p1:
            mlist = []
            for a, b in wA: mlist += [a * 1.0001, math.sqrt(a * b), b / 1.0001]
        else:
            bb = E["P1_mA"]["best"]; mlist = [bb["m_lo"] * 1.0001 if bb["m_lo"] > 0 else bb["m"], bb["m"], bb["m_hi"] / 1.0001]
        E["P2_m"] = mlist
        # P2 at the window (or diagnostic) m values
        sminA = float(np.concatenate([it["mA"] for it in S]).min())
        p2 = []
        for m in mlist:
            g = gates(Pt, layout(Pt, m)); s = g1(S, f, lambda it: m < it["mA"]); c2 = g["C2_raw"] - Q.BASE[f][0]
            nsp = sum(int((m >= it["mA"]).sum()) for it in S); ntot = sum(len(it["mA"]) for it in S)
            p2.append(dict(m=m, SPARC_points_normal=nsp, SPARC_points=ntot, all_condensed=bool(nsp == 0), G1=s, C2=c2, C2_ok=bool(abs(c2) <= 0.05),
                           G7=g["G7_median_shift"], G7_ok=g["G7"], C1_max=g["C1_max"], fracs={k: g[f"frac_cond_{k}"] for k in ("EL", "X", "GR", "LE", "DS")}))
            P_(f"P2 at m {m:.4g} eV: SPARC normal points {nsp}/{ntot} (min SPARC m_* {sminA:.4g}); G1 rms {s['rms']:.4f}@{s['U']:.2f} {'P' if s['line'] else 'F'}; "
               f"KiDS C2 {c2:+.3f} {'P' if abs(c2) <= 0.05 else 'F'} (cond frac {g['frac_cond_LE']:.2f}); dSph G7 {g['G7_median_shift']:+.4f} {'P' if g['G7'] else 'F'}; C1 max {g['C1_max']:.3f} (reported)")
        E["P2"] = p2
        a_ok = all(r["all_condensed"] and r["G1"]["line"] for r in p2); b_ok = all(r["C2_ok"] and r["G7_ok"] for r in p2)
        E["P2a_word"] = ("PASSES" if a_ok else "FAILS") if p1 else "NOT EVALUABLE (no P1 layout)"
        E["P2b_word"] = ("PASSES" if b_ok else "FAILS") if p1 else "NOT EVALUABLE (no P1 layout)"
        E["P2_diag"] = dict(a=a_ok, b=b_ok)
        # P2 on the whole m axis (log grid)
        grid = np.geomspace(1e-4, 1e4, 161); gr = []
        for m in grid:
            g = gates(Pt, layout(Pt, m)); nsp = sum(int((m >= it["mA"]).sum()) for it in S)
            gr.append(dict(m=float(m), G3=g["G3"], G4=g["G4"], G5=g["G5"], G3_D=g["G3_D"], X_mean=g["X_mean"], X_rms=g["X_rms"], G_fst0=g["G_fst0"], G_fst1=g["G_fst1"],
                           C2=g["C2_raw"] - Q.BASE[f][0], G7=g["G7_median_shift"], SPARC_normal=nsp, fracs={k: g[f"frac_cond_{k}"] for k in ("EL", "X", "GR", "LE", "DS")}))
        E["grid"] = gr
        P_("grid (every 0.5 dex): m eV | G3 D | X-COP mean/rms | groups [f1,f0] | KiDS C2 | G7 | SPARC normal pts | cond frac EL/X/GR/LE")
        for r in gr[::10]:
            P_(f"   {r['m']:.3g} | {r['G3_D']:+.3f} | {r['X_mean']:+.3f}/{r['X_rms']:.3f} | [{r['G_fst1']:+.3f},{r['G_fst0']:+.3f}] | {r['C2']:+.3f} | {r['G7']:+.4f} | {r['SPARC_normal']} | "
               f"{r['fracs']['EL']:.2f}/{r['fracs']['X']:.2f}/{r['fracs']['GR']:.2f}/{r['fracs']['LE']:.2f}")
        # KiDS: points with no condensate at any m (beyond R_TF)
        le = [p for p in Pt if p["cls"] == "LE"]; nz = sum(p["mA"] <= 0 for p in le)
        P_(f"KiDS lens points with rho_TF = 0 (beyond R_TF, normal at every m under A): {nz}/{len(le)}; radii {min(p['x'] for p in le):.0f}-{max(p['x'] for p in le):.0f} kpc")
        E["KiDS_no_condensate"] = [int(nz), len(le)]
        # KA3: QX28's own grade() through the subclass
        ka3 = []
        for m in mlist:
            o = Q.grade(LocalPhase(KMIN[f], m, a0k), a0k); g = gates(Pt, layout(Pt, m))
            dd = max(abs(o[k] - g[k]) for k in ("G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1", "G7_median_shift"))
            ka3.append(dict(m=m, maxdiff=float(dd)))
        ok3 = all(r["maxdiff"] <= 1e-9 for r in ka3); E["KA3"] = dict(rows=ka3, ok=ok3); allok &= ok3
        P_(f"KA3 QX28 grade() via the Phase subclass vs per-point aggregation: max diff {max(r['maxdiff'] for r in ka3):.1e} -> {'PASS' if ok3 else 'FAIL'}")
        # MT1 layout difference; MT3
        m0 = mlist[1]; diffpts = sum((m0 < p["mA"]) != (m0 < p["mT"]) for p in Pt if p["cls"] in ("EL", "X", "GR"))
        E["MT1"] = dict(m=m0, points_changed=int(diffpts), bites=bool(diffpts > 0 and abs(TcHeT - 3.13) > 0.01))
        E["MT3"] = dict(gates={k: gA[k] for k in ("G3", "G4", "G5")}, bites=bool(not (gA["G3"] and gA["G4"] and gA["G5"])))
        P_(f"MT1 (T_c ~ rho^-2/3): {diffpts} hot-side points change phase at m {m0:.4g} -> {'BITES' if E['MT1']['bites'] else 'DOES NOT BITE'}; "
           f"MT3 (no heating = all condensed): G3 {gA['G3']} G4 {gA['G4']} G5 {gA['G5']} -> {'BITES' if E['MT3']['bites'] else 'DOES NOT BITE'}")
        # P3
        Qm = Qm_SI(m0); condQ = [p["rhoA"] * RHO_U / (p["sigma"] * 1e3) ** 3 for p in Pt if p["cls"] in ("EL", "X", "GR", "LE", "DS") and m0 < p["mA"]]
        condQ += [float(it["rA"][k] * RHO_U / (it["sig"][k] * 1e3) ** 3) for it in S for k in range(len(it["R"])) if m0 < it["mA"][k]]
        Qneed = max(condQ) if condQ else float("nan")
        cosm = {}
        for z in (0, 10, 100, 1089):
            rho_c = RHOD0 * (1 + z) ** 3 * RHO_U
            smax = (rho_c / Qm) ** (1 / 3) / 1e3; sneed = (rho_c / Qneed) ** (1 / 3) / 1e3 if condQ else float("nan")
            cosm[z] = dict(sigma_max_condensed_kms=smax, sigma_max_liouville_kms=sneed, lamJ_thermal_at_smax=lamJ(z, smax), lamJ_thermal_at_sneed=lamJ(z, sneed) if condQ else None,
                           lamJ_K=lamJ(z, cs_K(z, KMIN[f])), Q_cosmic_at_smax=rho_c / (smax * 1e3) ** 3)
        inv = abs(cosm[1089]["Q_cosmic_at_smax"] / cosm[0]["Q_cosmic_at_smax"] - 1)
        twinfac = (1090.0) ** 1.5                                   # sigma ~ a^-1/2 if T ~ a^-1: Q ~ a^-3 / a^-3/2 = a^-3/2
        p3b = all(cosm[z]["lamJ_K"] <= JLINE for z in (10, 100, 1089))
        E["P3"] = dict(m=m0, Q_m=Qm, Q_needed_max_condensed=Qneed, cosmic=cosm, Q_invariance_rel=inv, MT2_factor=twinfac, MT2_bites=bool(twinfac > 1.01),
                       P3a_word="PASSES, with the choice Q_prim (the dark medium's primordial specific entropy)",
                       P3b_word="PASSES" if p3b else "FAILS (G6a: comoving Jeans length <= 0.42/h Mpc at z 10, 100, 1089 with the galaxies' condensed EOS P = K_min rho^3)")
        P_(f"P3 at m {m0:.4g} eV: Q_m {Qm:.3e} kg s^3 m^-6; largest Q among condensed points (Q_prim must be >= this) {Qneed:.3e}; Q invariance |dQ/Q| z 1089 -> 0 = {inv:.1e}; MT2 (T ~ a^-1) factor {twinfac:.3g} -> BITES")
        for z in (0, 10, 100, 1089):
            c = cosm[z]
            P_(f"   z {z}: sigma_cosmic must be < {c['sigma_max_condensed_kms']:.3g} km/s (condensed) and <= {c['sigma_max_liouville_kms']:.3g} (Liouville); thermal lambda_J at those "
               f"{c['lamJ_thermal_at_smax']:.3g} / {c['lamJ_thermal_at_sneed']:.3g} Mpc; with K_min EOS lambda_J {c['lamJ_K']:.3g} Mpc (line {JLINE:.3f})")
        P_(f"P3a {E['P3']['P3a_word']}; P3b {E['P3']['P3b_word']}")
        # P4 phase boundary per host at m0
        hosts = {}
        for p in Pt:
            if p["cls"] in ("EL", "X", "GR"): hosts.setdefault(p["host"], []).append(p)
        p4 = []
        rta_ref = Q.r_ta(10 ** 10.825); vstar = dict(canonical=668.5, alt=807.9)[f]
        for h, ps in hosts.items():
            cc = [m0 < p["mA"] for p in sorted(ps, key=lambda p: p["x"])]; xs = sorted(p["x"] for p in ps)
            rb = max([x for x, c in zip(xs, cc) if c], default=0.0)
            mono = all(not (cc[i + 1] and not cc[i]) for i in range(len(cc) - 1))
            p4.append(dict(host=h, cls=ps[0]["cls"], Mbt=ps[0]["Mbt"], Vf=ps[0]["Vf"], faster_than_vstar=bool(ps[0]["Vf"] > vstar), n=len(ps), n_cond=int(sum(cc)),
                           r_b_last_condensed=rb, r_ta=ps[0]["r_ta"], R3_scaled=99.0 * ps[0]["r_ta"] / rta_ref, core_condensed_envelope_normal=bool(mono), R_tf=ps[0]["R_tf"]))
        E["P4"] = p4
        P_(f"P4 at m {m0:.4g} eV (v* {vstar} km/s; R_3 scaled as 99 kpc x r_ta/r_ta(10^10.825)):")
        for r in p4:
            if r["cls"] == "GR" and not r["host"].endswith("f0"): continue
            P_(f"   {r['host']:>10s} M_b {r['Mbt']:.3g} V_f {r['Vf']:.0f} {'>v*' if r['faster_than_vstar'] else '<v*'} | condensed {r['n_cond']}/{r['n']} pts, last condensed r {r['r_b_last_condensed']:.0f} kpc, "
               f"R_TF {r['R_tf']:.0f}, R_3(scaled) {r['R3_scaled']:.0f}, r_ta {r['r_ta']:.0f} | core-in/envelope-out {r['core_condensed_envelope_normal']}")
        E["P1_lane_word"] = "ONE MASS FITS ALL THREE" if p1 else "NO SINGLE MASS"
        P_(f"[{f}] P1 {E['P1_word']} -> lane word {E['P1_lane_word']}; P2a {E['P2a_word']}; P2b {E['P2b_word']}; P3a {E['P3']['P3a_word']}; P3b {E['P3']['P3b_word']}")
    RES["known_answers_all_pass"] = bool(allok)
    P_(f"\nknown answers all pass: {allok}")
    json.dump(RES, open(os.path.join(HERE, "pa2.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "pa2.out"), "w").write("\n".join(OUT) + "\n")
