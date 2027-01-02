#!/usr/bin/env python3
"""RSV1: does a sound reading of the action on record at rest move ODF1's potential at 400 pc? (FROZEN_CRITERIA.md, 013539dfb3)

    python3 -I -B rsv1.py all                         checks, then every variant -> rsv1.out, rsv1_results.json
    RSV1_SAB=S1|S2|S3|S4 python3 -I -B rsv1.py checks  sabotage runs (known answers only) -> rsv1_checks_SABOTAGE_*.out

ODF1's solver is imported read-only. Units: kpc, km/s, Msun; Phi400 in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODFDIR = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
SAB = os.environ.get("RSV1_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []; T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


S = load("odf1_solver_ro", os.path.join(ODFDIR, "odf1_solver.py"))
PF = S.psr1()
R0, G, EPS, FOOT = S.R0, S.G, S.EPS, S.FOOT
A0 = S.A0
PC3 = 1e9
WA, WB = (301.8, 6.0), (312.9, 11.2)
LINE_A, LINE_B = WA[0] + 2 * WA[1], WB[0] + 2 * WB[1]
ZTOP = 0.04 if SAB == "S3" else 0.4
REF_ODF = {("mcm", "canonical"): 460.0, ("mcm", "alt"): 482.9, ("hmk", "canonical"): 376.1, ("hmk", "alt"): 397.7}
REF_N_MCM = 308.0

# ---------------------------------------------------------------- baryons
RHO_ROWS = {tag: rho for (lab, tag, rho) in S.baryon_rows()}


def rho_mcm(R, z):
    return PF.rho_stars_mcm(R, z) + PF.rho_gas(R, z)


def rho_high_mckee_glob():
    base = RHO_ROWS["R_APO_L_Val"]; s = 0.084 * PC3 / float(base(np.array([R0]), np.array([0.0]))[0])
    return lambda R, z: s * base(R, z)


def rho_layers(zthin=0.300, zthick=0.900, zhi=0.085, zh2=0.045):
    """McMillan 2017 with the layer thicknesses changed and surface densities kept (PSR1's constants)."""
    if SAB == "S4":
        zthin = 2 * zthin
    def rho(R, z):
        z = np.abs(z); Rs = np.maximum(R, 1e-6)
        thin = (PF.S0_THIN / (2 * zthin)) * np.exp(-z / zthin - R / PF.RD_THIN)
        thick = (PF.S0_THICK / (2 * zthick)) * np.exp(-z / zthick - R / PF.RD_THICK)
        rp = np.maximum(np.sqrt(R * R + (z / PF.Q_B) ** 2), 1e-7)
        bulge = PF.RHO0_B / (1 + rp / PF.R0_B) ** PF.ALPHA_B * np.exp(-(rp / PF.RCUT_B) ** 2)
        with np.errstate(over="ignore"):
            hi = (PF.S0_HI * np.exp(-4.0 / Rs - Rs / 7.0) / (4 * zhi)) / np.cosh(z / (2 * zhi)) ** 2
            h2 = (PF.S0_H2 * np.exp(-12.0 / Rs - Rs / 1.5) / (4 * zh2)) / np.cosh(z / (2 * zh2)) ** 2
        return thin + thick + bulge + hi + h2
    return rho


# ---------------------------------------------------------------- interpolating functions (signature mu(x, eps))
def mu_odf(x, eps=EPS):
    if SAB == "S1":
        return np.ones_like(x)
    return x / (1 + x) - eps * np.minimum(1.0, (x / 0.08) ** 2)


def mu_true(x, eps=EPS):                          # the reference law for known answers, never sabotaged
    return x / (1 + x) - EPS * np.minimum(1.0, (x / 0.08) ** 2)


def mu_exact(x, eps=EPS):                         # the action's form over the threshold, no taper
    return x / (1 + x) - EPS


def mu_eps0(x, eps=EPS):
    return x / (1 + x)


def mu_nfam(n):
    def mu(x, eps=EPS):
        return x / (1 + x ** n) ** (1.0 / n) - EPS * np.minimum(1.0, (x / 0.08) ** 2)
    return mu


def mu_ext(xe, along):
    """external-field bracket: mu of the total |g + e| (across: root sum of squares; along: sum)."""
    def mu(x, eps=EPS):
        xt = (x + xe) if along else np.sqrt(x * x + xe * xe)
        return mu_odf(xt)
    return mu


def nu_of(mu):
    def nu(y):
        y = np.maximum(np.asarray(y, float), 1e-300)
        if SAB == "S2":
            return np.ones_like(y)
        return S.invert_law(y, mu) / y
    return nu


def nu_rar(y):
    y = np.maximum(np.asarray(y, float), 1e-300)
    if SAB == "S2":
        return np.ones_like(y)
    return 1.0 / (1.0 - np.exp(-np.sqrt(y)))


# ---------------------------------------------------------------- solvers
GRIDS = {}


def grid(key):
    if key not in GRIDS:
        f, dl, rmax = key
        GRIDS[key] = S.SphGrid(f, dlam0=dl, r_max=rmax)
    return GRIDS[key]


def aqual(gr, M, a0, mu):
    if gr.f >= 2:                                   # D2: finer grids stop at 1e-5 (Phi400 moves far less than that)
        return S.solve(gr, M, a0, mu=mu, tol=1e-5, maxit=150)["P"]
    return S.solve(gr, M, a0, mu=mu)["P"]


def qumond(gr, M, a0, nu):
    ones = (np.ones_like(gr.Ar), np.ones(gr.nl), np.ones_like(gr.Al))
    lu = splu(gr.matrix(*ones))
    PN = lu.solve((4 * math.pi * G * M).ravel()).reshape(gr.nr, gr.nl)
    mr, mro, ml = gr.face_mag(PN)
    k = (nu(mr / a0), nu(mro / a0), nu(ml / a0))
    rhs = gr.flux_div(PN, *k)
    return lu.solve(rhs.ravel()).reshape(gr.nr, gr.nl)


def newton(gr, M):
    return S.solve(gr, M, None)["P"]


def phi400(gr, P, n=801, Rs=R0):
    F = S.Field(gr, P); zs = np.linspace(0.0, ZTOP, n)
    return float(np.trapz(-np.asarray(F(np.full_like(zs, Rs), zs)[1]), zs))


def run(rho, foot=None, form="aqual", mu=mu_odf, nu=None, gkey=(1, 0.002, 4000.0), n=801):
    gr = grid(gkey); M = gr.cell_mass(rho)
    if foot is None:
        P = newton(gr, M)
    elif form == "aqual":
        P = aqual(gr, M, A0[foot], mu)
    else:
        P = qumond(gr, M, A0[foot], nu)
    return phi400(gr, P, n=n)


# ---------------------------------------------------------------- known answers
def checks():
    ok = True
    def chk(good, msg):
        nonlocal ok
        ok &= bool(good); say(("PASS " if good else "FAIL ") + msg)
    base = (1, 0.002, 4000.0)
    # K4 (layers harness at McMillan's values)
    rng = np.random.default_rng(1); Rq = rng.uniform(0.01, 30, 2000); zq = rng.uniform(-5, 5, 2000)
    a, b = rho_layers()(Rq, zq), rho_mcm(Rq, zq)
    e4 = float(np.max(np.abs(a / b - 1)))
    chk(e4 <= 1e-12, f"K4 layer harness at McMillan's thicknesses vs PSR1 rho: max rel {e4:.1e} (line 1e-12)")
    # K2 Newton
    pN = run(rho_mcm); chk(abs(pN / REF_N_MCM - 1) <= 2e-3, f"K2 Newton McMillan Phi400 {pN:.2f} vs 308.0: {pN / REF_N_MCM - 1:+.4f} (line 2e-3)")
    # K1 base
    base_vals = {}
    for foot in FOOT:
        for case, rho in (("mcm", rho_mcm), ("hmk", rho_high_mckee_glob())):
            p = run(rho, foot); base_vals[(case, foot)] = p; ref = REF_ODF[(case, foot)]
            chk(abs(p / ref - 1) <= 2e-3, f"K1 {foot} {case} base Phi400 {p:.2f} vs {ref}: {p / ref - 1:+.4f} (line 2e-3)")
    # K4 second half: e = 0 and n = 1 reproduce base
    for foot in FOOT:
        p1 = run(rho_mcm, foot, mu=mu_ext(0.0, True)); p2 = run(rho_mcm, foot, mu=mu_nfam(1.0))
        r = max(abs(p1 / base_vals[("mcm", foot)] - 1), abs(p2 / base_vals[("mcm", foot)] - 1))
        chk(r <= 1e-9, f"K4 {foot} e = 0 and n = 1 harnesses vs base: max rel {r:.1e} (line 1e-9)")
    # K3 QUMOND: Plummer and Kuzmin
    gr = grid(base)
    for foot in FOOT:
        a0 = A0[foot]; nu = nu_of(mu_odf)
        P = qumond(gr, gr.cell_mass(S.plummer(1e10, 0.3)), a0, nu); F = S.Field(gr, P); errs = []
        for r in (1, 2, 5, 10, 20, 50):
            gR, gz = F(r * math.cos(0.3), r * math.sin(0.3)); g = math.hypot(gR.item(), gz.item())
            gN = S.plummer_gN(1e10, 0.3, r); gl = a0 * float(S.invert_law(gN / a0, mu_true))
            errs.append(abs(g / gl - 1))
        chk(max(errs) <= 0.01, f"K3 {foot} QUMOND Plummer 1e10, r 1-50 kpc: max |g/g_law - 1| {max(errs):.2e} (line 1e-2)")
        Mk, ak = 5e10, 3.0
        P = qumond(gr, gr.surface_mass(lambda R: Mk * ak / (2 * math.pi * (R * R + ak * ak) ** 1.5)), a0, nu); F = S.Field(gr, P)
        Rg, zg = np.meshgrid(np.linspace(2, 20, 19), np.array([0.3, 0.5, 1, 2, 3, 5]), indexing="ij")
        gR, gz = F(Rg, zg); d = np.sqrt(Rg ** 2 + (zg + ak) ** 2); gNm = G * Mk / d ** 2
        gm = a0 * S.invert_law(gNm / a0, lambda x, e=EPS: x / (1 + x) - e * np.minimum(1.0, (x / 0.08) ** 2))
        eR, ez = -gm * Rg / d, -gm * (zg + ak) / d
        em = float(np.max(np.abs(np.hypot(gR, gz) / gm - 1))); ea = float(np.max(np.abs(np.arctan2(gz, gR) - np.arctan2(ez, eR))))
        chk(em <= 0.02 and ea <= 0.02, f"K3 {foot} QUMOND thin Kuzmin disc, exact answer: |g| {em:.2e}, angle {ea:.2e} rad (line 2e-2)")
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if ok else 'SOME FAIL'}")
    return ok, base_vals, pN


# ---------------------------------------------------------------- variants
def variants():
    B = (1, 0.002, 4000.0)
    V = []   # (id, class, label, cases, kwargs-builder)
    def add(vid, cls, label, cases, **kw):
        V.append((vid, cls, label, cases, kw))
    both = ("mcm", "hmk")
    add("base", "A", "ODF1 as solved (AQUAL, mu = x/(1+x) - 0.003, f = 1, 4000 kpc)", both)
    add("N1", "A", "grid twice as fine (f = 2)", both, gkey=(2, 0.002, 4000.0))
    add("N2", "A", "first latitude step halved (8 pc at R0)", both, gkey=(1, 0.001, 4000.0))
    add("N3", "A", "outer radius 8000 kpc", both, gkey=(1, 0.002, 8000.0))
    add("N4", "A", "outer sphere at 150 kpc (threshold edge)", both, gkey=(1, 0.002, 150.0))
    add("N5", "A", "Phi400 read with 3201 points", both, n=3201)
    add("A2", "A", "the action's exact form x/(1+x) - eps, no taper (box of N4, D1)", both, mu=mu_exact, gkey=(1, 0.002, 150.0))
    add("B1", "D", "all layers thinner (0.25, 0.72, HI 0.06, H2 0.03)", ("mcm",), rho="B1")
    add("B2", "D", "all layers thicker (0.35, 1.08, HI 0.15, H2 0.08)", ("mcm",), rho="B2")
    add("B3", "D", "thin disc 0.25 alone", ("mcm",), rho="B3")
    add("B4", "D", "thin disc 0.35 alone", ("mcm",), rho="B4")
    for foot_e, lab in (("actual", "actual field 1.191e-12 m/s^2"), ("lit", "0.03 a0")):
        add(f"E1_{foot_e}", "D", f"external field across, {lab} (ESTIMATE)", both, ext=(foot_e, False))
        add(f"E2_{foot_e}", "D", f"external field along, {lab} (ESTIMATE, overestimate)", both, ext=(foot_e, True))
    add("C1", "A+D", "combined: N4 + external along 0.03 a0 (+ B2 on McMillan), f = 1", both, ext=("lit", True), gkey=(1, 0.002, 150.0), comb=True)
    add("C2", "A+D", "combined as C1, f = 2", both, ext=("lit", True), gkey=(2, 0.002, 150.0), comb=True)
    add("H1", "H", "QUMOND form, same mu (POSTULATED)", both, form="qumond", nu="odf")
    add("H2", "H", "eps = 0 (POSTULATED)", both, mu=mu_eps0)
    for n in (1.5, 2.0, 3.0, 5.0):
        add(f"H_n{n:g}", "H", f"mu = x/(1+x^n)^(1/n), n = {n:g} (n = 2: 'standard') (POSTULATED)", both, mu=mu_nfam(n))
    add("H_rar", "H", "McGaugh's RAR function, QUMOND form (POSTULATED)", both, form="qumond", nu="rar")
    return V


LAYERS = {"B1": dict(zthin=0.25, zthick=0.72, zhi=0.06, zh2=0.03), "B2": dict(zthin=0.35, zthick=1.08, zhi=0.15, zh2=0.08),
          "B3": dict(zthin=0.25), "B4": dict(zthin=0.35)}


def main():
    say(f"RSV1 full run; frozen page 013539dfb3; sabotage {SAB or 'none'}; lines: W-A 2 sigma <= {LINE_A:.1f}, W-B 2 sigma <= {LINE_B:.1f}")
    ok, base_vals, pN = checks()
    R = dict(K_ok=ok, newton_mcm=pN, rows=[], words={})
    hmk = rho_high_mckee_glob()
    for foot in FOOT:
        say(f"\n==================== {foot} (a0 = {S.A0_SI[foot]:.4e} m/s^2)")
        a0si = S.A0_SI[foot]
        for vid, cls, label, cases, kw in variants():
            for case in cases:
                t = time.time()
                rho = rho_mcm if case == "mcm" else hmk
                if kw.get("rho"):
                    rho = rho_layers(**LAYERS[kw["rho"]])
                if kw.get("comb") and case == "mcm":
                    rho = rho_layers(**LAYERS["B2"])
                mu = kw.get("mu", mu_odf)
                if kw.get("ext"):
                    which, along = kw["ext"]; xe = (1.191e-12 / a0si) if which == "actual" else 0.03
                    mu = mu_ext(xe, along)
                nu = None
                if kw.get("form") == "qumond":
                    nu = nu_rar if kw["nu"] == "rar" else nu_of(mu_odf)
                p = run(rho, foot, form=kw.get("form", "aqual"), mu=mu, nu=nu, gkey=kw.get("gkey", (1, 0.002, 4000.0)), n=kw.get("n", 801))
                d = p - base_vals[(case, foot)]
                inA, inB = p <= LINE_A, p <= LINE_B
                R["rows"].append(dict(foot=foot, id=vid, cls=cls, label=label, case=case, Phi400=p, delta=d,
                                      nA=(p - WA[0]) / WA[1], nB=(p - WB[0]) / WB[1], within=bool(inA or inB)))
                say(f"   {vid:9s} [{cls:3s}] {case}  Phi400 {p:7.1f}  Delta {d:+7.1f}  n W-A {(p - WA[0]) / WA[1]:+6.1f}  W-B {(p - WB[0]) / WB[1]:+5.1f}"
                    f"  {'WITHIN 2 sigma' if (inA or inB) else ''}   {label}  ({time.time() - t:.0f} s)")
        # n at which Phi400 reaches the W-A line (linear interpolation over the scan), information
        for case in ("mcm", "hmk"):
            pts = [(1.0, base_vals[(case, foot)])] + [(float(r["id"][3:]), r["Phi400"]) for r in R["rows"]
                                                     if r["foot"] == foot and r["case"] == case and r["id"].startswith("H_n")]
            pts.sort(); ncross = None
            for (n1, p1), (n2, p2) in zip(pts, pts[1:]):
                if p1 > LINE_A >= p2:
                    ncross = n1 + (p1 - LINE_A) * (n2 - n1) / (p1 - p2)
            R.setdefault("ncross", {})[f"{foot}|{case}"] = ncross
            say(f"   n-family: Phi400 reaches {LINE_A:.1f} at n ~ {ncross if ncross is None else round(ncross, 2)} ({case}, linear between scanned n)")
        sound = [r for r in R["rows"] if r["foot"] == foot and r["cls"] != "H"]
        soft = [r for r in sound if r["within"]]
        w = "NOT EVALUABLE" if not ok else ("SHAPE SOFT" if soft else "SHAPE ROBUST")
        low = min(sound, key=lambda r: r["Phi400"])
        mv = max((r for r in R["rows"] if r["foot"] == foot and r["id"] != "base"), key=lambda r: abs(r["delta"]))
        mvs = max((r for r in sound if r["id"] != "base"), key=lambda r: abs(r["delta"]))
        R["words"][foot] = dict(word=w, soft=[(r["id"], r["case"], r["Phi400"]) for r in soft], lowest_sound=low, biggest=mv, biggest_sound=mvs)
        say(f"   WORD {foot}: {w}; lowest sound Phi400 {low['Phi400']:.1f} ({low['id']}, {low['case']}); "
            f"biggest sound move {mvs['delta']:+.1f} ({mvs['id']}, {mvs['case']}); biggest of all {mv['delta']:+.1f} ({mv['id']}, {mv['case']})")
    say(f"\nrun time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "rsv1_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rsv1.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        checks()
        open(os.path.join(HERE, f"rsv1_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()
