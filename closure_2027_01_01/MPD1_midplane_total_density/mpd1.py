#!/usr/bin/env python3
"""MPD1: total mass density in the Galactic midplane at the Sun for ODF1's flattened cold shape and the rivals, against
published measurements (FROZEN_CRITERIA.md, 0597d36ca9).

    python3 -I -B mpd1.py all            full run: models, checks, scores, words -> mpd1.out, mpd1_results.json
    MPD1_SAB=S1|S2|S3 python3 -I -B mpd1.py checks     sabotage runs (known answers only, grid f = 1)
    MPD1_LEVELS=1,2  grid levels (default 1,2)

Units inside: kpc, km/s, Msun; densities printed in Msun/pc^3, surface densities in Msun/pc^2, potentials in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODFDIR = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
PSR = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
DPS = os.path.join(ROOT, "closure_2026_12_08", "DPS1_donlon2025_new_pulsars_g16")
SAB = os.environ.get("MPD1_SAB", "")
LEVELS = [int(x) for x in os.environ.get("MPD1_LEVELS", "1,2").split(",")]
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


sys.path.insert(0, ODFDIR)
S = load("odf1_solver", os.path.join(ODFDIR, "odf1_solver.py"))
TB = load("odf1_table", os.path.join(ODFDIR, "odf1_table.py"))
EV = load("psr1_eval", os.path.join(PSR, "psr1_eval.py"))

G = S.G; ACC = S.ACC; R0 = S.R0; FOUR_PI_G = 4 * math.pi * G
FOOT = ("canonical", "alt")
ODF_ROWS = [("mcmillan2017", "mcm"), ("low", "R_Lian_F_Lia"), ("middle1", "R_Lian_F_Val"), ("middle2", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
LABEL = {t: l for l, t in ODF_ROWS}
CENSUS = [t for _, t in ODF_ROWS[1:]]
MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
RHO = {tag: rho for (lab, tag, rho) in S.baryon_rows()}
PC3 = 1e9; PC2 = 1e6

# ------------------------------------------------------------------ measurements (FROZEN_CRITERIA.md section 3)
MEAS = [  # id, team, value, sigma_up (model above), sigma_down (model below), label
    ("M1", "HF2000", 0.102, 0.010, 0.010, "Holmberg & Flynn 2000"),
    ("M2", "WM2019", 0.119, 0.015, 0.012, "Widmark & Monari 2019 S1"),
    ("M3", "Schutz2018", 0.126, math.hypot(0.006, 0.012), math.hypot(0.006, 0.015), "Schutz+2018 A"),
    ("M4", "Schutz2018", 0.107, math.hypot(0.007, 0.012), math.hypot(0.007, 0.011), "Schutz+2018 F"),
    ("M5", "Schutz2018", 0.089, math.hypot(0.007, 0.010), math.hypot(0.006, 0.004), "Schutz+2018 early G"),
    ("M6", "Buch2019", 0.104, math.hypot(0.007, 0.010), math.hypot(0.007, 0.010), "Buch+2019 A"),
    ("M7", "Buch2019", 0.128, math.hypot(0.007, 0.008), math.hypot(0.007, 0.008), "Buch+2019 F"),
    ("M8", "Buch2019", 0.098, math.hypot(0.007, 0.010), math.hypot(0.007, 0.009), "Buch+2019 G"),
]
M9 = ("M9", "Widmark2021", 301.8, 6.0, 6.0, "Widmark+2021 Phi(400 pc)")
INFO_MEAS = [("Khoperskov+2026 C.2 sol. 1", 0.105), ("Khoperskov+2026 C.2 sol. 2", 0.113), ("McKee+2015 all matter (census + DM)", 0.097)]
CENSUSES = {"C-own": None, "C-McKee": (0.084, 0.006), "C-HF": (0.095, 0.010)}
DD_LIMIT = {0.020: 4.13, 0.050: 4.56, 0.100: 5.59}      # Widmark+2021 sec. 6, 95 %, Msun/pc^2 by h (kpc)


# ------------------------------------------------------------------ McMillan 2017 by hand (K2a): his Table parameters
def mcmillan_midplane_by_hand(R=R0):
    thin = 896.0 / (2 * 300.0) * math.exp(-R / 2.50)                  # Msun/pc^3 (Sigma0 Msun/pc^2, zd pc)
    thick = 183.0 / (2 * 900.0) * math.exp(-R / 3.02)
    hi = 53.1 * math.exp(-4.0 / R - R / 7.0) / (4 * 85.0)             # sech^2 discs: rho0 = Sigma/(4 zd)
    h2 = 2180.0 * math.exp(-12.0 / R - R / 1.5) / (4 * 45.0)
    return thin + thick + hi + h2, dict(thin=thin, thick=thick, HI=hi, H2=h2)


# ------------------------------------------------------------------ generic pillbox on a field function (km/s)^2/kpc
def pillbox(fn, Z, R=R0, h=0.02, n=401):
    """Sigma_tot(<Z) both sides, Msun/kpc^2, = (1/4 pi G) [ -2 g_z(Z) - int_{-Z}^{Z} (1/R) d(R g_R)/dR dz ]."""
    gz = float(np.asarray(fn(np.array([R]), np.array([Z]))[1]).ravel()[0])
    zs = np.linspace(-Z, Z, n)
    d = ((R + h) * np.asarray(fn(np.full_like(zs, R + h), zs)[0]) - (R - h) * np.asarray(fn(np.full_like(zs, R - h), zs)[0])) / (2 * h) / R
    rad = np.trapz(d, zs)
    return (-2.0 * gz - rad) / FOUR_PI_G


def phi400(fn, R=R0, n=801):
    zs = np.linspace(0.0, 0.4, n)
    return float(np.trapz(-np.asarray(fn(np.full_like(zs, R), zs)[1]), zs))    # (km/s)^2


def fit_even(z, y, order=2):
    """least squares y = a + b z^2 (+ c z^4): returns a."""
    A = np.stack([z ** (2 * k) for k in range(order)], 1)
    return float(np.linalg.lstsq(A, y, rcond=None)[0][0])


# ------------------------------------------------------------------ ODF1 on its own solver
class ODFRun:
    def __init__(self, f, tag, foot):
        self.gr = gr = grid(f); self.f = f; self.tag = tag; self.foot = foot
        a0 = S.A0[foot] * (2.0 if SAB == "S1" else 1.0)
        self.M = M = gr.cell_mass(RHO[tag])
        self.sT = S.solve(gr, M, a0)
        self.FT = S.Field(gr, self.sT["P"])
        ones = (np.ones_like(gr.Ar), np.ones(gr.nl), np.ones_like(gr.Al))
        tot = gr.flux_div(self.sT["P"], *ones) / FOUR_PI_G                       # method A: Gauss per cell
        self.rho_tot_cell = tot / gr.V                                            # Msun/kpc^3
        self.cold_cell = (tot - M) / gr.V
        lam = np.concatenate([-gr.lc[::-1], gr.lc]); lr = np.log(gr.rc)
        self.iA = RegularGridInterpolator((lr, lam), np.concatenate([self.rho_tot_cell[:, ::-1], self.rho_tot_cell], 1))

    def odf1_number(self):
        """ODF1's own 'cold density at R0 in the plane' (odf1_positivity.py): nearest radial cell, first latitude cell."""
        gr = self.gr; iR = int(np.argmin(np.abs(gr.rc - R0)))
        j = 0
        if SAB == "S3":
            j = int(np.argmin(np.abs(R0 * np.tan(gr.lc) - 0.3)))
        return self.cold_cell[iR, j] / PC3

    def rhoA(self, z, R=R0):
        z = np.atleast_1d(np.asarray(z, float))
        p = np.stack([0.5 * np.log(R * R + z * z), np.arctan2(z, R)], -1)
        return self.iA(p)

    def q0_A(self):
        """cell-centre values at R0 (interpolated in ln r at each of the first latitude cells), fit a + b z^2 + c z^4."""
        gr = self.gr; k = np.arange(4)
        lamk = gr.lc[k]; zk = R0 * np.tan(lamk); rk = R0 / np.cos(lamk)
        vals = np.array([np.interp(np.log(rk[i]), np.log(gr.rc), self.rho_tot_cell[:, i]) for i in k])
        return fit_even(zk, vals, 3) / PC3, fit_even(zk[:3], vals[:3], 2) / PC3, zk

    def fn(self, R, z):
        gR, gz = self.FT(R, z); return np.asarray(gR), np.asarray(gz)


def model_numbers_odf(run):
    gr = run.gr; tag = run.tag
    q0A, q0A_quad, zk = run.q0_A()
    Zs = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05])
    avgs = np.array([pillbox(run.fn, Z) / (2 * Z) for Z in Zs]) / PC3
    A = np.stack([np.ones_like(Zs), Zs ** 2 / 3, Zs ** 4 / 5], 1)
    q0B = float(np.linalg.lstsq(A, avgs, rcond=None)[0][0])
    q1 = pillbox(run.fn, 0.1) / 0.2 / PC3; q2 = pillbox(run.fn, 0.2) / 0.4 / PC3
    rb0 = float(RHO[tag](np.array([R0]), np.array([0.0]))[0]) / PC3
    # baryon averages (analytic density)
    def bavg(Z):
        zz = np.linspace(0, Z, 2001); return float(np.trapz(RHO[tag](np.full_like(zz, R0), zz), zz) / Z) / PC3
    rb1, rb2 = bavg(0.1), bavg(0.2)
    # cold profile from method A, and Sigma's
    zz = np.linspace(0, 1.1, 2201)
    rc = run.rhoA(zz) - RHO[tag](np.full_like(zz, R0), zz)                     # Msun/kpc^3
    rc_pc = rc / PC3
    def sig(Z):
        m = zz <= Z + 1e-12; return 2 * float(np.trapz(rc[m], zz[m])) / PC2
    c04 = float(np.interp(0.4, zz, rc))
    m4 = zz <= 0.4 + 1e-12
    sthin = 2 * float(np.trapz(rc[m4] - c04, zz[m4])) / PC2
    ex = rc[m4] - c04; half = 0.5 * ex[0]
    h12 = float(np.interp(-half, -ex, zz[m4])) if ex[0] > 0 else float("nan")   # ex decreasing
    # pillbox Sigma_cold (method B) for the check
    def sigB(Z):
        zb = np.linspace(0, Z, 2001); return (pillbox(run.fn, Z) - 2 * float(np.trapz(RHO[tag](np.full_like(zb, R0), zb), zb))) / PC2
    return dict(Q0_A=q0A, Q0_A_quad=q0A_quad, Q0_B=q0B, Q1=q1, Q2=q2, rho_b0=rb0, rho_b_avg100=rb1, rho_b_avg200=rb2,
                cold0=q0A - rb0, cold_avg100=q1 - rb1, cold_avg200=q2 - rb2, Phi400=phi400(run.fn),
                Sigma_cold_200=sig(0.2), Sigma_cold_1100=sig(1.1), Sigma_cold_200_B=sigB(0.2), Sigma_cold_1100_B=sigB(1.1),
                Sigma_thin=sthin, h_half=h12, cold_at_400=c04 / PC3, odf1_number=run.odf1_number(),
                cold_profile={f"{z:.1f}": float(np.interp(z, zz, rc_pc)) for z in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0)},
                first_cell_pc=float(R0 * np.tan(gr.le[1]) * 1000), it=run.sT["it"], change=run.sT["change"])


# ------------------------------------------------------------------ the record's tables (EF, N, H) and the round cold mass
F = None
COLD = json.load(open(os.path.join(DPS, "dps1_cold_mass.json")))
RS = np.array(COLD["r_kpc"])


def table_fn(key):
    T = F[key]
    def f(R, z):
        R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float))
        pts = np.stack([R.ravel(), z.ravel()], -1)
        return T["iR"](pts).reshape(R.shape) / ACC, T["iz"](pts).reshape(R.shape) / ACC
    return f


def divfd_table(key, R=R0, hz=0.0025, hR=0.1):
    """method C: -div g / 4 pi G by finite differences on the record's (R, z) table at (R, 0)."""
    fn = table_fn(key)
    gzp = fn(np.array([R]), np.array([hz]))[1][0]; gzm = fn(np.array([R]), np.array([-hz]))[1][0]
    dgz = (gzp - gzm) / (2 * hz)
    gRp = fn(np.array([R + hR]), np.array([0.0]))[0][0]; gRm = fn(np.array([R - hR]), np.array([0.0]))[0][0]
    rad = ((R + hR) * gRp - (R - hR) * gRm) / (2 * hR) / R
    return float(-(dgz + rad) / FOUR_PI_G) / PC3


def round_density_from_mass(Mfun, r, h=0.05):
    return (Mfun(r + h) - Mfun(r - h)) / (2 * h) / (4 * math.pi * r * r)


def round_model(tag, Mfun, gfn_base, rows_rho):
    """total = baryons (analytic) + round cold/dark density; field = base table + round pull (for Phi400)."""
    def rho_tot(z):
        z = np.asarray(z, float); r = np.sqrt(R0 * R0 + z * z)
        return rows_rho(np.full_like(z, R0), z) + round_density_from_mass(Mfun, r)
    def avg(Z):
        zz = np.linspace(0, Z, 2001); return float(np.trapz(rho_tot(zz), zz) / Z) / PC3
    def fn(R, z):
        gR, gz = gfn_base(R, z); r = np.hypot(R, z); gs = G * Mfun(r) / r ** 2
        return gR - gs * R / r, gz - gs * z / r
    q0 = float(rho_tot(np.array([0.0]))[0]) / PC3
    rb0 = float(rows_rho(np.array([R0]), np.array([0.0]))[0]) / PC3
    return dict(Q0=q0, Q1=avg(0.1), Q2=avg(0.2), rho_b0=rb0, round0=q0 - rb0, Phi400=phi400(fn))


def rec_models(foot):
    out = {}
    for tag in CENSUS + ["mcm"]:
        key = f"L_{foot}__{tag}"; fn = table_fn(key)
        rb0 = float(RHO[tag](np.array([R0]), np.array([0.0]))[0]) / PC3
        out[("EF", tag)] = dict(Q0=divfd_table(key), Q1=pillbox(fn, 0.1) / 0.2 / PC3, Q2=pillbox(fn, 0.2) / 0.4 / PC3,
                                rho_b0=rb0, Phi400=phi400(fn))
        fnN = table_fn(f"N__{tag}")
        out[("N", tag)] = dict(Q0=rb0, Q0_fd=divfd_table(f"N__{tag}"), Q1=pillbox(fnN, 0.1) / 0.2 / PC3,
                               Q2=pillbox(fnN, 0.2) / 0.4 / PC3, rho_b0=rb0, Phi400=phi400(fnN))
        for m in MASSES:
            TH, TN = F[f"{m}__{tag}"], F[f"N__{tag}"]
            def Mdm(r, TH=TH, TN=TN):
                r = np.atleast_1d(np.asarray(r, float)); pts = np.stack([r, np.zeros_like(r)], -1)
                return -(TH["iR"](pts) - TN["iR"](pts)) / ACC * r * r / G
            out[(m, tag)] = round_model(tag, Mdm, fnN, RHO[tag])
        if tag != "mcm":
            for v in ("v", "phi"):
                mc = np.array(COLD["rows"][tag][f"Mc_{v}_{foot}"])
                out[("RM" + v, tag)] = round_model(tag, lambda r, mc=mc: np.interp(r, RS, mc), fnN, RHO[tag])
    return out


def rmv_odf1(foot, f=1):
    """ODF1's own RM-v class on McMillan (information), round cloud M_c(r) = r v_law^2 / G - M_b(<r)."""
    gr = GRIDS[f]; M = gr.cell_mass(RHO["mcm"]); sN = S.solve(gr, M); FN = S.Field(gr, sN["P"])
    rm = TB.RMv(gr, M, FN, S.A0[foot])
    def Mc(r):
        r = np.atleast_1d(np.asarray(r, float)); gNR = -FN(r, np.zeros_like(r))[0]
        v2 = r * TB.law(gNR, S.A0[foot]); return r * v2 / G - rm.Mb(r)
    def fnN(R, z):
        gR, gz = FN(R, z); return np.asarray(gR), np.asarray(gz)
    return round_model("mcm", Mc, fnN, RHO["mcm"]), sN, M, gr


# ------------------------------------------------------------------ scoring
def nsig(model, meas):
    _, _, v, su, sd, _ = meas
    return (model - v) / (su if model >= v else sd)


def score(models_tot, census_sig):
    """models_tot: dict Q0, Q1 (model totals); census_sig: extra sigma (Q0, Q1) in quadrature. Returns per-measurement n's."""
    res = {}
    for m in MEAS:
        n = []
        for q, cs in zip(("Q0", "Q1"), census_sig):
            mid, team, v, su, sd, lab = m
            s = (su if models_tot[q] >= v else sd)
            n.append((models_tot[q] - v) / math.hypot(s, cs))
        res[m[0]] = dict(n_Q0=n[0], n_Q1=n[1], tension=bool(abs(n[0]) > 3 and abs(n[1]) > 3 and n[0] * n[1] > 0), team=m[1])
    return res


def team_count(sc, extra=None):
    teams = {}
    for mid, r in sc.items():
        if r["tension"]:
            teams.setdefault(r["team"], set()).add(1 if r["n_Q0"] > 0 else -1)
    if extra is not None and extra["tension"]:
        teams.setdefault(extra["team"], set()).add(1 if extra["n"] > 0 else -1)
    return sum(1 for t, s in teams.items() if len(s) == 1), sorted(teams)


# ------------------------------------------------------------------ main pieces
GRIDS = {}


def grid(f):
    if f not in GRIDS:
        GRIDS[f] = S.SphGrid(f)
    return GRIDS[f]


def checks_only():
    """sabotage runs: K1 and K2 on grid f = 1."""
    grid(1); ok = True
    for foot in FOOT:
        run = ODFRun(1, "mcm", foot); v = run.odf1_number(); ref = {"canonical": 0.0577, "alt": 0.0663}[foot]
        k1 = abs(v / ref - 1) <= 0.01; ok &= k1
        say(f"K1 {foot}: ODF1's plane-cell cold density {v:.4f} vs {ref} (1 %): {'PASS' if k1 else 'FAIL'}")
    k2 = k2_checks(1); ok &= k2
    say("ALL KNOWN ANSWERS:", "PASS" if ok else "FAIL"); return ok


def k2_checks(f):
    hand, parts = mcmillan_midplane_by_hand()
    rec = float(RHO["mcm"](np.array([R0]), np.array([0.0]))[0]) / PC3
    bulge = float((S.psr1().rho_stars_mcm(np.array([R0]), np.array([0.0])) - (896e6 / 0.6 * math.exp(-R0 / 2.5) + 183e6 / 1.8 * math.exp(-R0 / 3.02)))[0]) / PC3
    k2a = abs(rec / hand - 1) <= 0.01
    say(f"K2a McMillan 2017 midplane at R0 by hand {hand:.5f} (thin {parts['thin']:.5f}, thick {parts['thick']:.5f}, HI {parts['HI']:.5f}, "
        f"H2 {parts['H2']:.5f}) vs the record's density {rec:.5f} (bulge there {bulge:.1e}): {rec / hand - 1:+.2e} (1 %): {'PASS' if k2a else 'FAIL'}")
    gr = grid(f); M = gr.cell_mass(RHO["mcm"]); sN = S.solve(gr, M)
    ones = (np.ones_like(gr.Ar), np.ones(gr.nl), np.ones_like(gr.Al))
    tot = gr.flux_div(sN["P"], *ones) / FOUR_PI_G
    cold = tot - (2.0 if SAB == "S2" else 1.0) * M
    k = np.arange(4); lamk = gr.lc[k]; zk = R0 * np.tan(lamk); rk = R0 / np.cos(lamk)
    cv = np.array([np.interp(np.log(rk[i]), np.log(gr.rc), (cold / gr.V)[:, i]) for i in k])
    c0 = fit_even(zk, cv, 3) / PC3
    k2b = abs(c0) <= 0.02 * rec
    say(f"K2b Newton on McMillan, grid f = {f}: cold part of the Newtonian field at the plane {c0:+.2e} Msun/pc^3 vs 2 % of rho_b = {0.02 * rec:.2e}: {'PASS' if k2b else 'FAIL'}")
    return k2a and k2b


def main():
    global F
    F = EV.load_fields(ROOT)
    say("MPD1: midplane total density at R0 = 8.122 kpc | frozen page 0597d36ca9 | levels", LEVELS, "| sabotage:", SAB or "none")
    for f in LEVELS:
        say("  grid", grid(f).desc())
    R = dict(odf={}, rec={}, rmv_odf1={}, checks={}, scores={}, words={}, dd={})
    ok = True
    # K2
    ok &= k2_checks(1)
    # ODF1 rows, all levels
    for foot in FOOT:
        for lab, tag in ODF_ROWS:
            for f in LEVELS:
                t = time.time(); run = ODFRun(f, tag, foot); nm = model_numbers_odf(run)
                R["odf"][f"{foot}|{tag}|f{f}"] = nm
                say(f"  ODF1 {foot:9s} {lab:13s} f{f} (first cell {nm['first_cell_pc']:.1f} pc, it {nm['it']}, {time.time() - t:.0f} s): "
                    f"Q0 A {nm['Q0_A']:.4f} (quad {nm['Q0_A_quad']:.4f}) B {nm['Q0_B']:.4f}; Q1 {nm['Q1']:.4f}; Q2 {nm['Q2']:.4f}; rho_b0 {nm['rho_b0']:.4f}; "
                    f"cold0 {nm['cold0']:.4f} avg100 {nm['cold_avg100']:.4f} avg200 {nm['cold_avg200']:.4f}; Phi400 {nm['Phi400']:.1f}; "
                    f"Sigma_cold <200 {nm['Sigma_cold_200']:.2f} (B {nm['Sigma_cold_200_B']:.2f}) <1100 {nm['Sigma_cold_1100']:.2f} (B {nm['Sigma_cold_1100_B']:.2f}); "
                    f"Sigma_thin {nm['Sigma_thin']:.2f}, h1/2 {nm['h_half'] * 1000:.0f} pc; ODF1's number {nm['odf1_number']:.4f}")
                say(f"      cold profile (Msun/pc^3): " + ", ".join(f"z {k}: {v:.4f}" for k, v in nm["cold_profile"].items()))
                del run
    # K1 (f = 1, McMillan)
    for foot in FOOT:
        v = R["odf"][f"{foot}|mcm|f1"]["odf1_number"]; ref = {"canonical": 0.0577, "alt": 0.0663}[foot]
        k1 = abs(v / ref - 1) <= 0.01; ok &= k1; R["checks"][f"K1_{foot}"] = k1
        say(f"K1 {foot}: ODF1's plane-cell cold density {v:.4f} vs {ref} (1 %): {'PASS' if k1 else 'FAIL'}")
    fmax = max(LEVELS); fprev = sorted(LEVELS)[-2] if len(LEVELS) > 1 else None
    # K3 A vs B, K4 convergence
    k3w = 0.0; k4w = 0.0
    for foot in FOOT:
        for lab, tag in ODF_ROWS:
            a = R["odf"][f"{foot}|{tag}|f{fmax}"]
            k3w = max(k3w, abs(a["Q0_B"] / a["Q0_A"] - 1))
            if fprev:
                b = R["odf"][f"{foot}|{tag}|f{fprev}"]
                for q in ("Q0_A", "Q1", "Q2"):
                    k4w = max(k4w, abs(a[q] / b[q] - 1))
    k3 = k3w <= 0.03; ok &= k3; R["checks"]["K3"] = k3
    say(f"K3 second way: Gauss per cell (A) vs pillbox (B) at the plane, finest grid f{fmax}, worst |B/A - 1| = {k3w:.2e} (3 %): {'PASS' if k3 else 'FAIL'}")
    k4 = k4w <= 0.03; R["checks"]["K4"] = k4; R["checks"]["K4_worst"] = k4w
    say(f"K4 convergence f{fprev} -> f{fmax}: worst change in Q0, Q1, Q2 = {k4w:.2e} (3 %): {'PASS' if k4 else 'FAIL (difference added as error)'}")
    # record's models
    for foot in FOOT:
        rm = rec_models(foot)
        for (m, tag), v in rm.items():
            R["rec"][f"{foot}|{m}|{tag}"] = v
        r1, _, _, _ = rmv_odf1(foot); R["rmv_odf1"][foot] = r1
    # K3 (C) information: EF tables vs ODF1
    for foot in FOOT:
        for lab, tag in ODF_ROWS:
            a = R["odf"][f"{foot}|{tag}|f{fmax}"]; e = R["rec"][f"{foot}|EF|{tag}"]
            say(f"  K3(C) info {foot:9s} {lab:13s}: ODF1 Q0 {a['Q0_A']:.4f} vs record's EF tables (eps 0, other program) {e['Q0']:.4f} ({e['Q0'] / a['Q0_A'] - 1:+.2%}); "
                f"Q1 {a['Q1']:.4f} vs {e['Q1']:.4f}; Q2 {a['Q2']:.4f} vs {e['Q2']:.4f}; Phi400 {a['Phi400']:.1f} vs {e['Phi400']:.1f}")
        for tag in CENSUS + ["mcm"]:
            n = R["rec"][f"{foot}|N|{tag}"]
            say(f"  info N tables {foot} {LABEL[tag]:13s}: analytic rho_b {n['Q0']:.4f}, finite differences on the record's N table {n['Q0_fd']:.4f}")
    # scores and words
    for foot in FOOT:
        say(f"\n=== {foot}: ODF1 scores (finest grid f{fmax}); n = (model - measured)/sigma, Q0 / Q1; T = teams in tension")
        Tgrid = {}
        for lab, tag in ODF_ROWS:
            a = R["odf"][f"{foot}|{tag}|f{fmax}"]
            conv = 0.0
            if fprev and k4w > 0.03:
                b = R["odf"][f"{foot}|{tag}|f{fprev}"]; conv = abs(a["Q0_A"] - b["Q0_A"])
            for cen, cv in CENSUSES.items():
                if cv is None:
                    tot = dict(Q0=a["Q0_A"], Q1=a["Q1"]); cs = (conv, conv)
                else:
                    s1 = a["rho_b_avg100"] / a["rho_b0"]
                    tot = dict(Q0=a["cold0"] + cv[0], Q1=a["cold_avg100"] + cv[0] * s1); cs = (math.hypot(cv[1], conv), math.hypot(cv[1] * s1, conv))
                sc = score(tot, cs)
                extra = None
                if cen == "C-own":
                    n9 = (a["Phi400"] - M9[2]) / M9[3]; extra = dict(n=n9, tension=abs(n9) > 3, team=M9[1])
                T, teams = team_count(sc, extra)
                Tgrid[(tag, cen)] = T
                R["scores"][f"{foot}|{tag}|{cen}"] = dict(total=tot, sc=sc, M9=extra, T=T, teams=teams)
                say(f"  {LABEL[tag]:13s} {cen:8s} total Q0 {tot['Q0']:.4f} Q1 {tot['Q1']:.4f} | " +
                    " ".join(f"{k} {v['n_Q0']:+.1f}/{v['n_Q1']:+.1f}{'*' if v['tension'] else ''}" for k, v in sc.items()) +
                    (f" | M9 Phi400 {a['Phi400']:.1f}: {extra['n']:+.1f}{'*' if extra['tension'] else ''}" if extra else "") + f" | T = {T} {teams}")
        allT = list(Tgrid.values())
        word = "FLATTENED SHAPE IN TENSION" if min(allT) >= 2 else ("CONSISTENT" if max(allT) == 0 else "CANNOT TELL")
        R["words"][foot] = dict(word=word, Tmin=min(allT), Tmax=max(allT))
        say(f"  WORD {foot}: {word} (T from {min(allT)} to {max(allT)} over 5 rows x 3 censuses)")
        # dark disc
        dds = []
        for lab, tag in ODF_ROWS:
            a = R["odf"][f"{foot}|{tag}|f{fmax}"]; h = a["h_half"]
            hk = min(DD_LIMIT, key=lambda x: abs(x - h)); lim = DD_LIMIT[hk]
            dds.append(a["Sigma_thin"] > lim)
            say(f"  dark-disc comparison {LABEL[tag]:13s}: Sigma_thin {a['Sigma_thin']:.2f} Msun/pc^2, h1/2 {h * 1000:.0f} pc -> Widmark+2021 95 % limit at h = {hk * 1000:.0f} pc: {lim} "
                f"({'above' if a['Sigma_thin'] > lim else 'below'}){' (h1/2 above 100 pc: a stretch)' if h > 0.1 else ''}")
        ddw = "DARK-DISC LIMIT EXCEEDED" if all(dds) else ("WITHIN" if not any(dds) else "CANNOT TELL")
        R["dd"][foot] = ddw; say(f"  DARK-DISC WORD {foot}: {ddw}")
        # rivals, information
        say(f"  --- rivals, information ({foot}); C-own; n against M1, M2, M4, M7 on Q0 and M9")
        for key in sorted(k for k in R["rec"] if k.startswith(foot + "|")):
            _, m, tag = key.split("|"); v = R["rec"][key]
            if m == "RMphi":
                continue
            sc = score(dict(Q0=v["Q0"], Q1=v["Q1"]), (0.0, 0.0)); T, teams = team_count(sc, dict(n=(v["Phi400"] - M9[2]) / M9[3], tension=abs((v["Phi400"] - M9[2]) / M9[3]) > 3, team=M9[1]))
            say(f"   {m:7s} {LABEL[tag]:13s} Q0 {v['Q0']:.4f} Q1 {v['Q1']:.4f} Q2 {v['Q2']:.4f} Phi400 {v['Phi400']:.1f} | " +
                " ".join(f"{k} {sc[k]['n_Q0']:+.1f}" for k in ("M1", "M2", "M4", "M7")) + f" M9 {(v['Phi400'] - M9[2]) / M9[3]:+.1f} | T = {T}")
        v = R["rmv_odf1"][foot]
        say(f"   RMv(ODF1 class) McMillan Q0 {v['Q0']:.4f} Q1 {v['Q1']:.4f} round cold {v['round0']:.4f} Phi400 {v['Phi400']:.1f}")
    say("\ninformation (not scored): " + "; ".join(f"{a} {b}" for a, b in INFO_MEAS))
    say("ALL CHECKS (K1, K2, K3):", "PASS" if ok else "FAIL", f"| K4 {'PASS' if R['checks']['K4'] else 'FAIL'} | {time.time() - T0:.0f} s")
    R["checks"]["all_K1_K3"] = bool(ok)
    json.dump(R, open(os.path.join(HERE, "mpd1_results.json"), "w"), indent=1, default=float, sort_keys=True)
    open(os.path.join(HERE, "mpd1.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        ok = checks_only()
        open(os.path.join(HERE, f"mpd1_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
        sys.exit(0 if ok else 1)
    main()
