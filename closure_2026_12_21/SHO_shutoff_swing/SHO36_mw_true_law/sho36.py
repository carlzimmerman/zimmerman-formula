#!/usr/bin/env python3
"""SHO36: kappa from the Gaia DR4 Milky Way curve with the law itself in place of RM-v. Plan: PLAN.md. POST HOC, information only.
  sho36.py          controls, scans, tables -> sho36.out, sho36_tables.json (exit 1 if a control fails)
  sho36.py MUTATE   a0 ~ kappa^2 in the fit, and halved stars: the controls must fail (exit 1) -> sho36_MUTATE.out
Footings never pooled. kappa = 1/2 is FITTED. Record files are executed or imported read-only."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, json, math, time, io, contextlib, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import CubicSpline

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "../../.."))
for k in ("KAP1_MUTATE", "CFG532_MUTATE", "CFG516_MUTATE", "CFG514_MUTATE"):
    os.environ.pop(k, None)
LOG = []; FAILS = []; T0 = time.time()


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def check(ok, msg):
    P(("PASS " if ok else "FAIL ") + msg)
    if not ok: FAILS.append(msg)


def load(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp)
    with contextlib.redirect_stdout(io.StringIO()):
        sp.loader.exec_module(m)
    return m


K = load("kdr4_scan", os.path.join(ROOT, "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py"))
N532 = K.N5; N516 = N532["ns"]; N514 = N516["ns"]
G, A0, GR, ZC0, Mix, Base = K.G, K.A0, K.GR, K.ZC0, N532["Mix"], N532["Base"]
mono0 = K.nu_mono
KERN = {"mono": mono0, "adopted": lambda y: 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-30))}


def set_kernel(k):
    f = KERN[k]
    for ns in (N514, N516, N532): ns["nu_mono"] = f
    K.nu_mono = f


FOOTS = ("canonical", "alt"); VERS = ("RMv", "L1", "L2")
KW = np.round(np.arange(0.05, 3.0 + 1e-9, 0.0025), 4)          # wide grid; contains KAP1's grid
IN = (KW >= 0.3 - 1e-9) & (KW <= 0.8 + 1e-9)
assert np.allclose(KW[IN], K.KGRID)
LN = np.linspace(math.log(A0["canonical"] * 0.09), math.log(A0["alt"] * 6.3), 57)
SHALF = 0.5 if MUT else 1.0                                      # planted error (b)
rowB1 = {lab: K.b1mix(s * SHALF)[0] for s, lab in zip(K.S_LIST, K.S_LAB)}


def a0_fit(kappa, foot):
    return A0[foot] * ((kappa / 0.5) ** 2 if MUT else kappa / 0.5)   # planted error (a)


def v_rmv(mix, a0, R): return K.vc_rmv(mix, a0, R)


def v_l1(mix, a0, R):
    g = np.abs(mix.gN(R)); return np.sqrt(R * K.nu_mono(g / a0) * g)


def v_l2(mix, a0, R):
    A0["_x"] = a0
    pd, _ = N516["build_PD"](mix, 1.0, "_x"); del A0["_x"]
    return pd.vc(np.asarray(R, float))


VF = {"RMv": v_rmv, "L1": v_l1, "L2": v_l2}


class Tab:
    """speeds of one version on one baryon row at radii R for any a0; L2 splined in ln a0."""
    def __init__(s, ver, mix, R):
        s.ver, s.mix, s.R = ver, mix, np.asarray(R, float)
        if ver == "L2":
            s.sp = CubicSpline(LN, np.array([v_l2(mix, math.exp(x), s.R) for x in LN]))
        s.nu = K.nu_mono
    def __call__(s, a0):
        if s.ver == "L2": return s.sp(math.log(a0))
        keep = K.nu_mono; K.nu_mono = s.nu
        v = VF[s.ver](s.mix, a0, s.R); K.nu_mono = keep
        return v


def chi2(V, st, M, floor=K.FLOOR, norm=K.NORM):
    C = np.diag(st ** 2 + (floor * M) ** 2) + np.outer(norm * V, norm * V); r = V - M
    return float(r @ np.linalg.solve(C, r))


def curve(tab, foot, V, st, sel, grid=KW):
    return np.array([chi2(V[sel], st[sel], tab(a0_fit(k, foot))[sel]) for k in grid])


def fine(g, c, d):
    """closed interval at min + d on a grid, linear between nodes; nan if it reaches the edge."""
    i = int(np.argmin(c)); t = c[i] + d
    lo = np.nan; hi = np.nan
    for j in range(i, 0, -1):
        if c[j - 1] > t: lo = g[j - 1] + (c[j - 1] - t) / (c[j - 1] - c[j]) * (g[j] - g[j - 1]); break
    for j in range(i, len(g) - 1):
        if c[j + 1] > t: hi = g[j] + (t - c[j]) / (c[j + 1] - c[j]) * (g[j + 1] - g[j]); break
    return [float(lo), float(hi)]


def readout(c):
    ck = c[IN]; i = int(np.argmin(ck)); w = int(np.argmin(c)); h = int(np.argmin(abs(KW - 0.5)))
    return dict(kap1=dict(kappa_best=float(K.KGRID[i]), chi2_min=float(ck[i]), chi2_at_half=float(c[h]), ci68=K.interval(K.KGRID, ck, 1.0), ci95=K.interval(K.KGRID, ck, 4.0)),
                best=float(KW[w]), chi2_min=float(c[w]), chi2_at_half=float(c[h]), r68=fine(KW, c, 1.0), r95=fine(KW, c, 4.0))


fmt = lambda x: "open" if x != x else f"{x:.3f}"
iv = lambda r: f"{fmt(r[0])}-{fmt(r[1])}"
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/"
R, V, ST, ndrop = K.load_meas(os.path.join(ROOT, REL, "frozen/sb1_dr4_mwb1.json"))
SEL = {"all": np.ones(len(R), bool), "R<12": R < 12, "R>=12": R >= 12}

P(f"SHO36 {'MUTATE' if MUT else 'normal'}: the Milky Way curve read with the law itself. POST HOC, information only; kappa = 1/2 FITTED; footings never pooled")
P(f"{len(R)} bins, {R.min():.2f}-{R.max():.2f} kpc (dropped {ndrop}); bins inside / outside 12 kpc: {SEL['R<12'].sum()} / {SEL['R>=12'].sum()}")

# ------------------------------------------------------------------ controls
P("\n== controls (headline kernel)")
set_kernel("mono")
SEAL = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))["predictions"]
R2 = np.arange(5.0, 27.0 + 1e-9, 1.0)
for ver, sk in (("RMv", "RMv"), ("L2", "PD")):
    d = max(float(np.max(np.abs(VF[ver](m, A0[f], R2) / np.array(SEAL[f][sk][f"B1_{l}"]["P2"]["Vc"]) - 1))) for f in FOOTS for l, m in rowB1.items())
    check(d < 1e-6, f"C1 {ver} against CFG553's sealed {sk} speeds, 5 rows, both footings: max dev {d:.1e} (< 1e-6)")
TAB = {("mono", v, l): Tab(v, m, R) for v in VERS for l, m in rowB1.items()}
off = 0.0
for l in ("s-", "s+"):
    for a in (0.21, 0.5, 0.83, 1.9):
        a0 = A0["canonical"] * a / 0.5; off = max(off, float(np.max(np.abs(TAB["mono", "L2", l](a0) / v_l2(rowB1[l], a0, R) - 1))))
check(off < 1e-4, f"C4 L2 spline against direct solves between nodes: max dev {off:.1e} (< 1e-4)")
for f in FOOTS:
    for v in VERS:
        Vt = TAB["mono", v, "s1"](A0[f] * 0.60 / 0.5); c = curve(TAB["mono", v, "s1"], f, Vt, ST, SEL["all"], K.KGRID)
        kb = float(K.KGRID[np.argmin(c)]); check(abs(kb - 0.60) <= 0.005, f"C3 {v} [{f}] planted kappa 0.60 recovered {kb:.4f} (within 0.005)")

OLD = json.load(open(os.path.join(ROOT, "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_frozen.json")))["result"]
RES = {}


def scan(kern, ver, rows, V=V, ST=ST):
    out = {}
    for f in FOOTS:
        for rn, sel in SEL.items():
            rr = {l: readout(curve(TAB[kern, ver, l], f, V, ST, sel)) for l in rows}
            lo = [r["r68"][0] for r in rr.values()]; hi = [r["r68"][1] for r in rr.values()]
            k1 = [min(r["kap1"]["ci68"][0] for r in rr.values()), max(r["kap1"]["ci68"][1] for r in rr.values())]
            out[f, rn] = dict(rows=rr, env_kap1=k1, open_edge=[any(r["kap1"]["ci68"][2] for r in rr.values()), any(r["kap1"]["ci68"][3] for r in rr.values())],
                              env=[float(min(lo)) if not np.isnan(lo).any() else float("nan"), float(max(hi)) if not np.isnan(hi).any() else float("nan")])
    return out


RES["mono", "RMv"] = scan("mono", "RMv", list(rowB1))
bad = 0.0
for f in FOOTS:
    o = RES["mono", "RMv"][f, "all"]
    for l, r in OLD[f]["variants"].items():
        n = o["rows"][l]["kap1"]
        for q in ("kappa_best", "chi2_min", "chi2_at_half"): bad = max(bad, abs(n[q] - r[q]))
        for q in ("ci68", "ci95"): bad = max(bad, abs(n[q][0] - r[q][0]), abs(n[q][1] - r[q][1]))
    bad = max(bad, *(abs(a - b) for a, b in zip(o["env_kap1"], OLD[f]["envelope68"])))
check(bad < 1e-6, f"C2 KAP1's stored scan reproduced (best, intervals, chi2, envelopes): max dev {bad:.1e} (< 1e-6)")
for f in FOOTS:
    o = RES["mono", "RMv"][f, "all"]; P(f"   RM-v [{f}] central row {o['rows']['s1']['kap1']['kappa_best']:.4f}, envelope {o['env_kap1'][0]:.4f}-{o['env_kap1'][1]:.4f}")

# halo-free corners (centres), built with MWH1's own shapes
RM = os.path.join(ROOT, "closure_2026_12_07/MWH1_halo_free_mw_census/run"); sys.path.insert(0, RM)
import mwh1_shapes as SH
CEN = json.load(open(os.path.join(RM, "mwh1_inputs.json")))["census"]
mc = N514["rho_stars_only"]; gm = lambda fn: float(2 * np.sum(2 * math.pi * fn(GR.RR, GR.ZZ) * GR.VOL)); rowH = {}
bh = {}
for t in ("H1", "H2", "H3"):
    fn = SH.M.density_for(CEN[t]["spec"], mc); nrm = gm(mc) / gm(fn)
    bh[t] = Base(t, lambda R_, z_, fn=fn, nrm=nrm: nrm * fn(R_, z_)); rowH[t] = Mix([(bh[t], CEN[t]["M"] / 5.43e10 * SHALF), (N532["b_gas"], 1.0)])
d = 0.0
for t in rowH:
    T = json.load(open(os.path.join(RM, f"tab_Q{t}.json")))["predictions"]
    for f in FOOTS:
        for ver, sk in (("RMv", "RMv"), ("L2", "PD")):
            d = max(d, float(np.max(np.abs(VF[ver](rowH[t], A0[f], R2) / np.array(T[f][sk]["B1_s1"]["P2"]["Vc"]) - 1))))
check(d < 1e-6, f"C5 halo-free rows against MWH1's own tables (RM-v and full field): max dev {d:.1e} (< 1e-6)")

if MUT or FAILS:
    P(f"\n{len(FAILS)} control(s) fail; no kappa of L1 or L2 is read. {time.time() - T0:.0f} s")
    open(os.path.join(HERE, "sho36_MUTATE.out" if MUT else "sho36.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if FAILS else 0)

# ------------------------------------------------------------------ speeds
P("\n== speeds at kappa = 1/2, central row, headline kernel (km/s); data beside (nearest bin)")
rr = np.array([5, 6.25, 8.122, 10, 12, 15, 20, 26.0])
for f in FOOTS:
    s = {v: VF[v](rowB1["s1"], A0[f], rr) for v in VERS}
    P(f" {f}: R " + " ".join(f"{x:7.2f}" for x in rr))
    for v in VERS: P(f"   {v:4s}  " + " ".join(f"{x:7.1f}" for x in s[v]))
    P("   RMv/L1 " + " ".join(f"{x:7.3f}" for x in s["RMv"] / s["L1"])); P("   RMv/L2 " + " ".join(f"{x:7.3f}" for x in s["RMv"] / s["L2"]))
P("   data   " + " ".join(f"{V[np.argmin(abs(R - x))]:7.1f}" if x >= 6 else "      -" for x in rr))

# ------------------------------------------------------------------ scans
for v in ("L1", "L2"): RES["mono", v] = scan("mono", v, list(rowB1))
set_kernel("adopted")
for v in VERS:
    for l, m in rowB1.items(): TAB["adopted", v, l] = Tab(v, m, R)
    for t, m in rowH.items(): TAB["adopted", v, t] = Tab(v, m, R)
    RES["adopted", v] = scan("adopted", v, list(rowB1))
set_kernel("mono")
for v in VERS:
    for t, m in rowH.items(): TAB["mono", v, t] = Tab(v, m, R)
for kern in ("mono", "adopted"):
    P(f"\n== kappa, kernel {kern}{' (headline, KAP1)' if kern == 'mono' else ' (the adopted law)'}; wide grid 0.05-3; central row, then envelope of the five rows; chi2 on the central row")
    for f in FOOTS:
        for rn in SEL:
            for v in VERS:
                o = RES[kern, v][f, rn]; r = o["rows"]["s1"]
                P(f" {f:9s} {rn:5s} {v:4s} best {r['best']:.4f}  68% {iv(r['r68'])}  95% {iv(r['r95'])}  chi2 min {r['chi2_min']:.2f}, at 1/2 {r['chi2_at_half']:.2f} | "
                  f"best over rows {min(x['best'] for x in o['rows'].values()):.3f}-{max(x['best'] for x in o['rows'].values()):.3f}  envelope {iv(o['env'])}")
P("\n== KAP1's frozen word on its own grid (0.300-0.800, all bins)")
for kern in ("mono", "adopted"):
    for f in FOOTS:
        for v in VERS:
            o = RES[kern, v][f, "all"]; e = o["env_kap1"]; w = lambda x: "INSIDE" if e[0] <= x <= e[1] else "OUTSIDE"
            P(f" {kern:7s} {f:9s} {v:4s} envelope {e[0]:.4f}-{e[1]:.4f}{' (open at the upper edge)' if o['open_edge'][1] else ''}{' (open at the lower edge)' if o['open_edge'][0] else ''}: 1/2 {w(0.5)}, 0.551 {w(0.551)}")

P("\n== halo-free rows (centres), all bins, best kappa (68%), chi2 min / at 1/2")
HF = {}
for kern in ("mono", "adopted"):
    for f in FOOTS:
        for t in rowH:
            q = {v: readout(curve(TAB[kern, v, t], f, V, ST, SEL["all"])) for v in VERS}; HF[f"{kern}|{f}|{t}"] = q
            P(f" {kern:7s} {f:9s} {t} " + " | ".join(f"{v} {q[v]['best']:.3f} ({iv(q[v]['r68'])}) {q[v]['chi2_min']:.1f}/{q[v]['chi2_at_half']:.1f}" for v in VERS))

P("\n== the diagnostic curve (information, as in KAP1), headline kernel, central row and envelope")
Rd, Vd, Sd, _ = K.load_meas(os.path.join(ROOT, REL, "diag_h_fit_lt_34p5/sb1_dr4_mwb1.json")); assert np.allclose(Rd, R)
DIAG = {v: scan("mono", v, list(rowB1), Vd, Sd) for v in VERS}
for f in FOOTS:
    P(f" {f:9s} " + " | ".join(f"{v} {DIAG[v][f, 'all']['rows']['s1']['best']:.4f} env {iv(DIAG[v][f, 'all']['env'])}" for v in VERS))

# ------------------------------------------------------------------ the bias of the label alone
P("\n== a noiseless curve of the law at kappa = 1/2, read with RM-v (central row): the kappa RM-v returns, and its chi2")
BIAS = {}
for kern in ("mono", "adopted"):
    for f in FOOTS:
        for rn, sel in SEL.items():
            for v in ("L1", "L2"):
                Vt = TAB[kern, v, "s1"](A0[f]); c = curve(TAB[kern, "RMv", "s1"], f, Vt, ST, sel); i = int(np.argmin(c))
                BIAS[f"{kern}|{f}|{rn}|{v}"] = [float(KW[i]), float(c[i])]
            a, b = BIAS[f"{kern}|{f}|{rn}|L1"], BIAS[f"{kern}|{f}|{rn}|L2"]
            P(f" {kern:7s} {f:9s} {rn:5s}  true L1: {a[0]:.4f} (chi2 {a[1]:.2f})   true L2: {b[0]:.4f} (chi2 {b[1]:.2f})")

# ------------------------------------------------------------------ stellar mass wanted at kappa = 1/2
P("\n== stellar mass wanted at kappa = 1/2 (McMillan shape, gas held), 1e10 Msun; census 5.43 +- 0.57 (halo-fitted), halo-free 2.69-4.70")
SG = np.linspace(0.3, 2.2, 39); SF = np.linspace(0.3, 2.2, 1901); MS = {}
for kern in ("mono", "adopted"):
    set_kernel(kern)
    for f in FOOTS:
        VS = {v: CubicSpline(SG, np.array([VF[v](K.b1mix(s)[0], A0[f], R) for s in SG])) for v in VERS}
        for rn, sel in SEL.items():
            line = []
            for v in VERS:
                M = VS[v](SF); c = np.array([chi2(V[sel], ST[sel], m[sel]) for m in M]); i = int(np.argmin(c)); q = [x * 5.43 for x in fine(SF, c, 1.0)]
                inb = (SF >= K.S_LIST[0]) & (SF <= K.S_LIST[-1]); ib = int(np.argmin(np.where(inb, c, np.inf)))
                half = (q[1] - q[0]) / 2; z = (SF[i] * 5.43 - 5.43) / math.hypot(0.57, half)
                MS[f"{kern}|{f}|{rn}|{v}"] = dict(M=SF[i] * 5.43, r68=q, chi2=float(c[i]), z_census=z, chi2_in_census=float(c[ib]), s_in_census=float(SF[ib]))
                line.append(f"{v} {SF[i] * 5.43:.2f} ({iv(q)}; {z:+.1f} sig from census) chi2 {c[i]:.2f}, inside census {c[ib]:.2f} at {SF[ib]:.3f}")
            P(f" {kern:7s} {f:9s} {rn:5s} " + " | ".join(line))
set_kernel("mono")

# ------------------------------------------------------------------ which describes the curve better
P("\n== chi2(L) - chi2(RM-v) on the same data (positive: RM-v fits better); a preference needs 9. Expected = noiseless plant")
RO = K.load_meas(os.path.join(ROOT, REL, "frozen/sb1_dr4_mwb1_random_only.json")); assert np.allclose(RO[0], R)
CMP = {}


def kfree(tab, f, V_, st_, sel, floor=K.FLOOR):
    g = KW[::4]; return min(chi2(V_[sel], st_[sel], tab(a0_fit(k, f))[sel], floor) for k in g)


for kern in ("mono", "adopted"):
    for f in FOOTS:
        for rn, sel in SEL.items():
            r = RES[kern, "RMv"][f, rn]["rows"]["s1"]; tR = TAB[kern, "RMv", "s1"]; line = []
            for v in ("L1", "L2"):
                x = RES[kern, v][f, rn]["rows"]["s1"]; tL = TAB[kern, v, "s1"]
                VL, VR = tL(A0[f]), tR(A0[f])
                o = dict(half=x["chi2_at_half"] - r["chi2_at_half"], kappa_free=x["chi2_min"] - r["chi2_min"],
                         mass_free=MS[f"{kern}|{f}|{rn}|{v}"]["chi2_in_census"] - MS[f"{kern}|{f}|{rn}|RMv"]["chi2_in_census"],
                         exp_half=[-chi2(VL[sel], ST[sel], VR[sel]), chi2(VR[sel], ST[sel], VL[sel])],
                         exp_free=[-kfree(tR, f, VL, ST, sel), kfree(tL, f, VR, ST, sel)])
                CMP[f"{kern}|{f}|{rn}|{v}"] = o
                line.append(f"{v}: 1/2 {o['half']:+.2f}, kappa free {o['kappa_free']:+.2f}, stars free {o['mass_free']:+.2f}; expected at 1/2 {o['exp_half'][0]:+.2f} if L true, {o['exp_half'][1]:+.2f} if RM-v true; kappa free {o['exp_free'][0]:+.2f} / {o['exp_free'][1]:+.2f}")
            P(f" {kern:7s} {f:9s} {rn:5s} " + "\n                          ".join(line))
P(" random-only errors (information, no weight), kappa free, headline kernel, all bins, with the 2 % floor / without it:")
for f in FOOTS:
    for v in VERS:
        a = kfree(TAB["mono", v, "s1"], f, RO[1], RO[2], SEL["all"]); b = kfree(TAB["mono", v, "s1"], f, RO[1], RO[2], SEL["all"], 0.0)
        CMP[f"random|{f}|{v}"] = [a, b]; P(f"   {f:9s} {v:4s} chi2 {a:.1f} / {b:.1f} of 39")

# ------------------------------------------------------------------ L2 against the action's own equation
P("\n== L2 (QUMOND form, adopted kernel) against HLZ1's solver of div(mu grad Phi) = 4 pi G rho, central row, kappa = 1/2")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_10/HLZ1_helmholtz_curl_term"))
import hlz1_core as C
g = C.Grid(dR=0.1, R_u=20.0, dz0=0.01, fmax=3000.0, growth=1.07, z_u=0.0)
rho = N516["rho_mcm"]
with np.errstate(over="ignore"): Mc = g.cell_mass(rho)
Mt = 2 * Mc.sum(); rq = np.array([6.25, 8.122, 10, 12, 15, 20, 26.0]); AQ = {}
set_kernel("adopted")
for f in FOOTS:
    a0 = A0[f]; pN, p0 = C.solve_qumond(g, Mc, C.phi_newton_point(Mt), C.phi_law_point(Mt, a0), a0)
    pA, it, ch = C.solve_aqual(g, Mc, C.phi_law_point(Mt, a0), a0, p0, tol=1e-5, region=60)
    va = np.sqrt(rq * C.midplane_gR(g, pA, rq)); vq = np.sqrt(rq * C.midplane_gR(g, p0, rq)); v5 = v_l2(rowB1["s1"], a0, rq); v1 = v_l1(rowB1["s1"], a0, rq)
    AQ[f] = dict(R=rq.tolist(), action=va.tolist(), cfg516=v5.tolist(), L1=v1.tolist())
    P(f" {f:9s} R       " + " ".join(f"{x:7.2f}" for x in rq)); P("           action  " + " ".join(f"{x:7.1f}" for x in va)); P("           L2      " + " ".join(f"{x:7.1f}" for x in v5)); P("           L1      " + " ".join(f"{x:7.1f}" for x in v1))
    check(np.max(np.abs(v5 / va - 1)) < 0.01, f"C6 [{f}] L2 agrees with the action's own field: max dev {np.max(np.abs(v5 / va - 1)):.4f} (< 0.01); {it} steps, last change {ch:.0e}")
set_kernel("mono")

# ------------------------------------------------------------------ added after the first run (DEPARTURES.md 1): why the full range and its two halves differ
P("\n== added after the first run: the overall-level term. pull = shift of the whole curve the best fit uses, in units of its 3 % error (positive: data above the model); and kappa with that term dropped")
ADD = {"pull": {}, "rows": {}, "g12": {}}


def pull(V_, st_, M):
    C_ = np.diag(st_ ** 2 + (K.FLOOR * M) ** 2) + np.outer(K.NORM * V_, K.NORM * V_); return float(K.NORM * V_ @ np.linalg.solve(C_, V_ - M))


for kern in ("mono", "adopted"):
    for f in FOOTS:
        for rn, sel in SEL.items():
            line = []
            for v in VERS:
                t = TAB[kern, v, "s1"]; b = RES[kern, v][f, rn]["rows"]["s1"]["best"]
                p1, p2 = pull(V[sel], ST[sel], t(A0[f] * b / 0.5)[sel]), pull(V[sel], ST[sel], t(A0[f])[sel])
                c = np.array([chi2(V[sel], ST[sel], t(a0_fit(k, f))[sel], norm=0.0) for k in KW]); i = int(np.argmin(c))
                ADD["pull"][f"{kern}|{f}|{rn}|{v}"] = dict(at_best=p1, at_half=p2, no_level_best=float(KW[i]), no_level_r68=fine(KW, c, 1.0), no_level_chi2=float(c[i]))
                line.append(f"{v} pull {p1:+.2f} (at 1/2 {p2:+.2f}); without the term {KW[i]:.3f} ({iv(fine(KW, c, 1.0))}) chi2 {c[i]:.1f}")
            P(f" {kern:7s} {f:9s} {rn:5s} " + " | ".join(line))

P("\n== added: how far the DR4 score's in-plane rows move (kappa = 1/2; census band = five rows; headline kernel). RM-v and L2 equal the sealed tables")
rs = np.arange(15.0, 27.5 + 1e-9, 0.5); r5 = np.array([30.0, 40, 50, 60]); MEAS = {"Vc_R0": (229.1, 9.8), "V20": (202.5, 8.8)}
for f in FOOTS:
    for v in VERS:
        q = {}
        for l, m in rowB1.items():
            vv = VF[v](m, A0[f], np.concatenate([[8.122, 20.0], rs, r5])); q[l] = dict(Vc_R0=vv[0], V20=vv[1], slope=N532["slope"](rs, vv[2:-4], vv[2:-4] / 100, 15.0, 27.5)[0], P5=vv[-4:].tolist(), P5_slope=float(np.polyfit(np.log(r5), np.log(vv[-4:]), 1)[0]))
        ADD["rows"][f"{f}|{v}"] = q; bd = lambda k: (min(x[k] for x in q.values()), max(x[k] for x in q.values()))
        ds = {k: max(0.0, bd(k)[0] - MEAS[k][0], MEAS[k][0] - bd(k)[1]) / MEAS[k][1] for k in MEAS}
        P(f" {f:9s} {v:4s} V(R0) {bd('Vc_R0')[0]:.1f}-{bd('Vc_R0')[1]:.1f} (d {ds['Vc_R0']:.2f}) | V(20) {bd('V20')[0]:.1f}-{bd('V20')[1]:.1f} (d {ds['V20']:.2f}) | slope 15-27.5 {bd('slope')[0]:+.3f}..{bd('slope')[1]:+.3f} | V(30,40,50,60) central " + ", ".join(f"{x:.1f}" for x in q["s1"]["P5"])
          + f", slope {q['s1']['P5_slope']:+.3f} | pull V^2/R at R0 {q['s1']['Vc_R0'] ** 2 / 8.122 / 3.0857e19 * 1e16:.3f}e-10 (band {bd('Vc_R0')[0] ** 2 / 8.122 / 3.0857e19 * 1e16:.3f}-{bd('Vc_R0')[1] ** 2 / 8.122 / 3.0857e19 * 1e16:.3f}) m/s^2")

P("\n== added: gate row G12 (LFL1's rule: chi2 of the predicted halo minus form B's, preference at 9), ESTIMATE = record's value minus the rise in form B's chi2, stars free inside each census band")
W2 = json.load(open(os.path.join(ROOT, "closure_2026_12_07/MWK2_census_corners_on_the_law/mwk2.json")))["scores"]
for kern, kk in (("mono", "mono"), ("adopted", "law")):
    set_kernel(kern)
    for t in ("mcm", "H1", "H2", "H3"):
        s0, ds_ = CEN[t]["M"] / 5.43e10, CEN[t]["err"] / 5.43e10; sg = np.linspace(s0 - ds_, s0 + ds_, 9); sf = np.linspace(s0 - ds_, s0 + ds_, 201)
        mk = (lambda s, t=t: Mix([(bh[t], s), (N532["b_gas"], 1.0)])) if t != "mcm" else (lambda s: K.b1mix(s)[0])
        for f in FOOTS:
            c = {v: min(chi2(V, ST, m) for m in CubicSpline(sg, np.array([VF[v](mk(s), A0[f], R) for s in sg]))(sf)) for v in VERS}
            r = W2[kk][t][f]; e = {v: r["delta"] - (c[v] - c["RMv"]) for v in ("L1", "L2")}
            ADD["g12"][f"{kern}|{t}|{f}"] = dict(record=r["delta"], record_chi2=r["chi2_F"], mine=c, est=e)
            P(f" {kern:7s} {t:3s} {f:9s} record {r['delta']:+.2f} ({r['word']}; chi2 {r['chi2_F']:.2f}, mine {c['RMv']:.2f}) -> L1 {e['L1']:+.1f}, L2 {e['L2']:+.1f}")
set_kernel("mono")

P("\n== added: the chi2 difference (kappa free, all bins, central row) against what each version predicts; spread of such a difference = 2 sqrt(expected size)")
for kern in ("mono", "adopted"):
    for f in FOOTS:
        for v in ("L1", "L2"):
            o = CMP[f"{kern}|{f}|all|{v}"]; ob, eL, eR = o["kappa_free"], o["exp_free"][0], o["exp_free"][1]
            P(f" {kern:7s} {f:9s} {v}: seen {ob:+.2f}; {v} true {eL:+.2f} +- {2 * math.sqrt(-eL):.1f} ({(ob - eL) / 2 / math.sqrt(-eL):+.1f} sigma off); RM-v true {eR:+.2f} +- {2 * math.sqrt(eR):.1f} ({(ob - eR) / 2 / math.sqrt(eR):+.1f} sigma off)")
P("== added: stellar mass wanted at kappa = 1/2 (all bins) against MWH1's heaviest halo-free corner H3, 4.70 +- 0.47e10 (its disc shape differs from McMillan's), in sigma")
for kern in ("mono", "adopted"):
    P(f" {kern:7s} " + " | ".join(f"{f} {v} {(MS[f'{kern}|{f}|all|{v}']['M'] - 4.701) / math.hypot(0.468, (MS[f'{kern}|{f}|all|{v}']['r68'][1] - MS[f'{kern}|{f}|all|{v}']['r68'][0]) / 2):+.1f}" for f in FOOTS for v in VERS))

J = dict(bins=dict(R=R.tolist(), V=V.tolist(), stat=ST.tolist()), scans={f"{k}|{v}|{f}|{rn}": o for (k, v), d_ in RES.items() for (f, rn), o in d_.items()},
         halo_free=HF, diag={f"{v}|{f}|{rn}": o for v, d_ in DIAG.items() for (f, rn), o in d_.items()}, bias=BIAS, stellar_mass=MS, compare=CMP, action_field=AQ, added=ADD)
json.dump(J, open(os.path.join(HERE, "sho36_tables.json"), "w"), indent=0)
P(f"\n{'ALL CONTROLS PASS' if not FAILS else str(len(FAILS)) + ' FAIL'}; {time.time() - T0:.0f} s")
open(os.path.join(HERE, "sho36.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(1 if FAILS else 0)
