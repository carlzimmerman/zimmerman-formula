"""BFG1 part D, galaxies: the orbit-count lock proxy K_orb on the record's G10c rows, graded with G10C_FIRST's five words.
Spec: FROZEN_CRITERIA.md (committed alone first). Rows: LAW1 rows() (MASTER_SCREEN G10cHarness + q_table), read only.
Off-states: OFF-R (rules 3 + 5: reference cold layout, rgk1 mode 0) and OFF-N (bare Newton, bracket).
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing; changes no gate word. No network.
Env BFG1_MUTATE: "lockall" (N_c = 1e-6), "coldzero" (OFF-R cold x 0), "a0x10" (g_N x 10 in the proxy)."""
import os, sys, io, json, math, contextlib
import numpy as np
from scipy.integrate import quad

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
L1P = os.path.join(REPO, "closure_2026_12_09/LAW1_varying_law_search")
if L1P not in sys.path: sys.path.insert(0, L1P)
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import law1_core as L1
MUT = os.environ.get("BFG1_MUTATE", "")
TAG = (f"_MUTATE_{MUT}" if MUT else "") + ("_D1" if os.environ.get("BFG1_SPEC", "frozen") == "D1" else "")
FOOT = ("canonical", "alt"); A0 = L1.A0; G = L1.G; KPC = L1.KPC; MSUN = L1.MSUN
G10C = L1.G10C
OUT = dict(lane="BFG1", part="D galaxies", mutate=MUT, checks={}, foot={})
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

# ---------------- t0: age of the record's flat background (H0 67.4, Omega_L 0.6847), same on both footings
H0 = 67.4e3 / 3.0856775814913673e22; OL = 0.6847; OM = 1 - OL
t0 = quad(lambda a: 1.0 / (a * H0 * math.sqrt(OM / a ** 3 + OL)), 1e-12, 1.0, limit=200)[0]
GYR = 3.15576e16
P(f"t0 = {t0 / GYR:.4f} Gyr (flat, H0 67.4, Omega_L 0.6847)")
OUT["t0_Gyr"] = t0 / GYR
NC_PRIMARY = 1e-6 if MUT == "lockall" else 1.0

# ---------------- the record's reference layout (rgk1, mode 0)
RG = np.load(os.path.join(REPO, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"))
LMG = RG["LMG"]; FOOTL = list(RG["foots"]); VI = list(RG["variants"]).index("c")
def m_nfw(y):
    y = np.asarray(y, float); return np.log1p(y) - y / (1.0 + y)
def C_R(foot, Mb, R):
    """enclosed reference cold mass in units of M_b at radius R (m), nearest log M_b node, z = 0."""
    fi = FOOTL.index(foot); lg = np.log10(Mb)
    i = np.abs(LMG[None, :] - lg[:, None]).argmin(axis=1)
    X, xs, xta, mt = (RG[k][fi, VI, i, 0] for k in ("X", "xs", "xta", "mt"))
    rM = np.sqrt(G * Mb * MSUN / A0[foot])
    x = R / rM
    return X * m_nfw(np.minimum(x, xta) / xs) / mt, dict(X=X, xs=xs, xta=xta, mt=mt, x=x, lg_node=LMG[i])

def nu_B(y): return L1.nu_B(y)

def five(D_pred, disp, r):
    med = lambda k: float(np.median(D_pred[r[k]]))
    o = dict(hud=med("hud"), all=med("sp"), faint=med("faint"), gasrich=med("gasrich"),
             rms=float(np.sqrt(np.mean(disp[r["sp"]] ** 2))))
    ci = G10C["ci"]
    w = dict(line105=o["hud"] >= G10C["line105"], all=ci["all"][0] <= o["all"] <= ci["all"][1],
             faint=ci["faint"][0] <= o["faint"] <= ci["faint"][1],
             gasrich=ci["gasrich"][0] <= o["gasrich"] <= ci["gasrich"][1], rms=o["rms"] <= G10C["w3"])
    return o, {k: bool(v) for k, v in w.items()}

for foot in FOOT:
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        r = L1.rows(foot)
    a0 = A0[foot]; nu = r["nu"]; D = r["D"]; R = r["R"]
    y = 1.0 / ((nu - 0.5) ** 2 - 0.25); gN = y * a0                       # LAW1 rows(): y from the footing's nu
    SPEC = os.environ.get("BFG1_SPEC", "frozen")                        # "D1": the table's g_self at R_out (DEPARTURES D1)
    gS = gN if SPEC == "frozen" else r["g"]
    gNp = gS * (10.0 if MUT == "a0x10" else 1.0)
    V = np.sqrt(10.0 ** D * nu_B(gNp / a0) * gNp * R)                    # observed speed at R_out
    N = t0 * V / (2 * math.pi * R)
    Mb = gS * R ** 2 / G / MSUN
    CR, pr = C_R(foot, Mb, R)
    if MUT == "coldzero": CR = CR * 0.0
    res = dict(V_hud_kms=np.percentile(V[r["hud"]] / 1e3, [10, 50, 90]).tolist(), N_hud=np.percentile(N[r["hud"]], [0, 10, 50, 90, 100]).tolist(),
               N_sp=np.percentile(N[r["sp"]], [0, 10, 50, 90, 100]).tolist(),
               lgMb_hud_med=float(np.median(np.log10(Mb[r["hud"]]))), CR_hud_med=float(np.median(CR[r["hud"]])),
               x_hud_med=float(np.median(pr["x"][r["hud"]])))
    # K0: all locked reproduces the record; K3 planted
    o0, w0 = five(D, np.zeros_like(D), r)
    res["K0_all_locked"] = dict(o=o0, w=w0)
    plantD = np.where(r["hud"], D + np.log10(nu), D)
    oK3, _ = five(plantD, np.where(r["hud"], np.log10(nu), 0.0), r)
    k3 = abs(oK3["hud"] - float(np.median((D + np.log10(nu))[r["hud"]])))
    OUT["checks"][f"K3_planted|{foot}"] = dict(diff=k3, pass_=bool(k3 == 0.0))
    def grade_nc(Nc, off):
        free = N < Nc
        gr = (1.0 + CR) if off == "OFF-R" else np.ones_like(D)
        disp = np.where(free, np.log10(nu / gr), 0.0)
        o, w = five(D + disp, disp, r)
        return dict(Nc=Nc, off=off, free_hud=int(free[r["hud"]].sum()), free_sp=int(free[r["sp"]].sum()),
                    free_faint=int(free[r["faint"]].sum()), o=o, w=w, nwords=int(sum(w.values())), all5=bool(all(w.values())))
    res["primary"] = {off: grade_nc(NC_PRIMARY, off) for off in ("OFF-R", "OFF-N")}
    scan = {off: [grade_nc(float(nc), off) for nc in np.geomspace(0.1, 100.0, 41)] for off in ("OFF-R", "OFF-N")}
    res["scan_pass_Nc"] = {off: [s["Nc"] for s in scan[off] if s["all5"]] for off in scan}
    res["scan_best"] = {off: max(scan[off], key=lambda s: (s["nwords"], s["o"]["hud"])) for off in scan}
    res["scan"] = {off: [(round(s["Nc"], 4), s["nwords"], round(s["o"]["hud"], 4), round(s["o"]["all"], 4), round(s["o"]["faint"], 4),
                          round(s["o"]["rms"], 4), s["free_hud"], s["free_sp"]) for s in scan[off]] for off in scan}
    # HUD-only bound: every HUD free, every SPARC locked (the most a perfect proxy could give)
    res["perfect_split"] = {}
    for off in ("OFF-R", "OFF-N"):
        gr = (1.0 + CR) if off == "OFF-R" else np.ones_like(D)
        disp = np.where(r["hud"], np.log10(nu / gr), 0.0); o, w = five(D + disp, disp, r)
        res["perfect_split"][off] = dict(o=o, w=w)
    OUT["foot"][foot] = res
    P(f"\n=== {foot}: N_orb HUD pct(0,10,50,90,100) {np.round(res['N_hud'], 2).tolist()}  SPARC {np.round(res['N_sp'], 2).tolist()}")
    P(f"  HUD median log M_b {res['lgMb_hud_med']:.2f}, x = R_out / r_M {res['x_hud_med']:.1f}, OFF-R cold C_R {res['CR_hud_med']:.2f} M_b")
    P(f"  K0 all locked: {o0}  words {w0}")
    for off in ("OFF-R", "OFF-N"):
        g = res["primary"][off]
        P(f"  PRIMARY N_c = {NC_PRIMARY:g} {off}: free HUD {g['free_hud']}/105, free SPARC {g['free_sp']}/153 (faint {g['free_faint']}); "
          f"HUD med {g['o']['hud']:+.4f} all {g['o']['all']:+.4f} faint {g['o']['faint']:+.4f} gas {g['o']['gasrich']:+.4f} rms {g['o']['rms']:.4f} -> {g['w']}")
        ps = res["perfect_split"][off]
        P(f"  perfect split {off}: HUD med {ps['o']['hud']:+.4f} -> line105 {ps['w']['line105']}")
        P(f"  scan N_c passing all five ({off}): {[round(x, 3) for x in res['scan_pass_Nc'][off]]}; best {res['scan_best'][off]['nwords']}/5 at N_c {res['scan_best'][off]['Nc']:.3f}")

# Sun in the Milky Way (the record's numbers)
R0 = 8.2 * KPC; V0 = 229.8e3
OUT["N_sun"] = t0 * V0 / (2 * math.pi * R0); P(f"\nN_orb at the Sun (8.2 kpc, 229.8 km/s): {OUT['N_sun']:.1f}")
for k, v in OUT["checks"].items(): P(f"check {k}: {v}")
json.dump(OUT, open(os.path.join(HERE, f"bfg1_g10c{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"bfg1_g10c{TAG}.out"), "w").write("\n".join(LOG) + "\n")
