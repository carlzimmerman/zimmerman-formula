"""V4K1 item 3: the eps regulator on the record's G11a grader (read-only), cluster outskirts and SPARC (information).

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Harness: GLX1's prefix of ISO1's KRR1 build, exec'd read-only exactly as G11R1 does (no file of theirs is written).
Reading (i): EGA1's BLAWPT (bare law + linear neighbours) with nu(y) -> nu_eps(y); K0 at eps = 0 vs EGA1 (rel 1e-9).
Reading (ii): ISO1's R6cX CENTRAL (the record's W1, 199.1 / 195.8) with each lens's enclosed mass times x_eps/x_L at
its baryonic y (isolated-lens upper bound on the shift); K0 at eps = 0 vs ISO1 (rel 1e-9).
    python3 -I -B v4k1_g11a.py   -> v4k1_g11a.json / .out
"""
import json, math, os, sys, time, glob, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
GLX = os.path.join(REPO, "closure_2026_12_09", "GLX1_g11a_cold_layout_neighbours")
T0 = time.time(); LOG = []; RES = dict(lane="V4K1", part="item 3 (G11a, clusters, SPARC)", checks={}, rows={})
def out(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def save():
    json.dump(RES, open(os.path.join(HERE, "v4k1_g11a.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))
    open(os.path.join(HERE, "v4k1_g11a.out"), "w").write("\n".join(LOG) + "\n")
out("# V4K1 v4k1_g11a.py. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. "
    "kappa = 1/2, 5.41 and L* FITTED.")
EPS = 2e-3

def x_law(y):
    y = np.asarray(y, float); return y * (0.5 + np.sqrt(0.25 + 1.0 / y))
def x_eps(y, eps):
    y = np.asarray(y, float); b = y - eps; return 0.5 * (b + np.sqrt(b * b + 4.0 * y))
def ratio(y, eps): return x_eps(y, eps) / x_law(y)

# ---- the harness (GLX1 prefix), read-only
CSRC = open(os.path.join(GLX, "glx1_core.py")).read(); CC = {"__file__": os.path.join(GLX, "glx1_core.py"), "__name__": "glx1_core_lib"}
_a = sys.argv; sys.argv = [CC["__file__"]]
exec(compile(CSRC[:CSRC.index("# ================= K0 and the ladder (step 1)")], CC["__file__"], "exec"), CC); sys.argv = _a
NS, LAY, comps, corners, grade, line, node = (CC[k] for k in ("NS", "LAY", "comps", "corners", "grade", "line", "node"))
GROUPS = list(NS["GROUPS"]); FOOTS = ("canonical", "alt"); A0F = NS["A0"]
out(f"harness loaded (GLX1 prefix of ISO1's KRR1 build), KA pass {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
ISOJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
EGJ = json.load(open(os.path.join(REPO, "closure_2026_12_09", "EGA1_elastic_mass_slope_action", "ega1_g11a.json")))
M3_layout = NS["M3_formB"]; M3_LCDM0 = NS["M3_lcdm"]

def blaw_factory(f, eps):   # EGA1's M3_blaw_factory with nu -> nu_eps (eps = 0 is EGA1's verbatim)
    def mk(Ms, z):
        Mg = Ms * (1 + 10 ** (-0.69 * math.log10(Ms) + 6.63))
        def M3(r):
            r = np.maximum(np.asarray(r, float), 1e-12); y = 6.67430e-11 * Mg * 1.98847e30 / (r * 3.0856775814913673e22) ** 2 / A0F[f]
            return Mg * (0.5 + np.sqrt(0.25 + 1.0 / y)) if eps == 0.0 else Mg * x_eps(y, eps) / y
        return M3
    return mk
def layout_eps(eps):
    def M3(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
        M0 = M3_layout(f, Mb, z, k, sup, mult, t1)
        if eps == 0.0: return M0
        rM = NS["rM_Mpc"](Mb, A0F[f])
        return lambda r, M0=M0, rM=rM: M0(r) * ratio((rM / np.maximum(np.asarray(r, float), 1e-12)) ** 2, eps)
    return M3

def gsum(g): return {k: dict(logA=g[k]["logA"], sigma=g[k]["sigma"], nsig=g[k]["nsig"], pass_=bool(g[k]["pass_"])) for k in GROUPS} | dict(chi2=g["chi2"], n=g["n"], p=g["p"], pass_=bool(g["pass_"]))

ALLK0 = True
for f in FOOTS:
    for reading in ("i_BLAWPT", "ii_R6cX"):
        R = {}
        for eps in (0.0, EPS):
            if reading == "i_BLAWPT":
                NS["M3_lcdm"] = blaw_factory(f, eps); cc = comps("L", f, 2, "S1"); NS["M3_lcdm"] = M3_LCDM0
                ref = EGJ["runs"][f"BLAWPT|{f}"]["CENTRAL"]["chi2"]
            else:
                LAY.update(name="C0", scale=1.0); NS["M3_formB"] = layout_eps(eps); cc = comps("B", f, 3, "R6cX"); NS["M3_formB"] = M3_layout
                ref = ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]
            g = grade(corners(cc, "a1", "LIN", f)["CENTRAL"]); R[f"eps{eps:g}"] = gsum(g)
            out(f"[{f}|{reading}|eps {eps:g}] {line(g)}")
            if eps == 0.0:
                rel = abs(g["chi2"] / ref - 1); ok = rel <= 1e-9; ALLK0 &= ok
                RES["checks"][f"K0|{f}|{reading}"] = dict(chi2=g["chi2"], ref=ref, rel=rel, pass_=ok)
                out(f"  K0 [{f}|{reading}] chi2 {g['chi2']:.10f} vs record {ref:.10f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}")
        # frozen rule: a passing group flips, or a failing group moves away from 0 by >= 1 sigma
        a, b = R["eps0"], R[f"eps{EPS:g}"]; bad = []
        for k in GROUPS:
            dl = b[k]["logA"] - a[k]["logA"]; away = (abs(b[k]["logA"]) - abs(a[k]["logA"])) / a[k]["sigma"]
            R.setdefault("shift", {})[k] = dict(dlogA=dl, away_in_sigma=away)
            if a[k]["pass_"] and not b[k]["pass_"]: bad.append(f"{k} flips PASS -> FAIL")
            elif (not a[k]["pass_"]) and away >= 1.0: bad.append(f"{k} moves away by {away:.2f} sigma")
        R["bad"] = bad; R["dchi2"] = b["chi2"] - a["chi2"]
        out(f"  [{f}|{reading}] eps shift dlogA: " + " ".join(f"{k} {R['shift'][k]['dlogA']:+.4f} ({R['shift'][k]['away_in_sigma']:+.2f} s away)" for k in GROUPS)
            + f" | dchi2 {R['dchi2']:+.2f} | rule: {bad or 'no row moves that way'}")
        RES["rows"][f"G11a|{f}|{reading}"] = R
        save()

# ---- radii covered by the record's G11a data, and anything beyond 3 Mpc
RR = np.asarray(CC["RR0"]); RES["rows"]["G11a_radii_Mpc"] = [float(RR.min()), float(RR.max())]
out(f"\nG11a data radii {RR.min():.3f} - {RR.max():.3f} Mpc (B21; the record's raw K1000 stack RAW11 also ends at 3 Mpc)")
for f in FOOTS:
    for lg in (10.45, 10.7, 10.9):
        Mb = 10 ** lg; rM = NS["rM_Mpc"](Mb, A0F[f])
        rr = np.array([1.0, 3.0, 5.0, 10.0]); y = (rM / rr) ** 2
        out(f"[{f}] isolated log M_b {lg}: r_M {rM * 1e3:.1f} kpc; g_eps/g_law at 1, 3, 5, 10 Mpc: " + ", ".join(f"{v:.3f}" for v in ratio(y, EPS))
            + f"; 500 r_M = {500 * rM:.2f} Mpc")

# ---- cluster outskirts (information: the proposal puts clusters on the wall, AQUAL off)
out("\nCluster outskirts: DOES NOT APPLY (the proposal's clusters sit on the DBI wall, AQUAL off). Beside, if AQUAL held:")
for M, lab in ((5e14, "X-COP-like 5e14 Msun"), (1e14, "1e14 Msun")):
    for f in FOOTS:
        rr = np.array([1.42, 2.0, 3.0]) * 3.0856775814913673e22; y = 6.67430e-11 * M * 1.98847e30 / rr ** 2 / A0F[f]
        out(f"  [{f}] {lab}: x_law at 1.42/2/3 Mpc " + ", ".join(f"{v:.3f}" for v in x_law(y)) + "; dlog g (eps) "
            + ", ".join(f"{v:+.4f}" for v in np.log10(ratio(y, EPS))))

# ---- SPARC outermost points (information): rotmod files on disk
files = sorted(glob.glob(os.path.join(REPO, "real_research", "data", "sparc_data", "*_rotmod.dat")))
KPC = 3.0856775814913673e19
for f in FOOTS:
    sh = []
    for fn in files:
        try:
            rows = [l.split() for l in open(fn) if l.strip() and not l.startswith("#")]
            r, vg, vd, vb = (float(rows[-1][i]) for i in (0, 3, 4, 5))
        except Exception:
            continue
        gb = (vg * abs(vg) + 0.5 * vd * abs(vd) + 0.7 * vb * abs(vb)) * 1e6 / (r * KPC)   # Upsilon 0.5 / 0.7 (SPARC convention)
        if gb <= 0: continue
        sh.append(float(np.log10(ratio(gb / A0F[f], EPS))))
    sh = np.array(sh); RES["rows"][f"SPARC_last|{f}"] = dict(n=len(sh), median=float(np.median(sh)), worst=float(sh.min()))
    out(f"[{f}] SPARC outermost points (n {len(sh)}): dlog g from eps median {np.median(sh):+.4f}, worst {sh.min():+.4f} dex (information)")

RES["K0_all"] = bool(ALLK0)
bad_all = {k: v["bad"] for k, v in RES["rows"].items() if k.startswith("G11a|")}
word = "NOT DECIDED (K0 failed)" if not ALLK0 else ("EXCLUDED" if any(bad_all.values()) else "SURVIVES")
RES["eps_word_G11a"] = word; RES["eps_rows_bad"] = bad_all
out(f"\nEPS on G11a (frozen rule): {word}; rows: {bad_all}")
RES["peak_rss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6; RES["seconds"] = round(time.time() - T0, 1)
out(f"peak RSS {RES['peak_rss_MB']:.0f} MB; wall {RES['seconds']:.0f} s")
save()
