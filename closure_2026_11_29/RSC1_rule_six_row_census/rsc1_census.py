#!/usr/bin/env python3
"""RSC1 (criteria committed alone before this file): the 45 scorecard rows under the adopted rule 6, the law unscaled
inside the third caustic of the clock with XJ1's exact junction. For each row and footing: is the row's existing reading
a reading of the adopted form (classes U, G, L, L*, N, NP of FROZEN_CRITERIA.md section 2).
- The layout is XJ1's own code: the prefix of xj1_lens3.py up to its boundary marker, executed read-only as xj1_mw.py
  does, and profile_E(footing, log M_b, z, "k3"). Nothing of that lane is edited.
- Projected mass inside R of a spherical cold mass C(r): C(R) + integral_R^r_ta [1 - sqrt(1 - R^2/r^2)] dC(r).
  python3 -I -B rsc1_census.py            -> rsc1_census.json / .out
  python3 -I -B rsc1_census.py --mutate   -> rsc1_census_MUTATE.json / .out (wrong twin: R_fold in place of R_3)
Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math, csv, time, io, contextlib
import numpy as np
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
KCASE = 1.0 if MUT else "k3"                                # wrong twin: the first caustic (R_fold)
LINE = 0.02                                                 # dex, frozen
G_SI, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
sys.argv = _argv
halo, profile_E, Mph, surf_kpc = NS["halo"], NS["profile_E"], NS["Mph"], NS["surf_kpc"]

def layout(ft, lMb, z):
    X, xs, xta, xf, rM = halo(ft, lMb, z); pcs, M3, inf = profile_E(ft, lMb, z, KCASE); k = rM / KPC
    return dict(X=X, xta=xta, k=k, R3=inf["xset"] * k, Rfold=xf * k, Rta=xta * k, t=inf["t"], M3=M3,
                law=(lambda x, X=X: np.minimum(Mph(x), X)))
def mratio(L, r_kpc):
    x = r_kpc / L["k"]; return float((1.0 + float(L["M3"](x))) / (1.0 + float(L["law"](x))))
def projector(C, x0, xmax, n=3000):
    """projected cold mass inside x0 of a spherical cumulative mass C(x), integrated to xmax."""
    if x0 >= xmax: return float(C(xmax))
    g = np.geomspace(x0, xmax, n + 1); mid = np.sqrt(g[1:] * g[:-1]); c = np.asarray(C(g), float)
    return float(c[0] + np.sum((1.0 - np.sqrt(np.clip(1.0 - (x0 / mid) ** 2, 0.0, None))) * np.diff(c)))
def pratio(L, R_kpc):
    x0 = R_kpc / L["k"]; return (1.0 + projector(L["M3"], x0, L["xta"])) / (1.0 + projector(L["law"], x0, L["xta"]))
def dex(x): return math.log10(x)
def has(path, text):
    ok = text in open(os.path.join(REPO, path)).read()
    if not ok: P(f"QUOTE NOT FOUND in {path}: {text!r}")
    return ok

# ------------------------------------------------------------------ known answers
P(f"RSC1 census{' (WRONG TWIN: R_fold in place of R_3)' if MUT else ''}. Layout: XJ1's profile_E at {'R_fold' if MUT else 'the third caustic'}; line {LINE} dex.")
LMW = math.log10(6.681e10); MW = {ft: layout(ft, LMW, 0.0) for ft in FOOTS}
KA2T = {"canonical": {150: 10.7 / 10.4, 200: 13.8 / 13.7, 273: 17.5 / 18.6}, "alt": {150: 11.3 / 11.4, 200: 14.3 / 15.1, 273: 18.0 / 20.4}}
ka1 = all(abs(MW[ft]["R3"] - 99.0) <= 1.0 and abs(MW[ft]["Rfold"] - 186.0) <= 1.0 for ft in FOOTS)
ka2d = max(abs(mratio(MW[ft], r) - v) for ft in FOOTS for r, v in KA2T[ft].items()); ka2 = ka2d <= 0.01
def sis(x): return np.minimum(np.asarray(x, float), 1.0)
ka3d = max(abs(projector(sis, u, 5.0) / (u * math.acos(u) + 1.0 - math.sqrt(1.0 - u * u)) - 1.0) for u in (0.05, 0.2, 0.5)); ka3 = ka3d <= 1e-3
for ft in FOOTS: P(f"[{ft}] Milky Way, log M_b {LMW:.3f}, z 0: R_set {MW[ft]['R3']:.1f} kpc, R_fold {MW[ft]['Rfold']:.1f} kpc, t {MW[ft]['t']:.3f}; mass over the law's at 150 / 200 / 273 kpc " + " / ".join(f"{mratio(MW[ft], r):.4f}" for r in (150, 200, 273)))
P(f"KA1 (R_3 99 +- 1 kpc, R_fold 186 +- 1 kpc, both footings): {'PASS' if ka1 else 'FAIL'}")
P(f"KA2 (mass ratios against xj1_mw.out's printed lines, max dev {ka2d:.4f}, line 0.01): {'PASS' if ka2 else 'FAIL'}")
P(f"KA3 (projector on a cut isothermal sphere, max rel dev {ka3d:.1e}, line 1e-3): {'PASS' if ka3 else 'FAIL'}")
KA_OK = ka1 and ka2 and ka3
RES = dict(lane="RSC1", twin=MUT, line_dex=LINE, KA=dict(KA1=ka1, KA2=ka2, KA2_max_dev=ka2d, KA3=ka3, KA3_max_rel=ka3d, ok=KA_OK), rows={},
           note="Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
def finish():
    RES["runtime_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0
    P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, one process.")
    P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
    json.dump(RES, open(os.path.join(HERE, f"rsc1_census{TAG}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"rsc1_census{TAG}.out"), "w").write("\n".join(OUT) + "\n")
if not KA_OK:
    P("A known answer fails: no class is printed."); finish(); sys.exit(1 if not MUT else 0)

ROWS = {}
def row(n, name, cls, detail, src, fragile=None):
    """cls, detail: dict footing -> value (or one value for both)."""
    c = cls if isinstance(cls, dict) else {ft: cls for ft in FOOTS}; d = detail if isinstance(detail, dict) else {ft: detail for ft in FOOTS}
    fr = fragile or {ft: False for ft in FOOTS}
    ROWS[n] = dict(row=n, name=name, cls=c, detail=d, source=src, fragile=fr)
def contain_class(ratios_by_bracket):
    """ratios_by_bracket: dict bracket -> largest r / R_3. Central bracket '0'."""
    c = "L" if ratios_by_bracket["0"] <= 1.0 else None
    flips = any((v <= 1.0) != (ratios_by_bracket["0"] <= 1.0) for v in ratios_by_bracket.values())
    return c, flips

# ------------------------------------------------------------------ rows 1, 3, 4: SPARC containment (XJ1)
xc = json.load(open(os.path.join(XJ, "xj1_contain.json")))["footings"]
sp = {ft: {u: (xc[ft][u]["R_3"]["n_beyond"], xc[ft][u]["R_3"]["worst_ratio"], xc[ft][u]["R_3"]["worst"]) for u in ("ups0.5", "ups0.3", "ups0.8")} for ft in FOOTS}
for n, nm in ((1, "SPARC rotation curves"), (3, "What is not baryons, by shape"), (4, "Massive SPARC spirals")):
    row(n, nm, {ft: ("L" if all(v[0] == 0 for v in sp[ft].values()) else "N") for ft in FOOTS},
        {ft: "galaxies beyond R_3 at mass-to-light 0.5 / 0.3 / 0.8: " + " / ".join(str(sp[ft][u][0]) for u in ("ups0.5", "ups0.3", "ups0.8")) + f"; largest r / R_3 {max(v[1] for v in sp[ft].values()):.3f}" for ft in FOOTS},
        "XJ1 xj1_contain.json")
# ------------------------------------------------------------------ Milky Way rows
def mw_row(n, nm, rmax, src):
    cls, det, fr = {}, {}, {}
    for ft in FOOTS:
        br = {b: rmax / layout(ft, LMW + d, 0.0)["R3"] for b, d in (("0", 0.0), ("-", -0.2), ("+", 0.2))}
        if br["0"] <= 1.0: cls[ft] = "L"; det[ft] = f"largest radius {rmax:g} kpc; r / R_3 {br['0']:.3f} ({br['-']:.3f} / {br['+']:.3f} at M_b -0.2 / +0.2 dex)"
        else:
            dm = max(abs(dex(mratio(MW[ft], r))) for r in np.linspace(MW[ft]["R3"], rmax, 41))
            cls[ft] = "L*" if dm <= LINE else "N"; det[ft] = f"largest radius {rmax:g} kpc is beyond R_3 ({MW[ft]['R3']:.0f} kpc); largest mass change {dm:.4f} dex (at {rmax:g} kpc: {dex(mratio(MW[ft], rmax)):+.4f})"
        fr[ft] = any((v <= 1.0) != (br["0"] <= 1.0) for v in br.values())
    row(n, nm, cls, det, src, fr)
mw_row(2, "Solar System", 20.0, "criteria section 3 (Milky Way, 20 kpc)")
mw_row(27, "Halo stars directly, 20 to 80 kpc", 80.0, "RAW1, MWT1 (20 to 80 kpc)")
mw_row(28, "Halo stars with the slope from RR Lyrae", 80.0, "RRL1 to RRL3R (20 to 80 kpc)")
mw_row(29, "DESI shape-measuring curves", 80.0, "NMB1 (30 to 80 kpc)")
mw_row(31, "DESI DR2 enclosed-mass profile", 82.0, "DW1, MWM1 (graded radii to 82 kpc)")
mw_row(32, "Inner stellar mass the curve needs", 20.0, "MWI1")
mw_row(33, "Hot halo gas", 20.0, "MWG1")
mw_row(34, "LMC reflex", 120.0, "RFX1 (40 to 120 kpc)")
mw_row(38, "Wide binaries (Gaia DR4)", 20.0, "solar neighbourhood")
# ------------------------------------------------------------------ row 8: DSC1's discs below v*
ds = json.load(open(os.path.join(REPO, "closure_2026_11_13", "DSC1_joint_on_resolved_discs", "dsc1.json")))["foot"]
cls8, det8, fr8, per8 = {}, {}, {}, {}
for ft in FOOTS:
    rb = {}; per = []
    for run in ("main", "MBm", "MBp"):
        mem = [m for m in ds[ft][run]["members"] if not m["above"]]
        for b, d in ((("0", 0.0), ("-", -0.2), ("+", 0.2)) if run == "main" else (("0", 0.0),)):
            v = [m["Rmax_kpc"] / layout(ft, m["logMb"] + d, m["z"])["R3"] for m in mem]
            rb[("0" if (run == "main" and b == "0") else f"{run}{b}")] = max(v) if v else 0.0
            if run == "main" and b == "0": per = [(m["name"], m["z"], round(m["logMb"], 3), round(m["Rmax_kpc"], 2), round(x, 3)) for m, x in zip(mem, v)]
    c, fl = contain_class(rb); cls8[ft] = c or "N"; fr8[ft] = fl; per8[ft] = per
    det8[ft] = f"{len(per)} discs below v*; largest R_max / R_3 {rb['0']:.3f} (brackets {min(rb.values()):.3f} to {max(rb.values()):.3f}); per disc: " + "; ".join(f"{p[0]} z {p[1]} {p[4]}" for p in per)
row(8, "Resolved discs below v*", cls8, det8, "DSC1 dsc1.json (main run; MBm, MBp, M_b +-0.2 dex as brackets)", fr8)
# ------------------------------------------------------------------ rows 35 to 37: RB2's rows
rb2 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows", "rb2.json")))["footings"]
VC = {"MW": 200.0, "M31": 230.0}                            # RB2's host circular speeds (rb2.py line 356)
def dwarf_rows(ft):
    host = {h: layout(ft, math.log10((v * 1e3) ** 4 / (G_SI * A0[ft]) / MSUN), 0.0) for h, v in VC.items()}
    out = {35: [], 36: [], 37: []}
    for p in rb2[ft]["per_system"]:
        c = p["cls"]; n = 35 if (c.startswith("MW ultra-faint") or c.startswith("bright M31")) else 37 if c.startswith("MW classical") else 36 if p["name"] in ("NGC 147", "IC 1613") else None
        if n is None: continue
        own = {b: (p["r12_pc"] / 1e3) / surf_kpc(ft, 0.0, p["logMstar"] + d, 7 if not MUT else 2) for b, d in (("0", 0.0), ("-", -0.2), ("+", 0.2))}
        hd = 0.0; beyond = False
        if p["host"] in host and p.get("d_kpc"):
            H = host[p["host"]]; beyond = p["d_kpc"] > H["R3"]; hd = abs(dex(mratio(H, min(p["d_kpc"], H["Rta"])))) if beyond else 0.0
        out[n].append((p["name"], own, beyond, hd))
    return out, host
DW = {ft: dwarf_rows(ft) for ft in FOOTS}
NAMES = {35: "MW ultra-faints, M31 bright dwarfs", 36: "DF2, DF4, NGC 147, IC 1613", 37: "Coma UDGs, MW classical dwarfs"}
for n in (35, 36, 37):
    cls, det, fr = {}, {}, {}
    for ft in FOOTS:
        L_, host = DW[ft]; it = L_[n]
        own0 = max(x[1]["0"] for x in it); ownb = max(max(x[1].values()) for x in it); nbey = sum(x[2] for x in it); hmax = max([x[3] for x in it] + [0.0])
        extra = ""
        if n == 36:                                         # DF2, DF4: NGC 1052's mass is not in rb2.json; scan log M_b 10.5 to 11.6 at their projected distances
            df = rb2[ft]["df"]; sc = []
            for nm in ("DF2", "DF4"):
                d = df[nm]["d_proj_kpc"]
                for lm in np.arange(10.5, 11.61, 0.1):
                    H = layout(ft, float(lm), 0.0); sc.append(abs(dex(mratio(H, d))) if d > H["R3"] else 0.0)
            hmax = max(hmax, max(sc)); extra = f"; DF2 and DF4 at {df['DF2']['d_proj_kpc']:.0f} and {df['DF4']['d_proj_kpc']:.0f} kpc from NGC 1052, host mass change over log M_b 10.5 to 11.6 at most {max(sc):.4f} dex"
        if n == 37: extra = "; Coma's UDGs sit in a cluster above v* (reference at every radius), " + f"their own R_e / R_3 at most {max(g['Re_kpc'] / surf_kpc(ft, 0.0, math.log10(g['Ms']), 7 if not MUT else 2) for g in rb2[ft]['coma']['per_galaxy']):.3f}"
        ok_own = own0 <= 1.0; cls[ft] = ("L" if (nbey == 0 and hmax == 0.0) else "L*" if hmax <= LINE else "N") if ok_own else "N"
        fr[ft] = (ownb <= 1.0) != ok_own
        det[ft] = f"{len(it)} systems; own r_1/2 / R_3 at most {own0:.3f} ({ownb:.3f} over M_b +-0.2 dex); {nbey} satellites beyond their host's R_3 ({host['MW']['R3']:.0f} kpc MW, {host['M31']['R3']:.0f} kpc M31), host mass change there at most {hmax:.4f} dex" + extra
    row(n, NAMES[n], cls, det, "RB2 rb2.json (per_system, df, coma); hosts at RB2's circular speeds", fr)
# ------------------------------------------------------------------ rows 39 to 41: Euclid lenses, projected mass inside R_E
from scipy.integrate import quad
H0s = 67.74e3 / 3.0856775814913673e22; OM = 0.3089; CL = 299792458.0
def DA_kpc(z): return CL / H0s * quad(lambda t: 1.0 / math.sqrt(OM * (1 + t) ** 3 + 1 - OM), 0, z, epsabs=0, epsrel=1e-10)[0] / (1 + z) / KPC
LENS = []
with open(os.path.join(REPO, "closure_2026_11_13", "LNJ1_joint_switch_on_euclid_lenses", "lnj1_per_lens.csv")) as f:
    for r in csv.DictReader(f):
        try: z, th, lm = float(r["z_l"]), float(r["theta_E_arcsec"]), float(r["log_Mstar_common"])
        except ValueError: continue
        if not (z > 0 and th > 0 and math.isfinite(lm)): continue
        LENS.append((r["unique_identifier"], z, th, lm, th / 206264.806 * DA_kpc(z)))
P(f"Euclid lenses read: {len(LENS):,} (lnj1_per_lens.csv)")
col = 7 if not MUT else 2
t1 = time.process_time(); _ = [pratio(layout("canonical", l[3], l[1]), l[4]) for l in LENS[:20]]; per = (time.process_time() - t1) / 20
est = per * len(LENS) * 2 * 3; FULL = est <= 1800.0
P(f"per-lens cost {per * 1e3:.1f} ms CPU; full run (two footings, three M_b brackets) about {est:.0f} s CPU -> {'per lens, all lenses' if FULL else 'subsample of criteria section 3'}")
def lens_run(ft):
    u = np.array([l[4] / surf_kpc(ft, l[1], l[3], col) for l in LENS])
    if FULL: idx = np.arange(len(LENS))
    else:
        rng = np.random.default_rng(1); idx = np.unique(np.concatenate([np.argsort(u)[-200:], rng.choice(len(LENS), 200, replace=False)]))
    D = {b: np.array([dex(pratio(layout(ft, LENS[i][3] + d, LENS[i][1]), LENS[i][4])) for i in idx]) for b, d in (("0", 0.0), ("-", -0.3), ("+", 0.3))}
    th = np.array([LENS[i][2] for i in idx]); return idx, u, D, th
LR = {ft: lens_run(ft) for ft in FOOTS}
for n, nm, sel in ((39, "Euclid lenses at the law's ceiling", None), (40, "Wide lenses break the ceiling", 1.7), (41, "Wide-lens extra mass as hot gas", 1.7)):
    cls, det, fr = {}, {}, {}
    for ft in FOOTS:
        idx, u, D, th = LR[ft]; m = np.ones(len(idx), bool) if sel is None else th >= sel
        a0_ = np.abs(D["0"][m]); ab = {b: float(np.max(np.abs(D[b][m]))) for b in D}
        cls[ft] = "L*" if ab["0"] <= LINE else "N"; fr[ft] = any((v <= LINE) != (ab["0"] <= LINE) for v in ab.values())
        det[ft] = (f"{int(m.sum()):,} lenses{'' if FULL else ' (subsample)'}; R_E / R_3 median {float(np.median(u[idx][m])):.3f}, largest {float(np.max(u[idx][m])):.3f}; projected mass inside R_E, adopted layout against the law: "
                   f"largest change {ab['0']:.4f} dex, median {float(np.median(a0_)):.4f}, signed range {float(np.min(D['0'][m])):+.4f} to {float(np.max(D['0'][m])):+.4f}; above the line {int((a0_ > LINE).sum())}; at M_b -0.3 / +0.3 dex largest {ab['-']:.4f} / {ab['+']:.4f}")
    row(n, nm, cls, det, "LNJ1 lnj1_per_lens.csv; flat cosmology H0 67.74, Omega_m 0.3089" + ("; theta_E >= 1.7 arcsec" if sel else ""), fr)
# ------------------------------------------------------------------ quoted rows (G), untouched (U), not graded (N), no power (NP)
Q = True
XR = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md"; WR = "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md"
Q &= has(XR, "So every RC100 disc below v* stays inside the third caustic at 2.2 R_e")
row(5, "RC100 coverage at 2.2 R_e", "G", "XJ1: every RC100 disc below v* stays inside the third caustic at 2.2 R_e; the coverage fail is the discs above v*(z), unchanged: FAILS ON COVERAGE ONLY", XR)
Q &= has(XR, "third caustic +0.57 /") and has(XR, "PASS on both footings at every radius of this lane.")
row(11, "KiDS early-type lenses at 1.6 R_h (G4)", "G", {"canonical": "XJ1: PASS (early-type z +0.57 at the third caustic)", "alt": "XJ1: PASS (+1.04)"}, XR)
Q &= has(XR, "| Ec3 | 2.87 PASS | 6.37 FAIL |")
row(21, "Forest at matter level", "G", {"canonical": "XJ1: 2.87 PASS (gate 4)", "alt": "XJ1: 6.37 FAIL (gate 4)"}, XR)
Q &= has(XR, "| Ec3 (A5) | third caustic, 0.47 to 0.51 R_fold at z 2.2 to 4.4 | 0.512 (0.049) | FOREST ROW HOLDS AT FLUX LEVEL | 0.691 (0.052) | FOREST ROW HOLDS AT FLUX LEVEL |")
Q &= has("closure_2026_11_14/XJ1R_blind_caustic_junction/RESULT_BLIND.md", "| third caustic | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) |")
Q &= has("closure_2026_11_14/BJ1_charge_budget_junction/RESULT.md", "FAILS THE FOREST (caustic 3)")
row(22, "Forest at flux level", "G", {"canonical": "XJ1: FOREST ROW HOLDS AT FLUX LEVEL, 0.512 (0.049); XJ1R: CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5); the charge-conserving layout (BJ1): FAILS THE FOREST (caustic 3)",
                                        "alt": "XJ1: FOREST ROW HOLDS AT FLUX LEVEL, 0.691 (0.052); XJ1R: CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5); the charge-conserving layout (BJ1): FAILS THE FOREST (caustic 3)"}, XR + "; XJ1R RESULT_BLIND.md; BJ1 RESULT.md")
Q &= has(WR, "| Row 24 summary | ROW HOLDS WITH THE EXACT JUNCTION |") and has(WR, "Ec3 NO VERDICT (C5 TENSION, d_cold 4.85)")
row(24, "Matter-power redistribution", "G", {"canonical": "WLJ2 at Ec3: HOLDS", "alt": "WLJ2 at Ec3: NO VERDICT (C5 TENSION, d_cold 4.85)"}, WR)
Q &= has(WR, "| Row 25 summary (WLJ1's gate rule) | ROW FAILS WITH THE EXACT JUNCTION | ROW FAILS WITH THE EXACT JUNCTION |") and has(WR, "| Ec3 | +0.352 | +0.376 | +0.044 | +0.453 | +0.734 | +0.105 | WORSENS / WORSENS |") and has(WR, "| REF (value) | 5.409 | 1.481 | 2.159 | 5.408 | 1.499 | 2.105 | - |")
row(25, "Weak-lensing amplitude", "G", {"canonical": "WLJ2: ROW FAILS WITH THE EXACT JUNCTION; raw KiDS tension of the reference 5.409 widths, the third-caustic layout adds 0.352", "alt": "WLJ2: ROW FAILS WITH THE EXACT JUNCTION; reference 5.408 widths, the layout adds 0.453"}, WR)
MO = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_mw.out"
Q &= has(MO, "median field stars +1.40, satellites and streams +0.75") and has(MO, "median field stars +1.47, satellites and streams +0.86") and has(MO, "median field stars +1.39, satellites and streams +0.85") and has(MO, "median field stars +1.57, satellites and streams +1.18")
row(30, "Outer masses, 100 kpc and beyond", "G", {"canonical": "XJ1 (post hoc reading): median pulls +1.40 field stars, +0.75 satellites and streams (the law at every radius: +1.39, +0.85)", "alt": "XJ1: +1.47, +0.86 (the law: +1.57, +1.18)"}, MO)
for n, nm, why in ((6, "RC100 discs under the reference layout", "discs above v*: the reference at every radius"), (7, "Resolved z about 2 discs above v*", "above v*: the reference at every radius"),
                   (14, "X-COP amount, one-sided ceiling", "clusters above v*"), (15, "X-COP amount, two-sided", "clusters above v*"), (16, "X-COP radial shape", "clusters above v*"),
                   (19, "The Bullet", "a cluster above v*"), (20, "Outer cluster shear", "clusters above v*"), (23, "CMB peaks, CMB lensing, growth", "linear cosmology"),
                   (42, "kappa = 1/2", "a constant, FITTED"), (43, "The share 5.41", "a constant, FITTED"), (44, "f", "f is not a number of the adopted form; the integer k = 3 replaces it"),
                   (45, "R_fold", "a construction (FLD1's shells); R_3 rests on the same construction")):
    row(n, nm, "U", why, "criteria section 3")
row(12, "KiDS by type, neighbours modelled", "N", "KO2 graded form B's truncated halo, not the third-caustic layout; a re-grade needs KO2's stack run with XJ1's exact_fn", "the scorecard's note on row 12")
row(13, "KiDS host-free lenses", "N", "ONE1 graded PD1's share with the law's layout; a re-grade needs ONE1's stack run with XJ1's exact_fn", "the scorecard's note on row 13")
for n, nm in ((9, "ALPAKA ring curves"), (10, "ALMA limit on one disc"), (17, "Groups, f_ret at R500"), (18, "Groups to turnaround")):
    row(n, nm, "NP", "the scorecard's word is NO POWER; no per-system radius and mass read here; not re-read", "criteria section 3")
row(26, "Flat a0 at z 2.33", "NP", "AZ2 is a Lyman-alpha Alcock-Paczynski lane, not a disc lane, so the criteria's condition for class L does not apply; not re-read", "criteria section 3")
if not Q:
    P("A quotation was not found: no class is printed."); RES["quotes_ok"] = False; finish(); sys.exit(2)
RES["quotes_ok"] = True
# ------------------------------------------------------------------ the table and the counts
P(""); P("| row | name | canonical | alt | detail (canonical) | detail (alt) | source |"); P("|---|---|---|---|---|---|---|")
for n in sorted(ROWS):
    r = ROWS[n]; c = {ft: r["cls"][ft] + (", FRAGILE" if r["fragile"][ft] else "") for ft in FOOTS}
    P(f"| {n} | {r['name']} | {c['canonical']} | {c['alt']} | {r['detail']['canonical']} | {r['detail']['alt']} | {r['source']} |")
missing = [n for n in range(1, 46) if n not in ROWS]
P(""); P(f"Rows classed: {len(ROWS)} of 45" + (f"; MISSING {missing}" if missing else ""))
for ft in FOOTS:
    cnt = {}
    for r in ROWS.values(): cnt[r["cls"][ft]] = cnt.get(r["cls"][ft], 0) + 1
    P(f"[{ft}] counts by class: " + "; ".join(f"{k} {cnt[k]}" for k in ("U", "G", "L", "L*", "N", "NP") if k in cnt) + f"; FRAGILE flags on rows {[n for n in sorted(ROWS) if ROWS[n]['fragile'][ft]]}")
    P(f"[{ft}] rows classed N: {[n for n in sorted(ROWS) if ROWS[n]['cls'][ft] == 'N']}")
RES["rows"] = {str(n): ROWS[n] for n in sorted(ROWS)}; RES["row8_per_disc"] = per8; RES["lens_full"] = FULL
finish()
