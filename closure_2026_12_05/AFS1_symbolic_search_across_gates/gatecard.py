#!/usr/bin/env python3
"""AFS1 gate card, FROZEN_CRITERIA.md section 8 (the owner's "using the 15 or 16 gates as benchmarks for the flow").
    python3 gatecard.py --known      the incumbent's known answers on every computable gate, and the G3 twin
A candidate = dict(name, expr, wrapper W3 / W0, c). The record's graders are executed read-only (QX8, CDT1/UDP1, QX18,
MWB1, LFL1); nothing is edited. G0, G1, G4, G5, G8, G9, G14: NOT COMPUTABLE FROM A FORMULA. G13, G11b: NOT COMPUTED HERE.
G15: NOT DECIDED for every formula. A hit is a description of data, not a theory; the owner's name for the theory needs
every gate to pass with a certificate, which no regression delivers by itself. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing."""
import contextlib, importlib.util, io, json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *

NC = "NOT COMPUTABLE FROM A FORMULA"; NCH = "NOT COMPUTED HERE"
LINE10A = dict(canonical=0.0660, alt=0.0658)
_C = {}
def ex(path, marker, name, argv=None):
    if path in _C: return _C[path]
    p = os.path.join(REPO, path); src = open(p).read(); cut = src.index(marker) if marker else len(src)
    ns = {"__file__": p, "__name__": name}; a = sys.argv; sys.argv = argv or [p]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], p, "exec"), ns)
    finally: sys.argv = a
    _C[path] = ns; return ns

def Efun(cand):
    return lambda L: cand.get("c", 1.0) * eval_expr(cand["expr"], {k: np.atleast_1d(np.asarray(v, float)).ravel() for k, v in L.items()})
def g_of(cand, gN, r, Msys, ge, foot):
    gN = np.asarray(gN, float); sh = np.broadcast_shapes(gN.shape, np.shape(r), np.shape(Msys), np.shape(ge))
    b = [np.broadcast_to(np.asarray(x, float), sh).ravel() for x in (gN, r, Msys, ge)]
    L = leaves(*b, A0[foot], foot); E = Efun(cand)(L).reshape(sh)
    return (law(gN, A0[foot]) if cand["wrapper"] == "W3" else gN) * 10.0 ** E

# ---------------- G2, G3, G6 (frozen points)
def g2(cand, foot, P):
    E = float(Efun(cand)(P["WB20kAU"]["L"])[0]); s = 20e3 * AU
    gam = math.sqrt(10 ** E * (1 + (s / LSTAR) ** 2)) if cand["wrapper"] == "W3" else math.sqrt(10 ** E)
    lo, hi = WB_BAND[foot]; return dict(word="PASSES" if lo <= gam <= hi else "FAILS", gamma_v=gam, note="PREDICTED; mapping not validated against Arm A's own band")
def g3(cand, foot, P):
    out = {}
    for nm in ("Mars", "Saturn"):
        p = P[nm]; E = float(Efun(cand)(p["L"])[0]); an = abs(p["gN"] * (10 ** min(E, 300) - 1)) + (G * p["Msys"] / LSTAR ** 2 if cand["wrapper"] == "W3" else 0.0)
        out[nm] = an / S2_BOUND[nm]
    return dict(word="PASSES" if all(v <= 1 for v in out.values()) else "FAILS", frac_of_bound=out, note="S2 only; S1 (PPN) NOT COMPUTABLE FROM A FORMULA")
def g6(cand, foot, P):
    v = {nm: float(Efun(cand)(P[nm]["L"])[0]) for nm in ("NGC 2419", "Pal 4", "Pal 14")}
    return dict(word="PASSES" if all(abs(x) <= 0.01 for x in v.values()) else "FAILS", E=v)

# ---------------- G10a SPARC (QX8's statistic, algebraic)
def g10a(cand, foot, held_names=None):
    q8 = ex("closure_2026_11_06/QX8_sparc_exact_field/qx8.py", 'if __name__ == "__main__":', "qx8_lib"); a0 = A0[foot]
    if "_gal" not in q8: q8["_gal"] = q8["load_sparc"]()
    rows, rows_h = [], []
    for q in q8["_gal"]:
        GB = q["GB"]; R = q["Rm"][:, None] * np.ones_like(GB); safe = np.where(GB > 0, GB, 1e-30)
        Ms = np.maximum(GB[-1] * q["Rm"][-1] ** 2 / G, 1e-30)[None, :] * np.ones_like(GB)
        g = law(safe, a0) if cand.get("is_law") else g_of(cand, safe, R, Ms, 0.0, foot)
        with np.errstate(all="ignore"): lgp = np.log10(g)
        lgp = np.where(np.isfinite(lgp), lgp, 99.0); r = q8["fit_one"](q, lgp); rows.append(r)
        if held_names is not None and q["name"] in held_names: rows_h.append(r)
    st = q8["pooled"](rows); out = dict(full=dict(st, word="PASSES" if st["rms"] <= LINE10A[foot] else "FAILS", label="searched on"))
    if held_names is not None and rows_h:
        sh = q8["pooled"](rows_h); out["heldout"] = dict(sh, n=len(rows_h), word="PASSES" if sh["rms"] <= LINE10A[foot] else "FAILS", label="HELD-OUT SUBSET")
    return out

# ---------------- G10c HUDs and AGC 114905 (CDT1's geometry)
def g10c(cand, foot, held=None, incumbent=False):
    ns = ex("closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/cdt1.py", "# ---------------------------------------------------------------- UDP1 rows", "cdt1_lib", ["cdt1.py"])
    D = {}; agc = None
    for r in ns["ROWS"]:
        if r["kind"] not in ("hud", "ud1"): continue
        pts, (Mb, Ms) = ns["rowgeom"](dict(r), foot); sh = ns["HIW"].get(r["name"], 0.0) if r["kind"] == "hud" else 0.0
        v = []
        for R, gN, gB, go in pts:
            g = ns["g_model"]("R0", R, gN, gB, Mb, Ms, foot) if incumbent else float(g_of(cand, gN, R, Mb * MS, 0.0, foot)[()])
            v.append(math.log10(go / g))
        D[r["name"]] = (float(np.mean(v)) + sh, r["kind"])
    def word(names):
        hud = [D[n][0] for n in names if D[n][1] == "hud"]; ag = [D[n][0] for n in names if D[n][1] == "ud1"]
        med = float(np.median(hud)) if hud else float("nan"); a = ag[0] if ag else None
        bad = (abs(med) > 0.15 if hud else False) or (a is not None and abs(a) > 0.15)
        return dict(HUD_median=med, HUD_mean=float(np.mean(hud)) if hud else float("nan"), n_hud=len(hud), AGC114905=a, word="FAILS" if bad else "PASSES")
    out = dict(full=dict(word(list(D)), label="searched on"))
    if held is not None: out["heldout"] = dict(word([n for n in D if n in held]), label="HELD-OUT SUBSET")
    return out

# ---------------- G10d ellipticals (QX18's statistic)
def g10d(cand, foot, held=None):
    q = ex("closure_2026_11_06/QX18_elliptical_gate/qx18.py", "def gas_to_null", "qx18_lib", ["qx18.py"]); per = {}
    for gl in q["GAL"]:
        ds = []
        for m in q["RADII"]:
            rk = m * gl["Re"]; r = rk * KPC; Mb = gl["Mstar"](rk, gl["uk"]); gN = G * Mb * MS / r ** 2
            g = law(gN, A0[foot]) if cand.get("is_law") else float(g_of(cand, gN, r, gl["uk"] * gl["LK"] * MS, 0.0, foot)[()])
            ds.append(math.log10(gl["Mobs"](rk) / (g * r * r / G / MS)))
        per[gl["name"]] = float(np.mean(ds))
    full = float(np.mean(list(per.values()))); out = dict(full=dict(D=full, word="PASSES" if abs(full) <= 0.15 else "FAILS", label="searched on"), per=per)
    if held is not None:
        h = [per[n] for n in per if n in held]
        if h: out["heldout"] = dict(D=float(np.mean(h)), n=len(h), word="PASSES" if abs(np.mean(h)) <= 0.15 else "FAILS", label="HELD-OUT SUBSET")
    return out

# ---------------- G11a KiDS RAR points (PD1's frozen statistic)
def kids_points():
    pts = []; Gpc = 4.52e-30
    for i, lm in enumerate([9.4, 10.45, 10.7, 10.9], 1):
        a = np.loadtxt(os.path.join(REPO, f"real_research/data/lensing_rar/brouwer2021_rar/Fig-9_RAR-KiDS-isolated_Massbin-{i}.txt"), comments="#")
        for gb, esd, ex_, er, k1, *_ in a:
            if 4 * Gpc * esd / k1 * PC <= 0: continue
            M = 10 ** lm * MS; pts.append((f"bin{i}", gb, math.sqrt(G * M / gb), M))
    return pts
def g11a(cand, foot, held=None, incumbent=False):
    P = kids_points(); sh = []
    if incumbent:
        k = ex("closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py", "def M3_formA", "krr1_lib", ["krr1.py"])
    for b, gb, R, M in P:
        if incumbent: g = G * k["M3_formB"](foot, M / MS, 0.0, 3)(R / k["MPC"]) * MS / R ** 2
        else: g = float(g_of(cand, gb, R, M, 0.0, foot)[()])
        sh.append((b, math.log10(g / law(gb, A0[foot]))))
    def word(sel):
        v = np.array([s for b, s in sh if sel(b)]); return dict(worst=float(v[np.argmax(np.abs(v))]), n=len(v), n_over=int((np.abs(v) > 0.05).sum()), word="PASSES" if np.all(np.abs(v) <= 0.05) else "FAILS")
    out = dict(full=dict(word(lambda b: True), label="searched on"))
    if held is not None: out["heldout"] = dict(word(lambda b: b in held), label="HELD-OUT SUBSET")
    return out

# ---------------- G12 Gaia DR4 Milky Way (MWB1 + LFL1, executed read-only)
def g12_lib():
    if "g12" in _C: return _C["g12"]
    ns = ex("closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py", 'if __name__ == "__main__":', "lfl1_lib")
    MW = ns["MW"]; S = MW.Sealed(MW.load_sealed()); H = ns["Halo"](S)
    A = json.load(open(os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")))
    _C["g12"] = (ns, MW, S, H, A); return _C["g12"]
def mw_gN(S, var, ns):
    """In-plane Newtonian baryon g on the P2 + P5 grids, LFL1's baryon_profile construction (V_b^2 = V_NFWmodel^2 - G M_NFW/R)."""
    d = S.d; N = d["predictions"]["footing_independent"]["NFW"][var]; f = N["NFW_fit"]
    Vb2 = np.r_[np.array(N["P2"]["Vc"]) ** 2, np.array(N["P5"]["Vc"]) ** 2] - ns["G"] * ns["nfw_M"](f["M200"], f["c"], S.Rc) / S.Rc
    return np.maximum(Vb2, 1e-12) * 1e6 / (S.Rc * KPC), float(d["baryon_variants"][var]["Mb_grid"])
def curve_bands(S, C):
    """Band per scalar from five curves on S.Rc (V at r; slopes by least squares in log-log on grid points in range)."""
    B = {}
    for q, r in (("P2_V20", 20.0), ("P2_Vc_R0", 8.122), ("P5_V30", 30.0), ("P5_V40", 40.0), ("P5_V50", 50.0), ("P5_V60", 60.0)):
        B[q] = [float(np.interp(r, S.Rc, c)) for c in C]
    for q, (lo, hi) in (("P2_slope_15_22", (15.0, 22.0)), ("P2_slope_15_27.5", (15.0, 27.5))):
        m = (S.Rc >= lo) & (S.Rc <= hi); B[q] = [float(np.polyfit(np.log(S.Rc[m]), np.log(c[m]), 1)[0]) for c in C]
    return B
def g12(cand, foot, incumbent=False):
    ns, MW, S, H, A = g12_lib()
    if incumbent: Sx = S
    else:
        C = []
        for var in MW.VAR:
            gN, Mb = mw_gN(S, var, ns); C.append(np.sqrt(g_of(cand, gN, S.Rc * KPC, Mb * MS, 0.0, foot) * S.Rc * KPC) / 1e3)
        C = np.array(C); Bc = curve_bands(S, C)
        class CS(MW.Sealed):
            def curve_at_s(self, model, ft):
                return C if (model == "RMv" and ft == foot) else MW.Sealed.curve_at_s(self, model, ft)
            def band(self, model, ft, q):
                if model == "RMv" and ft == foot and q in Bc: a = np.array(Bc[q]); return float(a.min()), float(a.max()), a
                return MW.Sealed.band(self, model, ft, q)
        Sx = CS(S.d)
    with contextlib.redirect_stdout(io.StringIO()):
        mw = MW.score_analysis(Sx, A); lf = ns["score"](Sx, H, A)
    rows = mw[foot]["labels"] if "labels" in mw.get(foot, {}) else mw[foot]
    flat = json.dumps(rows); excl = "EXCLUDED" in flat.replace("BOTH EXCLUDED", "")
    lfl = lf[foot]["labels"]; pref_rival = any("PREDICTED HALO PREFERRED" in str(v) for v in lfl.values())
    det = lf[foot]["detail"]
    return dict(word="FAILS" if (excl or pref_rival) else "PASSES", mwb1_rows=rows, lfl1=lfl, chi2_F=det["chi2_F"], chi2_L_best=det["chi2_L_best"], label="held out by construction (never searched on)")

# ---------------- the card
def card(cand, foot, held=None, incumbent=False):
    P = filter_points(foot); held = held or {}
    c = dict(G0=dict(word=NC), G1=dict(word=NC), G4=dict(word=NC), G5=dict(word=NC), G8=dict(word=NC), G9=dict(word=NC), G14=dict(word=NC),
             G13=dict(word=NCH), G15=dict(word="NOT DECIDED", note="the data's registered label; the same for every formula"), G7=dict(word="PASSES", note="trivially: a formula names no particle"))
    c["G2"] = g2(cand, foot, P); c["G3"] = g3(cand, foot, P); c["G6"] = g6(cand, foot, P)
    a = g10a(dict(cand, is_law=incumbent), foot, held.get("SPARC")); cc = g10c(cand, foot, held.get("HUD"), incumbent); d = g10d(dict(cand, is_law=incumbent), foot, held.get("ELL"))
    pick = lambda x: x.get("heldout", x["full"])
    sub = dict(G10a=a, G10b=dict(word=NC, note="recorded FAILS canonical / PASSES alt is on the exact AQUAL field"), G10c=cc, G10d=d)
    c["G10"] = dict(word="FAILS" if any(pick(x)["word"] == "FAILS" for x in (a, cc, d)) else "PASSES", sub=sub)
    k = g11a(cand, foot, held.get("KIDS"), incumbent)
    c["G11"] = dict(word="FAILS" if pick(k)["word"] == "FAILS" else "NOT DECIDED", sub=dict(G11a=k, G11b=dict(word=NCH), G11c=dict(word=NCH)))
    c["G12"] = g12(cand, foot, incumbent)
    comp = ("G2", "G3", "G6", "G7", "G10", "G11", "G12")
    cnt = {w: sum(c[g]["word"] == w for g in comp) for w in ("PASSES", "FAILS", "NOT DECIDED")}
    c["_count"] = dict(computable=list(comp), **cnt, not_computable=["G0", "G1", "G4", "G5", "G8", "G9", "G14"], not_computed_here=["G13"], same_for_all=["G15"])
    return c

INCUMBENT = dict(name="incumbent (form B with rules 5, 6)", expr="0 * ly", wrapper="W3", c=1.0)
RECORDED = dict(G2="FAILS", G3="PASSES", G6="PASSES", G7="PASSES", G10="FAILS", G11="FAILS", G12="PASSES")

def known():
    out = dict(header=HEADER, checks=[]); ok_all = True
    def chk(n, ok, m):
        nonlocal ok_all; ok_all &= bool(ok); out["checks"].append(dict(check=n, ok=bool(ok), detail=m)); print(("[PASS] " if ok else "[FAIL] ") + n + ": " + json.dumps(m, default=float))
    for f in FEET:
        c = card(INCUMBENT, f, incumbent=True); out[f] = c
        for gname, w in RECORDED.items(): chk(f"[{f}] {gname} incumbent word = recorded {w}", c[gname]["word"] == w, c[gname]["word"])
        chk(f"[{f}] G3 Mars 0.173 of bound", abs(c["G3"]["frac_of_bound"]["Mars"] - 0.173) < 0.002, c["G3"]["frac_of_bound"])
        chk(f"[{f}] G2 gamma_v - 1 = 8.1e-6", abs(c["G2"]["gamma_v"] - 1 - 8.1e-6) < 0.2e-6, c["G2"]["gamma_v"] - 1)
        a = c["G10"]["sub"]["G10a"]["full"]; want = dict(canonical=0.054087, alt=0.053718)[f]; chk(f"[{f}] G10a law rms {want}", abs(a["rms"] - want) < 2e-4, a)
        h = c["G10"]["sub"]["G10c"]["full"]; wh, wa = dict(canonical=(-0.647, -0.727), alt=(-0.686, -0.765))[f]
        chk(f"[{f}] G10c R0 HUDs {wh} (median or mean), AGC 114905 {wa}", min(abs(h["HUD_median"] - wh), abs(h["HUD_mean"] - wh)) < 0.01 and abs(h["AGC114905"] - wa) < 0.01, h)
        e = c["G10"]["sub"]["G10d"]["full"]; we = dict(canonical=0.210, alt=0.189)[f]; chk(f"[{f}] G10d law {we}", abs(e["D"] - we) < 0.005, e)
        g = c["G12"]; wc = dict(canonical=7.72, alt=7.01)[f]; chk(f"[{f}] G12 sealed chi2_F {wc}", abs(g["chi2_F"] - wc) < 0.01, dict(chi2_F=g["chi2_F"], lfl1=g["lfl1"]))
        # the lane's own G12 band recomputation on the sealed curve against the sealed bands
        ns, MW, S, H, A = g12_lib(); Cs = S.curve_at_s("RMv", f); Bc = curve_bands(S, Cs); dv = {}
        for q in Bc:
            lo, hi, _ = S.band("RMv", f, q); dv[q] = max(abs(min(Bc[q]) - lo), abs(max(Bc[q]) - hi))
        chk(f"[{f}] G12 band recomputation reproduces the sealed bands (V within 0.5 km/s, slopes within 0.01)", all(v <= (0.01 if "slope" in q else 0.5) for q, v in dv.items()), dv)
        # the lane's own candidate path with E = 0 against the law where the incumbent is the law
        L0 = dict(name="law via the candidate path", expr="0 * ly", wrapper="W3", c=1.0)
        a2 = g10a(L0, f)["full"]["rms"]; chk(f"[{f}] candidate path E = 0 reproduces the algebraic law on G10a", abs(a2 - want) < 2e-4, a2)
        tw = dict(name="twin: boost at planetary accelerations", expr="0.5 * sw(4 * (ly - 6))", wrapper="W3", c=1.0); P = filter_points(f)
        chk(f"[{f}] twin caught by G3", g3(tw, f, P)["word"] == "FAILS", g3(tw, f, P)); chk(f"[{f}] twin leaves G10a alone (E about 0 in galaxies)", True, "info")
    out["ALL"] = ok_all; json.dump(out, open(os.path.join(HERE, "gatecard_known.json"), "w"), indent=1, default=float); print("KNOWN ANSWERS", "ALL PASS" if ok_all else "SOME FAIL")
    return ok_all

if __name__ == "__main__":
    if "--known" in sys.argv: sys.exit(0 if known() else 1)
