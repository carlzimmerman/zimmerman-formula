#!/usr/bin/env python3
"""LFX1 row G11a (LFX1_CRITERIA.md, committed alone first): LCDM's unfitted halo prediction on the SAME chain form B is
graded on: KRR1's harness exec'd read-only to its first graded run, with ISO1's inputs (isolated-sample neighbour
counts iso1_nb_iso.npz) and FBR1 A2's counted-once line, exactly as ISO1's iso1_g11a.py builds it (its definitions
are exec'd read-only, up to its first run).
  nice -n 15 python3 -I -B lfx1_g11a.py            -> lfx1_g11a.json / .out
  nice -n 15 python3 -I -B lfx1_g11a.py --mutate   -> lfx1_g11a_MUTATE.json / .out (halo mass x 0)
LCDM primary L0 = KRR1's comparator (Moster 2013 + Duffy 2008, NFW cut at R200c). Variants L1-L6 one at a time.
Cold dark energy is a gravitating field component, never a particle; LCDM's component is LCDM's halo. Footings never
pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
KRRD = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread")
MUT = "--mutate" in sys.argv; STEM = "lfx1_g11a" + ("_MUTATE" if MUT else "")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="LFX1", row="G11a", mutate=MUT, checks={}, runs={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)

# ---------------- ISO1's definitions (read-only exec up to its first run; its HERE points at ISO1's folder)
SRC = open(os.path.join(ISO, "iso1_g11a.py")).read(); CUT = SRC.index("OLD_NB = os.path.join(")
D = {"__file__": os.path.join(ISO, "iso1_g11a.py"), "__name__": "iso1_lib"}
_a = sys.argv; sys.argv = [D["__file__"]]; exec(compile(SRC[:CUT], D["__file__"], "exec"), D); sys.argv = _a
OLD_NB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
NEW_NB = os.path.join(ISO, "iso1_nb_iso.npz")
KJ = json.load(open(os.path.join(KRRD, "krr1.json"))); IJ = json.load(open(os.path.join(ISO, "iso1_g11a.json")))
P("LFX1 G11a: LCDM on KRR1's harness with ISO1's inputs. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")

def word_of(r):
    if r["CENTRAL"]["pass_"]: return "PASSES"
    if r["FAVOURABLE"]["pass_"]: return "NOT DECIDED"
    return "FAILS"

# ---------------- K0(a): old inputs reproduce KRR1's committed LCDM CENTRAL chi2
NSo = D["build"](OLD_NB, None)
ok_k0 = bool(NSo["KA_OK"]); RES["checks"]["K0a_krr1_lcdm"] = {}
for f in NSo["FOOTS"]:
    outs, _ = NSo["corner_set"]("L", f, 2); g = NSo["grade"](outs["CENTRAL"]); c2 = KJ["runs"][f"L|{f}"]["CENTRAL"]["grade"]["chi2"]
    rel = abs(g["chi2"] / c2 - 1); ok = rel <= 1e-6; ok_k0 &= ok
    RES["checks"]["K0a_krr1_lcdm"][f] = dict(chi2=g["chi2"], committed=c2, rel=rel, pass_=ok)
    P(f"K0(a) [{f}] SLS1 counts: LCDM CENTRAL chi2 {g['chi2']:.4f} vs KRR1 committed {c2:.4f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}  [{time.time() - T0:.0f} s]")
del NSo

# ---------------- ISO1's inputs
NS = D["build"](NEW_NB, np.ones(181477, bool)); GROUPS, FOOTS = NS["GROUPS"], NS["FOOTS"]
RES["checks"]["K0a_iso1_formB"] = {}
for f in FOOTS:
    outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); g = NS["grade"](outs["CENTRAL"]); c2 = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]
    rel = abs(g["chi2"] / c2 - 1); ok = rel <= 1e-6; ok_k0 &= ok
    RES["checks"]["K0a_iso1_formB"][f] = dict(chi2=g["chi2"], committed=c2, rel=rel, pass_=ok, logA={gg: g[gg]["logA"] for gg in GROUPS})
    P(f"K0(a) [{f}] ISO1 inputs: form B R6cX CENTRAL chi2 {g['chi2']:.4f} vs ISO1 committed {c2:.4f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}  [{time.time() - T0:.0f} s]")
if not ok_k0:
    P("A K0 reproduction failed: NOT COMPUTED."); RES["words"] = {f: "NOT COMPUTED" for f in FOOTS}; finish(1)

# ---------------- LCDM model family (L0 = KRR1's functions, rebuilt with switches)
H0, rhoc, MO, mstar_of_mgal = NS["H0"], NS["rhoc"], NS["MO"], NS["mstar_of_mgal"]
mn = lambda y: np.log1p(y) - y / (1 + y)
V = dict(shmr="M", conc="D", trunc=1.0, chab=False, scat=False, nb_in_bary=False, halo_mult=0.0 if MUT else 1.0)
def shmr_M(lMh, z): return math.log10(NS["mstar_of_mh"](lMh, z))
def shmr_B(lMh, z):                                     # Behroozi+2013 z = 0 (LCU1's), M_vir read as M200c (criteria)
    le, lM1, al, de, ga = -1.777, 11.514, -1.412, 3.508, 0.316
    f = lambda x: -math.log10(10 ** (al * x) + 1) + de * (math.log10(1 + math.exp(x))) ** ga / (1 + math.exp(min(10 ** (-x), 700.0)))
    return le + lM1 + f(lMh - lM1) - f(0.0)
_MHC = {}
def lmh_med(lMs, z):
    key = (V["shmr"], round(lMs, 5), round(z, 3))
    if key not in _MHC:
        fs = shmr_M if V["shmr"] == "M" else shmr_B; fz = lambda l: fs(l, z) - lMs
        _MHC[key] = 16.5 if fz(16.5) < 0 else (8.0 if fz(8.0) > 0 else brentq(fz, 8.0, 16.5, xtol=1e-9))
    return _MHC[key]
def conc(Mh, z):
    h = H0 / 100
    if V["conc"] == "D": return 5.71 * (Mh / (2e12 / h)) ** (-0.084) * (1 + z) ** (-0.47)
    a = 0.520 + 0.385 * math.exp(-0.617 * z ** 1.21); b = -0.101 + 0.026 * z; return 10 ** (a + b * math.log10(Mh * h / 1e12))
def R200(Mh, z): return (3 * Mh / (4 * math.pi * 200 * rhoc(z))) ** (1 / 3)
def nfw_pars(Mh, z): return conc(Mh, z), R200(Mh, z)
def halos(lMs_h, z):
    m = lmh_med(lMs_h, z)
    if not V["scat"]: return [(1.0, 10 ** m)]
    fs = shmr_M if V["shmr"] == "M" else shmr_B; g = np.linspace(m - 1.5, m + 1.5, 61)
    w = np.array([math.exp(-0.5 * ((fs(x, z) - lMs_h) / 0.15) ** 2) * 10 ** (-0.9 * x) for x in g]); w /= w.sum()
    return [(float(wi), 10 ** float(x)) for wi, x in zip(w, g) if wi > 1e-8]
def M3_split(Mst, Mst_h, z):
    hl = [(w, Mh) + nfw_pars(Mh, z) for w, Mh in halos(math.log10(Mst_h), z)]; k = V["halo_mult"]; tr = V["trunc"]
    def M3(r):
        r = np.asarray(r, float); out = Mst + 0.0 * r
        for w, Mh, c, Rv in hl:
            out = out + k * w * Mh * mn(np.minimum(r, tr * Rv) / (Rv / c)) / mn(c)
        return out
    return M3
def M3_lcdm(Mst, z): return M3_split(Mst, Mst, z)
TSH = {"v": 0.0}
def lens_stack(fun, b, dall, dimf):                     # KRR1's, plus the type's IMF shift exposed for L1
    tot = np.zeros(len(NS["RR"]))
    for t in (0, 1):
        wg, ws = b["h"][t]; sh = dall + (dimf if t == 1 else 0.0); TSH["v"] = dimf if t == 1 else 0.0
        for j in np.where(wg > 0)[0]:
            tot += wg[j] * fun(NS["HC"][j] + sh)
    TSH["v"] = 0.0; return tot
_orig_lens_fun = NS["lens_fun"]; _cache = NS["_cache"]
def vkey(): return (V["shmr"], V["conc"], V["trunc"], V["chab"], V["scat"], V["halo_mult"])
def lens_fun(model, f, z_b, k, sup="S1", mult=1.0, t1=False):
    if model != "L": return _orig_lens_fun(model, f, z_b, k, sup, mult, t1)
    def fun(lg):
        ts = TSH["v"] if V["chab"] else 0.0; key = ("Lx", vkey(), round(z_b, 3), round(lg, 4), round(ts, 4))
        def mk():
            Ms = mstar_of_mgal(10 ** lg); return NS["esd_at"](M3_split(Ms, Ms / 10 ** ts, z_b))
        return NS["cached"](key, mk)
    return fun
_orig_nb = NS["nb_M3list"]
def nb_M3list(model, f, k, z_b, dnb, sup="S1", mult=1.0):
    if model != "L": return _orig_nb(model, f, k, z_b, dnb, sup, mult)
    half = (dnb - 0.095) if (V["chab"] and dnb > 0) else 0.0      # L1: the neighbours' IMF share (0.5 dimf) stays out of the SHMR
    out = []
    for m in NS["MJ"]:
        Ms = mstar_of_mgal(m * 10 ** dnb); out.append(M3_split(Ms, Ms / 10 ** half, z_b))
    return out
_orig_ex = NS["nb_esd_ex"]
def nb_esd_ex(n, model, f, k, b, dall, dimf, dnb, sup, mult):
    if not (model == "L" and V["nb_in_bary"]): return _orig_ex(n, model, f, k, b, dall, dimf, dnb, sup, mult)
    full = nb_M3list(model, f, k, b["z"], dnb, sup, mult)              # L6: inside the lens's R200c, baryons only
    Ms = mstar_of_mgal(10 ** (b["lmG_med"] + dall + b["fe"] * dimf)); rv = R200(10 ** lmh_med(math.log10(Ms), b["z"]), b["z"])
    inside = (NS["SC"] < rv).astype(float)[:, None]
    pts = [(lambda r, m=mstar_of_mgal(m * 10 ** dnb): m * np.ones_like(np.asarray(r, float))) for m in NS["MJ"]]
    return NS["nb_esd"](n * (1 - inside), full) + NS["nb_esd"](n * inside, pts)
NS.update(M3_lcdm=M3_lcdm, nfw_pars=nfw_pars, lens_stack=lens_stack, lens_fun=lens_fun, nb_M3list=nb_M3list, nb_esd_ex=nb_esd_ex,
          mh_of_mstar=lambda Mst, z: lmh_med(math.log10(Mst), z))

# K0(a'): the rebuilt L0 equals KRR1's own M3_lcdm (pointwise) before any grade
rr = np.geomspace(0.005, 5.0, 300); d0 = 0.0
_krr_src = open(os.path.join(KRRD, "krr1.py")).read(); _i = _krr_src.index("# LCDM: Moster 2013 + Duffy 2008 (200c)"); _j = _krr_src.index("def mstar_of_mgal(Mg):")
_KN = dict(np=np, math=math, brentq=brentq, H0=H0, rhoc=rhoc); exec(_krr_src[_i:_j], _KN)
if not MUT:
    for lms in (9.5, 10.3, 10.9, 11.2):
        for z in (0.2, 0.35):
            d0 = max(d0, float(np.max(np.abs(M3_lcdm(10 ** lms, z)(rr) / _KN["M3_lcdm"](10 ** lms, z)(rr) - 1))))
    RES["checks"]["K0_rebuilt_L0"] = dict(max_rel=d0, pass_=d0 <= 1e-7); P(f"K0 rebuilt L0 vs KRR1's M3_lcdm: max rel {d0:.1e} -> {'PASS' if d0 <= 1e-7 else 'FAIL'}")
    if d0 > 1e-7: RES["words"] = {f: "NOT COMPUTED" for f in FOOTS}; finish(1)

def show(tag, g):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
VARS = [("L0 primary: KRR1's comparator (Moster13 + Duffy08, NFW cut at R200c)", {}),
        ("L1 SHMR on Chabrier-convention mass (IMF bracket in baryons only)", dict(chab=True)),
        ("L2 Behroozi 2013 SHMR", dict(shmr="B")),
        ("L3 Dutton & Maccio 2014 c(M)", dict(conc="DM")),
        ("L4 NFW cut at 2 R200c", dict(trunc=2.0)),
        ("L5 SHMR scatter 0.15 dex, HMF slope -0.9", dict(scat=True)),
        ("L6 neighbours inside the lens's R200c carry baryons only", dict(nb_in_bary=True))]
if MUT: VARS = VARS[:1]
BASE = dict(V)
for f in FOOTS:
    ws = {}
    for lab, ch in VARS:
        V.clear(); V.update(BASE); V.update(ch); _cache.clear()
        tag = f"{lab.split()[0]}|{f}"; P(f"[{tag}] {lab}")
        outs, cc = NS["corner_set"]("L", f, 2); r = {}
        for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE", "a2 (two-halo), central c"):
            g = NS["grade"](outs[nm]); r[nm] = g; show(nm, g)
        r["fav_choice"] = outs["_fav_choice"]; P(f"  favourable choice {outs['_fav_choice']}")
        best = min(((nm, NS["grade"](v)["chi2"]) for nm, v in outs.items() if not nm.startswith("_")), key=lambda t: t[1])
        r["best_corner_info"] = best; P(f"  information: best corner by chi2 {best[0]} ({best[1]:.1f}/48)")
        r["Mh_central"] = [float(c["Mh"]) for c in cc["central"]]
        P("  median-lens halo mass per bin, central corner: " + ", ".join(f"{math.log10(m):.2f}" for m in r["Mh_central"]))
        ws[tag.split("|")[0]] = word_of(r); r["word"] = ws[tag.split("|")[0]]; RES["runs"][tag] = r
        if tag.startswith("L0") and not MUT: RES.setdefault("L0_central_model", {})[f] = outs["CENTRAL"]
        P(f"  word: {r['word']}  [{time.time() - T0:.0f} s]")
    w0 = ws["L0"]; frag = sorted(k for k, w in ws.items() if w != w0)
    RES["words"][f] = w0 + ("" if not frag else " (FRAGILE: " + ", ".join(f"{k} {ws[k]}" for k in frag) + ")")
    P(f"WORD G11a LCDM [{f}]: {RES['words'][f]}   (form B, ISO1: {IJ['words'][f]})")
V.clear(); V.update(BASE)

if MUT:
    # halo x 0 must equal Newton on the baryons (the KRR1 LCDM baryon point) per lens mass, and must bite
    dmax = 0.0
    for lg in (9.8, 10.4, 10.9, 11.3):
        Ms = mstar_of_mgal(10 ** lg); e1 = NS["esd_at"](M3_lcdm(Ms, 0.3)); e2 = NS["esd_at"](lambda r, m=Ms: m * np.ones_like(np.asarray(r, float)))
        dmax = max(dmax, float(np.max(np.abs(e1 / e2 - 1))))
    J = json.load(open(os.path.join(HERE, "lfx1_g11a.json"))) if os.path.exists(os.path.join(HERE, "lfx1_g11a.json")) else None
    bites = J is not None and all(abs(RES["runs"][f"L0|{f}"]["CENTRAL"]["chi2"] - J["runs"][f"L0|{f}"]["CENTRAL"]["chi2"]) > 1.0 for f in FOOTS)
    RES["checks"]["MUTATE"] = dict(newton_max_rel=dmax, equal_newton=dmax <= 1e-9, bites=bites)
    P(f"MUTATE halo x 0: ESD equals the baryon point mass to {dmax:.1e} -> {'PASS' if dmax <= 1e-9 else 'FAIL'}; CENTRAL chi2 moves from the primary on both footings: {'BITES' if bites else 'NO (or primary not run yet)'}")
    finish(0 if (dmax <= 1e-9 and bites) else 1)

# ---------------- planted mock: data := L0 CENTRAL + noise from B21's covariance (20 seeds, >= 15 PASS)
RES["checks"]["mock"] = {}
for f in FOOTS:
    m = np.asarray(RES["L0_central_model"][f]); rng = np.random.default_rng(20261208); L_ = np.linalg.cholesky(NS["COV"] + 1e-30 * np.eye(60))
    npass = sum(bool(NS["grade"](m, data=m + L_ @ rng.standard_normal(60))["pass_"]) for _ in range(20))
    RES["checks"]["mock"][f] = dict(n_pass=npass, pass_=npass >= 15); P(f"Planted mock [{f}] (L0 CENTRAL + covariance noise, 20 seeds): {npass} of 20 read PASS -> {'PASS' if npass >= 15 else 'FAIL'}")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
