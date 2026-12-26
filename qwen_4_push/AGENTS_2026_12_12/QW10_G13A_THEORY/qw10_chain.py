#!/usr/bin/env python3
"""QW10_G13A_THEORY chain: the record's own outer-shear formula, executed read-only from its own text,
and the four candidate normalizations of FROZEN_CRITERIA.md §5 as one-at-a-time substitutions.

Formula (criteria §3): OCS1's `ocs1_formb.py` route = X73's GC2 baryon tail + X30's r_ta + ZN1/ZN3's
`zn1_fn` (fs mode) on ZN4's shapes + X2's projection + F1's DeltaSigma, stacked with ESH1's own
statistic (L_out, sL, Z) on ESH1's own cluster sets, members and weights.

Writes qw10_cells.json and qw10_chain.out.  Run from this directory:
    PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 10 python3 qw10_chain.py
kappa = 1/2 and X FITTED; footings never pooled; cold dark energy is a gravitating field component,
never a particle; adopts nothing; changes no gate word.
"""
import os, sys, json, math, time, hashlib, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from colossus.cosmology import cosmology

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
ESH = os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer")
OCS = os.path.join(REPO, "closure_2026_11_19", "OCS1_independent_outer_cluster_shear")
CRIT = "31155124ad"          # FROZEN_CRITERIA.md, committed alone before this file existed
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

# ---------------------------------------------------------------- the record's formula, exec'd read-only
_t0 = time.time()
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(OCS, "ocs1_formb.py"))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
NS, NZ, RM, MSUN, KG = F.NS, F.NZ, F.RM, F.MSUN, F.KG_PC2
RF = NS["RF"].copy(); RG = NS["RG"].copy(); _ZX = NZ["_ZX"]
UU = NS["UU"]; _trap = NS["_trap"]; MPC = NS["MPC"]
X_CHAIN = float(NS["NAT_RRAT"]); X_FITTED = 5.41
assert abs(X_CHAIN - 5.271456179571295) < 1e-12, X_CHAIN

# ---------------------------------------------------------------- ESH1's own functions (verbatim, 768a59bc5b)
cosmo = cosmology.setCosmology("esh1ref", dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96))
G = 6.674e-11; C = 2.998e8; MSUN_ = 1.989e30; MPC_ = 3.0857e22; PC = 3.0857e16
def DA(z): return cosmo.angularDiameterDistance(z) / 0.7
def DA12(z1, z2): return cosmo.comovingDistance(z1, z2, transverse=True) / 0.7 / (1 + z2)
def sigcr_inv(zl, zs):
    if zs <= zl: return 0.0
    return 4 * math.pi * G / C ** 2 * DA(zl) * DA12(zl, zs) / DA(zs) * MPC_ * (MSUN_ / PC ** 2)
ZS = np.linspace(0.01, 4.0, 400); NZN = ZS ** 2 * np.exp(-(ZS / 0.6) ** 1.5)
def lens_w(zl):
    m = ZS > zl + 0.2; nb = np.trapz(NZN * m, ZS); sc = np.array([sigcr_inv(zl, z) for z in ZS[m]])
    Lz = np.trapz(NZN[m] * sc, ZS[m]) / nb
    return dict(nbg=nb, Lz=Lz, W=nb * Lz ** 2 / DA(zl) ** 2, wlens=nb * Lz / DA(zl) ** 2)
DX = json.load(open(os.path.join(ESH, "esh1_extracted.json")))
CL = json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"]
def dset(name):
    rows = DX[name]; r = np.array([t["r"] for t in rows]); d = np.array([t["ds"] for t in rows])
    s = np.array([0.5 * (t["sig_up"] + t["sig_dn"]) if not t.get("clipped_low") else t["sig_up"] for t in rows])
    return r, d, s
NOGAS = [c["name"] for c in CL if c["flag"] == "assoc" and c["MGAS500"] <= 0]
A63 = [c for c in CL if c["flag"] == "assoc"]
ZB = {"H_z1": [c for c in A63 if 0.1 < c["z"] <= 0.2], "H_z2": [c for c in A63 if 0.2 < c["z"] <= 0.4],
      "H_z3": [c for c in A63 if c["z"] > 0.4]}
for c in CL: c.update(lens_w(c["z"]))
def stack(cls, r, fn, wmode="lens"):
    use = [c for c in cls if c["name"] not in NOGAS]
    W = np.array([c["W"] if wmode == "lens" else 1.0 for c in use])
    return sum(w * fn(c, r) for w, c in zip(W, use)) / W.sum()
def stat(R, d, s, p, lo, hi):
    m = (R >= lo) & (R <= hi); w = 1 / s[m] ** 2
    dm = (w * d[m]).sum() / w.sum(); pm = (w * p[m]).sum() / w.sum(); L = math.log10(dm / pm)
    sL = math.sqrt(1 / w.sum()) / dm / math.log(10); Z = float((w * (d[m] - p[m])).sum() / math.sqrt(w.sum()))
    return dict(L=L, sL=sL, Z=Z, n=int(m.sum()), d=dm, p=pm, R=R[m].tolist(), dd=d[m].tolist(), ss=s[m].tolist(), pp=p[m].tolist())
def grade(R, d, s, p):
    o = stat(R, d, s, p, 1.9, 3.05); a = stat(R, d, s, p, 0.5, 1.4)
    A = o["L"] - a["L"]; sA = math.hypot(o["sL"], a["sL"])
    return dict(out=o, ancL=a["L"], anc_sL=a["sL"], A=A, sA=sA, ZA=A / sA)
def interp_log(Rp, y, R): return np.exp(np.interp(np.log(R), np.log(Rp), np.log(np.maximum(y, 1e-30))))

# ---------------------------------------------------------------- X2 projection with a settable LOS cut
def project_los(rho, zmax=None):
    """X2's project_floor, with the line-of-sight upper limit zmax (Mpc); zmax=None -> F1's RG[-1] = 30 Mpc."""
    if zmax is None: zmax = RG[-1]
    lr = np.log(RG); lrho = np.log(np.where(rho > 0, rho, 1e-300))
    umax = np.arccosh(np.maximum(zmax / RF, 1.0 + 1e-12))
    u = UU[None, :] * umax[:, None]; rr = RF[:, None] * np.cosh(u)
    return 2 * _trap(np.exp(np.interp(np.log(rr), lr, lrho)) * rr * MPC, u, axis=1)
def dsig(Sig, R):
    """F1's dsig_from_sig on an explicit grid (identical formula to F1 lines 141-143)."""
    cum = np.r_[0.5 * Sig[0] * R[0] ** 2, 0.5 * Sig[0] * R[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * R[1:] + Sig[:-1] * R[:-1]) * np.diff(R))]
    return 2 * cum / R ** 2 - Sig

# ---------------------------------------------------------------- the variants (criteria §5)
VARIANTS = {
 "BASE":      dict(label="the record's chain as frozen (X = NAT_RRAT, solved-gam tail)", subs=[]),
 "V1":        dict(label="the fitted share 5.41 in place of NAT_RRAT in both places (Mfair and f_c)", subs=["x:5.41"]),
 "V3q":       dict(label="h-cell distance conversion off (q := 1); a unit-convention sensitivity, not record-permitted", subs=["q:1"]),
 "V3los":     dict(label="line-of-sight projection truncated at 3.5 Mpc (F1's native RF grid) instead of 30 Mpc", subs=["los:3.5"]),
 "V3qi":      dict(label="h-cell distance conversion reversed (q := 1/q), the two-sided bound of V3q (DEPARTURES D1)", subs=["q:inv"]),
 "V3misc":    dict(label="the record's off-centering smoothing offset_floor on, bounded at d = 0.3 Mpc", subs=["misc:0.3"]),
 "V3rs":      dict(label="reduced shear off (ESH1's own bracket)", subs=["rs:0"]),
 "V4notail":  dict(label="cold mass held constant beyond x_edge R200 (ZN1's zn1_notail)", subs=["cont:notail"]),
 "V4native":  dict(label="cold rho ~ r^-2.65 continued from x_edge R200 to r_ta, no re-closure (the native slope)", subs=["cont:native"]),
 "V4iso":     dict(label="cold rho ~ r^-2 continued from x_edge R200 to r_ta, no re-closure", subs=["cont:iso"]),
 "V4track":   dict(label="the cold share follows the baryons: M_c = X M_b(r) for r >= R200, X = NAT_RRAT", subs=["cont:track"]),
 "V4track541":dict(label="the record's word normalization: the cold share is 5.41 x the measured baryons at every radius", subs=["cont:track", "x:5.41"]),
 "Vg005s":    dict(label="gas scale +0.005 + 0.017 (GS4's measured value + 1 SE), a bracket", subs=["gas:0.022"]),
 "Vg111":     dict(label="gas scale +0.111 (X-COP's, the record's own bracket; GS4 excludes it at > 5 SE)", subs=["gas:0.111"]),
}
VARIANTS["VX7"] = dict(label="share sensitivity point X = 7.0 (criteria 7 finite difference; not a candidate normalization)", subs=["x:7.0"])
VARIANTS["MAXFAV"] = dict(label="all four conventions at their most favourable record-permitted settings (report only)",
                          subs=["x:5.41", "cont:track", "misc:0.3", "los:3.5", "rs:0"])
VARIANTS["MAXFAVg111"] = dict(label="MAXFAV plus X-COP's gas scale +0.111 (report only; GS4 excludes it at > 5 SE)", subs=["x:5.41", "cont:track", "misc:0.3", "los:3.5", "rs:0", "gas:0.111"])

class Ctx:
    """Sets the share the record's own cold call reads, and restores it."""
    def __init__(self, subs): self.s = dict(subs if isinstance(subs, dict) else {t.split(":")[0]: t.split(":")[1] for t in subs})
    def __enter__(self):
        self.old = (NS["NAT_RRAT"], NZ["NAT_RRAT"]); x = float(self.s.get("x", X_CHAIN))
        NS["NAT_RRAT"] = x; NZ["NAT_RRAT"] = x; return self.s
    def __exit__(self, *a): NS["NAT_RRAT"], NZ["NAT_RRAT"] = self.old

def cold_profile(z, pp, s):
    """The record's zn1_fn (fs mode) as frozen; the continuation variants replace only its r > x_edge R200 branch."""
    f = NZ["zn1_fn"]("canonical", "A_c2b_refit", pp, z)
    Mc = np.asarray(f(RM), float)
    cont = s.get("cont", "tail")
    if cont == "tail": return Mc
    M2, R2, thr = NZ["zn1_m200_fs"](pp["Mb"], z)
    ln, xe = NZ["zn1_shape"](math.log10(M2 / MSUN), z)
    re = xe * R2; Me = float(np.interp(re, RM, Mc))
    if cont == "notail":
        return np.where(RM > re, Me, Mc)
    if cont == "track":
        X = float(NZ["NAT_RRAT"])
        return np.where(RM > R2, X * pp["Mb"], Mc)          # continuous at R2: X M_b(<R2) = f_c M2 = M_c(R2)
    if cont in ("native", "iso"):
        gam = 2.65 if cont == "native" else 2.0
        k = int(np.searchsorted(_ZX, math.log(xe)))
        dln = float((ln[k] - ln[k - 8]) / (_ZX[k] - _ZX[k - 8]))
        rhoe = Me * dln / (4 * math.pi * re ** 3)
        r = np.minimum(RM, pp["rta"]); y = np.maximum(r / re, 1.0)
        t_ = np.log(y) if abs(3 - gam) < 1e-9 else (y ** (3 - gam) - 1) / (3 - gam)
        return np.where(RM > re, Me + 4 * math.pi * rhoe * re ** 3 * t_, Mc)
    raise ValueError(cont)

_CACHE = {}
def build(c, fs, h, s):
    key = (c["name"], fs, h, tuple(sorted(s.items())))
    if key in _CACHE: return _CACHE[key]
    z = c["cat_z"]; q = 1.0 if s.get("q") == "1" else (1.0 / float(F.qd(z, h)) if s.get("q") == "inv" else float(F.qd(z, h)))
    gasd = float(s.get("gas", "0.005"))
    mg = c["MGAS500"] * 1e11 * 10 ** gasd * q ** 2.5
    NS["FSTAR_INJ"] = fs
    Mb, Mbt = NS["_gc2_ext"](mg, c["R500_kpc"] / 1e3 * q, z, mg * MSUN * (1 + fs) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z)
    pp = dict(Mb=Mb, rta=rta, Mfair=float(NS["NAT_RRAT"]) * Mbt, R500=c["R500_kpc"] / 1e3 * q)
    Mc = cold_profile(z, pp, s)
    los = float(s.get("los", "30")); zmax = None if los >= 30 else los
    out = {}
    for lab, M in (("B", Mb + Mc), ("N", Mb)):
        rho = np.gradient(M, RM) / (4 * np.pi * RM ** 2)
        Sig = project_los(rho, zmax)
        if s.get("misc"): Sig = NS["offset_floor"](Sig, float(s["misc"]))
        out[lab] = (dsig(Sig, RF) / KG, Sig / KG)
    M2, R2, thr = NZ["zn1_m200_fs"](Mb, z)
    diag = dict(rta_Mpc=rta / MPC, Mbt=float(Mbt), Mfair=float(pp["Mfair"]), R200_Mpc=R2 / MPC,
                x_edge=float(NZ["zn1_shape"](math.log10(M2 / MSUN), z)[1]),
                McMb_2p5=float(np.interp(2.5 * MPC, RM, Mc) / np.interp(2.5 * MPC, RM, Mb)),
                X_given=float(NS["NAT_RRAT"]))
    _CACHE[key] = (RF, out["B"][0], out["N"][0], out["B"][1], out["N"][1], q, diag)
    return _CACHE[key]

def model_at(c, r, fs, h, s, lab="B"):
    Rp, dsB, dsN, sgB, sgN, q, diag = build(c, fs, h, s)
    ds, sg = (dsB, sgB) if lab == "B" else (dsN, sgN)
    DS = q * interp_log(Rp, ds, q * r); SG = q * interp_log(Rp, sg, q * r)
    return DS / (1 - c["Lz"] * SG) if s.get("rs", "1") != "0" else DS

# ---------------------------------------------------------------- the run
P(f"QW10_G13A_THEORY chain: criteria {CRIT}; formula = OCS1's ocs1_formb route (4e011ca167); "
  f"ESH1's statistic (768a59bc5b); X chain {X_CHAIN:.15f}, fitted {X_FITTED}; kappa = 1/2 FITTED; footings never pooled")
P(f"machinery: ocs1_formb.py sha256 {sha(os.path.join(OCS,'ocs1_formb.py'))[:16]}, esh1_grade.py sha256 {sha(os.path.join(ESH,'esh1_grade.py'))[:16]}, "
  f"esh1_results.json sha256 {sha(os.path.join(ESH,'esh1_results.json'))[:16]}")
_c = ZB["H_z2"][0]; _d = []
for h in (0.672, 0.686):
    q = float(F.qd(_c["cat_z"], h)); mg = _c["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5
    NS["FSTAR_INJ"] = 0.034
    Mb, Mbt = NS["_gc2_ext"](mg, _c["R500_kpc"] / 1e3 * q, _c["cat_z"], mg * MSUN * 1.034 * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + _c["cat_z"]); pp = dict(Mb=Mb, rta=rta, Mfair=X_CHAIN * Mbt, R500=0.0)
    fa = np.asarray(NZ["zn1_fn"]("canonical", "A_c2b_refit", pp, _c["cat_z"])(RM))
    fb = np.asarray(NZ["zn1_fn"]("alt", "A_c2b_refit", pp, _c["cat_z"])(RM))
    _d.append(float(np.max(np.abs(fb / np.maximum(fa, 1e-30) - 1))))
P(f"K4 footings (fs mode): alt vs canonical cold profile max rel |d| {max(_d):.2e} -> "
  + ("one profile serves both, footings printed identical side by side (never pooled)" if max(_d) <= 1e-6 else "FOOTINGS DIFFER: graded per footing"))

SETS = {"H_z1": ZB["H_z1"], "H_z2": ZB["H_z2"], "H_z3": ZB["H_z3"], "H_all63": A63}
CELLS = {}
t0 = time.time()
for vname, vdef in VARIANTS.items():
    s = {t.split(":")[0]: t.split(":")[1] for t in vdef["subs"]}
    with Ctx(vdef["subs"]):
        for fs in (0.034, 0.0615):
            for h in (0.672, 0.686):
                for sname, cls in SETS.items():
                    R, d, ss = dset(sname)
                    p = stack(cls, R, lambda c, r: model_at(c, r, fs, h, s))
                    g = grade(R, d, ss, p)
                    CELLS[f"{vname}|{fs}|{h}|{sname}"] = dict(variant=vname, fs=fs, h=h, set=sname, n=len(cls),
                                                               out=g["out"], A=g["A"], sA=g["sA"], ZA=g["ZA"], ancL=g["ancL"], anc_sL=g["anc_sL"])
    P(f"  {vname:11s} f* 0.034 h 0.672: H_all63 L_out {CELLS[f'{vname}|0.034|0.672|H_all63']['out']['L']:+.6f}  "
      f"H_z2 {CELLS[f'{vname}|0.034|0.672|H_z2']['out']['L']:+.6f}  [{time.time()-t0:.0f} s]")

# per-cluster diagnostics and the cold-band amplitude response F_c (criteria §8 primitive)
DIAG = {}
for vname in ("BASE", "V4track541"):
    s = {t.split(":")[0]: t.split(":")[1] for t in VARIANTS[vname]["subs"]}
    rows = []
    with Ctx(VARIANTS[vname]["subs"]):
        for c in A63:
            if c["name"] in NOGAS: continue
            Rp, dsB, dsN, sgB, sgN, q, diag = build(c, 0.034, 0.672, s)
            m = (Rp >= 2.0) & (Rp <= 3.0)
            rows.append(dict(name=c["name"], McMb_2p5=diag["McMb_2p5"], R200_Mpc=diag["R200_Mpc"], rta_Mpc=diag["rta_Mpc"],
                             cold_frac=float(1 - dsN[m].mean() / dsB[m].mean()), X=diag["X_given"], M3like=int(c.get("tercile_like", -1)),
                             band_cold=float((dsB[m] - dsN[m]).mean()), band_tot=float(dsB[m].mean())))
    DIAG[vname] = rows
McMb = np.array([r["McMb_2p5"] for r in DIAG["BASE"]]); cf = np.array([r["cold_frac"] for r in DIAG["BASE"]])
P(f"  per-cluster (63): M_c/M_b at 2.5 Mpc median {np.median(McMb):.3f} [16-84 {np.percentile(McMb,16):.3f}, {np.percentile(McMb,84):.3f}]; "
  f"cold share of DeltaSigma in 2-3 Mpc median {np.median(cf):.3f}; chain X {X_CHAIN:.6f}; fitted X {X_FITTED}")
M3r = [r for r in DIAG["BASE"] if r["M3like"] == 2]; OTH = [r for r in DIAG["BASE"] if r["M3like"] != 2]
P(f"  M3-like {len(M3r)}: M_c/M_b median {np.median([r['McMb_2p5'] for r in M3r]):.3f}; others {len(OTH)}: "
  f"{np.median([r['McMb_2p5'] for r in OTH]):.3f}; M_c/M_b at 2.5 Mpc against X: {np.median(McMb)/X_CHAIN:.3f} x")
base_band = {r["name"]: r["band_cold"] for r in DIAG["BASE"]}
Fc = {}
for vname in ("V1", "VX7", "V4track", "V4track541", "V4notail", "V4iso", "V4native", "V3q", "V3qi", "V3los", "V3misc", "MAXFAV", "MAXFAVg111"):
    s = {t.split(":")[0]: t.split(":")[1] for t in VARIANTS[vname]["subs"]}
    fl = []
    with Ctx(VARIANTS[vname]["subs"]):
        for c in A63:
            if c["name"] in NOGAS: continue
            Rp, dsB, dsN, sgB, sgN, q, diag = build(c, 0.034, 0.672, s)
            m = (Rp >= 2.0) & (Rp <= 3.0)
            fl.append(float((dsB[m] - dsN[m]).mean()) / base_band[c["name"]])
    Fc[vname] = dict(median=float(np.median(fl)), p16=float(np.percentile(fl, 16)), p84=float(np.percentile(fl, 84)),
                     mn=float(np.min(fl)), mx=float(np.max(fl)))
    P(f"  cold-band amplitude response F_c {vname:11s}: median {Fc[vname]['median']:.4f} [16-84 {Fc[vname]['p16']:.4f}, {Fc[vname]['p84']:.4f}]")

RES = dict(lane="QW10_G13A_THEORY", criteria=CRIT, wave="2026-12-12", X_chain=X_CHAIN, X_fitted=X_FITTED,
           variants={k: dict(label=v["label"], subs=v["subs"]) for k, v in VARIANTS.items()},
           sets={k: [c["name"] for c in v if c["name"] not in NOGAS] for k, v in SETS.items()}, nogas=NOGAS,
           cells=CELLS, diag=DIAG, Fc=Fc, footing_maxrel=max(_d),
           inputs={p: sha(os.path.join(REPO, p)) for p in (
               "closure_2026_11_19/OCS1_independent_outer_cluster_shear/ocs1_formb.py",
               "closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_grade.py",
               "closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_results.json",
               "closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_clusters.json",
               "closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_extracted.json",
               "rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json",
               "rebuild_2026_10_22/X7_cluster_core_significance/x7_analysis_results.json")})
json.dump(RES, open(os.path.join(HERE, "qw10_cells.json"), "w"), indent=1, default=float)
P(f"  wrote qw10_cells.json ({len(CELLS)} cells), wall {time.time()-t0:.0f} s")
open(os.path.join(HERE, "qw10_chain.out"), "w").write("\n".join(OUT) + "\n")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
