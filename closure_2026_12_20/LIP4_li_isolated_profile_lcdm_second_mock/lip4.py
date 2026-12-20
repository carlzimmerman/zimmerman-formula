#!/usr/bin/env python3
"""LIP4 (FROZEN_CRITERIA.md, committed alone first): LIP3's isolated-lens LCDM test repeated on a second mock built a
different way, the Simba hydrodynamic simulation (run m100n1024, CAESAR catalogue of snapshot 140, z = 0.192).
LIP3's lip3.py is executed up to its mock block (it executes LIP2's in turn), so the data, the rebuilt lens population,
the veto function, the stacking and the grading are the earlier lanes' own code. New here: the reader of the second
mock, the estimator of P(M_h given M*) for a sixteen-times smaller sample, and their controls.
  nice -n 15 python3 -I -B lip4.py                        -> lip4.out / lip4.json  (one graded run)
                                                             without the second mock: lip4_nosimba.out / .json, exit 2
  nice -n 15 python3 -I -B lip4.py --mutate M1|M2|M3|M4   -> lip4_MUTATE_<M>.out / .json  (exit 0 if the registered bite occurs)
Both mock files are read as data only. INFORMATION ONLY; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled. Cold dark energy is a gravitating field component, never a particle. Adopts nothing."""
import argparse, contextlib, hashlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import minimize

_ap = argparse.ArgumentParser(); _ap.add_argument("--mutate", choices=["M1", "M2", "M3", "M4"], default=None)
MUT = _ap.parse_args().mutate
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LIP3D = os.path.join(REPO, "closure_2026_12_20", "LIP3_li_isolated_profile_lcdm_mock"); LANE3 = os.path.join(LIP3D, "lip3.py")
SIMBA = os.path.join(REPO, "_external_data", "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"); HAVE = os.path.exists(SIMBA)
STEM = ("lip4" if HAVE else "lip4_nosimba") if MUT is None else f"lip4_MUTATE_{MUT}"; T0 = time.time(); OUT = []
RES = dict(lane="LIP4", mutate=MUT, checks={}, lines={}, head_to_head={}, words={}, info={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
P(f"LIP4{'' if MUT is None else ' MUTATE ' + MUT}. INFORMATION ONLY; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")

# ---------------- LIP3's own code up to its mock block (it executes LIP2's lip2.py in turn)
src3 = open(LANE3).read(); cutA = src3.index("# ---------------- the mock\n"); cutB = src3.index("DT = np.dtype(["); cutC = src3.index("# KM5: brute force")
N = {"__file__": LANE3, "__name__": "lip3_lib"}; _a = sys.argv; sys.argv = [LANE3]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src3[:cutA], LANE3, "exec"), N)
sys.argv = _a
L = N["L"]; G = N["G"]; NS = N["NS"]; Rl = N["Rl"]; D1 = N["D1"].copy(); C1 = N["C1"]; FOOTS = list(N["FOOTS"]); GR = N["GR"]; ALL = N["ALL"]; OUTG = N["OUTG"]; OUTI = N["OUTI"]
full = N["full"]; chi2f = N["chi2f"]; LMH = N["LMH"]; ZEFF = N["ZEFF"]; FB = N["FB"]; FBM = N["FBM"]; J2 = N["J2"]; JA = N["JA"]; build = N["build"]; veto = N["veto"]
make_conv = N["make_conv"]; mn = N["mn"]; LG2 = N["LG2"]; W2 = N["W2"]; LOG_HALF = N["LOG_HALF"]; SEED = N["SEED"]; FLOOR = N["FLOOR"]; PMEAS = N["PMEAS"]
c3 = N["RES"]["checks"]; RES["checks"]["K1"] = dict(pass_=bool(c3["K1"]["pass_"])); RES["checks"]["LIP2_machinery"] = dict(c3["LIP2_machinery"])
for k in ("KM2", "KM3", "KM4"): RES["checks"]["LIP3_" + k] = dict(pass_=bool(c3[k]["pass_"]))
P(f"lip3.py prefix executed: {len(L['I']):,} lenses; LIP2 machinery {RES['checks']['LIP2_machinery']}; LIP3's KM2 {c3['KM2']['pass_']}, KM3 {c3['KM3']['pass_']}, KM4 {c3['KM4']['pass_']}  [{time.time() - T0:.0f} s]")
J3 = json.load(open(os.path.join(LIP3D, "lip3.json"))); A3 = float(J3["lines"]["LM"]["grade"]["ABS"]["G1M"]["A"])
TS = np.array(JA["thresholds"]); NC = np.array(JA["n_cat"]["effective area|all"])

if MUT == "M2":
    ok2, rows2 = N["km2"](invert=True); bite = not ok2; RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; RES["checks"]["MUTATE"] = dict(run="M2", cases=rows2, registered_bite=bool(bite))
    P(f"M2 (veto mass test inverted): planted cases {sum(r['ok'] for r in rows2)} of {len(rows2)}; the control {'fails' if bite else 'passes'}; lane word NOT EVALUABLE. registered bite: {bite}"); finish(0 if bite else 1)

# ---------------- the estimator of P(M_h | M*) (criteria section 5, item 3) and the mass mapping (item 1)
class Mix4:
    def __init__(self, lms, l200, ts=None, off=None, shift=True):
        o = np.argsort(lms); self.s = np.asarray(lms, float)[o]; self.h = np.asarray(l200, float)[o]; self.ts = ts; self.off = off; self.shift = shift; self.cache = {}; self.n = {}; self.ext = {}
    def mock_mass(self, l): return l if self.ts is None else l - float(np.interp(l, self.ts, self.off))
    def beta(self, m):
        a, b = np.searchsorted(self.s, [m - 0.25, m + 0.25])
        if b - a < 40:
            c = int(np.clip(np.searchsorted(self.s, m), min(20, len(self.s)), max(len(self.s) - 20, min(20, len(self.s))))); a, b = max(c - 20, 0), min(c + 20, len(self.s))
        ss = self.s[a:b]; v = float(np.var(ss))
        return 0.0 if v <= 0 else float(np.clip(np.mean((ss - ss.mean()) * (self.h[a:b] - self.h[a:b].mean())) / v, 0.0, 4.0))
    def __call__(self, Mst, z, scat, grid=None):
        l = round(math.log10(Mst), 3)
        if l not in self.cache:
            m = self.mock_mass(l)
            for w in (0.05, 0.10, 0.15, 0.20, 0.25):
                a, b = np.searchsorted(self.s, [m - w, m + w])
                if b - a >= 50: break
            if b - a < 50:                                     # criteria: failing 50 in the widest window, the 20 nearest in rank
                c = int(np.clip(np.searchsorted(self.s, m), 10, len(self.s) - 10)); a, b = c - 10, c + 10
            hh = self.h[a:b] + (self.beta(m) * np.clip(m - self.s[a:b], -0.25, 0.25) if self.shift else 0.0)
            idx = np.clip(np.rint((hh - LMH[0]) / (LMH[1] - LMH[0])).astype(int), 0, len(LMH) - 1); wt = np.bincount(idx, minlength=len(LMH)) / float(b - a); k = wt > 0
            self.cache[l] = (10 ** LMH[k], wt[k]); self.n[l] = int(b - a); self.ext[l] = bool(m > self.s[-1] or m < self.s[0])
        return self.cache[l]
def shares(mix):
    ks = [round(math.log10(L["mst_of"](float(LG2[k]))), 3) for k in range(len(LG2))]
    return float(sum(W2[k] for k in range(len(LG2)) if mix.n.get(ks[k], 10 ** 6) < 50)), float(sum(W2[k] for k in range(len(LG2)) if mix.ext.get(ks[k], False)))
def offsets(lcen, vol, minrank=30):
    """Catalogue minus mock log M* at equal number density of centrals; thresholds with fewer than minrank mock centrals
    above the mapped mass are not used and take the offset of the last usable one."""
    srt = np.sort(lcen[np.isfinite(lcen)])[::-1]; rank = NC * vol; off = TS - np.interp(rank, np.arange(1, len(srt) + 1), srt); ok = rank >= minrank
    if ok.any() and not ok.all():
        last = int(np.where(ok)[0].max()); off[(~ok) & (np.arange(len(TS)) > last)] = off[last]
    return off, int(ok.sum())

# ---------------- KM4b: the estimator on synthetic samples with a known answer
def synth(seed, n=8000):
    r = np.random.default_rng(seed); a = 2.5 * math.log(10.0); s = 10.5 - np.log(1 - r.random(n) * (1 - math.exp(-a * 1.5))) / a
    return s, 12.0 + 1.8 * (s - 10.8) + r.normal(0.0, 0.2, n)
TG = (11.0, 11.4, 11.7); est = {t: [] for t in TG}; raw = {t: [] for t in TG}
for k in range(40):
    s_, h_ = synth(SEED + 200 + k); ma = Mix4(s_, h_); mb = Mix4(s_, h_, shift=False)
    for t in TG:
        for mx, dst in ((ma, est), (mb, raw)):
            Mh, w = mx(10 ** t, 0.2, 0.15); dst[t].append(float(np.sum(w * np.log10(Mh))))
tru = {t: 12.0 + 1.8 * (t - 10.8) for t in TG}; e4b = max(abs(float(np.mean(est[t])) - tru[t]) for t in TG)
RES["checks"]["KM4b"] = dict(targets=list(TG), truth=[tru[t] for t in TG], shifted=[float(np.mean(est[t])) for t in TG], unshifted=[float(np.mean(raw[t])) for t in TG], max_abs_dex=e4b, pass_=bool(e4b <= 0.03))
P("KM4b estimator on 40 synthetic samples of 8,000: " + "; ".join(f"target {t}: truth {tru[t]:.3f}, estimator {np.mean(est[t]):.3f}, unshifted window {np.mean(raw[t]):.3f}" for t in TG)
  + f" -> max {e4b:.3f} dex (line 0.03) -> {'PASS' if e4b <= 0.03 else 'FAIL'}")

# ---------------- lines, grading (as LIP3)
def grade_line(name, mix, spec="L3", fresh=True, quiet=False):
    S = build(mix, spec, fresh); r = full(S["model"], D1, C1); thin, ext = shares(mix)
    RES["lines"][name] = dict(grade=r, model=S["model"], lens=S["lens"], twoh=S["twoh"], log_mean_Mh=S["log_mean_Mh"], thin_cell_weight=thin, beyond_range_weight=ext, n_sample=int(len(mix.s)))
    if quiet: return S, r
    P(f"\n================ [{name}] sample {len(mix.s):,} mock centrals; log10 mean M200c {S['log_mean_Mh']:.3f}; stack weight in cells with fewer than 50 mock haloes {thin:.4f}, beyond the mock's mass range {ext:.4f}  [{time.time() - T0:.0f} s]")
    P("  D-ABS  : " + " ".join(f"{g} {r['ABS'][g]['A']:.3f}+-{r['ABS'][g]['sigma']:.3f}({r['ABS'][g]['nsig']:+.2f}s){'' if r['ABS'][g]['pass_'] else '*'}" for g in GR) + f" | chi2 {r['ABS_chi2']:.1f}/{len(ALL)} p {r['ABS_p']:.3g}")
    P("  D-SHAPE: " + " ".join(f"{g} {r['SHAPE'][g]['A']:.3f}+-{r['SHAPE'][g]['sigma']:.3f}({r['SHAPE'][g]['nsig']:+.2f}s){'' if r['SHAPE'][g]['pass_'] else '*'}" for g in OUTG)
      + f" | chi2 {r['SHAPE_chi2']:.1f}/{len(OUTI)} p {r['SHAPE_p']:.3g} (anchor {r['anchor']:.3f}) -> {r['word']}")
    return S, r
def hh_word(d): return "FORM B CLOSER" if d >= 9.0 else ("LCDM CLOSER" if d <= -9.0 else "NOT SEPARATED")

# ---------------- KM6: known answer on the first mock (full sample, then thinned to the second box's volume)
PTHIN = 0.0634; SIG_S = float("nan"); A_FULL = float("nan")
if MUT is None:
    if not os.path.exists(N["MOCK"]):
        RES["checks"]["KM6"] = dict(pass_=False, note="first mock file absent"); P("KM6: the first mock file is absent -> FAIL")
    else:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(src3[cutB:cutC], LANE3, "exec"), N)
        lo3 = N["lo"]; h3 = N["l200"]; cen3 = N["cen"]; co3 = N["idx_o"][N["cl_o"]]; k03 = N["k0_o"]; VOL3 = N["VOL"]; off3, _ = offsets(lo3[cen3], VOL3)
        _, r = grade_line("UM_full_this_estimator", Mix4(lo3[co3][k03], h3[co3][k03], TS, off3), quiet=True); A_FULL = float(r["ABS"]["G1M"]["A"]); thin = []
        P(f"KM6 (a) first mock, {int(k03.sum()):,} kept centrals through this lane's estimator: data / model at 0.5-1.1 Mpc {A_FULL:.4f}; LIP3 printed {A3:.4f}; ratio {A_FULL / A3:.4f} (line within 2 %)  [{time.time() - T0:.0f} s]")
        for k in range(6):
            sel = np.random.default_rng(SEED + 100 + k).random(len(lo3)) < PTHIN; offk, nuse = offsets(lo3[cen3 & sel], VOL3 * PTHIN); kp = sel[co3][k03]
            _, r = grade_line(f"UM_thin_{k}", Mix4(lo3[co3][k03][kp], h3[co3][k03][kp], TS, offk), quiet=True); thin.append(float(r["ABS"]["G1M"]["A"]))
            P(f"    thinning {k}: {int(kp.sum()):,} kept centrals, {nuse} of {len(TS)} thresholds usable, data / model {thin[-1]:.4f}  [{time.time() - T0:.0f} s]")
        SIG_S = float(np.std(thin, ddof=1)); mth = float(np.mean(thin)); oka = abs(A_FULL / A3 - 1) <= 0.02; okb = abs(mth / A_FULL - 1) <= 0.04
        RES["checks"]["KM6"] = dict(A_full=A_FULL, A_lip3=A3, thinned=thin, thinned_mean=mth, sigma_s=SIG_S, ratio_a=A_FULL / A3, ratio_b=mth / A_FULL, pass_=bool(oka and okb))
        P(f"KM6 (b) thinned to the second box's volume (p = {PTHIN}), six seeds: mean {mth:.4f} = {mth / A_FULL:.4f} of (a) (line within 4 %); scatter sigma_s {SIG_S:.4f} -> (a) {'PASS' if oka else 'FAIL'}, (b) {'PASS' if okb else 'FAIL'}")
        for k in [n for n in RES["lines"] if n.startswith("UM_")]: RES["info"].setdefault("first_mock_lines", {})[k] = RES["lines"].pop(k)["grade"]["ABS"]["G1M"]

# ---------------- the second mock
if not HAVE:
    RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; P("second mock file absent: every control that does not need it ran; nothing from it was graded. NOT EVALUABLE."); finish(2)
import h5py
size = os.path.getsize(SIMBA); hsh = hashlib.sha256()
with open(SIMBA, "rb") as fh:
    for blk in iter(lambda: fh.read(1 << 24), b""): hsh.update(blk)
f = h5py.File(SIMBA, "r")
PATHS = dict(pos="galaxy_data/pos", vel="galaxy_data/vel", central="galaxy_data/central", phi="galaxy_data/parent_halo_index", mstar="galaxy_data/dicts/masses.stellar",
             m200="halo_data/dicts/virial_quantities.m200c", r200="halo_data/dicts/virial_quantities.r200c", m500="halo_data/dicts/virial_quantities.m500c")
ds = {k: f.get(p) for k, p in PATHS.items()}; missing = [PATHS[k] for k, v in ds.items() if v is None]
def fail_km1(why, extra=None):
    RES["checks"]["KM1"] = dict(bytes=size, sha256=hsh.hexdigest(), pass_=False, why=why, extra=extra); RES["words"] = {f_: "NOT EVALUABLE" for f_ in FOOTS}
    P(f"KM1 second mock file: {size:,} bytes, sha256 {hsh.hexdigest()} -> FAIL: {why}. NOT EVALUABLE.")
    if extra: P("    " + json.dumps(extra)[:3000])
    finish(1)
if missing:
    fail_km1("datasets not found: " + ", ".join(missing), {g: sorted(f[g].keys())[:120] for g in ("galaxy_data", "halo_data", "galaxy_data/dicts", "halo_data/dicts", "simulation_attributes") if g in f})
def ustr(d):
    u = d.attrs.get("unit")
    if u is None: return None
    if isinstance(u, np.ndarray): u = u.ravel()[0]
    return u.decode() if isinstance(u, (bytes, np.bytes_)) else str(u)
units = {k: ustr(ds[k]) for k in ("pos", "vel", "mstar", "m200", "r200", "m500")}; attrs = {}
if "simulation_attributes" in f:
    for k, v in f["simulation_attributes"].attrs.items():
        a = np.asarray(v); attrs[k] = float(a.ravel()[0]) if (a.size == 1 and a.dtype.kind in "fiu") else str(v)[:60]
def pick(names, default):
    for n in names:
        if isinstance(attrs.get(n), float): return attrs[n], True
    return default, False
HS, hasH = pick(("hubble_constant",), 0.68); OMS, hasO = pick(("omega_matter",), 0.30); ZS, hasZ = pick(("redshift",), 1 / 0.838906 - 1); BOXS = 100.0
attr_ok = (not hasH or abs(HS / 0.68 - 1) <= 0.01) and (not hasO or abs(OMS / 0.30 - 1) <= 0.01) and (not hasZ or abs(ZS / (1 / 0.838906 - 1) - 1) <= 0.01)
ES = math.sqrt(OMS * (1 + ZS) ** 3 + 1 - OMS); AS = 1 / (1 + ZS); VH = 100.0 * ES * AS; RP = 1.0 * HS / AS; DS = 1000.0 / VH; VOLS = (BOXS / HS) ** 3; RHOC_S = 2.77536627e11 * HS ** 2 * ES ** 2
LENU = {"kpccm": ("c", False), "kpccm/h": ("c", True), "kpc": ("p", False), "kpc/h": ("p", True)}
def len_to(v, u, target):                      # target "cMpc/h" (comoving Mpc/h) or "pMpc" (physical Mpc)
    fr, hh = LENU[u]; v = np.asarray(v, float) / 1000.0
    if hh: v = v / HS
    if fr == "c": v = v / (1 + ZS)
    return v if target == "pMpc" else v * (1 + ZS) * HS
def mass_to(v, u): return np.asarray(v, float) * {"Msun": 1.0, "Msun/h": 1.0 / HS}["Msun/h" if MUT == "M4" else u]
bad_units = [f"{k}: {units[k]}" for k in ("pos", "r200") if units[k] not in LENU] + [f"{k}: {units[k]}" for k in ("mstar", "m200", "m500") if units[k] not in ("Msun", "Msun/h")] + ([] if units["vel"] == "km/s" else [f"vel: {units['vel']}"])
if bad_units: fail_km1("unit labels not recognised: " + "; ".join(bad_units), dict(units=units, attrs=attrs))
pos = len_to(ds["pos"][...], units["pos"], "cMpc/h"); vz = np.asarray(ds["vel"][...], float)[:, 2]; cen = np.asarray(ds["central"][...]).astype(bool); phi = np.asarray(ds["phi"][...]).astype(np.int64)
mst = mass_to(ds["mstar"][...], units["mstar"]); m200h = mass_to(ds["m200"][...], units["m200"]); m500h = mass_to(ds["m500"][...], units["m500"]); r200p = len_to(ds["r200"][...], units["r200"], "pMpc"); f.close()
plo, phi_ = np.percentile(pos, [0.1, 99.9], axis=0); span_ok = bool(np.all(phi_ - plo > 99.0)); pmin = float(pos.min()); pmax = float(pos.max()); out_share = float(np.mean(((pos < 0) | (pos >= BOXS)).any(axis=1)))
big = (m200h > 1e12) & (r200p > 0); clos = float(np.median(np.log10(m200h[big] / (4 * math.pi / 3 * 200.0 * RHOC_S * r200p[big] ** 3)))) if big.any() else float("nan"); vrms = float(np.std(vz))
with np.errstate(divide="ignore"):
    lms = np.log10(mst)
n11 = float(np.sum(cen & (lms >= 11.0)) / VOLS); host_ok = (phi >= 0) & (phi < len(m200h)); hp = np.where(host_ok, phi, 0)
k1 = dict(span=span_ok, inside=bool(pmin >= -10.0 and pmax <= BOXS + 10.0), closure=bool(abs(clos) <= 0.05), velocity=bool(150.0 <= vrms <= 700.0), attributes=bool(attr_ok), density=bool(0.25 <= n11 / 2.57e-4 <= 4.0))
k1ok = all(k1.values())
RES["checks"]["KM1"] = dict(bytes=size, sha256=hsh.hexdigest(), units=units, attrs=attrs, h=HS, omega_m=OMS, z=ZS, from_file=dict(h=hasH, omega_m=hasO, z=hasZ), galaxies=int(len(lms)), haloes=int(len(m200h)), central_share=float(cen.mean()),
                            log_mstar_min=float(np.nanmin(lms[np.isfinite(lms)])), pos_p001=plo.tolist(), pos_p999=phi_.tolist(), pos_min=pmin, pos_max=pmax, share_outside_box=out_share, unit_closure_dex=clos, n_closure=int(big.sum()),
                            vz_rms=vrms, n_cen_above_11=n11, ratio_to_catalogue=n11 / 2.57e-4, clauses=k1, pass_=bool(k1ok))
P(f"KM1 second mock file: {size:,} bytes, sha256 {hsh.hexdigest()}; unit labels {units}; h {HS} ({'file' if hasH else 'criteria'}), Omega_m {OMS} ({'file' if hasO else 'criteria'}), z {ZS:.4f} ({'file' if hasZ else 'criteria'})")
P(f"    {len(lms):,} galaxies (centrals {cen.mean():.3f}; smallest log M* {RES['checks']['KM1']['log_mstar_min']:.2f}), {len(m200h):,} haloes; positions {pmin:.3f} to {pmax:.3f} Mpc/h, 0.1-99.9 % range {np.round(phi_ - plo, 2).tolist()}, share outside the box {out_share:.5f}")
P(f"    unit closure of m200c against r200c ({int(big.sum()):,} haloes above 1e12): {clos:+.4f} dex (line 0.05); 1-d velocity rms {vrms:.0f} km/s; centrals above log M* 11.0: {n11:.3e} per Mpc^3 = {n11 / 2.57e-4:.2f} x the catalogue's")
P(f"    clauses {k1} -> {'PASS' if k1ok else 'FAIL'}  [{time.time() - T0:.0f} s]")
if MUT == "M4":
    bite = not k1["closure"]; RES["words"] = {f_: "NOT EVALUABLE" for f_ in FOOTS}; RES["checks"]["MUTATE"] = dict(run="M4", unit_closure_dex=clos, registered_bite=bool(bite))
    P(f"M4 (masses read as Msun/h): unit closure {clos:+.4f} dex, the clause {'fails' if bite else 'passes'}; lane word NOT EVALUABLE. registered bite: {bite}"); finish(0 if bite else 1)

# ---------------- KM3s: the two mass conversions of this lane against an independent bisection
conv200 = make_conv(200.0, RHOC_S, ZS); conv500 = make_conv(500.0, RHOC_S, ZS); e3 = 0.0; ex3 = {}
for dl, cv in ((200.0, conv200), (500.0, conv500)):
    for lmv in (11.5, 13.0, 14.5):
        Mv = 10 ** lmv; rv = (3 * Mv / (4 * math.pi * dl * RHOC_S)) ** (1 / 3); lo_, hi_ = lmv - 1.0, lmv + 1.0
        for _ in range(80):
            mid = 0.5 * (lo_ + hi_); c, R2 = NS["nfw_pars"](10 ** mid, ZS); enc = 10 ** mid * mn(rv / (R2 / c)) / mn(c); lo_, hi_ = (mid, hi_) if enc < Mv else (lo_, mid)
        e3 = max(e3, abs(0.5 * (lo_ + hi_) - float(cv(lmv)))); ex3[f"{int(dl)}c {lmv}"] = float(cv(lmv))
RES["checks"]["KM3s"] = dict(bisection_max_dex=e3, examples=ex3, pass_=bool(e3 <= 1e-4))
P(f"KM3s conversions to the lane's M200c (simulation's 200c and 500c): vs bisection {e3:.1e} dex (line 1e-4); " + ", ".join(f"{k} -> {v:.3f}" for k, v in ex3.items()) + f" -> {'PASS' if e3 <= 1e-4 else 'FAIL'}")

# ---------------- veto in the second mock
x = pos[:, 0]; y = pos[:, 1]; s = pos[:, 2] + vz / VH; H3 = math.log10(3.0) if MUT == "M3" else 0.0
with np.errstate(divide="ignore", invalid="ignore"):
    l200 = np.where(host_ok & (m200h[hp] > 0), conv200(np.log10(np.maximum(m200h[hp], 1.0))), np.nan) + H3; l500 = np.where(host_ok & (m500h[hp] > 0), conv500(np.log10(np.maximum(m500h[hp], 1.0))), np.nan) + H3
def run_veto(lm, with_meas, seed=SEED):
    ok = np.isfinite(lm); idx = np.where(ok)[0]; cand_local = np.where(cen[idx] & (lm[idx] >= 9.1))[0]; meas = (np.random.default_rng(seed).random(len(lm)) < PMEAS)[idx] if with_meas else None
    k0, k1_ = veto(x[idx], y[idx], s[idx], lm[idx], cand_local, BOXS, RP, DS, meas=meas, floor=FLOOR); return idx, cand_local, k0, k1_
idx_o, cl_o, k0_o, k1_o = run_veto(lms, True); co = idx_o[cl_o]; nohalo = float(np.mean(~np.isfinite(l200[co])))
P(f"veto: {len(cl_o):,} candidate centrals above log M* 9.1; kept V0 {k0_o.mean():.3f}, V0+V1 {k1_o.mean():.3f}; candidates without a positive host m200c: {nohalo:.4f}  [{time.time() - T0:.0f} s]")
pick_ = np.random.default_rng(SEED + 1).choice(len(cl_o), size=min(1000, len(cl_o)), replace=False); xo, yo, so, mo = x[idx_o], y[idx_o], s[idx_o], lms[idx_o]; nbad = 0
for q in pick_:
    i = cl_o[q]; dx = xo - xo[i]; dx -= BOXS * np.round(dx / BOXS); dy = yo - yo[i]; dy -= BOXS * np.round(dy / BOXS); dz = so - so[i]; dz -= BOXS * np.round(dz / BOXS)
    hit = (dx * dx + dy * dy < RP * RP) & (np.abs(dz) < DS) & (mo > mo[i] + LOG_HALF); hit[i] = False; nbad += int(bool(hit.any()) == bool(k0_o[q]))
RES["checks"]["KM5"] = dict(n=int(len(pick_)), disagreements=int(nbad), pass_=bool(nbad == 0)); P(f"KM5 brute-force veto for {len(pick_)} random candidates: {nbad} disagreements -> {'PASS' if nbad == 0 else 'FAIL'}")

# ---------------- kept fraction by stellar mass beside the catalogue's and the first mock's; satellites among the kept
Lc = G["L"]; lmc = np.asarray(G["lm"], float)[Lc]; kc = np.asarray(G["keep"], bool); edges = np.arange(9.5, 12.0001, 0.25); tab = []; mo_c = lms[co]; t3 = J3["info"]["kept_fraction"]["table"]
for n_, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
    r = (lmc >= a) & (lmc < b); q = (mo_c >= a) & (mo_c < b)
    tab.append(dict(lo=float(a), hi=float(b), share_of_candidates=float(r.mean()), catalogue=float(kc[r].mean()) if r.any() else float("nan"), first_mock_v0=float(t3[n_]["mock_v0"]),
                    mock_v0=float(k0_o[q].mean()) if q.any() else float("nan"), mock_v1=float(k1_o[q].mean()) if q.any() else float("nan"), n_mock=int(q.sum()), n_kept=int(k0_o[q].sum())))
wsum = sum(t["share_of_candidates"] for t in tab if t["n_mock"]); av0 = sum(t["share_of_candidates"] * t["mock_v0"] for t in tab if t["n_mock"]) / wsum; av1 = sum(t["share_of_candidates"] * t["mock_v1"] for t in tab if t["n_mock"]) / wsum
RES["info"]["kept_fraction"] = dict(table=tab, catalogue_all=float(kc.mean()), mock_v0_weighted=av0, mock_v1_weighted=av1, first_mock_v0_weighted=float(J3["info"]["kept_fraction"]["mock_v0_weighted"]))
P("kept fraction by log M* (catalogue | first mock V0 | this mock V0 | this mock V0+V1), each mock in its own masses:")
for t in tab: P(f"    {t['lo']:.2f}-{t['hi']:.2f}: {t['catalogue']:.2f} | {t['first_mock_v0']:.2f} | {t['mock_v0']:.2f} | {t['mock_v1']:.2f}   (candidate share {t['share_of_candidates']:.3f}; mock N {t['n_mock']:,})")
P(f"  all candidates: catalogue {kc.mean():.3f}; weighted to the catalogue's candidate masses: first mock V0 {RES['info']['kept_fraction']['first_mock_v0_weighted']:.3f}; this mock V0 {av0:.3f}, V0+V1 {av1:.3f}")
anyc = np.where(mo >= 10.0)[0]; ka, _ = veto(xo, yo, so, mo, anyc, BOXS, RP, DS); issat = ~cen[idx_o][anyc]; sat_share = float(issat[ka].mean()); sat11 = float(issat[ka & (mo[anyc] >= 11.0)].mean())
RES["info"]["satellite_share_among_kept"] = dict(above_10=sat_share, above_11=sat11); P(f"satellites among all mock galaxies passing V0: {sat_share:.3f} (log M* >= 10), {sat11:.3f} (>= 11)")
OFF, nuse = offsets(lms[cen], VOLS); RES["info"]["abundance_offsets"] = dict(thresholds=TS.tolist(), offsets=OFF.tolist(), usable=nuse)
P(f"abundance offsets (catalogue minus mock, dex), {nuse} of {len(TS)} thresholds usable: " + " ".join(f"{t:.1f}:{o:+.2f}" for t, o in zip(TS[::2], OFF[::2])))
with np.errstate(invalid="ignore"):
    for a_, b_ in ((10.4, 10.6), (10.9, 11.1), (11.4, 11.6)):
        q = np.isfinite(l200[co]) & (lms[co] >= a_) & (lms[co] < b_); qk = q & k0_o
        P(f"    centrals at log M* {a_}-{b_}: median log M200c all {np.median(l200[co][q]) if q.any() else float('nan'):.2f} (N {int(q.sum())}), kept {np.median(l200[co][qk]) if qk.any() else float('nan'):.2f} (N {int(qk.sum())})")

# ---------------- lines
def mix_of(keep, lm=None, lh=None, off=OFF, cand=None):
    lm = lms if lm is None else lm; lh = l200 if lh is None else lh; c = co if cand is None else cand; g = keep & np.isfinite(lh[c]); return Mix4(lm[c][g], lh[c][g], TS if off is not None else None, off)
mixLM = mix_of(k0_o)
if MUT == "M1":
    S, _ = grade_line("LM", mixLM); D1 = S["model"].copy(); r = full(S["model"], D1, C1); ok = r["word"].startswith("PASSES") and all(abs(r["ABS"][g]["A"] - 1) < 1e-9 for g in GR); hh = {}
    for f_ in FOOTS:
        cb = full(FBM[f_], D1, C1)["ABS_chi2"]; d = r["ABS_chi2"] - cb; hh[f_] = (d, hh_word(d)); ok &= hh[f_][1] == "LCDM CLOSER"; P(f"  [M1] [{f_}] form B chi2 {cb:.1f}; Dchi2 (LM - form B) {d:+.1f} -> {hh[f_][1]}")
    RES["checks"]["MUTATE"] = dict(run="M1", LM_word=r["word"], head_to_head=hh, registered_bite=bool(ok)); P(f"M1 (data := LM model): LM reads {r['word']}. registered bite: {bool(ok)}"); finish(0 if ok else 1)
if MUT == "M3":
    _, r3 = grade_line("LM_masses_x3", mixLM); _, r0 = grade_line("LM", mix_of(k0_o, lh=l200 - H3)); ratio = r3["ABS"]["G1M"]["A"] / r0["ABS"]["G1M"]["A"]; bite = ratio < 0.75
    RES["checks"]["MUTATE"] = dict(run="M3", ratio_G1M=ratio, registered_bite=bool(bite)); P(f"M3 (mock halo masses x 3): data / model at 0.5-1.1 Mpc falls to {ratio:.3f} of its unmutated value (bite line 0.75). registered bite: {bool(bite)}"); finish(0 if bite else 1)
RL = {}; SLM = {}
_, RL["LM0"] = grade_line("LM0", mix_of(np.ones(len(co), bool)))
SLM["LM"], RL["LM"] = grade_line("LM", mixLM)
_, RL["LMn"] = grade_line("LMn", mixLM, spec="LMn", fresh=False)
_, RL["LMv1"] = grade_line("LMv1", mix_of(k1_o))
_, RL["LMf"] = grade_line("LMf", mix_of(k0_o, off=None))
lms_s = lms + np.random.default_rng(20261222).normal(0.0, 0.10, len(lms)); idx_s, cl_s, k0_s, _ = run_veto(lms_s, False); OFF_S, nuse_s = offsets(lms_s[cen], VOLS)
P(f"\n[LMs] 0.10 dex scatter added to mock stellar masses: {len(cl_s):,} candidates, kept V0 {k0_s.mean():.3f}; offsets at 10.8 / 11.2 / 11.6: " + " / ".join(f"{float(np.interp(t, TS, OFF_S)):+.2f}" for t in (10.8, 11.2, 11.6)))
_, RL["LMs"] = grade_line("LMs", mix_of(k0_s, lm=lms_s, off=OFF_S, cand=idx_s[cl_s]))
_, RL["LM5"] = grade_line("LM5", mix_of(k0_o, lh=l500))
half = x[co] < BOXS / 2
_, RL["LMa"] = grade_line("LMa", mix_of(k0_o & half)); _, RL["LMb"] = grade_line("LMb", mix_of(k0_o & ~half))
ORDER = ["LM0", "LM", "LMn", "LMv1", "LMf", "LMs", "LM5", "LMa", "LMb"]
P("\ndata / model at 0.5-1.1 Mpc: form B " + " / ".join(f"{FB[f_]['ABS']['G1M']['A']:.3f} +- {FB[f_]['ABS']['G1M']['sigma']:.3f}" for f_ in FOOTS) + f"; LIP2's L3 {J2['lines']['L3']['grade']['ABS']['G1M']['A']:.3f}; first mock (LIP3's LM) {A3:.3f}; "
  + "; ".join(f"{n} {RL[n]['ABS']['G1M']['A']:.3f} +- {RL[n]['ABS']['G1M']['sigma']:.3f}" for n in ORDER))

# ---------------- the single NFW closest to LM and to the data
Ci = np.linalg.inv(C1[np.ix_(ALL, ALL)])
def nfw_esd(lM, lc):
    Mh = 10 ** lM; c = 10 ** lc; R2 = (3 * Mh / (4 * math.pi * 200 * NS["rhoc"](ZEFF))) ** (1 / 3); rs = R2 / c
    return L["esd_of"](lambda r: Mh * mn(np.asarray(r, float) / rs) / mn(c), Rl)
def fit(vec):
    fun = lambda p: (lambda d: float(d @ Ci @ d))((vec - nfw_esd(p[0], p[1]))[ALL])
    best = min((minimize(fun, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=600)) for x0 in ((12.5, 0.7), (13.2, 0.5))), key=lambda o: o.fun)
    return dict(log10_M200c=float(best.x[0]), c=float(10 ** best.x[1]))
RES["info"]["closest_nfw"] = {"data": fit(D1), "LM": fit(SLM["LM"]["model"])}
P(f"single NFW closest to the data: log M200c {RES['info']['closest_nfw']['data']['log10_M200c']:.2f}; to LM: {RES['info']['closest_nfw']['LM']['log10_M200c']:.2f} (first mock's LM 12.70; LIP2's L3 12.96)")

# ---------------- between the mocks (criteria 6 (d)); K2, K3; head to head; words
A_S = float(RL["LM"]["ABS"]["G1M"]["A"]); DEL = A_S - A_FULL; lab = ("MOCKS AGREE" if abs(DEL) <= 2 * SIG_S else ("MOCKS DIFFER (second mock higher)" if DEL > 0 else "MOCKS DIFFER (second mock lower)")) if np.isfinite(SIG_S) else "NOT EVALUABLE"
RES["info"]["between_mocks"] = dict(A_second=A_S, A_first=A_FULL, delta=DEL, sigma_s=SIG_S, label=lab)
P(f"\nBetween the mocks, LM at 0.5-1.1 Mpc: second {A_S:.3f}, first {A_FULL:.3f}, difference {DEL:+.3f}, sampling scatter sigma_s {SIG_S:.3f} -> {lab}")
cx, px = chi2f(np.zeros_like(G["X1"]), G["X1"], G["CX"], ALL); RES["checks"]["K2"] = dict(chi2=cx, p=px, pass_=bool(px >= 0.01))
RN_ = G["RN_"]; DN = G["DN"]; CN = G["CN"]; ix = np.where((RN_ >= 0.5) & (RN_ <= 1.1))[0]; Cn = np.linalg.inv(CN[np.ix_(ix, ix)]); one = np.ones(len(ix))
mu3 = float(one @ Cn @ DN[ix] / (one @ Cn @ one)); s3 = float(1 / math.sqrt(one @ Cn @ one)); RES["checks"]["K3"] = dict(z=mu3 / s3, pass_=bool(mu3 / s3 >= 2.0))
P(f"K2 cross shear p {px:.3g} -> {'PASS' if px >= 0.01 else 'FAIL'}; K3 Li's redshift effect {mu3 / s3:+.2f} sigma -> {'PASS' if mu3 / s3 >= 2 else 'FAIL'}")
CONTROLS = ("K1", "K2", "K3", "LIP3_KM2", "LIP3_KM3", "LIP3_KM4", "KM1", "KM3s", "KM4b", "KM5", "KM6")
ev = all(RES["checks"][k]["pass_"] for k in CONTROLS) and all(RES["checks"]["LIP2_machinery"].values()); RES["info"]["controls"] = {k: bool(RES["checks"][k]["pass_"]) for k in CONTROLS}
def lane_word(hLM, hV1, hN):
    if hLM == "LCDM CLOSER": return "LIP4-LCDM-MOCK-CLOSER"
    if hLM == hV1 == hN == "FORM B CLOSER": return "LIP4-FORM-B-CLOSER-THAN-MOCK"
    return "LIP4-NOT-SEPARATED"
P("\nHead to head: Dchi2 = chi2(line) - chi2(form B); D-ABS sets the word (15 bins), D-SHAPE printed beside (9 bins).")
for f_ in FOOTS:
    T = {n: dict(dchi2_abs=RL[n]["ABS_chi2"] - FB[f_]["ABS_chi2"], dchi2_shape=RL[n]["SHAPE_chi2"] - FB[f_]["SHAPE_chi2"]) for n in ORDER}
    for n in ORDER: T[n]["word_abs"] = hh_word(T[n]["dchi2_abs"]); T[n]["word_shape"] = hh_word(T[n]["dchi2_shape"])
    RES["head_to_head"][f_] = T; P(f"  [{f_}] form B chi2 D-ABS {FB[f_]['ABS_chi2']:.1f}, D-SHAPE {FB[f_]['SHAPE_chi2']:.1f}")
    for n in ORDER: P(f"    {n:5s} chi2 D-ABS {RL[n]['ABS_chi2']:8.1f}  Dchi2 {T[n]['dchi2_abs']:+8.1f} -> {T[n]['word_abs']:14s} | D-SHAPE chi2 {RL[n]['SHAPE_chi2']:7.1f}  Dchi2 {T[n]['dchi2_shape']:+7.1f} -> {T[n]['word_shape']}")
    h = {n: T[n]["word_abs"] for n in ORDER}; w = lane_word(h["LM"], h["LMv1"], h["LMn"]); fr = {n: lane_word(h[n], h["LMv1"], h["LMn"]) for n in ("LMf", "LMs", "LM5", "LMa", "LMb")}
    frag = any(v != w for v in fr.values()) or (w == "LIP4-LCDM-MOCK-CLOSER" and not (h["LMv1"] == h["LMn"] == "LCDM CLOSER"))
    RES["words"][f_] = dict(would_be=w, fragile=bool(frag), fragility=fr, word=(w + (" (FRAGILE)" if frag else "")) if ev else "NOT EVALUABLE"); P(f"    fragility (line in LM's place -> word): {fr}")
P("")
P("Registered like-for-like word (PRX1 section 6 (c), addendum A3): form B's SPLIT maps to CANNOT BE DECIDED whatever LCDM reads. Unchanged.")
for n in ("LM0", "LM", "LMv1"): P(f"LCDM second-mock line {n} own word: {RL[n]['word']}")
P(f"controls: {RES['info']['controls']}")
for f_ in FOOTS: P(f"LIP4 WORD [{f_}]: {RES['words'][f_]['word']}" + ("" if ev else f"   (would-be: {RES['words'][f_]['would_be']}{' (FRAGILE)' if RES['words'][f_]['fragile'] else ''})"))
P(f"done [{time.time() - T0:.0f} s]. G11a's frozen word unchanged. Information only. Adopts nothing.")
finish(0)
