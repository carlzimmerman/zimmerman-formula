#!/usr/bin/env python3
"""LIP3 (FROZEN_CRITERIA.md, committed alone first): LCDM with the isolation veto applied to a simulated galaxy
catalogue (UniverseMachine DR1 on Bolshoi-Planck, snapshot a = 0.842842), graded on Li et al.'s 1-Mpc-veto profile.
LIP2's lip2.py is executed up to its mutation block, so the data, the rebuilt lens population, the stacking and the
grading are LIP2's own; only P(M_h given M*) changes: it is the halo-mass distribution of mock centrals kept by the veto.
  nice -n 15 python3 -I -B lip3.py                    -> lip3.out / lip3.json           (one graded run)
  nice -n 15 python3 -I -B lip3.py --mutate M1|M2|M3  -> lip3_MUTATE_<M>.out / .json    (exit 0 if the registered bite occurs)
The mock file is read as data only. Without it the script runs its mock-free controls and stops (exit 2).
INFORMATION ONLY; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a
gravitating field component, never a particle. Adopts nothing."""
import argparse, contextlib, hashlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.spatial import cKDTree

_ap = argparse.ArgumentParser(); _ap.add_argument("--mutate", choices=["M1", "M2", "M3"], default=None)
MUT = _ap.parse_args().mutate
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LIP2D = os.path.join(REPO, "closure_2026_12_20", "LIP2_li_isolated_profile_lcdm"); LANE = os.path.join(LIP2D, "lip2.py")
MOCK = os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
STEM = "lip3" if MUT is None else f"lip3_MUTATE_{MUT}"; T0 = time.time(); OUT = []
RES = dict(lane="LIP3", mutate=MUT, checks={}, lines={}, head_to_head={}, words={}, info={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
P(f"LIP3{'' if MUT is None else ' MUTATE ' + MUT}. INFORMATION ONLY; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")

# ---------------- LIP2's own code up to its mutation block
src = open(LANE).read(); cut = src.index("# ---------------- mutations M1 and M2")
L = {"__file__": LANE, "__name__": "lip2_lib"}; _a = sys.argv; sys.argv = [LANE]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], LANE, "exec"), L)
sys.argv = _a
G = L["G"]; NS = L["NS"]; Rl = L["Rl"]; D1 = L["D1"].copy(); C1 = L["C1"]; FOOTS = list(L["FOOTS"]); GR = L["GR"]; GIDX = L["GIDX"]; ALL = L["ALL"]
OUTG = L["OUTG"]; OUTI = L["OUTI"]; full = L["full"]; chi2f = L["chi2f"]; w_eq = L["w_eq"]; stack_L = L["stack_L"]; LMH = L["LMH"]; mix0 = L["halo_mix"]; ZEFF = L["ZEFF"]
RES["checks"]["K1"] = dict(pass_=bool(G["k1"])); RES["checks"]["LIP2_machinery"] = {k: L["RES"]["checks"][k]["pass_"] for k in ("KL1", "KL2", "KL3", "KL4", "KL5")}
P(f"lip2.py prefix executed: {len(L['I']):,} lenses; LIP2 machinery controls {RES['checks']['LIP2_machinery']}  [{time.time() - T0:.0f} s]")
J2 = json.load(open(os.path.join(LIP2D, "lip2.json"))); JA = json.load(open(os.path.join(LIP2D, "lip2_abundance.json")))
FB = {f: J2["formB"][f]["grade"] for f in FOOTS}; FBM = {f: np.array(J2["formB"][f]["model"]) for f in FOOTS}

# ---------------- mock constants (Bolshoi-Planck) and the veto
HM, OMM, AM_, BOX = 0.678, 0.307, 0.842842, 250.0; ZM = 1 / AM_ - 1; EM = math.sqrt(OMM * (1 + ZM) ** 3 + 1 - OMM)
VH = 100.0 * EM * AM_                 # km/s per comoving Mpc/h along the line of sight (Hubble flow)
RP = 1.0 * HM / AM_                   # 1 physical Mpc in comoving Mpc/h
DS = 1000.0 / VH                      # 1000 km/s in comoving Mpc/h of redshift-space coordinate
LOG_HALF = math.log10(0.5); FLOOR = 10.2; PMEAS = 0.794; SEED = 20261220
def wrap(v, box):
    q = np.asarray(v, float) % box; q[q >= box] = 0.0; return q
def veto(x, y, s, lms, cand, box, rp, ds, meas=None, floor=None, invert=False):
    """Keep flags per candidate. A candidate is removed if another galaxy above half its stellar mass lies inside the
    cylinder (projected < rp, |ds| < ds). With meas: also removed if it has neighbours above the floor and fewer than
    80 % of them are measured. Periodic in all three coordinates."""
    sc = rp / ds; Lz = box * sc; pts = np.c_[wrap(x, box), wrap(y, box), wrap(wrap(s, box) * sc, Lz)]; tree = cKDTree(pts, boxsize=[box, box, Lz])
    keep0 = np.ones(len(cand), bool); keepc = np.ones(len(cand), bool); rball = rp * math.sqrt(2.0) * (1 + 1e-9)
    for i0 in range(0, len(cand), 20000):
        ci = cand[i0:i0 + 20000]; lists = tree.query_ball_point(pts[ci], r=rball); n = np.fromiter((len(l) for l in lists), np.int64, len(lists))
        if n.sum() == 0: continue
        j = np.concatenate([np.asarray(l, dtype=np.int64) for l in lists if len(l)]); k = np.repeat(np.arange(len(ci)), n); i = ci[k]
        dx = pts[j, 0] - pts[i, 0]; dx -= box * np.round(dx / box); dy = pts[j, 1] - pts[i, 1]; dy -= box * np.round(dy / box)
        dz = pts[j, 2] - pts[i, 2]; dz -= Lz * np.round(dz / Lz)
        incyl = (j != i) & (dx * dx + dy * dy < rp * rp) & (np.abs(dz) < rp)
        comp = (lms[j] <= lms[i] + LOG_HALF) if invert else (lms[j] > lms[i] + LOG_HALF)
        keep0[i0 + np.unique(k[incyl & comp])] = False
        if meas is not None:
            nb = incyl & (lms[j] >= floor); nt = np.bincount(k[nb], minlength=len(ci)); nm = np.bincount(k[nb], weights=meas[j][nb].astype(float), minlength=len(ci))
            keepc[i0:i0 + len(ci)] = ~((nt > 0) & (nm < 0.8 * nt))
    return keep0, (keep0 & keepc if meas is not None else None)

# ---------------- KM2: planted cases (eight of the criteria, two more for the completeness clause)
def km2(invert):
    rp, ds, box = RP, DS, 50.0; X = []; cases = []
    def add(x, y, s, m): X.append((x, y, s, m)); return len(X) - 1
    def case(name, x0, y0, s0, comps, expect0, expect1=None, m=11.0):
        i = add(x0, y0, s0, m); js = [add(x0 + dx, y0, s0 + dsv, mm) for dx, dsv, mm in comps]; cases.append((name, i, expect0, expect1)); return js
    case("inside, above half", 5, 5, 5, [(0.9 * rp, 0.5 * ds, 11.0 + math.log10(0.6))], False)
    case("outside in projection", 5, 10, 5, [(1.1 * rp, 0.5 * ds, 11.0 + math.log10(0.6))], True)
    case("outside in velocity", 5, 15, 5, [(0.5 * rp, 1.2 * ds, 11.0 + math.log10(0.6))], True)
    case("inside, below half", 5, 20, 5, [(0.5 * rp, 0.9 * ds, 11.0 + math.log10(0.4))], True)
    case("across the x boundary", 0.1, 25, 5, [(-0.4, 0.2 * ds, 11.0 + math.log10(0.6))], False)
    case("across the line-of-sight boundary", 5, 30, 0.5, [(0.3 * rp, -3.5, 11.0 + math.log10(0.6))], False)
    case("heavier companion inside", 5, 35, 5, [(0.5 * rp, 0.3 * ds, 11.0 + math.log10(2.2))], False)
    case("isolated", 5, 40, 5, [], True)
    j3 = case("completeness 3 of 5", 15, 5, 5, [(0.1 * rp * q, 0.1 * ds, 10.5) for q in (1, 2, 3, 4, 5)], True, False, m=11.5)
    j4 = case("completeness 4 of 5", 15, 15, 5, [(0.1 * rp * q, 0.1 * ds, 10.5) for q in (1, 2, 3, 4, 5)], True, True, m=11.5)
    A = np.array(X); meas = np.ones(len(A), bool); meas[j3[:2]] = False; meas[j4[:1]] = False
    cand = np.array([c[1] for c in cases]); k0, k1 = veto(A[:, 0], A[:, 1], A[:, 2], A[:, 3], cand, box, rp, ds, meas=meas, floor=FLOOR, invert=invert)
    rows = []; ok = True
    for n, (name, i, e0, e1) in enumerate(cases):
        good = (bool(k0[n]) == e0) and (e1 is None or bool(k1[n]) == e1); ok &= good; rows.append(dict(case=name, kept_v0=bool(k0[n]), expected_v0=e0, kept_v1=bool(k1[n]), expected_v1=e1, ok=bool(good)))
    return ok, rows
ok2, rows2 = km2(invert=(MUT == "M2")); RES["checks"]["KM2"] = dict(pass_=bool(ok2), cases=rows2)
P(f"KM2 veto on planted cases: {sum(r['ok'] for r in rows2)} of {len(rows2)} as constructed -> {'PASS' if ok2 else 'FAIL'}" + ("" if ok2 else "  failing: " + "; ".join(r["case"] for r in rows2 if not r["ok"])))
if MUT == "M2":
    bite = not ok2; RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; RES["checks"]["MUTATE"] = dict(run="M2", registered_bite=bool(bite))
    P(f"M2 (veto mass test inverted): KM2 {'fails' if bite else 'passes'}; lane word NOT EVALUABLE. registered bite: {bite}"); finish(0 if bite else 1)

# ---------------- KM3: virial mass (mock convention) -> M200c (lane convention)
mn = lambda v: np.log1p(v) - v / (1 + v)
def bn98(om, z):
    E2 = om * (1 + z) ** 3 + 1 - om; xx = om * (1 + z) ** 3 / E2 - 1; return 18 * math.pi ** 2 + 82 * xx - 39 * xx ** 2
RHOC_M = 2.77536627e11 * HM ** 2 * EM ** 2; DVIR = bn98(OMM, ZM)
def conv_table(delta, rho, z):
    g = np.arange(8.5, 16.8001, 0.01); out = np.empty_like(g)
    for n, l in enumerate(g):
        M = 10 ** l; c, R2 = NS["nfw_pars"](M, z); rs = R2 / c
        r = brentq(lambda r: M * mn(r / rs) / mn(c) - 4 * math.pi / 3 * delta * rho * r ** 3, 0.05 * R2, 20 * R2, xtol=1e-12, rtol=1e-12); out[n] = math.log10(4 * math.pi / 3 * delta * rho * r ** 3)
    return g, out
def make_conv(delta, rho, z):
    g, lv = conv_table(delta, rho, z); return lambda lmv: np.interp(lmv, lv, g)
conv = make_conv(DVIR, RHOC_M, ZM); ident = make_conv(200.0, NS["rhoc"](ZM), ZM); t = np.array([11.5, 13.0, 14.5]); e_id = float(np.max(np.abs(ident(t) - t))); e_bi = 0.0
for lmv in t:
    Mv = 10 ** lmv; rv = (3 * Mv / (4 * math.pi * DVIR * RHOC_M)) ** (1 / 3); lo, hi = lmv - 1.0, lmv + 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi); c, R2 = NS["nfw_pars"](10 ** mid, ZM); enc = 10 ** mid * mn(rv / (R2 / c)) / mn(c)
        lo, hi = (mid, hi) if enc < Mv else (lo, mid)
    e_bi = max(e_bi, abs(0.5 * (lo + hi) - float(conv(lmv))))
RES["checks"]["KM3"] = dict(identity_max_dex=e_id, bisection_max_dex=e_bi, delta_vir=DVIR, example={str(x): float(conv(x)) for x in t}, pass_=bool(e_id <= 1e-6 and e_bi <= 1e-4))
P(f"KM3 mass conversion (BN98 Delta {DVIR:.1f} x mock rho_c -> 200 x lane rho_c): identity {e_id:.1e} dex (line 1e-6); vs bisection {e_bi:.1e} dex (line 1e-4); "
  + ", ".join(f"{x} -> {float(conv(x)):.3f}" for x in t) + f" -> {'PASS' if RES['checks']['KM3']['pass_'] else 'FAIL'}")

# ---------------- the mock path: P(M_h | M*) from a sample of (log M*, log M200c)
class Mix:
    def __init__(self, lms, l200, ts=None, off=None):
        o = np.argsort(lms); self.s = np.asarray(lms, float)[o]; self.h = np.asarray(l200, float)[o]; self.ts = ts; self.off = off; self.cache = {}; self.n = {}
    def mock_mass(self, l): return l if self.ts is None else l - float(np.interp(l, self.ts, self.off))
    def __call__(self, Mst, z, scat, grid=None):
        l = round(math.log10(Mst), 3)
        if l not in self.cache:
            m = self.mock_mass(l)
            for w in (0.05, 0.10, 0.15, 0.20, 0.25):
                a, b = np.searchsorted(self.s, [m - w, m + w])
                if b - a >= 100: break
            if b - a < 20:
                c = int(np.clip(np.searchsorted(self.s, m), 10, len(self.s) - 10)); a, b = c - 10, c + 10
            idx = np.clip(np.rint((self.h[a:b] - LMH[0]) / (LMH[1] - LMH[0])).astype(int), 0, len(LMH) - 1); wt = np.bincount(idx, minlength=len(LMH)) / float(b - a); k = wt > 0
            self.cache[l] = (10 ** LMH[k], wt[k]); self.n[l] = int(b - a)
        return self.cache[l]
LGB = L["LGB"][False]; LG1 = np.unique(np.round(LGB, 1)); LG2, INV2 = np.unique(np.round(LGB, 2), return_inverse=True); W2 = np.bincount(INV2) / len(LGB)
for lg in LG1: L["host_profile"](float(lg), 0.15, True)                       # host term exactly as L3, cached before the mock path is installed
L["LINES"]["LMn"] = (False, 0.15, True, False, True)
def build(mix, spec="L3", fresh=True):
    L["halo_mix"] = mix
    if fresh: L["_PROF"].clear(); L["_TWOH"].clear()
    S = stack_L(spec, w_eq); L["halo_mix"] = mix0; return S
def thin_share(mix):
    return float(sum(W2[k] for k in range(len(LG2)) if mix.n.get(round(math.log10(L["mst_of"](float(LG2[k]))), 3), 1000) < 100))

# ---------------- KM4: the histogram path against LIP2's own posterior
rng = np.random.default_rng(SEED); k4 = 0.0
for lMs in (10.8, 11.3):
    Mst = 10 ** lMs; Mh, w = mix0(Mst, 0.2, 0.15); draw = rng.choice(np.log10(Mh), size=200000, p=w); mixt = Mix(np.full(200000, lMs), draw)
    L["halo_mix"] = mixt; pa = L["esd_of"](L["M3_line"](Mst, 0.2, 0.15, True)[0], Rl); L["halo_mix"] = mix0; pb = L["esd_of"](L["M3_line"](Mst, 0.2, 0.15, True)[0], Rl)
    k4 = max(k4, float(np.max(np.abs(pa[ALL] / pb[ALL] - 1))))
RES["checks"]["KM4"] = dict(max_rel=k4, pass_=bool(k4 <= 0.02)); P(f"KM4 histogram path vs LIP2's posterior (200,000 draws, two masses): max rel {k4:.2e} (line 2e-2) -> {'PASS' if k4 <= 0.02 else 'FAIL'}  [{time.time() - T0:.0f} s]")

# ---------------- the mock
if not os.path.exists(MOCK):
    RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; P("mock file absent: the mock-free controls above ran; nothing was graded. NOT EVALUABLE."); finish(2)
DT = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("uparent_dist", "f4"), ("pos", "f4", (6,)), ("vmp", "f4"), ("lvmp", "f4"), ("mp", "f4"), ("m", "f4"),
               ("v", "f4"), ("r", "f4"), ("rank1", "f4"), ("rank2", "f4"), ("ra", "f4"), ("rarank", "f4"), ("A_UV", "f4"), ("sm", "f4"), ("icl", "f4"), ("sfr", "f4"),
               ("obs_sm", "f4"), ("obs_sfr", "f4"), ("obs_uv", "f4"), ("empty", "f4")], align=True)
size = os.path.getsize(MOCK); hsh = hashlib.sha256()
with open(MOCK, "rb") as fh:
    for blk in iter(lambda: fh.read(1 << 24), b""): hsh.update(blk)
if size % DT.itemsize != 0:
    RES["checks"]["KM1"] = dict(bytes=size, sha256=hsh.hexdigest(), pass_=False); RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}
    P(f"KM1 mock file: {size:,} bytes is not a multiple of {DT.itemsize} -> FAIL. NOT EVALUABLE."); finish(1)
mm = np.memmap(MOCK, dtype=DT, mode="r"); cols = {k: [] for k in ("cen", "x", "y", "z", "vz", "m", "sm", "osm")}; nrec = len(mm); pmin, pmax = 1e9, -1e9
for i0 in range(0, nrec, 2000000):
    b = np.array(mm[i0:i0 + 2000000]); pmin = min(pmin, float(b["pos"][:, :3].min())); pmax = max(pmax, float(b["pos"][:, :3].max()))
    g = (np.maximum(b["sm"], b["obs_sm"]) >= 10 ** 8.2)
    for k, v in (("cen", b["upid"][g] == -1), ("x", b["pos"][g, 0]), ("y", b["pos"][g, 1]), ("z", b["pos"][g, 2]), ("vz", b["pos"][g, 5]), ("m", b["m"][g]), ("sm", b["sm"][g]), ("osm", b["obs_sm"][g])): cols[k].append(np.array(v))
del mm
M = {k: np.concatenate(v) for k, v in cols.items()}
VOL = (BOX / HM) ** 3
with np.errstate(divide="ignore"):
    lo = np.log10(M["osm"].astype(float)); lt = np.log10(M["sm"].astype(float)); l200 = conv(np.log10(np.maximum(M["m"].astype(float), 1.0) / HM))
cen = M["cen"]; x = M["x"].astype(float); y = M["y"].astype(float); s = M["z"].astype(float) + M["vz"].astype(float) / VH
n11 = float(np.sum(cen & (lo >= 11.0)) / VOL); k1frozen = (size % 128 == 0) and (pmin >= -1e-3) and (pmax <= BOX + 1e-3) and (0.5 <= n11 / 2.57e-4 <= 2.0)
k1ok = (size % 128 == 0) and (pmin >= -10.0) and (pmax <= BOX + 10.0) and (0.5 <= n11 / 2.57e-4 <= 2.0)      # DEPARTURES D2: periodic wrap
RES["checks"]["KM1"] = dict(bytes=size, sha256=hsh.hexdigest(), records=int(nrec), pos_min=pmin, pos_max=pmax, galaxies_above_8p2=int(len(lo)), central_share=float(cen.mean()),
                            n_cen_above_11=n11, ratio_to_catalogue=n11 / 2.57e-4, pass_as_frozen=bool(k1frozen), pass_=bool(k1ok))
P(f"KM1 mock file: {size:,} bytes, sha256 {hsh.hexdigest()}; {nrec:,} records; positions {pmin:.3f} to {pmax:.3f} Mpc/h; {len(lo):,} galaxies above 10^8.2 (centrals {cen.mean():.3f}); "
  f"centrals above log M* 11.0: {n11:.3e} per Mpc^3 = {n11 / 2.57e-4:.2f} x the catalogue's -> as frozen {'PASS' if k1frozen else 'FAIL'}; under D2 (periodic wrap) {'PASS' if k1ok else 'FAIL'}  [{time.time() - T0:.0f} s]")

# ---------------- veto in the mock
meas = np.random.default_rng(SEED).random(len(lo)) < PMEAS
def run_veto(lms, with_meas):
    ok = np.isfinite(lms) & (lms >= 8.2); idx = np.where(ok)[0]; cand_local = np.where(cen[idx] & (lms[idx] >= 8.5) & (lms[idx] < 12.0))[0]
    k0, k1 = veto(x[idx], y[idx], s[idx], lms[idx], cand_local, BOX, RP, DS, meas=(meas[idx] if with_meas else None), floor=FLOOR)
    return idx, cand_local, k0, k1
idx_o, cl_o, k0_o, k1_o = run_veto(lo, True); P(f"veto on observed masses: {len(cl_o):,} candidates; kept V0 {k0_o.mean():.3f}, V0+V1 {k1_o.mean():.3f}  [{time.time() - T0:.0f} s]")
idx_t, cl_t, k0_t, _ = run_veto(lt, False); P(f"veto on true masses: {len(cl_t):,} candidates; kept V0 {k0_t.mean():.3f}  [{time.time() - T0:.0f} s]")
# KM5: brute force for 1,000 random candidates
pick = np.random.default_rng(SEED + 1).choice(len(cl_o), size=min(1000, len(cl_o)), replace=False); xo, yo, so, mo = x[idx_o], y[idx_o], s[idx_o], lo[idx_o]; nbad = 0
for q in pick:
    i = cl_o[q]; dx = xo - xo[i]; dx -= BOX * np.round(dx / BOX); dy = yo - yo[i]; dy -= BOX * np.round(dy / BOX); dz = so - so[i]; dz -= BOX * np.round(dz / BOX)
    hit = (dx * dx + dy * dy < RP * RP) & (np.abs(dz) < DS) & (mo > mo[i] + LOG_HALF); hit[i] = False; nbad += int(bool(hit.any()) == bool(k0_o[q]))
RES["checks"]["KM5"] = dict(n=int(len(pick)), disagreements=int(nbad), pass_=bool(nbad == 0)); P(f"KM5 brute-force veto for {len(pick)} random candidates: {nbad} disagreements -> {'PASS' if nbad == 0 else 'FAIL'}  [{time.time() - T0:.0f} s]")

# ---------------- kept fraction by stellar mass, mock beside the catalogue; satellites among the kept
Lc = G["L"]; lmc = np.asarray(G["lm"], float)[Lc]; kc = np.asarray(G["keep"], bool); edges = np.arange(9.5, 12.0001, 0.25); tab = []; mo_c = lo[idx_o][cl_o]
for a, b in zip(edges[:-1], edges[1:]):
    r = (lmc >= a) & (lmc < b); q = (mo_c >= a) & (mo_c < b)
    tab.append(dict(lo=float(a), hi=float(b), share_of_candidates=float(r.mean()), catalogue=float(kc[r].mean()) if r.any() else float("nan"), mock_v0=float(k0_o[q].mean()) if q.any() else float("nan"), mock_v1=float(k1_o[q].mean()) if q.any() else float("nan"), n_mock=int(q.sum())))
wsum = sum(t["share_of_candidates"] for t in tab); av0 = sum(t["share_of_candidates"] * t["mock_v0"] for t in tab if t["n_mock"]) / wsum; av1 = sum(t["share_of_candidates"] * t["mock_v1"] for t in tab if t["n_mock"]) / wsum
RES["info"]["kept_fraction"] = dict(table=tab, catalogue_all=float(kc.mean()), mock_v0_weighted=av0, mock_v1_weighted=av1)
P("kept fraction by log M* (catalogue | mock V0 | mock V0+V1), mock in its own masses:")
for t in tab: P(f"    {t['lo']:.2f}-{t['hi']:.2f}: {t['catalogue']:.2f} | {t['mock_v0']:.2f} | {t['mock_v1']:.2f}   (candidate share {t['share_of_candidates']:.3f}; mock N {t['n_mock']:,})")
P(f"  all candidates: catalogue {kc.mean():.3f}; mock weighted to the catalogue's candidate masses: V0 {av0:.3f}, V0+V1 {av1:.3f}")
anyc = np.where((mo >= 10.0) & (mo < 12.0))[0]; ka, _ = veto(xo, yo, so, mo, anyc, BOX, RP, DS); issat = ~cen[idx_o][anyc]; sat_share = float(issat[ka].mean()); sat_share11 = float(issat[ka & (mo[anyc] >= 11.0)].mean())
RES["info"]["satellite_share_among_kept"] = dict(above_10=sat_share, above_11=sat_share11); P(f"satellites among all mock galaxies passing V0: {sat_share:.3f} (log M* >= 10), {sat_share11:.3f} (>= 11)  [{time.time() - T0:.0f} s]")

# ---------------- abundance mapping (catalogue masses -> mock masses at equal density of centrals)
TS = np.array(JA["thresholds"]); NC = np.array(JA["n_cat"]["effective area|all"])
def offsets(lms):
    srt = np.sort(lms[cen & np.isfinite(lms)])[::-1]; rank = NC * VOL; return TS - np.interp(rank, np.arange(1, len(srt) + 1), srt)
OFF_O = offsets(lo); OFF_T = offsets(lt); RES["info"]["abundance_offsets"] = dict(thresholds=TS.tolist(), observed=OFF_O.tolist(), true=OFF_T.tolist())
P("abundance offsets (catalogue minus mock, dex) at log M* " + " ".join(f"{t:.1f}:{o:+.2f}" for t, o in zip(TS[::2], OFF_O[::2])) + "   [true masses: " + " ".join(f"{o:+.2f}" for o in OFF_T[::2]) + "]")

# ---------------- lines
co = idx_o[cl_o]; ct = idx_t[cl_t]; H3 = math.log10(3.0) if MUT == "M3" else 0.0
def grade_line(name, mix, spec="L3", fresh=True):
    S = build(mix, spec, fresh); r = full(S["model"], D1, C1)
    RES["lines"][name] = dict(grade=r, model=S["model"], lens=S["lens"], twoh=S["twoh"], log_mean_Mh=S["log_mean_Mh"], thin_cell_weight=thin_share(mix), n_sample=int(len(mix.s)))
    P(f"\n================ [{name}] sample {len(mix.s):,} mock centrals; log10 mean M200c {S['log_mean_Mh']:.3f}; stack weight in cells with fewer than 100 mock haloes {RES['lines'][name]['thin_cell_weight']:.4f}  [{time.time() - T0:.0f} s]")
    P("  D-ABS  : " + " ".join(f"{g} {r['ABS'][g]['A']:.3f}+-{r['ABS'][g]['sigma']:.3f}({r['ABS'][g]['nsig']:+.2f}s){'' if r['ABS'][g]['pass_'] else '*'}" for g in GR) + f" | chi2 {r['ABS_chi2']:.1f}/{len(ALL)} p {r['ABS_p']:.3g}")
    P("  D-SHAPE: " + " ".join(f"{g} {r['SHAPE'][g]['A']:.3f}+-{r['SHAPE'][g]['sigma']:.3f}({r['SHAPE'][g]['nsig']:+.2f}s){'' if r['SHAPE'][g]['pass_'] else '*'}" for g in OUTG)
      + f" | chi2 {r['SHAPE_chi2']:.1f}/{len(OUTI)} p {r['SHAPE_p']:.3g} (anchor {r['anchor']:.3f}) -> {r['word']}")
    return S, r
def hh_word(d): return "FORM B CLOSER" if d >= 9.0 else ("LCDM CLOSER" if d <= -9.0 else "NOT SEPARATED")
mixLM = Mix(lo[co][k0_o], l200[co][k0_o] + H3, TS, OFF_O)
if MUT == "M1":
    S, _ = grade_line("LM", mixLM); D1 = S["model"].copy(); r = full(S["model"], D1, C1); ok = r["word"].startswith("PASSES") and all(abs(r["ABS"][g]["A"] - 1) < 1e-9 for g in GR); hh = {}
    for f in FOOTS:
        cb = full(FBM[f], D1, C1)["ABS_chi2"]; d = r["ABS_chi2"] - cb; hh[f] = (d, hh_word(d)); ok &= hh[f][1] == "LCDM CLOSER"; P(f"  [M1] [{f}] form B chi2 {cb:.1f}; Dchi2 (LM - form B) {d:+.1f} -> {hh[f][1]}")
    RES["checks"]["MUTATE"] = dict(run="M1", LM_word=r["word"], head_to_head=hh, registered_bite=bool(ok)); P(f"M1 (data := LM model): LM reads {r['word']}. registered bite: {bool(ok)}"); finish(0 if ok else 1)
if MUT == "M3":
    _, r3 = grade_line("LM_masses_x3", mixLM); _, r0 = grade_line("LM", Mix(lo[co][k0_o], l200[co][k0_o], TS, OFF_O)); ratio = r3["ABS"]["G1M"]["A"] / r0["ABS"]["G1M"]["A"]; bite = ratio < 0.75
    RES["checks"]["MUTATE"] = dict(run="M3", ratio_G1M=ratio, registered_bite=bool(bite)); P(f"M3 (mock halo masses x 3): data / model at 0.5-1.1 Mpc falls to {ratio:.3f} of its unmutated value (bite line 0.75). registered bite: {bool(bite)}"); finish(0 if bite else 1)
RL = {}; SLM = {}
_, RL["LM0"] = grade_line("LM0", Mix(lo[co], l200[co], TS, OFF_O))
SLM["LM"], RL["LM"] = grade_line("LM", mixLM)
_, RL["LMn"] = grade_line("LMn", mixLM, spec="LMn", fresh=False)
_, RL["LMv1"] = grade_line("LMv1", Mix(lo[co][k1_o], l200[co][k1_o], TS, OFF_O))
_, RL["LMf"] = grade_line("LMf", Mix(lo[co][k0_o], l200[co][k0_o]))
_, RL["LMt"] = grade_line("LMt", Mix(lt[ct][k0_t], l200[ct][k0_t], TS, OFF_T))
half = x[co][k0_o] < BOX / 2
_, RL["LMa"] = grade_line("LMa", Mix(lo[co][k0_o][half], l200[co][k0_o][half], TS, OFF_O)); _, RL["LMb"] = grade_line("LMb", Mix(lo[co][k0_o][~half], l200[co][k0_o][~half], TS, OFF_O))
ORDER = ["LM0", "LM", "LMn", "LMv1", "LMf", "LMt", "LMa", "LMb"]
P("\ndata / model at 0.5-1.1 Mpc: form B " + " / ".join(f"{FB[f]['ABS']['G1M']['A']:.3f} +- {FB[f]['ABS']['G1M']['sigma']:.3f}" for f in FOOTS) + f"; LIP2's L3 {J2['lines']['L3']['grade']['ABS']['G1M']['A']:.3f}; "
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
P(f"single NFW closest to the data: log M200c {RES['info']['closest_nfw']['data']['log10_M200c']:.2f}; to LM: {RES['info']['closest_nfw']['LM']['log10_M200c']:.2f} (LIP2: data 12.52, L3 12.96)")

# ---------------- K2, K3, head to head, words
cx, px = chi2f(np.zeros_like(G["X1"]), G["X1"], G["CX"], ALL); RES["checks"]["K2"] = dict(chi2=cx, p=px, pass_=bool(px >= 0.01))
RN_ = G["RN_"]; DN = G["DN"]; CN = G["CN"]; ix = np.where((RN_ >= 0.5) & (RN_ <= 1.1))[0]; Cn = np.linalg.inv(CN[np.ix_(ix, ix)]); one = np.ones(len(ix))
mu3 = float(one @ Cn @ DN[ix] / (one @ Cn @ one)); s3 = float(1 / math.sqrt(one @ Cn @ one)); RES["checks"]["K3"] = dict(z=mu3 / s3, pass_=bool(mu3 / s3 >= 2.0))
P(f"\nK2 cross shear p {px:.3g} -> {'PASS' if px >= 0.01 else 'FAIL'}; K3 Li's redshift effect {mu3 / s3:+.2f} sigma -> {'PASS' if mu3 / s3 >= 2 else 'FAIL'}")
ev = all(RES["checks"][k]["pass_"] for k in ("K1", "K2", "K3", "KM1", "KM2", "KM3", "KM4", "KM5")) and all(RES["checks"]["LIP2_machinery"].values())
def lane_word(hLM, hV1, hN):
    if hLM == "LCDM CLOSER": return "LIP3-LCDM-MOCK-CLOSER"
    if hLM == hV1 == hN == "FORM B CLOSER": return "LIP3-FORM-B-CLOSER-THAN-MOCK"
    return "LIP3-NOT-SEPARATED"
P("\nHead to head: Dchi2 = chi2(line) - chi2(form B); D-ABS sets the word (15 bins), D-SHAPE printed beside (9 bins).")
for f in FOOTS:
    T = {n: dict(dchi2_abs=RL[n]["ABS_chi2"] - FB[f]["ABS_chi2"], dchi2_shape=RL[n]["SHAPE_chi2"] - FB[f]["SHAPE_chi2"]) for n in ORDER}
    for n in ORDER: T[n]["word_abs"] = hh_word(T[n]["dchi2_abs"]); T[n]["word_shape"] = hh_word(T[n]["dchi2_shape"])
    RES["head_to_head"][f] = T; P(f"  [{f}] form B chi2 D-ABS {FB[f]['ABS_chi2']:.1f}, D-SHAPE {FB[f]['SHAPE_chi2']:.1f}")
    for n in ORDER: P(f"    {n:5s} chi2 D-ABS {RL[n]['ABS_chi2']:8.1f}  Dchi2 {T[n]['dchi2_abs']:+8.1f} -> {T[n]['word_abs']:14s} | D-SHAPE chi2 {RL[n]['SHAPE_chi2']:7.1f}  Dchi2 {T[n]['dchi2_shape']:+7.1f} -> {T[n]['word_shape']}")
    h = {n: T[n]["word_abs"] for n in ORDER}; w = lane_word(h["LM"], h["LMv1"], h["LMn"]); fr = {n: lane_word(h[n], h["LMv1"], h["LMn"]) for n in ("LMf", "LMt", "LMa", "LMb")}
    frag = any(v != w for v in fr.values()) or (w == "LIP3-LCDM-MOCK-CLOSER" and not (h["LMv1"] == h["LMn"] == "LCDM CLOSER"))
    RES["words"][f] = dict(would_be=w, fragile=bool(frag), fragility=fr, word=(w + (" (FRAGILE)" if frag else "")) if ev else "NOT EVALUABLE"); P(f"    fragility (line in LM's place -> word): {fr}")
P("")
P("Registered like-for-like word (PRX1 section 6 (c), addendum A3): form B's SPLIT maps to CANNOT BE DECIDED whatever LCDM reads. Unchanged.")
for n in ("LM0", "LM", "LMv1"): P(f"LCDM mock line {n} own word: {RL[n]['word']}")
for f in FOOTS:
    RES["words"][f]["word_as_frozen"] = RES["words"][f]["word"] if k1frozen else "NOT EVALUABLE"
    P(f"LIP3 WORD [{f}] as frozen: {RES['words'][f]['word_as_frozen']}" + ("" if k1frozen else "   (KM1 position clause; DEPARTURES D2)"))
    P(f"LIP3 WORD [{f}] under D2: {RES['words'][f]['word']}" + ("" if ev else f"   (would-be: {RES['words'][f]['would_be']})"))
P(f"done [{time.time() - T0:.0f} s]. G11a's frozen word unchanged. Information only. Adopts nothing.")
finish(0)
