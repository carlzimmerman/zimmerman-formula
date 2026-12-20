#!/usr/bin/env python3
"""LIP4 independent check of the second-mock path (information; changes no word). Committed before the graded run and
before the second mock was on disk.

  nice -n 15 python3 -I -B lip4_verify.py      -> lip4_verify.out / lip4_verify.json   (needs lip4.json and the mock file)

Shares no code with lip4.py, lip3.py or lip2.py: its own reading of the file and of its unit labels, its own veto by a
hash grid (the lane uses a k-d tree), its own conversion of halo masses, its own shifted-window estimator, its own NFW
projection (Gauss-Legendre) and its own stack. Only the lens population (log M*, z) is taken from lip1.py, and the
catalogue's number densities from LIP2's lip2_abundance.json.

Agreement lines, written before this script was run:
  W1  candidates and V0-kept counts in each 0.25 dex bin from log M* 9.5 to 12.0 equal lip4.json's exactly
  W2  the abundance offsets agree with lip4.json's to 0.005 dex at every threshold
  W3  the stacked LM lens term agrees with lip4.json's to 3 % at every graded radius (0.08-2.7 Mpc)
A line that is missed is reported as missed."""
import contextlib, io, json, math, os, sys, time
import numpy as np
import h5py

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LIP = os.path.join(REPO, "closure_2026_12_16", "LIP1_li_isolated_profile_test", "lip1.py")
MOCK = os.path.join(REPO, "_external_data", "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5")
JA = json.load(open(os.path.join(REPO, "closure_2026_12_20", "LIP2_li_isolated_profile_lcdm", "lip2_abundance.json"))); J4 = json.load(open(os.path.join(HERE, "lip4.json")))
T0 = time.time(); OUT = []; RES = {}
def P(s=""): OUT.append(str(s)); print(s, flush=True)

# ---- lens population from lip1.py
src = open(LIP).read(); cut = src.index("# ---------------- stacked model at Li's radii")
G = {"__file__": LIP, "__name__": "lip1_lib"}; _a = sys.argv; sys.argv = [LIP]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], LIP, "exec"), G)
sys.argv = _a
Rl = np.asarray(G["Rl"], float); lmL = np.asarray(G["lm"], float)[G["I"]]; zL = np.asarray(G["z"], float)[G["I"]]
zb = np.round(np.clip(np.round(zL / 0.05) * 0.05, 0.05, 0.50), 2); GRADED = (Rl >= 0.08) & (Rl <= 2.7)
P(f"LIP4 verify. lens population from lip1.py: {len(lmL):,}  [{time.time() - T0:.0f} s]")

# ---- own reading: constants from the file's attributes where present, units from the labels' own words
f = h5py.File(MOCK, "r"); sa = dict(f["simulation_attributes"].attrs) if "simulation_attributes" in f else {}
num = lambda k, d: float(np.asarray(sa[k]).ravel()[0]) if k in sa else d
h = num("hubble_constant", 0.68); om = num("omega_matter", 0.30); z = num("redshift", 1 / 0.838906 - 1); box = 100.0
def label(d):
    u = d.attrs["unit"]; u = u.ravel()[0] if isinstance(u, np.ndarray) else u; return u.decode() if isinstance(u, bytes) else str(u)
def length(d):                                  # comoving Mpc/h
    u = label(d); v = np.array(d, dtype=float) / 1e3
    if not u.endswith("/h"): v = v * h
    if "cm" not in u: v = v * (1 + z)
    return v
def mass(d):                                    # solar masses
    v = np.array(d, dtype=float); return v / h if label(d).endswith("/h") else v
gd = f["galaxy_data"]; hd = f["halo_data"]; pos = length(gd["pos"]); vz = np.array(gd["vel"], dtype=float)[:, 2]; cen_all = np.array(gd["central"]).astype(bool); par = np.array(gd["parent_halo_index"]).astype(np.int64)
ms = mass(gd["dicts/masses.stellar"]); mh = mass(hd["dicts/virial_quantities.m200c"]); f.close()
E = math.sqrt(om * (1 + z) ** 3 + 1 - om); a = 1 / (1 + z); VH = 100 * E * a; rp = h / a; dsv = 1000.0 / VH
g = ms > 0; lo = np.log10(ms[g]); cen = cen_all[g]; par = par[g]; x = pos[g, 0] % box; y = pos[g, 1] % box; s = (pos[g, 2] + vz[g] / VH) % box
P(f"own read: {len(ms):,} galaxies, {len(mh):,} haloes; h {h}, Omega_m {om}, z {z:.4f}  [{time.time() - T0:.0f} s]")

# ---- own veto: hash grid of 1 Mpc/h cells in (x, y); candidates = centrals with log M* >= 9.1
NCL = 100; cx = np.minimum((x * NCL / box).astype(np.int64), NCL - 1); cy = np.minimum((y * NCL / box).astype(np.int64), NCL - 1); cid = cx * NCL + cy
order = np.argsort(cid, kind="stable"); cs = cid[order]; start = np.searchsorted(cs, np.arange(NCL * NCL)); stop = np.searchsorted(cs, np.arange(NCL * NCL), side="right")
cand = np.where(cen & (lo >= 9.1))[0]; removed = np.zeros(len(cand), bool); LOGH = math.log10(0.5)
for ox in (-1, 0, 1):
    for oy in (-1, 0, 1):
        nb = ((cx[cand] + ox) % NCL) * NCL + (cy[cand] + oy) % NCL; c = stop[nb] - start[nb]; k = np.repeat(np.arange(len(cand)), c)
        if len(k) == 0: continue
        st = np.repeat(start[nb], c); within = np.arange(len(k)) - np.repeat(np.cumsum(c) - c, c); j = order[st + within]; i = cand[k]
        dx = x[j] - x[i]; dx -= box * np.round(dx / box); dy = y[j] - y[i]; dy -= box * np.round(dy / box); dz = s[j] - s[i]; dz -= box * np.round(dz / box)
        bad = (j != i) & (dx * dx + dy * dy < rp * rp) & (np.abs(dz) < dsv) & (lo[j] > lo[i] + LOGH); removed[np.unique(k[bad])] = True
keep = ~removed; P(f"own veto (hash grid): {len(cand):,} candidates above 10^9.1, kept {keep.mean():.4f}  [{time.time() - T0:.0f} s]")

# ---- W1: counts per bin against lip4.json
w1 = True; rows = []
for t in J4["info"]["kept_fraction"]["table"]:
    q = (lo[cand] >= t["lo"]) & (lo[cand] < t["hi"]); nk = int(keep[q].sum()); okb = (int(q.sum()) == t["n_mock"]) and (nk == t["n_kept"]); w1 &= okb
    rows.append(dict(lo=t["lo"], hi=t["hi"], n_own=int(q.sum()), n_lane=t["n_mock"], kept_own=nk, kept_lane=t["n_kept"], ok=bool(okb)))
RES["W1"] = dict(within=bool(w1), rows=rows); P("W1 candidates and kept counts per 0.25 dex bin: " + "; ".join(f"{r['lo']:.2f}: {r['n_own']}/{r['kept_own']} vs {r['n_lane']}/{r['kept_lane']}" for r in rows) + f" -> {'WITHIN' if w1 else 'MISSED'}")

# ---- W2: abundance offsets (rank interpolated by hand; thresholds below 30 mock centrals take the last usable offset)
TS = np.array(JA["thresholds"]); ncat = np.array(JA["n_cat"]["effective area|all"]); V = (box / h) ** 3; srt = np.sort(lo[cen])[::-1]; off = np.zeros(len(TS)); usable = []
for n_, nn in enumerate(ncat):
    rk = nn * V; i0 = int(math.floor(rk)); fr = rk - i0; lo_m = srt[0] if rk <= 1 else (srt[-1] if i0 >= len(srt) else srt[i0 - 1] + fr * (srt[i0] - srt[i0 - 1]))
    off[n_] = TS[n_] - lo_m; usable.append(rk >= 30)
usable = np.array(usable)
if usable.any() and not usable.all():
    last = int(np.where(usable)[0].max()); off[(~usable) & (np.arange(len(TS)) > last)] = off[last]
d2 = float(np.max(np.abs(off - np.array(J4["info"]["abundance_offsets"]["offsets"]))))
RES["W2"] = dict(max_abs_dex=d2, within=bool(d2 <= 0.005), own=off.tolist()); P(f"W2 abundance offsets: max difference {d2:.4f} dex (line 0.005) -> {'WITHIN' if d2 <= 0.005 else 'MISSED'}")

# ---- own conversion: the simulation's 200c -> the lane's 200c (H0 70, Omega_m 0.315; Duffy 2008)
def rhoc(zz, hh, oo): return 2.77536627e11 * hh ** 2 * (oo * (1 + zz) ** 3 + 1 - oo)
rho_v = 200 * rhoc(z, h, om); rho_2 = 200 * rhoc(z, 0.70, 0.315); mu = lambda v: np.log1p(v) - v / (1 + v)
def m200_lane(lmv):
    Mv = 10 ** lmv; rv = (3 * Mv / (4 * math.pi * rho_v)) ** (1 / 3); l2 = np.full_like(lmv, 0.0) + lmv
    for _ in range(60):                                   # fixed point: M200 = Mv mu(c) / mu(rv / rs)
        M2 = 10 ** l2; c = 5.71 * (M2 / (2e12 / 0.70)) ** (-0.084) * (1 + z) ** (-0.47); r2 = (3 * M2 / (4 * math.pi * rho_2)) ** (1 / 3); l2 = np.log10(Mv * mu(c) / mu(rv / (r2 / c)))
    return l2
hostm = np.where((par >= 0) & (par < len(mh)), mh[np.clip(par, 0, len(mh) - 1)], 0.0); has = hostm > 0; l200 = np.full(len(lo), np.nan); l200[has] = m200_lane(np.log10(hostm[has]))

# ---- own NFW projection (cut at R200c), tabulated on a 0.02 dex mass grid per redshift bin
XG, WG = np.polynomial.legendre.leggauss(400); SG = 0.5 * (XG + 1); WS = 0.5 * WG; LG = np.round(np.arange(9.5, 16.0001, 0.02), 2)
def dsig(Mh, zz, R):
    c = 5.71 * (Mh / (2e12 / 0.70)) ** (-0.084) * (1 + zz) ** (-0.47); R2 = (3 * Mh / (4 * math.pi * 200 * rhoc(zz, 0.70, 0.315))) ** (1 / 3); rs = R2 / c
    rho0 = Mh / (4 * math.pi * rs ** 3 * mu(c)); out = np.zeros((len(Mh), len(R)))
    for jj, Rp in enumerate(R):
        ins = Rp < R2; Lh = np.sqrt(np.where(ins, R2 ** 2 - Rp ** 2, 0.0)); l = Lh[:, None] * SG[None, :] ** 2; dl = 2 * Lh[:, None] * SG[None, :] * WS[None, :]
        r = np.sqrt(Rp ** 2 + l ** 2); yv = r / rs[:, None]; rho = rho0[:, None] / (yv * (1 + yv) ** 2); Sig = 2 * np.sum(rho * dl, axis=1)
        yR = np.minimum(Rp, R2) / rs; Mcyl = Mh * mu(yR) / mu(c) + np.sum(4 * math.pi * rho * (r - l) * l * dl, axis=1)
        out[:, jj] = np.where(ins, Mcyl / (math.pi * Rp ** 2) - Sig, Mh / (math.pi * Rp ** 2)) / 1e12
    return out

# ---- own estimator: window to 50, else the 20 nearest; shift by a local slope
sel = keep & np.isfinite(l200[cand]); ks = np.argsort(lo[cand][sel]); sK = lo[cand][sel][ks]; hK = l200[cand][sel][ks]
def sample(m):
    got = None
    for w in (0.05, 0.10, 0.15, 0.20, 0.25):
        i0, i1 = np.searchsorted(sK, [m - w, m + w])
        if i1 - i0 >= 50: got = (i0, i1); break
    if got is None:
        cc = int(min(max(np.searchsorted(sK, m), 10), len(sK) - 10)); got = (cc - 10, cc + 10)
    j0, j1 = np.searchsorted(sK, [m - 0.25, m + 0.25])
    if j1 - j0 < 40:
        cc = int(min(max(np.searchsorted(sK, m), 20), len(sK) - 20)); j0, j1 = cc - 20, cc + 20
    xs = sK[j0:j1]; ys = hK[j0:j1]; den = float(np.sum((xs - xs.mean()) ** 2)); slope = 0.0 if den <= 0 else min(max(float(np.sum((xs - xs.mean()) * (ys - ys.mean())) / den), 0.0), 4.0)
    return hK[got[0]:got[1]] + slope * np.minimum(np.maximum(m - sK[got[0]:got[1]], -0.25), 0.25)

# ---- own stack of the LM lens term
pair = np.c_[np.round(lmL, 2), zb]; u, inv = np.unique(pair, axis=0, return_inverse=True); W = np.bincount(inv.ravel()) / len(lmL); own = np.zeros(len(Rl)); WT = {}
for zz in np.unique(zb):
    tab = dsig(10 ** LG, float(zz), Rl)
    for i in np.where(u[:, 1] == zz)[0]:
        lc = float(u[i, 0])
        if lc not in WT:
            hs = sample(lc - float(np.interp(lc, TS, off))); idx = np.clip(np.rint((hs - LG[0]) / 0.02).astype(int), 0, len(LG) - 1); WT[lc] = np.bincount(idx, minlength=len(LG)) / len(hs)
        own += W[i] * (WT[lc] @ tab + 10 ** lc / (math.pi * Rl ** 2) / 1e12)
rel = own / np.array(J4["lines"]["LM"]["lens"]) - 1; m3 = float(np.max(np.abs(rel[GRADED])))
RES["W3"] = dict(max_abs_rel=m3, within=bool(m3 <= 0.03), rel=rel.tolist(), own_lens=own.tolist())
P(f"W3 stacked LM lens term: max |own / lane - 1| = {m3:.4f} (line 0.03) -> {'WITHIN' if m3 <= 0.03 else 'MISSED'}  [{time.time() - T0:.0f} s]")
P("    R (Mpc): " + " ".join(f"{r:.2f}" for r in Rl[GRADED])); P("    own / lane - 1: " + " ".join(f"{v:+.3f}" for v in rel[GRADED]))
RES["seconds"] = round(time.time() - T0, 1); json.dump(RES, open(os.path.join(HERE, "lip4_verify.json"), "w"), indent=1)
open(os.path.join(HERE, "lip4_verify.out"), "w").write("\n".join(OUT) + "\n")
