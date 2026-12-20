#!/usr/bin/env python3
"""LIP3 independent check of the mock path (information; changes no word). Committed before the graded run.

  nice -n 15 python3 -I -B lip3_verify.py      -> lip3_verify.out / lip3_verify.json   (needs lip3.json and the mock file)

Shares no code with lip3.py or lip2.py: its own reader of the mock file (byte offsets), its own veto by a hash grid
(lip3.py uses a k-d tree), its own virial-to-200c conversion, relation-free halo assignment from the kept mock centrals,
its own NFW projection (Gauss-Legendre) and its own stack. Only the lens population (log M*, z) is taken from lip1.py,
and the catalogue's number densities from LIP2's lip2_abundance.json.

Agreement lines, written before this script was run:
  W1  mock candidates and V0-kept counts in each 0.25 dex bin from log M* 9.5 to 12.0 equal lip3.json's exactly
  W2  the abundance offsets agree with lip3.json's to 0.005 dex at every threshold
  W3  the stacked LM lens term agrees with lip3.json's to 3 % at every graded radius (0.08-2.7 Mpc)
Candidates below log M* 9.5 are not vetoed here (they carry a negligible share of the signal); the unvetoed mock
centrals stand in for them. A line that is missed is reported as missed."""
import contextlib, io, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LIP = os.path.join(REPO, "closure_2026_12_16", "LIP1_li_isolated_profile_test", "lip1.py")
MOCK = os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
JA = json.load(open(os.path.join(REPO, "closure_2026_12_20", "LIP2_li_isolated_profile_lcdm", "lip2_abundance.json"))); J3 = json.load(open(os.path.join(HERE, "lip3.json")))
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
P(f"LIP3 verify. lens population from lip1.py: {len(lmL):,}  [{time.time() - T0:.0f} s]")

# ---- own reader: 128-byte records; upid at byte 16 (i8); pos at 32 (6 x f4); m at 68; sm at 100; obs_sm at 112
REC = 128; raw = np.memmap(MOCK, dtype=np.uint8, mode="r"); n = len(raw) // REC
def col(off, typ, cnt=1):
    return np.ndarray(shape=(n, cnt), dtype=typ, buffer=raw, offset=off, strides=(REC, np.dtype(typ).itemsize)).copy()
osm = col(112, "<f4")[:, 0]; g = osm >= 10 ** 9.15; pos = col(32, "<f4", 6)[g]; upid = col(16, "<i8")[:, 0][g]; mvir = col(68, "<f4")[:, 0][g]; osm = osm[g]; del raw
lo = np.log10(osm.astype(float)); cen = upid == -1
h, om, a, box = 0.678, 0.307, 0.842842, 250.0; z = 1 / a - 1; E = math.sqrt(om * (1 + z) ** 3 + 1 - om); VH = 100 * E * a; rp = h / a; ds = 1000.0 / VH
x = pos[:, 0].astype(float) % box; y = pos[:, 1].astype(float) % box; s = (pos[:, 2].astype(float) + pos[:, 5].astype(float) / VH) % box
P(f"own read: {n:,} records, {len(lo):,} galaxies above 10^9.15  [{time.time() - T0:.0f} s]")

# ---- own veto: hash grid of 1 Mpc/h cells in (x, y); candidates = centrals with 9.5 <= log M* < 12
NC = 250; cx = np.minimum((x * NC / box).astype(np.int64), NC - 1); cy = np.minimum((y * NC / box).astype(np.int64), NC - 1); cid = cx * NC + cy
order = np.argsort(cid, kind="stable"); cs = cid[order]; start = np.searchsorted(cs, np.arange(NC * NC)); stop = np.searchsorted(cs, np.arange(NC * NC), side="right")
cand = np.where(cen & (lo >= 9.5) & (lo < 12.0))[0]; removed = np.zeros(len(cand), bool); LOGH = math.log10(0.5)
for ox in (-1, 0, 1):
    for oy in (-1, 0, 1):
        nb = ((cx[cand] + ox) % NC) * NC + (cy[cand] + oy) % NC; cnt = stop[nb] - start[nb]
        for i0 in range(0, len(cand), 200000):
            c = cnt[i0:i0 + 200000]; k = np.repeat(np.arange(i0, i0 + len(c)), c)
            if len(k) == 0: continue
            st = np.repeat(start[nb[i0:i0 + 200000]], c); within = np.arange(len(k)) - np.repeat(np.cumsum(c) - c, c); j = order[st + within]; i = cand[k]
            dx = x[j] - x[i]; dx -= box * np.round(dx / box); dy = y[j] - y[i]; dy -= box * np.round(dy / box); dz = s[j] - s[i]; dz -= box * np.round(dz / box)
            bad = (j != i) & (dx * dx + dy * dy < rp * rp) & (np.abs(dz) < ds) & (lo[j] > lo[i] + LOGH); removed[np.unique(k[bad])] = True
keep = ~removed; P(f"own veto (hash grid): {len(cand):,} candidates above 10^9.5, kept {keep.mean():.4f}  [{time.time() - T0:.0f} s]")

# ---- W1: counts per bin against lip3.json
w1 = True; rows = []
for t in J3["info"]["kept_fraction"]["table"]:
    q = (lo[cand] >= t["lo"]) & (lo[cand] < t["hi"]); nk = int(keep[q].sum()); n3 = t["n_mock"]; k3 = int(round(t["mock_v0"] * n3)) if n3 else 0
    okb = (int(q.sum()) == n3) and (nk == k3); w1 &= okb; rows.append(dict(lo=t["lo"], hi=t["hi"], n_own=int(q.sum()), n_lip3=n3, kept_own=nk, kept_lip3=k3, ok=bool(okb)))
RES["W1"] = dict(within=bool(w1), rows=rows); P("W1 candidates and kept counts per 0.25 dex bin: " + "; ".join(f"{r['lo']:.2f}: {r['n_own']}/{r['kept_own']} vs {r['n_lip3']}/{r['kept_lip3']}" for r in rows) + f" -> {'WITHIN' if w1 else 'MISSED'}")

# ---- W2: abundance offsets
TS = np.array(JA["thresholds"]); ncat = np.array(JA["n_cat"]["effective area|all"]); V = (box / h) ** 3; srt = np.sort(lo[cen])[::-1]
off = TS - np.array([srt[int(round(nn * V)) - 1] for nn in ncat]); d2 = float(np.max(np.abs(off - np.array(J3["info"]["abundance_offsets"]["observed"]))))
RES["W2"] = dict(max_abs_dex=d2, within=bool(d2 <= 0.005), own=off.tolist()); P(f"W2 abundance offsets: max difference {d2:.4f} dex (line 0.005) -> {'WITHIN' if d2 <= 0.005 else 'MISSED'}")

# ---- own conversion virial -> 200c (lane halo convention: H0 70, Omega_m 0.315; Duffy 2008)
def rhoc(zz, hh, oo): return 2.77536627e11 * hh ** 2 * (oo * (1 + zz) ** 3 + 1 - oo)
xx = om * (1 + z) ** 3 / E ** 2 - 1; dvir = 18 * math.pi ** 2 + 82 * xx - 39 * xx ** 2; rho_v = dvir * rhoc(z, h, om); rho_2 = 200 * rhoc(z, 0.70, 0.315)
mu = lambda v: np.log1p(v) - v / (1 + v)
def m200_of_mvir(lmv):
    Mv = 10 ** lmv; rv = (3 * Mv / (4 * math.pi * rho_v)) ** (1 / 3); l2 = np.full_like(lmv, 0.0) + lmv
    for _ in range(60):                                   # fixed point: M200 = Mv mu(c) / mu(rv / rs)
        M2 = 10 ** l2; c = 5.71 * (M2 / (2e12 / 0.70)) ** (-0.084) * (1 + z) ** (-0.47); r2 = (3 * M2 / (4 * math.pi * rho_2)) ** (1 / 3); l2 = np.log10(Mv * mu(c) / mu(rv / (r2 / c)))
    return l2
l200 = m200_of_mvir(np.log10(np.maximum(mvir.astype(float), 1.0) / h))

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

# ---- own stack of the LM lens term
ks = np.argsort(lo[cand][keep]); sK = lo[cand][keep][ks]; hK = l200[cand][keep][ks]            # kept, above 9.5
low = np.where(cen & (lo < 9.5))[0]; kl = np.argsort(lo[low]); sLo = lo[low][kl]; hLo = l200[low][kl]   # stand-in below 9.5
def sample(m):
    S, H = (sK, hK) if m >= 9.55 else (sLo, hLo)
    for w in (0.05, 0.10, 0.15, 0.20, 0.25):
        a0, b0 = np.searchsorted(S, [m - w, m + w])
        if b0 - a0 >= 100: break
    if b0 - a0 < 20:
        cc = int(np.clip(np.searchsorted(S, m), 10, len(S) - 10)); a0, b0 = cc - 10, cc + 10
    return H[a0:b0]
pair = np.c_[np.round(lmL, 2), zb]; u, inv = np.unique(pair, axis=0, return_inverse=True); W = np.bincount(inv.ravel()) / len(lmL); own = np.zeros(len(Rl)); WT = {}
for zz in np.unique(zb):
    tab = dsig(10 ** LG, float(zz), Rl)
    for i in np.where(u[:, 1] == zz)[0]:
        lc = float(u[i, 0])
        if lc not in WT:
            hs = sample(lc - float(np.interp(lc, TS, off))); idx = np.clip(np.rint((hs - LG[0]) / 0.02).astype(int), 0, len(LG) - 1); WT[lc] = np.bincount(idx, minlength=len(LG)) / len(hs)
        own += W[i] * (WT[lc] @ tab + 10 ** lc / (math.pi * Rl ** 2) / 1e12)
rel = own / np.array(J3["lines"]["LM"]["lens"]) - 1; m3 = float(np.max(np.abs(rel[GRADED])))
RES["W3"] = dict(max_abs_rel=m3, within=bool(m3 <= 0.03), rel=rel.tolist(), own_lens=own.tolist())
P(f"W3 stacked LM lens term: max |own / lane - 1| = {m3:.4f} (line 0.03) -> {'WITHIN' if m3 <= 0.03 else 'MISSED'}  [{time.time() - T0:.0f} s]")
P("    R (Mpc): " + " ".join(f"{r:.2f}" for r in Rl[GRADED])); P("    own / lane - 1: " + " ".join(f"{v:+.3f}" for v in rel[GRADED]))
RES["seconds"] = round(time.time() - T0, 1); json.dump(RES, open(os.path.join(HERE, "lip3_verify.json"), "w"), indent=1)
open(os.path.join(HERE, "lip3_verify.out"), "w").write("\n".join(OUT) + "\n")
