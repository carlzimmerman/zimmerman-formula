#!/usr/bin/env python3
"""MSS2 step 1 (FROZEN_CRITERIA.md): the repairs R1 to R6 on a copy of the data tree, with checks MB1 to MB3. python3 -W ignore -B mss2_build.py columns | tree | pairs -> _external_data/mss2/ (outside git), mss2_columns.out, patches/. No speed and no shear is read. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, glob, shutil, subprocess, difflib; sys.dont_write_bytecode = True
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X = os.path.join(REPO, "_external_data"); M2 = os.path.join(X, "mss2"); SH = os.path.join(M2, "shadow"); SR = os.path.join(SH, "repo"); SX = os.path.join(SR, "_external_data"); C22 = "closure_2026_12_22"; LANES = ("RBS1_red_blue_satellite_speeds", "LVM1_light_and_motion", "KND1_what_kind"); DG = "desi_dr1_bgs_groups_v1.0"; FN = "bgs-groups-dr1-v1.0.fits"; O = []
def P(s): print(s, flush=True); O.append(s)
U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
BIN = ((10.7, 10.9), (10.9, 11.1), (11.1, 11.3))
def columns():
    D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; ra, de, z, lm, gr, mr, ap = (np.array(D[k], float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "G_R", "ABS_MAG_R", "APP_MAG_R")); q = np.array(D["QUIESCENT"]).astype(bool); fl = np.array(D["Z_ASSIGNED_FLAG"])
    w = fits.open(os.path.join(REPO, "..", "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; wm, wz = np.array(w["MSTELLAR_MEDIAN"], float), np.array(w["Z"], float); g = np.flatnonzero((wm > 10) & (wz > .005) & (wz < .27)); ca = np.array(w["CALPHA"])[g].astype(float); nn = np.array(w["CALPHA_NORM"])[g].astype(float); ca = ca / (nn[:, None] if nn.ndim == 1 else nn); wm, wz = wm[g], wz[g]
    s = np.flatnonzero(((fl == 0) | (fl == -1)) & (z > .02) & (z < .25) & (lm > 9.5)); e, i = cKDTree(U(np.array(w["RA"], float)[g], np.array(w["DEC"], float)[g])).query(U(ra[s], de[s])); m = (e * 206265 < 1.5) & (np.abs(wz[i] - z[s]) < .002); s, i = s[m], i[m]; M = wm[i]; b = fl[s] == 0; good = np.isfinite(ca[i]).all(1) & (np.abs(ca[i]) < 1e3).all(1); ok = True
    # R1 label
    A = np.c_[np.ones(len(s)), np.where(good[:, None], ca[i], 0.), M - 11, z[s] - .1]; hi = good & (M > 10.6) & (M < 11.6); half = np.random.default_rng(1).random(len(s)) < .5; tr = b & hi & half; te = b & hi & ~half; B = np.linalg.lstsq(A[tr], q[s][tr].astype(float), rcond=None)[0]; v = A @ B; cut = np.quantile(v[tr], 1 - q[s][tr].mean()); r = v > cut
    ag = np.mean(r[te] == q[s][te]); ok &= ag >= .9; P(f"MB1 index against QUIESCENT, {te.sum():,} flag 0 galaxies not used: agrees for {ag:.3f}: {'PASS' if ag >= .9 else 'FAIL'}")
    for lo, up in BIN:
        for nm, zc in (("below", z[s] < .1), ("above", z[s] >= .1)): c = te & zc & (M >= lo) & (M < up); d = r[c].mean() - q[s][c].mean(); ok &= abs(d) < .02; P(f"  mass {lo} to {up}, z {nm} 0.1: {c.sum():,} galaxies, red share by label {q[s][c].mean():.3f}, by index {r[c].mean():.3f}: {'PASS' if abs(d) < .02 else 'FAIL'}")
    Q = q.copy(); Q[s[~b & good]] = r[~b & good]; qi = np.full(len(z), np.nan); qi[s[good]] = r[good]; f1 = (fl == -1) & (z > .02) & (z < .16) & (lm > 10.6); P(f"R1: flag -1 galaxies of z 0.02 to 0.16, log M above 10.6: {f1.sum():,}, without an index {np.isnan(qi[f1]).sum():,}; red share {q[f1].mean():.3f} by the catalogue, {Q[f1].mean():.3f} repaired")
    # R2 star mass, per repaired colour
    new = lm.copy(); bi = lambda c, F, k: [np.median(F[c & (fl[s] == t) & k]) for t in (-1, 0)]
    for nm, c in (("red", True), ("blue", False)):
        k = b & (q[s] == c); a = np.c_[np.ones(k.sum()), M[k] - 11, z[s[k]] - .1, (M[k] - 11) ** 2]; y = lm[s[k]] - M[k]; u = np.ones(len(y), bool)
        for _ in range(10): C = np.linalg.lstsq(a[u], y[u], rcond=None)[0]; e_ = y - a @ C; sd = 1.4826 * np.median(np.abs(e_[u] - np.median(e_[u]))); u = np.abs(e_) < 4 * sd
        f = (fl == -1) & (Q == c); new[f] = lm[f] + C[0] + C[1] * (lm[f] - 11) + C[2] * (np.clip(z[f], .02, .25) - .1) + C[3] * (np.clip(lm[f], 10, 12) - 11) ** 2; P(f"R2 {nm}: {k.sum():,} flag 0 galaxies with both; DESI less Wisconsin = {C[0]:+.3f} {C[1]:+.3f} (log M - 11) {C[2]:+.3f} (z - 0.1) {C[3]:+.3f} (log M - 11)^2; flag -1 moved {f.sum():,}")
        for lo, up in BIN: x = bi(Q[s] == c, new[s] - M, (M >= lo) & (M < up)); g2 = abs(x[0] - x[1]) < .02; ok &= g2; P(f"  MB2 {nm} {lo} to {up}: flag -1 {x[0]:+.3f}, flag 0 {x[1]:+.3f}: {'PASS' if g2 else 'FAIL'}")
    # R3 colour and brightness
    zz = np.linspace(0, 1.2, 6001); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); DL = np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * 299792.458 / 70 * (1 + z); dm = 5 * np.log10(np.maximum(DL, 1e-3)) + 25; G2, R2 = gr.copy(), mr.copy()
    for nm, arr, y in (("G_R", G2, gr[s]), ("ABS_MAG_R less APP_MAG_R plus distance modulus", R2, (mr - ap + dm)[s])):
        for cn, c in (("red", True), ("blue", False)):
            C = []
            for t in (0, -1):
                k = (fl[s] == t) & (Q[s] == c) & hi & np.isfinite(y); u = np.ones(k.sum(), bool); a = np.c_[A[k][:, 0], A[k][:, 8:], v[k]]; yy = y[k]
                for _ in range(10): B_ = np.linalg.lstsq(a[u], yy[u], rcond=None)[0]; e_ = yy - a @ B_; sd = 1.4826 * np.median(np.abs(e_[u] - np.median(e_[u]))); u = np.abs(e_) < 4 * sd
                C.append(B_)
            k = ~b & (Q[s] == c) & good; a = np.c_[A[k][:, 0], np.clip(A[k][:, 8], -1, 1), A[k][:, 9], v[k]]; arr[s[k]] += a @ (C[0] - C[1]); L0 = np.c_[A[:, 0], np.clip(A[:, 8], -1, 1), A[:, 9], v] @ C[0]; yn = (arr if nm == "G_R" else arr - ap + dm)[s]; x = [np.median((yn - L0)[(fl[s] == t) & (Q[s] == c) & hi & np.isfinite(yn)]) for t in (-1, 0)]; arr[s[k]] -= x[0] - x[1]; yn = (arr if nm == "G_R" else arr - ap + dm)[s]
            for lo, up in BIN: x, x0 = (bi((Q[s] == c) & hi, F, (M >= lo) & (M < up)) for F in (yn, y)); g3 = abs(x[0] - x[1]) < .02; ok &= g3; P(f"  MB3 {nm}, {cn} {lo} to {up}: flag -1 {x[0]:+.3f} (was {x0[0]:+.3f}), flag 0 {x[1]:+.3f}: {'PASS' if g3 else 'FAIL'}")
    P(f"MB1 to MB3 {'PASS' if ok else 'FAIL'}"); os.makedirs(M2, exist_ok=True); np.savez(os.path.join(M2, "columns.npz"), LOGMSTAR=new, QUIESCENT=Q, G_R=G2, ABS_MAG_R=R2, qi=qi, qc=q.astype(float), f0=fl == 0, ok=ok)
clone = lambda a, b: subprocess.run(["cp", "-c", a, b], check=True)
def plant():
    os.makedirs(os.path.join(SR, C22)); os.symlink(os.path.join(os.path.dirname(REPO), "_external_data"), os.path.join(SH, "_external_data")); os.makedirs(SX)
    for n in os.listdir(REPO):
        if n not in (".git", C22, "_external_data"): os.symlink(os.path.join(REPO, n), os.path.join(SR, n))
    for n in os.listdir(X):
        if n not in ("rbs1", "lvm1", "knd1", "fsk1", DG) and not n.startswith("mss"): os.symlink(os.path.join(X, n), os.path.join(SX, n))
    for n in ("rbs1", "lvm1", "knd1", "knd1/real", "knd1/chk", "fsk1", DG): os.makedirs(os.path.join(SX, n))
    for f in glob.glob(os.path.join(X, "fsk1", "*")):
        if os.path.isfile(f): clone(f, os.path.join(SX, "fsk1", os.path.basename(f)))
    for n in os.listdir(os.path.join(REPO, C22)):
        a, b = os.path.join(REPO, C22, n), os.path.join(SR, C22, n)
        if n in LANES: os.makedirs(b); [shutil.copy(f, b) for f in glob.glob(os.path.join(a, "*.py")) + glob.glob(os.path.join(a, "rbs1_shape.json"))]
        elif not n.startswith("MSS"): os.symlink(a, b)
    t = os.path.join(SX, DG, FN); clone(os.path.join(X, DG, FN), t); os.chmod(t, 0o644)
RB, LV, KN = LANES; W1 = "* np.maximum(1 - F[b, r[{}]], .02)"
EDIT = {
 (RB, "rbs1_lib.py"): [
  ("meas=(fl == 0) | (fl == -1), M=M, ap=ap, gr=gr, DA=DA, u=u)", "meas=(fl == 0) | (fl == -1), M=M, ap=ap, gr=gr, DA=DA, u=u, **{k: v.astype(float) for k, v in np.load(os.path.join(W_, \"extra.npz\")).items()})"),
  ('def sample(c, p, iso=1., by="mag", lone=True, R=(30., 300.), mass=(10.9, 11.3), zr=(.02, .16), W=2000., col="q", keep=None, pb=None):', 'def sample(c, p, iso=1., by="mass", lone=True, R=(30., 300.), mass=(10.9, 11.3), zr=(.02, .16), W=2000., col="q", keep=None, pb=None, dex=.5, f0=False):'),
  ('(b["dm"], iso) if by == "mag" else (-b["dl"], .5)', '(b["dm"], iso) if by == "mag" else (-b["dl"], dex)'),
  ("ok = ok if keep is None else ok & keep\n", 'ok = ok if keep is None else ok & keep; ok = ok & (c["f0"][h] == 1) if f0 else ok; ok = ok & np.isfinite(c["qi"][h]) if col == "qi" else ok\n'),
  ("(dd >= lim)", '(dd >= (iso if by == "mag" else .5))'),
  ('red = (c["q"][h] == 1) if col == "q" else (c["gr"][h] > .85)', 'red = (c["gr"][h] > .85) if col == "gr" else (c[col][h] == 1)')],
 (RB, "rbs1.py"): [
  ('(p["dm"] >= 1)', '(p["dl"] <= -.5)'),
  ('("isolation 1.5 magnitudes", dict(iso=1.5), {}, True), ("isolation by star mass, 0.5 dex", dict(by="mass"), {}, True)', '("lone: none within 0.7 dex", dict(dex=.7), {}, True), ("lone by the old rule, 1 magnitude", dict(by="mag"), {}, True)'),
  ('("hosts only brightest within 1 Mpc", dict(lone=False), {}, False)]', '("hosts only heaviest within 1 Mpc", dict(lone=False), {}, False), ("index label for every host", dict(col="qi"), {}, True), ("flag 0 hosts only", dict(f0=True), {}, True), ("catalogue\'s label for flag -1", dict(col="qc"), {}, False), ("lone: none within 1.0 dex", dict(dex=1.), {}, False)]')],
 (LV, "lvm1_motion.py"): [
  ('("brightest", dict(lone=False))):', '("brightest", dict(lone=False)), ("oldrule", dict(by="mag")), ("index", dict(col="qi")), ("flag0", dict(f0=True)), ("catlabel", dict(col="qc")), ("dex1", dict(dex=1.))):'),
  ("4); n = np.zeros((nb + 1, 10))", "4); n = np.zeros((nb + 1, 10)); F = np.zeros((nb + 1, 10))"),
  ("n[:, t] = w[:, u].sum(1) * (1 - f[:, 0])", "n[:, t] = w[:, u].sum(1) * (1 - f[:, 0]); F[:, t] = f[:, 0]"),
  ("[(s[b], n[b], R[k], lm[k], w[0, k], single, beta) for b", "[(s[b], n[b], R[k], lm[k], w[0, k] " + W1.format("k") + ", single, beta) for b")],
 (LV, "lvm1_light.py"): [
  ("lone, cen = np.ones(len(h), bool), np.ones(len(h), bool)", "lone, cen, lonem, lone1 = (np.ones(len(h), bool) for _ in range(4))"),
  ("d = M[n] - M[k];", "d = M[n] - M[k]; dl = lm[n] - lm[k];"),
  ("lone[t] = not np.any(d < 1) and b.min() > 1; cen[t] = not np.any(d < 0) and b.min() > 0", "lone[t] = not np.any(dl > -.5) and b.min() > 1; cen[t] = not np.any(dl > 0) and b.min() > 0; lonem[t] = not np.any(d < 1) and b.min() > 1; lone1[t] = not np.any(dl > -1.) and b.min() > 1"),
  ("k = cen; h, lone, comp = h[k], lone[k], comp[k];", "k = cen | lonem; h, lone, comp, cen, lonem, lone1 = (x[k] for x in (h, lone, comp, cen, lonem, lone1));"),
  ("brightest within 1 Mpc red {red[h].sum():,}, blue {(~red[h]).sum():,}", "heaviest within 1 Mpc red {(cen & red[h]).sum():,}, blue {(cen & ~red[h]).sum():,}; old rule {lonem.sum():,}, none within 1.0 dex {lone1.sum():,}"),
  ("fresh=fr[h], NR=5)", 'fresh=fr[h], NR=60, cen=cen, lonem=lonem, lone1=lone1, qi=c["qi"][h], qc=c["qc"][h], f0=c["f0"][h] == 1)'),
  ("S, NR=5, seed=2)", "S, NR=60, seed=2)")],
 (LV, "lvm1_grade.py"): [
  ('k = (LT["lone"] if smp == "lone" else np.ones(len(s.z), bool)) & (True if keep is None else keep); o = []', 'k = dict(lone=LT["lone"], brightest=LT["cen"], oldrule=LT["lonem"], index=LT["lone"] & np.isfinite(LT["qi"]), flag0=LT["lone"] & LT["f0"], catlabel=LT["lone"], dex1=LT["lone1"])[smp] & (True if keep is None else keep); rd = dict(index=LT["qi"] == 1, catlabel=LT["qc"] == 1).get(smp, s.red); o = []'),
  ('sel = k & (s.red == c); o.append(share(', 'sel = k & (rd == c); o.append(share('),
  ('("without 160-250 kpc", s, dict(rings=(0, 1)))):', '("without 160-250 kpc", s, dict(rings=(0, 1))), ("lone by the old rule", s, dict(smp="oldrule")), ("index label for every host", s, dict(smp="index")), ("flag 0 hosts only", s, dict(smp="flag0"))):'),
  ('("hosts only brightest within 1 Mpc", dict(smp="brightest")),', '("hosts only heaviest within 1 Mpc", dict(smp="brightest")), ("catalogue\'s label for flag -1", dict(smp="catlabel")), ("lone: none within 1.0 dex", dict(smp="dex1")),')],
 (KN, "knd1_core.py"): [
  ('lone=True, R=(30., 450.), zr=(.02, .16)):', 'lone=True, R=(30., 450.), zr=(.02, .16), **kw):'),
  ("keep=k, col=col, zr=zr)", "keep=k, col=col, zr=zr, **kw)"),
  ('dv = S["dv"][k]; o[q] = np.array([ww[0, r == t].sum() * (1 - fit(dv[r == t] / V[r == t], V[r == t], 2000., ww[:, r == t], np.zeros((r == t).sum(), int), 1)[1][0, 0]) for t in range(10)])', 'dv = S["dv"][k]; F = np.array([fit(dv[r == t] / V[r == t], V[r == t], 2000., ww[:, r == t], np.zeros((r == t).sum(), int), 1)[1][0, 0] for t in range(10)]); o[q] = np.array([ww[0, r == t].sum() for t in range(10)]) * (1 - F); o["F" + q] = F'),
  ('o[q] = lawtab((n[q], S["R"][k], S["lm"][i], w[i] / nh[i], b))', 'o[q] = lawtab((n[q], S["R"][k], S["lm"][i], w[i] / nh[i] * np.maximum(1 - n["F" + q][np.clip(np.searchsorted(ED, S["R"][k], side="right") - 1, 0, 9)], .02), b))')],
 (KN, "knd1_real.py"): [
  ("n = np.zeros((NB + 1, 10)); a = R < 300", "n = np.zeros((NB + 1, 10)); F = np.zeros((NB + 1, 10)); a = R < 300"),
  ("for t in range(10): u = r == t; n[:, t] = w[:, u].sum(1) * (1 - fit(dv[u] / V[u], V[u], 2000., w[:, u], np.zeros(u.sum(), int), 1)[1][:, 0])", "for t in range(10): u = r == t; F[:, t] = fit(dv[u] / V[u], V[u], 2000., w[:, u], np.zeros(u.sum(), int), 1)[1][:, 0]; n[:, t] = w[:, u].sum(1) * (1 - F[:, t])"),
  ('w[0, a], 0.) for b', 'w[0, a] ' + W1.format("a") + ', 0.) for b'),
  ('"only the brightest within 1 Mpc (no word)"]', '"only the brightest within 1 Mpc (no word)", "lone by the old rule", "index label for every host", "flag 0 hosts only", "catalogue\'s label for flag -1 (no word)", "none within 1.0 dex (no word)"]'),
  ('if nm.startswith("only"): a["lone"] = False', 'if nm.startswith("only"): a["lone"] = False\n    a.update({"lone b": dict(by="mag"), "index ": dict(col="qi"), "flag 0": dict(f0=True), "catalo": dict(col="qc"), "none w": dict(dex=1.)}.get(nm[:6], {}))'),
  ('("N of LVM1\'s full sample", lambda: (*full, g))):', '("N of LVM1\'s full sample", lambda: (*full, g)), *((t, lambda t=t: (np.exp(rows[t]["N0r"][:, f]), np.exp(rows[t]["N0b"][:, f]), g)) for t in ("lone by the old rule", "index label for every host", "flag 0 hosts only"))):')],
 (KN, "knd1_checks.py"): [
  ('ok = abs(N["red"][0] - 3.08) < .05 and abs(N["blue"][0] - 1.28) < .05; json.dump(dict(N=N, ok=bool(ok))', 'mt = np.load(os.path.join(REPO_, "_external_data", "lvm1", "motion.npz")); tg = [float(mt[f"lone|main|{q}"][0, 0]) for q in ("red", "blue")]; ok = abs(N["red"][0] - tg[0]) < .05 and abs(N["blue"][0] - tg[1]) < .05; json.dump(dict(N=N, tg=tg, ok=bool(ok))'),
  ("(3.08, 1.28): {'PASS'", "(LVM1's motion side {k4['tg'][0]:.2f}, {k4['tg'][1]:.2f}): {'PASS'")]}
def patch():
    os.makedirs(os.path.join(HERE, "patches"), exist_ok=True)
    for (l, f), L in EDIT.items():
        a = open(os.path.join(REPO, C22, l, f)).read(); b = a
        for x, y in L: assert b.count(x) == 1, (f, b.count(x), x[:80]); b = b.replace(x, y)
        compile(b, f, "exec"); open(os.path.join(SR, C22, l, f), "w").write(b); open(os.path.join(HERE, "patches", f + ".diff"), "w").write("".join(difflib.unified_diff(a.splitlines(True), b.splitlines(True), f"{l}/{f}", f"MSS2/{f}", n=0)))
    P(f"programs edited: {', '.join(f for _, f in EDIT)}; {sum(map(len, EDIT.values()))} replacements, each found exactly once")
def tree():
    c = np.load(os.path.join(M2, "columns.npz")); assert c["ok"], "MB1 to MB3 must pass first"
    if not os.path.exists(SR): plant()
    t = os.path.join(SX, DG, FN)
    with fits.open(t, mode="update", memmap=True) as h:
        for k in ("LOGMSTAR", "QUIESCENT", "G_R", "ABS_MAG_R"): h[1].data[k][:] = c[k]
        h.flush()
    n = fits.open(t, memmap=True)[1].data; o = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; f1 = np.array(o["Z_ASSIGNED_FLAG"]) == -1
    for k in ("LOGMSTAR", "QUIESCENT", "G_R", "ABS_MAG_R"): a, b = np.array(n[k], float), np.array(o[k], float); d = np.abs(a - b) > 1e-6; assert not (d & ~f1).any() and np.nanmax(np.abs(a - c[k].astype(float))) < 1e-5; P(f"{k}: {d.sum():,} rows differ from the published catalogue, all of flag -1")
    np.savez(os.path.join(SX, "rbs1", "extra.npz"), qi=c["qi"], qc=c["qc"], f0=c["f0"]); patch()
def lib(root): sys.path.insert(0, os.path.join(root, C22, RB)); import rbs1_lib as r; assert r.HERE.startswith(root + os.sep + C22); return r
def pairs():
    r = lib(SR); c = r.catalogue(); np.savez(os.path.join(SX, "rbs1", "cat.npz"), **{k: v for k, v in c.items() if k != "u"}); p = r.pairs(c); np.savez(os.path.join(SX, "rbs1", "pairs.npz"), **p); np.savez(os.path.join(SX, "rbs1", "pairs_shift.npz"), **r.pairs(c, shift=6000.))
    for nm, k in (("main rule", {}), ("old rule", dict(by="mag")), ("none within 1.0 dex", dict(dex=1.)), ("index label", dict(col="qi")), ("flag 0", dict(f0=True)), ("catalogue's label", dict(col="qc"))): S = r.sample(c, p, **k); q = S["red"][S["i"]]; P(f"{nm}: lone hosts of log M 10.9 to 11.3 red {(S['ok'] & S['red']).sum():,}, blue {(S['ok'] & ~S['red']).sum():,}; pairs {q.sum():,} / {(~q).sum():,}")
if __name__ == "__main__": globals()[sys.argv[1]](); open(os.path.join(HERE, f"mss2_{sys.argv[1]}.out"), "w").write("\n".join(O) + "\n")
