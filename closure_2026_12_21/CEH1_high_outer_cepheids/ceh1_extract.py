#!/usr/bin/env python3
"""CEH1 extract: MWD1's giants reduced to disc stars, with DR4 motions. python3 -B ceh1_extract.py WORKDIR OUT.npz (both outside the repository)."""
import hashlib, importlib.util, math, os, sys, time
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sp = importlib.util.spec_from_file_location("mwd1_run", os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_run.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
w, out = sys.argv[1:3]; t = time.time(); xp, vp = (os.path.join(w, f) for f in ("mwd1_xmatch.npz", "mwd1_vel.npz"))
sx, sv = sha(xp), sha(vp); print(f"xmatch {sx[:16]} vel {sv[:16]}"); assert sx.startswith("4318dcaae1864c8e") and sv.startswith("f7d645ee002eb317")
Z = np.load(xp); X = {k: Z[k] for k in ("source_id", "ra", "dec", "l", "parallax", "parallax_error", "tentative_parallax_bias", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "radial_velocity_error", "bp", "rp", "logg", "z_w", "z_werr", "z_feh", "z_logg", "z_qf")}
T, seq = M.sample_from_xmatch(X); [print(" ", k, v) for k, v in seq]; del X
V = np.load(vp); vid = V["source_id"]; o = np.argsort(vid); j = o[np.clip(np.searchsorted(vid[o], T["source_id"]), 0, len(vid) - 1)]; hit = vid[j] == T["source_id"]
for a, b in (("pmra", "pmra"), ("pmdec", "pmdec"), ("rv", "radial_velocity")): T[a] = np.where(hit, V[b][j], np.nan)
ok = np.ones(len(hit), bool)
for k in ("pmra", "pmdec", "rv", "epmra", "epmdec", "rho", "erv", "plx", "eplx"): ok &= np.isfinite(T[k])
print("  finite motions:", int(ok.sum())); T = {k: v[ok] for k, v in T.items()}
R, phi, z, vR, vp, vz = M.to_cyl(T["ra"], T["dec"], T["plx"], T["pmra"], T["pmdec"], T["rv"], M.frame())
keep = T["chem"] & (R > 5.5) & ((np.abs(z) < 1.4) | (np.abs(z) / R < math.tan(math.radians(8))))        # wider than MWD1's cuts, which are applied later
T = {k: v[keep] for k, v in T.items() if k in ("source_id", "ra", "dec", "l", "plx", "eplx", "pmra", "pmdec", "rv", "epmra", "epmdec", "rho", "erv", "z_feh", "chem", "parallax", "parallax_error", "tentative_parallax_bias")}
np.savez(out, **T); print(f"kept {int(keep.sum())}; {time.time() - t:.0f} s; sha256 {sha(out)}")
