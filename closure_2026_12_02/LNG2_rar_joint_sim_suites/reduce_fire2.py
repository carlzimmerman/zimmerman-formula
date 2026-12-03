#!/usr/bin/env python3
"""LNG2: reduce one FIRE-2 z = 0 snapshot (single hdf5 or a snapdir) to spherical enclosed-mass profiles (FROZEN_CRITERIA.md).
Usage: python3 -I reduce_fire2.py NAME SNAPSHOT_PATH(file or dir) PARAMS_FILE OUTDIR
Writes OUTDIR/NAME.npz with radii, M_tot, M_star, M_gas_cold, M_gas_all, R200c, properties; prints a summary line."""
import sys, os, glob, math
import numpy as np, h5py
name, path, pfile, outdir = sys.argv[1:5]
files = sorted(glob.glob(os.path.join(path, "*.hdf5"))) if os.path.isdir(path) else [path]
G = 4.30091e-6                                         # kpc (km/s)^2 / Msun
with h5py.File(files[0], "r") as f:
    hd = dict(f["Header"].attrs); h = float(hd["HubbleParam"]); z = float(hd.get("Redshift", 0.0))
a = 1 / (1 + z)
eps_dm = None
for line in open(pfile):
    t = line.split()
    if len(t) >= 2 and t[0] in ("Softening_Type1", "SofteningHalo"):
        eps_dm = float(t[1]) * a / h; break               # physical kpc
pos, mass, kind, pot = [], [], [], []
TK = []
for fn in files:
    with h5py.File(fn, "r") as f:
        for pt, k in (("PartType0", 0), ("PartType1", 1), ("PartType2", 2), ("PartType4", 4)):
            if pt not in f: continue
            g = f[pt]; x = g["Coordinates"][:] * a / h; m = g["Masses"][:] * 1e10 / h
            pos.append(x); mass.append(m); kind.append(np.full(len(m), k, np.int8))
            pot.append(g["Potential"][:] if "Potential" in g else np.full(len(m), np.nan))
            if k == 0:
                u = g["InternalEnergy"][:]; xe = g["ElectronAbundance"][:]
                Y = g["Metallicity"][:, 1] if g["Metallicity"].ndim == 2 else np.full(len(u), 0.24)
                mu = 4.0 / (1 + 3 * (1 - Y) + 4 * (1 - Y) * xe)          # X = 1 - Y (metals neglected), mean molecular weight
                TK.append((5 / 3 - 1) * u * 1e6 * mu * 1.6726e-27 / 1.380649e-23)
            else:
                TK.append(np.full(len(m), np.nan))
pos = np.concatenate(pos); mass = np.concatenate(mass); kind = np.concatenate(kind); pot = np.concatenate(pot); TK = np.concatenate(TK)
st = kind == 4
# centre: star particle of minimum potential, then shrinking sphere of stars 10 kpc -> 0.5 kpc (x0.8)
HOSTF = sys.argv[5] if len(sys.argv) > 5 else None          # D-LNG2-03: the release's track/host_coordinates.hdf5 (host.position, snapshot 600)
if HOSTF:
    c = np.array(h5py.File(HOSTF, "r")["host.position"][600, 0], float) * a   # comoving kpc -> physical (a = 1 at z = 0)
    c_host = c.copy()
elif np.isfinite(pot[st]).any():
    c = pos[st][np.nanargmin(pot[st])]
else:                                                   # fallback (declared in the output): stellar mass-weighted densest cell
    H, ed = np.histogramdd(pos[st], bins=200, weights=mass[st]); i = np.unravel_index(np.argmax(H), H.shape)
    c = np.array([0.5 * (ed[d][i[d]] + ed[d][i[d] + 1]) for d in range(3)])
rad = 10.0; sp = pos[st]; sm = mass[st]
while rad > 0.5:
    sel = np.linalg.norm(sp - c, axis=1) < rad
    if sel.sum() < 50: break
    c = np.average(sp[sel], axis=0, weights=sm[sel]); rad *= 0.8
if HOSTF and np.linalg.norm(c - c_host) > 1.0:              # shrinking sphere wandered > 1 kpc from the release's host: keep the host
    print(f"{name}: shrinking sphere moved {np.linalg.norm(c - c_host):.2f} kpc from host; host position kept"); c = c_host
r = np.linalg.norm(pos - c, axis=1)
o = np.argsort(r); rs = r[o]; cm = np.cumsum(mass[o])
rhoc = 3 * (100 * h) ** 2 / (8 * math.pi * G) / 1e6      # Msun / kpc^3  (H in km/s/kpc)
dens = cm / (4 / 3 * math.pi * np.maximum(rs, 1e-3) ** 3)
idx = np.where(dens >= 200 * rhoc)[0]; R200 = float(rs[idx[-1]]); M200 = float(cm[idx[-1]])
radii = np.logspace(np.log10(0.005 * R200), np.log10(0.2 * R200), 60)
def enc(sel): rr = np.sort(r[sel]); mm = np.cumsum(mass[sel][np.argsort(r[sel])]); return np.interp(radii, rr, mm, left=0.0)
Mtot = np.interp(radii, rs, cm, left=0.0)
Mst = enc(st); Mgc = enc((kind == 0) & (TK < 10 ** 4.5)); Mga = enc(kind == 0)
r10 = 0.1 * R200
Ms10 = float(np.interp(r10, radii, Mst)); Mgc10 = float(np.interp(r10, radii, Mgc)); Mb10 = Ms10 + Mgc10
ins = st & (r < r10); rr = np.sort(r[ins]); mm = np.cumsum(mass[ins][np.argsort(r[ins])])
rhalf = float(np.interp(0.5 * mm[-1], mm, rr)) * 0.75
np.savez(os.path.join(outdir, f"{name}.npz"), radii=radii, Mtot=Mtot, Mstar=Mst, Mgas_cold=Mgc, Mgas_all=Mga, R200=R200, M200=M200,
         Mbar10=Mb10, fgas10=Mgc10 / Mb10, Sigma_eff=Ms10 / (2 * math.pi * rhalf ** 2), rhalf_proj=rhalf, eps_dm=eps_dm if eps_dm else np.nan,
         centre=c, h=h, z=z, host_offset=float(np.linalg.norm(c - c_host)) if HOSTF else np.nan, used_potential=bool(np.isfinite(pot[st]).any()))
print(f"{name}: R200c {R200:.1f} kpc  M200c {M200:.3e}  M*(<0.1R200) {Ms10:.3e}  Mcold {Mgc10:.3e}  fgas {Mgc10/Mb10:.3f}  r_half,proj {rhalf:.2f} kpc  eps_dm {eps_dm}  potential-centre {np.isfinite(pot[st]).any()}")
