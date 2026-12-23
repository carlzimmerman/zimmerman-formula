#!/usr/bin/env python3
"""ENV3 step 0: reads the simulated catalogue once (UniverseMachine DR1 on Bolshoi-Planck, z 0.1865): every host halo above 1e10 Msun/h and every galaxy above 10^8.3 suns of stars, with the row of its host. No light bending is read.
nice -n 10 python3 -B env3_prep.py -> scratch um.npz, env3_prep.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
from env3_lib import *
F = os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"); P = Out("env3_prep")
DT = np.dtype([("id","i8"),("descid","i8"),("upid","i8"),("flags","i4"),("uparent_dist","f4"),("pos","f4",(6,)),("vmp","f4"),("lvmp","f4"),("mp","f4"),("m","f4"),("v","f4"),("r","f4"),("rank1","f4"),("rank2","f4"),("ra","f4"),("rarank","f4"),("A_UV","f4"),("sm","f4"),("icl","f4"),("sfr","f4"),("obs_sm","f4"),("obs_sfr","f4"),("obs_uv","f4"),("empty","f4")], align=True)
mm = np.memmap(F, dtype=DT, mode="r"); H, Hi, G, Gi, Gu = [], [], [], [], []
for i in range(0, len(mm), 2000000):
    b = np.array(mm[i:i + 2000000]); c = b["upid"] == -1; k = c & (b["m"] > 1e10); H.append(np.c_[b["pos"][k, :3], b["m"][k]].astype("f4")); Hi.append(b["id"][k])
    g = b["sm"] > 10 ** 8.3; G.append(np.c_[b["pos"][g], np.log10(b["sm"][g]), b["m"][g], b["mp"][g], np.log10(np.maximum(b["obs_sm"][g], 1)), b["r"][g]].astype("f4")); Gi.append(b["id"][g]); Gu.append(b["upid"][g])
H, Hi, G, Gi, Gu = map(np.concatenate, (H, Hi, G, Gi, Gu)); o = np.argsort(Hi); hid = np.where(Gu == -1, Gi, Gu); k = np.minimum(np.searchsorted(Hi[o], hid), len(Hi) - 1); hr = np.where(Hi[o][k] == hid, o[k], -1)
P(f"catalogue rows {len(mm):,}; hosts above 1e10 Msun/h {len(H):,}; galaxies {len(G):,}, satellites {np.mean(Gu != -1):.3f}; galaxies whose host is not on the host list {np.mean(hr < 0):.5f}")
m = H[:, 3].astype(float); V = 250.0 ** 3
for t in (1e10, 1e11, 1e12, 1e13, 1e14): P(f"   hosts above {t:.0e}: number per (Mpc/h)^3 {np.sum(m > t) / V:.3e}, share of all matter {m[m > t].sum() / V / (.307 * 2.7754e11):.3f}")
r = G[:, 10].astype(float); c = (Gu == -1) & (G[:, 7] > 1e12); D = np.median(G[c, 7] / (4 * np.pi / 3 * (r[c] / 1e3) ** 3)) / 2.7754e11; P(f"units: with masses in Msun/h and radii in kpc/h (comoving), centrals above 1e12 hold {D:.1f} times the critical density of today inside their radius; Bryan and Norman 1998 at z 0.1865 ask {VIR0:.1f}")
s = (Gu != -1); P(f"satellites, present mass over peak mass, 16/50/84 per cent: {np.percentile(G[s, 7] / G[s, 8], [16, 50, 84]).round(3)}"); P(f"scatter of obs_sm against sm: {np.std((G[:, 9] - G[:, 6])[G[:, 6] > 9.5]):.3f} dex")
np.savez(os.path.join(W, "um.npz"), H=H, G=G, host=hr.astype("i4"), sat=s); P.save()
