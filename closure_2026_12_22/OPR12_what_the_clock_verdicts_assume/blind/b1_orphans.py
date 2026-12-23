"""Step 1a: which rows of MGP1's galaxy table are orphans, with host place and speed. -> gal.npz"""
from b0 import *
P = Out("b1_orphans.out"); g = M.simbase(); d = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), M.W2.DT, "r"); n = len(g["lm"])
sel = []; hid = []; hrow = []
for i in range(0, len(d), 1000000):
    x = d[i:i + 1000000]; k = np.flatnonzero((x["obs_sm"] > 3e9) & (x["flags"] & 16 == 0)); sel.append(np.array(x[k]))
s = np.concatenate(sel); need = np.unique(s["upid"][s["upid"] != -1]); nroot = 0
for i in range(0, len(d), 1000000): x = d[i:i + 1000000]; k = np.flatnonzero(np.isin(x["id"], need)); hid.append(np.array(x["id"][k])); hrow.append(np.array(x[["pos", "m", "r", "v", "upid"]][k]))
hid = np.concatenate(hid); H = np.concatenate(hrow); o = np.argsort(hid); hid, H = hid[o], H[o]
key = lambda p: np.ascontiguousarray(p.astype("f4")).view("V24").ravel()
ks = key(s["pos"]); kg = key(np.c_[g["P"], g["V"]]); order = np.argsort(np.array([hash(b.tobytes()) for b in ks])); hs = np.array([hash(b.tobytes()) for b in ks])[order]; hg = np.array([hash(b.tobytes()) for b in kg]); j = np.searchsorted(hs, hg); assert (hs[j] == hg).all() and len(np.unique(hs)) == len(hs); s = s[order[j]]
assert np.array_equal(s["pos"][:, :3], g["P"]) and np.array_equal(s["pos"][:, 3:], g["V"]) and np.allclose(s["m"] / h_, g["M"])
orph = (s["flags"] & 8) != 0; q = np.minimum(np.searchsorted(hid, s["upid"]), len(hid) - 1); sat = s["upid"] != -1
P(f"galaxies in the table {n}, all matched by place and speed; satellites {sat.sum()} ({sat.mean():.3f}), flag 8 set {orph.sum()} ({orph.mean():.3f} of all, {orph[sat].mean():.3f} of satellites)")
P(f"named host is itself a satellite: orphans {np.mean(H['upid'][q][orph] != -1):.3f}, other satellites {np.mean(H['upid'][q][sat & ~orph] != -1):.3f}"); P("flag values of flag-8 rows:", dict(zip(*[x.tolist() for x in np.unique(s["flags"][orph], return_counts=True)]))); P("flag values of the others:", dict(zip(*[x.tolist() for x in np.unique(s["flags"][~orph], return_counts=True)])))
idg = s["id"] // 10 ** 15
P(f"meaning of flag 8, read off the data: ids above 1e15 (made up after the simulation's own ids): flag 8 {np.mean(idg[orph] > 0):.4f}, others {np.mean(idg[~orph] > 0):.4f}; flag-8 rows that are nobody's satellite {np.mean(~sat[orph]):.4f}; median m/mp flag 8 {np.median(s['m'][orph] / s['mp'][orph]):.4f}, other satellites {np.median(s['m'][sat & ~orph] / s['mp'][sat & ~orph]):.4f}; median mp {np.median(s['mp'][orph]):.2e} and {np.median(s['mp'][sat & ~orph]):.2e} Msun/h")
q = np.searchsorted(hid, s["upid"]); q = np.minimum(q, len(hid) - 1); ok = sat & (hid[q] == s["upid"]); P(f"satellites whose host was found (the host is the halo the catalogue names, which may itself be a satellite): {ok[sat].mean():.4f}; orphans {ok[orph].mean():.4f}")
dx = g["P"].astype(float) - H["pos"][q][:, :3]; dx -= 250 * np.round(dx / 250); r = np.sqrt((dx ** 2).sum(1)) * M.K2; dv = g["V"].astype(float) - H["pos"][q][:, 3:]; Rh = H["r"][q] * a_ / h_; Mh = H["m"][q] / h_; x = r / Rh; vc = np.sqrt(M.G * Mh / Rh); vr = (dv * dx).sum(1) / np.maximum(np.sqrt((dx ** 2).sum(1)), 1e-9)
for lo, hi in ((10.0, 10.6), (10.6, 11.0), (11.0, 11.4)): k = sat & (g["lm"] >= lo) & (g["lm"] < hi); P(f"log star mass {lo} to {hi}: satellites {k.sum()}, orphan share {orph[k].mean():.3f}; of all galaxies there {orph[(g['lm'] >= lo) & (g['lm'] < hi)].mean():.3f}")
np.savez(BIG + "/gal.npz", orph=orph, sat=sat, host=ok, x=x, r=r, dv=dv, vr=vr, vc=vc, Mh=Mh, Rh=Rh, Vh=H["pos"][q][:, 3:], m=s["m"] / h_, mp=s["mp"] / h_, vmp=s["vmp"], v=s["v"], upid=s["upid"], id=s["id"], sm=s["sm"], hrow=q, hsat=H['upid'][q] != -1)
P.close()
