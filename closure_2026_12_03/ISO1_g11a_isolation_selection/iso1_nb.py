#!/usr/bin/env python3
"""ISO1 step 2-4, 6, 7 (FROZEN_CRITERIA.md, committed alone first): the isolation flag, SLS1's neighbour counting code
(sls1_nb.py, verbatim logic, parameterised by the lens set), the known answer, the recount around B21's isolated lenses,
the shuffled-flag twin and the direct per-bin counts.
  (a) flag: B21's rule as the record implements it (lr_esd_remeasure.py stage_lens v4 / CFG96 stage / LTP1 hostscan):
      no pool galaxy with log M* > log M*_lens - 1 within 3 Mpc transverse and |dchi| < W (W = 10 Mpc, count-calibrated),
      lens selection r < 20, 0.1 < z < 0.5, unmasked, 7 < log M* < 11. Recomputed here over the parent selection with
      hostscan's scan(); must reproduce lr_lenses.npz exactly (count, order, ra, dec, z, Mgal, typ, chi) and CFG96's
      f20 / f30.
  (b) known answer: the parameterised SLS1 code on the 40,667 host-free lenses must reproduce sls1_nb.npz exactly.
  (c) recount: the same code around the isolated lenses -> iso1_nb_iso.npz (same keys as sls1_nb.npz).
      Information only: around CFG96's stricter windows f20 / f30 -> iso1_nb_f20.npz / iso1_nb_f30.npz.
  (d) twin: the W10 flag shuffled across the parent selection (seed 20261203) -> counts must change; reported.
  (e) second route: isolated lenses per B21 mass bin by direct numpy counting on the recomputed flag.
  nice -n 17 python3 -I -B iso1_nb.py   -> iso1_nb.json / iso1_nb.out (+ the npz files)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41
FITTED. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, time, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
SLS = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search")
EVID = os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence")
T0 = time.time(); OUT = []; RES = dict(lane="ISO1", stage="neighbour recount", checks={}, counts={})
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = OUT
    json.dump(RES, open(os.path.join(HERE, "iso1_nb.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "iso1_nb.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; c_SI = 2.998e8; H0_SI = 70e3 / Mpc; NPAT = 50
WMAX = 460.0; WPRI = 230.0; DCHI_BG = 500.0
def DC(z, n=4096):                                     # sls1_nb.py verbatim
    zz = np.linspace(0, max(np.max(z), 1.0), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def DC_iso(z, n=2048):                                 # lr_esd_remeasure.py / CFG96 / hostscan verbatim (lens chi)
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
def mgal_of(lm): return 10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63))
def assign_patches(ra, dec, npatch=NPAT):              # agentK / CFG96 verbatim
    south = dec < -15.0; ra_u = np.where(south, (ra + 180.0) % 360.0, ra); patch = np.zeros(len(ra), dtype=np.int64); off = 0
    for m in (~south, south):
        npr = npatch // 2; q = np.quantile(ra_u[m], np.linspace(0, 1, npr + 1)); q[0] -= 1e-6; q[-1] += 1e-6
        patch[m] = off + np.clip(np.searchsorted(q, ra_u[m], side='right') - 1, 0, npr - 1); off += npr
    return patch

# ---------------- catalogue (read once)
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
assert np.array_equal(np.asarray(b["ID"]), np.asarray(Lp["ID"]))
r_ = np.array(b["MAG_AUTO_CALIB"], "f8"); z_ = np.array(b["zphot_ANNz2"], "f8"); masked = np.array(b["masked"]).astype(np.int64)
lM_ = np.array(Lp["MASS_MED"], "f8") + 0.15; ra_ = np.array(b["RAJ2000"], "f8"); dec_ = np.array(b["DECJ2000"], "f8")
ur_ = np.array(Lp["MAG_ABS_u"] - Lp["MAG_ABS_r"], "f8")
del b, Lp; HB.close(); HL.close()
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); FL = np.load(os.path.join(DATA, "cfg96_isoflags.npz"))
patch_all = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
props = np.load(os.path.join(SLS, "sls1_lensprops.npz"))
P(f"ISO1 recount. catalogue {len(ra_):,} objects; lr_lenses {len(ln['ra']):,}  [{time.time() - T0:.0f} s]")

# ---------------- (a) the isolation flag, recomputed over the parent selection (hostscan's scan, dmass -1, strict)
poolI = (r_ < 20) & (z_ > 0.1) & (z_ < 0.5) & (masked == 0) & np.isfinite(lM_) & (lM_ > 7)
selI = poolI & (lM_ < 11.0) & np.isfinite(ur_)
ipI = np.where(poolI)[0]; il = np.where(selI)[0]; posI = np.searchsorted(ipI, il)
zP = z_[ipI]; lMP = lM_[ipI]; chiP = DC_iso(zP); xP = unitvec(ra_[ipI], dec_[ipI]); treeP = cKDTree(xP)
def scan_dmin(Lx, Lchi, LlogM, Lself, chord, CH=500):
    n = len(Lchi); dmin = np.full(n, np.inf)
    for i0 in range(0, n, CH):
        i1 = min(i0 + CH, n); lists = treeP.query_ball_point(Lx[i0:i1], r=chord[i0:i1])
        c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists)); tot = int(c.sum())
        if tot == 0: continue
        k = np.repeat(np.arange(len(c)), c); j = np.fromiter((jj for x in lists for jj in x), dtype=np.int64, count=tot); li = i0 + k
        keep = (j != Lself[li]) & (lMP[j] > LlogM[li] - 1.0); li, j = li[keep], j[keep]
        np.minimum.at(dmin, li, np.abs(chiP[j] - Lchi[li]))
    return dmin
dminI = scan_dmin(xP[posI], chiP[posI], lMP[posI], posI, 3.0 / chiP[posI])
iso10 = dminI >= 10.0                                   # isolated: no qualifying neighbour with |dchi| < 10 (W10)
zS = zP[posI]; chiS = chiP[posI]; lMS = lMP[posI]; typS = np.where(ur_[il] > 2.0, 1, 0); MgS = mgal_of(lMS)
same = int(iso10.sum()) == len(ln["ra"]) and all(np.array_equal(a, ln[k]) for a, k in (
    (ra_[il][iso10], "ra"), (dec_[il][iso10], "dec"), (zS[iso10], "z"), (lMS[iso10], "logM"), (MgS[iso10], "Mgal"), (typS[iso10], "typ"), (chiS[iso10], "chi")))
ok20 = bool(np.array_equal((dminI >= 20)[iso10], FL["f20"])); ok30 = bool(np.array_equal((dminI >= 30)[iso10], FL["f30"]))
catl_iso = il[iso10]; okcat = bool(np.array_equal(catl_iso, props["cat_idx"]))
RES["checks"]["flag"] = dict(parent=int(len(il)), isolated_W10=int(iso10.sum()), frac=float(iso10.mean()), reproduces_lr_lenses=bool(same),
                             f20_reproduced=ok20, f30_reproduced=ok30, cat_idx_equal_sls1_prep=okcat, cfg96_c1=bool(FL["c1"]), cfg96_n=FL["n"].tolist(),
                             B21_isolated=259383, record_earlier_use=181477,
                             W20=int((dminI >= 20).sum()), W30=int((dminI >= 30).sum()))
P(f"(a) flag: parent selection {len(il):,}; isolated at W10 {int(iso10.sum()):,} ({100 * iso10.mean():.1f}%); reproduces lr_lenses.npz exactly "
  f"(count, order, ra, dec, z, logM, Mgal, typ, chi): {same}; CFG96 f20 / f30 reproduced: {ok20} / {ok30}; catalogue index = sls1_prep cat_idx: {okcat}; "
  f"cfg96_isoflags c1 {bool(FL['c1'])}, n {FL['n'].tolist()}  [{time.time() - T0:.0f} s]")
P(f"    B21 states 259,383 isolated lenses (of the full KiDS-bright sample); the record's earlier use of this flag (lr_lenses.npz, "
  f"CFG96 C1, hostscan KA2, SLS1 prep) is 181,477 -> {'MATCHES the record' if same and len(ln['ra']) == 181477 else 'DISAGREES'}")
if not (same and okcat):
    P("Flag check failed: NO VERDICT."); RES["word"] = "NO VERDICT"; finish(1)

# ---------------- SLS1's neighbour counting (sls1_nb.py verbatim logic; the lens set is the only parameter)
pool = (r_ < 20) & (z_ >= 0.02) & (z_ <= 0.8) & np.isfinite(lM_) & (lM_ > 7); ip = np.where(pool)[0]
xN = unitvec(ra_[ip], dec_[ip]); chiN = DC(z_[ip]); lMbN = np.log10(mgal_of(lM_[ip])); tree = cKDTree(xN)
RHO = np.logspace(np.log10(2.0), np.log10(3000.0), 90); SE = np.concatenate([[0.0], RHO])
ME = np.arange(7.0, 12.55, 0.1); NM = len(ME) - 1
def count(L, seed=20261119):
    zl, chil, typ, Mgal, patch, catl, ur = L["z"], L["chi"], L["typ"], L["Mgal"], L["patch"], L["catl"], L["ur"]
    n = len(zl); lMbl = np.log10(Mgal)
    DAl = chil / (1 + zl); RH = np.minimum(3.0, np.sqrt(G * Mgal * Msun / 1e-15) / Mpc); chord = 2 * np.sin(RH / DAl / 2)
    selfN = np.searchsorted(ip, catl); assert np.all(ip[selfN] == catl); xL = xN[selfN]
    rng = np.random.default_rng(seed); partners = np.zeros((3, n), np.int64)
    for t in (0, 1):
        it = np.where(typ == t)[0]
        for d in range(3):
            for i in it:
                while True:
                    j = it[rng.integers(len(it))]
                    if abs(chil[j] - chil[i]) > DCHI_BG: break
                partners[d, i] = j
    def pairs(Xc, selfmask):
        Ls, S, D, M = [], [], [], []
        for i0 in range(0, n, 400):
            i1 = min(i0 + 400, n)
            lists = tree.query_ball_point(Xc[i0:i1], r=chord[i0:i1])
            c = np.fromiter((len(x) for x in lists), np.int64, len(lists)); tot = int(c.sum())
            if tot == 0: continue
            li = i0 + np.repeat(np.arange(len(c)), c); j = np.fromiter((jj for x in lists for jj in x), np.int64, tot)
            dc = np.abs(chiN[j] - chil[li]); keep = dc < WMAX
            if selfmask: keep &= j != selfN[li]
            li, j, dc = li[keep], j[keep], dc[keep]
            s = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[j] - Xc[li], axis=1) / 2, 1.0)) * DAl[li] * 1e3
            Ls.append(li.astype(np.int32)); S.append(s.astype(np.float32)); D.append(dc.astype(np.float32)); M.append(lMbN[j].astype(np.float32))
        return [np.concatenate(a) for a in (Ls, S, D, M)]
    SETS = {"real": pairs(xL, True)}
    for d in range(3): SETS[f"bg{d + 1}"] = pairs(xL[partners[d]], False)
    li, s, dc, lm = SETS["real"]; m = (s < 1000.0) & (dc < WPRI)
    env = np.bincount(li[m], weights=10 ** lm[m].astype(np.float64), minlength=n)
    def halves(V, use_colour=True, seed=0, shuffle=False):
        rg = np.random.default_rng(seed); lab = np.full(n, -1)
        key = (typ.astype(np.int64) * 10 ** 9 + np.floor(lMbl / 0.2).astype(np.int64) * 10 ** 6 + np.floor(zl / 0.05).astype(np.int64) * 10 ** 3
               + (np.floor(ur / 0.15).astype(np.int64) if use_colour else 0))
        for kk in np.unique(key):
            ii = np.where(key == kk)[0]
            if len(ii) < 2: continue
            v = V[ii].copy()
            if shuffle: v = rg.permutation(v)
            o = ii[np.argsort(v + 1e-12 * rg.random(len(ii)), kind="stable")]
            lab[o[: len(o) // 2]] = 0; lab[o[len(o) - len(o) // 2:]] = 1
            if len(o) % 2: lab[o[len(o) // 2]] = 0
        return lab
    envh = halves(env)
    gM = np.clip(np.floor((lMbl - 9.6) / 0.1).astype(int), 0, 14); gZ = np.clip(np.floor((zl - 0.1) / 0.05).astype(int), 0, 7)
    gE = np.where(envh == 1, 1, 0); grp = ((typ * 15 + gM) * 8 + gZ) * 2 + gE; NG = 2 * 15 * 8 * 2; Ng = np.bincount(grp, minlength=NG)
    def hist(name, W, by="grp"):
        li, s, dc, lm = SETS[name]; m = dc < W
        sb = np.clip(np.searchsorted(SE, s[m], side="right") - 1, 0, len(RHO) - 1)
        mb = np.clip(np.floor((lm[m] - 7.0) / 0.1).astype(int), 0, NM - 1)
        if by == "grp": k = grp[li[m]]; NGx = NG
        else: k = typ[li[m]] * NPAT + patch[li[m]]; NGx = 2 * NPAT
        return np.bincount((k * len(RHO) + sb) * NM + mb, minlength=NGx * len(RHO) * NM).reshape(NGx, len(RHO), NM)
    H = {}; HP = {}; summ = {}
    for W in (WPRI, WMAX):
        hr, h1, h2, h3 = (hist(k, W) for k in ("real", "bg1", "bg2", "bg3"))
        H[f"ex{int(W)}"] = (hr - 0.5 * (h1 + h2)).astype(np.float32); H[f"ka4_{int(W)}"] = (h3 - 0.5 * (h1 + h2)).astype(np.float32)
        pr, p1, p2, p3 = (hist(k, W, by="patch") for k in ("real", "bg1", "bg2", "bg3"))
        HP[f"ex{int(W)}"] = (pr - 0.5 * (p1 + p2)).astype(np.float32); HP[f"ka4_{int(W)}"] = (p3 - 0.5 * (p1 + p2)).astype(np.float32)
        for t, nm in ((0, "late"), (1, "early")):
            sl = slice(t * 240, (t + 1) * 240); nt = max(int((typ == t).sum()), 1)
            tot = lambda h: float((h[sl].sum(1) * 10 ** (ME[:-1] + 0.05)[None, :]).sum()) / nt
            summ[f"W{int(W)}|{nm}"] = dict(real=tot(hr), bg1=tot(h1), bg2=tot(h2), bg3=tot(h3), excess=tot(hr) - 0.5 * (tot(h1) + tot(h2)),
                                           excess_pairs=float(H[f'ex{int(W)}'][sl].sum()) / nt, n=int((typ == t).sum()))
    npairs = {k: [int(len(v[0])), int((v[2] < WPRI).sum())] for k, v in SETS.items()}
    del SETS
    out = dict(grp=grp, Ng=Ng, envh=envh, env=env, RHO=RHO, ME=ME, partners=partners, **H, **{"P" + k: v for k, v in HP.items()})
    return out, summ, npairs
def lensset(idx_lr=None, parent_idx=None):
    """lens arrays from lr_lenses (idx_lr) or from the parent selection (parent_idx), identical constructions."""
    if idx_lr is not None:
        return dict(z=ln["z"][idx_lr], chi=ln["chi"][idx_lr], typ=ln["typ"][idx_lr], Mgal=ln["Mgal"][idx_lr], patch=patch_all[idx_lr],
                    catl=props["cat_idx"][idx_lr], ur=props["ur"][idx_lr])
    q = parent_idx
    return dict(z=zS[q], chi=chiS[q], typ=typS[q], Mgal=MgS[q], patch=assign_patches(ra_[il][q], dec_[il][q]), catl=il[q], ur=ur_[il][q])
def show(tag, summ, npairs):
    P(f"  [{tag}] pairs (|dchi| < 460 / < 230): " + "; ".join(f"{k} {v[0]:,} / {v[1]:,}" for k, v in npairs.items()))
    for k, v in summ.items():
        P(f"  [{tag}] {k} (n {v['n']:,}): per lens real {v['real']:.3e} bg1 {v['bg1']:.3e} bg2 {v['bg2']:.3e} bg3 {v['bg3']:.3e} Msun of M_b; "
          f"excess {v['excess']:.3e}; excess pairs {v['excess_pairs']:.2f}")

# ---------------- (b) known answer: host-free set
NB0 = np.load(os.path.join(SLS, "sls1_nb.npz")); hf = np.load(os.path.join(EVID, "hostfree.npz"))["dmin"] >= 230.0
assert int(hf.sum()) == 40667
Ihf = np.where(hf)[0]; o0, s0, n0 = count(lensset(idx_lr=Ihf)); show("host-free", s0, n0)
keys = ["grp", "Ng", "envh", "env", "RHO", "ME", "partners", "ex230", "ka4_230", "ex460", "ka4_460", "Pex230", "Pka4_230", "Pex460", "Pka4_460"]
ka = {k: bool(np.array_equal(o0[k], NB0[k])) for k in keys}; ka["I"] = bool(np.array_equal(Ihf, NB0["I"]))
RES["checks"]["known_answer"] = dict(per_key=ka, pass_=all(ka.values()))
P(f"(b) known answer: SLS1's code on the 40,667 host-free lenses reproduces sls1_nb.npz exactly, key by key: "
  + ", ".join(f"{k} {'=' if v else 'DIFF'}" for k, v in ka.items()) + f" -> {'PASS' if all(ka.values()) else 'FAIL'}  [{time.time() - T0:.0f} s]")
if not all(ka.values()):
    P("Known answer failed: NO VERDICT."); RES["word"] = "NO VERDICT"; finish(1)
RES["counts"]["host-free"] = dict(summary=s0, pairs=n0)
del o0

# ---------------- (c) the recount around B21's isolated lenses (W10 = every lens of lr_lenses.npz)
Iiso = np.arange(len(ln["ra"]))
o1, s1, n1 = count(lensset(idx_lr=Iiso)); show("isolated W10", s1, n1)
np.savez_compressed(os.path.join(HERE, "iso1_nb_iso.npz"), I=Iiso, zb=NB0["zb"], mlim=NB0["mlim"], **o1)
RES["counts"]["isolated_W10"] = dict(summary=s1, pairs=n1, n=int(len(Iiso)))
ex_hf = float((NB0["ex230"].astype(np.float64).sum((0, 1)) * 10 ** (ME[:-1] + 0.05)).sum()) / 40667
ex_iso = float((o1["ex230"].astype(np.float64).sum((0, 1)) * 10 ** (ME[:-1] + 0.05)).sum()) / len(Iiso)
P(f"  excess M_b per lens, W 230, all s <= R_h: host-free {ex_hf:.3e}; isolated W10 {ex_iso:.3e} Msun  [{time.time() - T0:.0f} s]")
RES["counts"]["excess_Mb_per_lens_W230"] = dict(host_free=ex_hf, isolated_W10=ex_iso)
del o1

# ---------------- information only: CFG96's stricter windows f20 / f30 (not B21's rule)
for nm in ("f20", "f30"):
    Ix = np.where(FL[nm])[0]; ox, sx, nx = count(lensset(idx_lr=Ix)); show(f"info {nm}", sx, nx)
    np.savez_compressed(os.path.join(HERE, f"iso1_nb_{nm}.npz"), I=Ix, zb=NB0["zb"], mlim=NB0["mlim"], **ox)
    exx = float((ox["ex230"].astype(np.float64).sum((0, 1)) * 10 ** (ME[:-1] + 0.05)).sum()) / len(Ix)
    RES["counts"][f"info_{nm}"] = dict(summary=sx, pairs=nx, n=int(len(Ix)), excess_Mb_per_lens_W230=exx)
    P(f"  info {nm}: excess M_b per lens, W 230: {exx:.3e} Msun  [{time.time() - T0:.0f} s]"); del ox

# ---------------- (d) twin: the W10 flag shuffled across the parent selection
rs = np.random.default_rng(20261203); fsh = rs.permutation(iso10)
Itw = np.where(fsh)[0]; ot, st, nt = count(lensset(parent_idx=Itw)); show("twin shuffled flag", st, nt)
ext = float((ot["ex230"].astype(np.float64).sum((0, 1)) * 10 ** (ME[:-1] + 0.05)).sum()) / len(Itw)
overlap = float((fsh & iso10).sum() / iso10.sum())
chg = not np.array_equal(ot["ex230"], np.load(os.path.join(HERE, "iso1_nb_iso.npz"))["ex230"])
EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
RES["checks"]["twin"] = dict(n=int(len(Itw)), overlap_with_isolated=overlap, excess_Mb_per_lens_W230=ext, isolated=ex_iso, counts_changed=bool(chg),
                             per_bin_N=np.histogram(lMS[fsh], EDG)[0].tolist(), summary=st, pairs=nt)
P(f"(d) twin: shuffled flag ({len(Itw):,} lenses, {100 * overlap:.1f}% overlap with the isolated set): excess M_b per lens W 230 {ext:.3e} vs isolated "
  f"{ex_iso:.3e}; counts changed: {chg} -> {'PASS' if chg else 'FAIL'}  [{time.time() - T0:.0f} s]")
np.savez_compressed(os.path.join(HERE, "iso1_nb_twin.npz"), I_parent=Itw, zb=NB0["zb"], mlim=NB0["mlim"], **ot); del ot

# ---------------- (e) second route: isolated lenses per B21 mass bin by direct numpy counting
d_iso = np.histogram(lMS[iso10], EDG)[0]; d_lr = np.histogram(ln["logM"], EDG)[0]
d_par = np.histogram(lMS, EDG)[0]; d20 = np.histogram(ln["logM"][FL["f20"]], EDG)[0]; d30 = np.histogram(ln["logM"][FL["f30"]], EDG)[0]
RES["checks"]["second_route_bins"] = dict(isolated_recomputed=d_iso.tolist(), lr_lenses=d_lr.tolist(), parent=d_par.tolist(), f20=d20.tolist(), f30=d30.tolist(),
                                          equal=bool(np.array_equal(d_iso, d_lr)))
P(f"(e) isolated lenses per B21 bin (direct numpy, recomputed flag): {d_iso.tolist()}; lr_lenses {d_lr.tolist()} -> {'EQUAL' if np.array_equal(d_iso, d_lr) else 'DIFFER'}; "
  f"parent {d_par.tolist()}; info f20 {d20.tolist()}, f30 {d30.tolist()}")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
