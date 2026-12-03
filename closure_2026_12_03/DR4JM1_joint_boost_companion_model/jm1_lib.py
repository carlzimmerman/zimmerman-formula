#!/usr/bin/env python3
"""DR4JM1 library (criteria FROZEN_CRITERIA.md, committed alone first as f9bd9def53).

POST HOC, information only, no weight for any registered label.  Sample U of DR4SX1, 0.3-30 kAU, vtilde < 6 (every pair
d < 250 pc, asserted before any velocity is formed).  Machinery imported unchanged: DR4SX1 (mock_x, cut_ok, draw_orbits_x),
DR4EC1 (orbit_pool_alpha, fold), DR4CS1 (boost_of, r3d_of, systemic_draw), DR4SR1 (G018 table, tab_factor), DR4NZ1 (chol).
  build : per-pair draws (K = 160), decomposed into orbital, noise+perspective and companion parts; data cell counts.
  grid C: model histograms M0[k, A, alpha, cell], Mc[k, A, alpha, v_c, cell] for template-footing C.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B jm1_lib.py build | grid <combo>
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
for sub_ in ("DR4SX1_rb_outside_2_30_kau", "DR4EC1_eccentricity_law_from_angles", "DR4SR1_slight_rise_templates"):
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", sub_))
import sx1_run as SX  # noqa: E402  (read-only; imports DR4CS1's harness: socket guard, pipeline hash checks)
import ec1_run as EC  # noqa: E402  (read-only)
import sr1_skies as SR1  # noqa: E402  (read-only; constants and tab_factor)
for _ in range(3):
    sys.path.pop(0)
CM, nz, wbp, B = SX.CM, SX.nz, SX.wbp, SX.B
G, MSUN, KAU = SX.G, SX.MSUN, SX.KAU

LIB = os.path.join(HERE, "lib")
EDGES = SX.EDGES_W[:13]                       # 0.3 ... 30 kAU, 12 bins
NBIN = 12
RUWE_EDGES = SX.RUWE_EDGES                    # (1.0127, 1.0386)
NV, NA = 14, 6
VEDGES = 0.1 * 60.0 ** (np.arange(NV + 1) / NV)
NCELL_B = NV * NA
NBLK = NBIN * 3
NCELL = NBLK * NCELL_B
K = 160
SEED_LIB, SEED_POOL = 20261209000, 20261209001
ALPHA_POOL = 1.4
KG = np.round(np.arange(0.99, 1.08001, 0.005), 4)          # D1 (was 0.98-1.10 step 0.01)
AG = np.round(np.arange(-1.0, 3.0001, 0.2), 4)
ALG = np.round(np.arange(1.0, 1.90001, 0.075), 4)          # D1 (was 0.8-2.0 step 0.15)
VCG = np.array([0.04, 0.06, 0.09, 0.13, 0.19, 0.28, 0.40, 0.60, 0.85, 1.2, 1.7, 2.4])   # D1 (was up to 0.60)
FG = np.round(np.arange(0.0, 0.70001, 0.025), 4)
COMBOS = {"TP6_canonical": ("TP", 1.0725, "canonical"), "TP6_alt": ("TP", 1.09, "alt"),
          "THAT_canonical": ("BO", "T_canonical", "canonical"), "THAT_alt": ("BO", "T_alt", "alt"),
          "G018t": ("G018", None, None),
          "BL_canonical": ("BO", "H2_canonical", "canonical"), "BL_alt": ("BO", "H2_alt", "alt")}
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing."
CHUNK = 300_000


def load_inputs():
    """sample U pairs in 0.3-30 kAU with vtilde < 6; star columns; data cells.  d < 250 pc asserted first."""
    rows = list(csv.DictReader(open(SX.CATU)))
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    d_all = fcol("d_pc")
    assert np.all(d_all < 250.0), "a pair at d >= 250 pc in sample U"
    assert SX.H.sha256(SX.CATU).startswith("d33195d271bf28f6")
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    _, vt_all, _ = wbp.ingest_csv(SX.CATU)
    s = c["sep_kAU"]
    keep = (s >= EDGES[0]) & (s < EDGES[-1]) & (vt_all < wbp.VTCAP)
    ix = np.flatnonzero(keep)
    c = {k: v[ix] for k, v in c.items()}
    vt = vt_all[ix]
    sid1 = np.array([int(rows[i]["source_id1"]) for i in ix]); sid2 = np.array([int(rows[i]["source_id2"]) for i in ix])
    ruwe = fcol("ruwe_max")[ix]; th = fcol("theta_arcsec")[ix]; reg = fcol("in_registered")[ix] > 0.5
    S = np.load(os.path.join(SX.EXT, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(SX.EXT, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
                  "radial_velocity"):
            star[f + t] = np.asarray(S[f][k], float)
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del S
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    terc = np.where(ruwe <= RUWE_EDGES[0], 0, np.where(ruwe <= RUWE_EDGES[1], 1, 2))
    sbin = np.searchsorted(EDGES, c["sep_kAU"], "right") - 1
    blk = sbin * 3 + terc
    dE_d, dN_d = star["pmra1"] - star["pmra2"], star["pmdec1"] - star["pmdec2"]
    ang = EC.fold(c["pa_deg"], dE_d, dN_d)
    cell_d = cell_of(blk, vt, ang)
    return dict(c=c, star=star, n=len(ix), vt=vt, ang=ang, terc=terc, sbin=sbin, blk=blk, cell=cell_d, ruwe=ruwe, th=th, reg=reg,
                has_rv=has_rv, vr=vr, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), ix_U=ix)


def cell_of(blk, vt, ang):
    vb = np.clip(np.floor(np.log(np.maximum(vt, 1e-30) / 0.1) / (np.log(60.0) / NV)).astype(int), 0, NV - 1)
    ab = np.clip((ang / 15.0).astype(int), 0, NA - 1)
    return blk * NCELL_B + vb * NA + ab


def take(dct, idx):
    return {k: v[idx] for k, v in dct.items()}


def gamma_of(combo, cs, pool, oi):
    kind, a, foot = COMBOS[combo]
    if kind == "G018":
        return SR1.tab_factor(cs["sep_kAU"], SR1.G018_EDGES, SR1.G018_T)
    if kind == "TP":
        a0 = CM.H.FOOT[foot]
        Mt = (cs["M1_msun"] + cs["M2_msun"]) * MSUN
        r3 = CM.r3d_of(cs, pool, oi)
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, a, wbp.y_extN(a0))
    return CM.boost_of(a, cs, pool, oi)


# ------------------------------------------------------------------ build
def build():
    t0 = time.time()
    os.makedirs(LIB, exist_ok=True)
    Dd = load_inputs()
    n = Dd["n"]
    print(f"[build] {n} pairs (0.3-30 kAU, vt < 6, d < 250 pc asserted); K = {K}", flush=True)
    pool = EC.orbit_pool_alpha(nz.NPOOL, np.random.default_rng(SEED_POOL), ALPHA_POOL)
    print(f"[build] pool ({time.time() - t0:.0f} s)", flush=True)
    c, star = Dd["c"], Dd["star"]
    out = {k: [] for k in ("pair", "oE", "oN", "bE", "bN", "cE", "cN", "conv", "thr", "e") + tuple("g_" + x for x in COMBOS)}
    chk = []
    pair_all = np.repeat(np.arange(n), K)
    rng = np.random.default_rng(SEED_LIB)
    for c0 in range(0, len(pair_all), CHUNK):
        gi = pair_all[c0:c0 + CHUNK]
        m = len(gi)
        cs, ss = take(c, gi), take(star, gi)
        oi = SX.draw_orbits_x(pool, cs["sep_kAU"], rng)
        z1, z2, zv = rng.standard_normal((m, 3)), rng.standard_normal((m, 3)), rng.standard_normal((m, 3))
        cx = rng.standard_normal((m, 2))
        vr = np.where(Dd["has_rv"][gi], Dd["vr"][gi], CM.systemic_draw(cs["l_gal"], cs["b_gal"], cs["d_pc"], zv)[2])
        persp = (ss["pmra1"], ss["pmdec1"], vr)
        o1 = SX.mock_x(cs, ss, Dd["L1"][gi], Dd["L2"][gi], oi, pool, z1, z2, persp=persp)
        o0 = SX.mock_x(cs, ss, Dd["L1"][gi], Dd["L2"][gi], oi, pool, z1, z2, boost=np.zeros(m), persp=persp)
        o00 = dict(o0); o00["dE"] = np.zeros(m); o00["dN"] = np.zeros(m)
        stat = SX.cut_ok(o00, ss)                       # every cut but the dmu one (dmu = 0 always passes it)
        conv = 4.74047 * o1["dist"] / 1000 * 1e3 / np.sqrt(G * o1["Mt"] * MSUN / (o1["sk"] * KAU))
        thr = 0.44428 * o1["p1"] ** 1.5 * o1["th"] ** -0.5
        cE, cN = -cx[:, 0] / (4.74047 * cs["d_pc"] / 1000), -cx[:, 1] / (4.74047 * cs["d_pc"] / 1000)
        oE, oN = o1["dE"] - o0["dE"], o1["dN"] - o0["dN"]
        if c0 == 0:   # K1: recomposition at F = 1.07 and v_c = 0.2 equals mock_x / cut_ok directly
            fac = np.full(m, 1.07)
            od = SX.mock_x(cs, ss, Dd["L1"][gi], Dd["L2"][gi], oi, pool, z1, z2, boost=fac, add=(0.2 * cx[:, 0], 0.2 * cx[:, 1]),
                           persp=persp)
            okd = SX.cut_ok(od, ss)
            dE, dN = 1.07 * oE + o0["dE"] + 0.2 * cE, 1.07 * oN + o0["dN"] + 0.2 * cN
            ok2, vt2 = pass_and_vt(dE, dN, stat, thr, ss, conv)
            chk.append(dict(maxdiff_vt=float(np.nanmax(np.abs(vt2 - od["vt"]) / od["vt"])), cut_agree=float(np.mean(okd == ok2))))
            print(f"[build] K1 recomposition: max rel diff vt {chk[-1]['maxdiff_vt']:.1e}, cut agreement {chk[-1]['cut_agree']:.6f}",
                  flush=True)
        keep = stat
        out["pair"].append(gi[keep].astype(np.int32))
        for k_, v_ in (("oE", oE), ("oN", oN), ("bE", o0["dE"]), ("bN", o0["dN"]), ("cE", cE), ("cN", cN), ("conv", conv),
                       ("thr", thr), ("e", pool["e"][oi])):
            out[k_].append(v_[keep].astype(np.float32))
        for cb in COMBOS:
            out["g_" + cb].append(np.asarray(gamma_of(cb, cs, pool, oi), float)[keep].astype(np.float32))
        print(f"[build] {c0 + m:,d} / {len(pair_all):,d} ({time.time() - t0:.0f} s)", flush=True)
    arr = {k: np.concatenate(v) for k, v in out.items()}
    np.savez(os.path.join(LIB, "draws.npz"), **arr)
    np.savez(os.path.join(LIB, "data.npz"), cell=Dd["cell"], blk=Dd["blk"], terc=Dd["terc"], sbin=Dd["sbin"], reg=Dd["reg"],
             th=Dd["th"], vt=Dd["vt"], ang=Dd["ang"], ix_U=Dd["ix_U"])
    json.dump(dict(n=n, K=K, n_draws=int(len(arr["pair"])), K1=chk, sec=time.time() - t0), open(os.path.join(LIB, "build.json"), "w"))
    print(f"[build] done: {len(arr['pair']):,d} draws kept ({time.time() - t0:.0f} s)", flush=True)


def pass_and_vt(dE, dN, stat, thr, ss_or_err, conv):
    if isinstance(ss_or_err, dict) and "pmra_error1" in ss_or_err:
        s = ss_or_err
        sra2 = s["pmra_error1"] ** 2 + s["pmra_error2"] ** 2; sde2 = s["pmdec_error1"] ** 2 + s["pmdec_error2"] ** 2
    else:
        sra2, sde2 = ss_or_err
    dmu = np.hypot(dE, dN)
    sd = np.sqrt(sra2 * dE ** 2 + sde2 * dN ** 2) / dmu
    vt = conv * dmu
    return stat & (dmu < thr + 2 * sd) & (vt < wbp.VTCAP), vt


# ------------------------------------------------------------------ grid
def grid(combo):
    t0 = time.time()
    info = combo.endswith(":info")
    amid = combo.endswith(":Amid")                 # D2: midpoint A nodes -0.5 ... 1.9 (step 0.2)
    combo = combo.split(":")[0]
    tag = combo + ("_info" if info else "") + ("_Amid" if amid else "")
    AGx = np.round(np.arange(-0.5, 1.9001, 0.2), 4) if amid else AG
    outp = os.path.join(LIB, f"model_{tag}.npz")
    ckp = os.path.join(LIB, f"ckpt_{tag}.npz")
    Z = dict(np.load(os.path.join(LIB, "draws.npz")))
    Dt = dict(np.load(os.path.join(LIB, "data.npz")))
    Dd = load_inputs_light()
    pair = Z["pair"].astype(np.int64)
    npair = len(Dt["blk"])
    g1 = Z["g_" + combo].astype(np.float32) - 1.0
    for k_ in list(Z):
        if k_.startswith("g_"):
            del Z[k_]
    sra2 = (Dd["e_ra1"] ** 2 + Dd["e_ra2"] ** 2)[pair].astype(np.float32)
    sde2 = (Dd["e_de1"] ** 2 + Dd["e_de2"] ** 2)[pair].astype(np.float32)
    sinpa = np.sin(np.radians(Dd["pa"]))[pair].astype(np.float32); cospa = np.cos(np.radians(Dd["pa"]))[pair].astype(np.float32)
    blkd = Dt["blk"][pair] * NCELL_B
    e = Z["e"].astype(np.float64)
    wal = [((1 + a) * e ** a / ((1 + ALPHA_POOL) * e ** ALPHA_POOL)).astype(np.float32) for a in ALG]
    sets = {} if info else {"all": None}
    if info:
        sets["reg"] = Dt["reg"][pair] & (Dt["sbin"][pair] >= 5)
        sets["th4"] = Dt["th"][pair] >= 4.0
    nk, nA, nal, nv = len(KG), len(AGx), len(ALG), len(VCG)
    M0 = {s: np.zeros((nk, nA, nal, NCELL), np.float32) for s in sets}
    Mc = {s: np.zeros((nk, nA, nal, nv, NCELL), np.float32) for s in sets}
    done = np.zeros((nk, nA), bool)
    if os.path.exists(ckp):
        cz = np.load(ckp)
        done = cz["done"]
        for s in sets:
            M0[s] = cz["M0_" + s]; Mc[s] = cz["Mc_" + s]
        print(f"[grid {combo}] resumed: {done.sum()} of {done.size}", flush=True)
    oE, oN, bE, bN, cE, cN, conv, thr = (Z[k_] for k_ in ("oE", "oN", "bE", "bN", "cE", "cN", "conv", "thr"))
    last = time.time()
    for ik, kk in enumerate(KG):
        for iA, AA in enumerate(AGx):
            if done[ik, iA]:
                continue
            fac = (kk * (1.0 + AA * g1)).astype(np.float32)
            xE, xN = fac * oE + bE, fac * oN + bN
            for iv in range(nv + 1):
                if iv == 0:
                    dE, dN = xE, xN
                else:
                    vc = np.float32(VCG[iv - 1]); dE, dN = xE + vc * cE, xN + vc * cN
                dmu = np.hypot(dE, dN)
                sd = np.sqrt(sra2 * dE * dE + sde2 * dN * dN) / dmu
                vt = conv * dmu
                ok = (dmu < thr + 2 * sd) & (vt < 6.0)
                vb = np.clip(np.floor(np.log(np.maximum(vt[ok], 1e-30) / 0.1) / (np.log(60.0) / NV)).astype(np.int64), 0, NV - 1)
                cang = np.abs(sinpa[ok] * dE[ok] + cospa[ok] * dN[ok]) / dmu[ok]
                ab = np.clip((np.degrees(np.arccos(np.clip(cang, 0, 1))) / 15.0).astype(np.int64), 0, NA - 1)
                cell = blkd[ok] + vb * NA + ab
                pr = pair[ok]
                for ia in range(nal):
                    w = wal[ia][ok]
                    Np = np.bincount(pr, weights=w, minlength=npair)
                    contrib = w / np.maximum(Np[pr], 1e-300)
                    for s, msk in sets.items():
                        if msk is None:
                            h = np.bincount(cell, weights=contrib, minlength=NCELL)
                        else:
                            mm = msk[ok]
                            h = np.bincount(cell[mm], weights=contrib[mm], minlength=NCELL)
                        h = h.reshape(NBLK, NCELL_B)
                        tot = h.sum(1, keepdims=True)
                        h = np.where(tot > 0, h / np.maximum(tot, 1e-300), 0.0).reshape(-1)
                        if iv == 0:
                            M0[s][ik, iA, ia] = h
                        else:
                            Mc[s][ik, iA, ia, iv - 1] = h
            done[ik, iA] = True
            if time.time() - last > 300:
                np.savez(ckp, done=done, **{f"M0_{s}": M0[s] for s in sets}, **{f"Mc_{s}": Mc[s] for s in sets})
                last = time.time()
                print(f"[grid {combo}] {done.sum()} / {done.size} ({time.time() - t0:.0f} s)", flush=True)
    np.savez(outp, KG=KG, AG=AGx, ALG=ALG, VCG=VCG, **{f"M0_{s}": M0[s] for s in sets}, **{f"Mc_{s}": Mc[s] for s in sets})
    if os.path.exists(ckp):
        os.remove(ckp)
    print(f"[grid {combo}] done ({time.time() - t0:.0f} s)", flush=True)


def load_inputs_light():
    """per-pair error terms and position angle of the library's pairs (no velocity)."""
    Dd = load_inputs()
    st = Dd["star"]
    return dict(e_ra1=st["pmra_error1"], e_ra2=st["pmra_error2"], e_de1=st["pmdec_error1"], e_de2=st["pmdec_error2"],
                pa=Dd["c"]["pa_deg"])


# ------------------------------------------------------------------ genuine conditioned mock sky (twins)
def twin_sky(Dd, combo, A, k, alpha, vc, fts, seed, max_it=60):
    """one draw per pair from an independent pool at the planted alpha, F = k [1 + A (gamma - 1)], companions with probability
    f_t (tercile t) adding vc x N(0,1) km/s per axis; rejection until cut_ok and vtilde < 6 pass.  Returns the cell per pair."""
    c, star, n = Dd["c"], Dd["star"], Dd["n"]
    rng = np.random.default_rng(seed)
    pool = EC.orbit_pool_alpha(nz.NPOOL, np.random.default_rng([seed, 1]), float(alpha))
    todo = np.arange(n)
    vt_o, ang_o = np.full(n, np.nan), np.full(n, np.nan)
    ft = np.asarray(fts, float)[Dd["terc"]]
    for it in range(max_it):
        m = len(todo)
        cs, ss = take(c, todo), take(star, todo)
        oi = SX.draw_orbits_x(pool, cs["sep_kAU"], rng)
        z1, z2, zv = rng.standard_normal((m, 3)), rng.standard_normal((m, 3)), rng.standard_normal((m, 3))
        flag = rng.random(m) < ft[todo]
        cx = rng.standard_normal((m, 2)) * (vc * flag)[:, None]
        vr = np.where(Dd["has_rv"][todo], Dd["vr"][todo], CM.systemic_draw(cs["l_gal"], cs["b_gal"], cs["d_pc"], zv)[2])
        bo = k * (1.0 + A * (np.asarray(gamma_of(combo, cs, pool, oi), float) - 1.0)) if combo else np.full(m, k)
        o = SX.mock_x(cs, ss, Dd["L1"][todo], Dd["L2"][todo], oi, pool, z1, z2, boost=bo, add=(cx[:, 0], cx[:, 1]),
                      persp=(ss["pmra1"], ss["pmdec1"], vr))
        ok = SX.cut_ok(o, ss) & (o["vt"] < wbp.VTCAP)
        vt_o[todo[ok]] = o["vt"][ok]
        ang_o[todo[ok]] = EC.fold(cs["pa_deg"][ok], o["dE"][ok], o["dN"][ok])
        todo = todo[~ok]
        if len(todo) == 0:
            break
    good = np.isfinite(vt_o)
    return cell_of(Dd["blk"][good], vt_o[good], ang_o[good]), int((~good).sum())


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build()
    elif sys.argv[1] == "grid":
        grid(sys.argv[2])
