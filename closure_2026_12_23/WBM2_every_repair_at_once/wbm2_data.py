#!/usr/bin/env python3
"""WBM2, the pairs (rules: FROZEN_CRITERIA.md, aec292be05).  OUT is a folder outside the repository.
  python3 -B wbm2_data.py trials OUT U|R      the last cut again: error of the scaled speed from 8 x 1,000 trials -> OUT/trials_U.npz
  python3 -B wbm2_data.py build OUT           near, far and close pairs with every repair (and without single ones) -> OUT/pairs.npz; K1
No middle speed and no gamma of the repaired pairs is printed here. Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, os
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in ("closure_2026_12_23/WBJ1_two_samples_ordinary_causes", "prep_2026/gaia_dr4_prep", "prep_2026/gaia_dr4_prep/catalog_builder", "prep_2026/gaia_dr4_prep/dr4_ready_1"):
    sys.path.insert(0, os.path.join(ROOT, p))
import wbj1 as W  # noqa: E402
import build_catalog as B, cones_cut13  # noqa: E402
wbp, H, K = W.wbp, W.H, 4.74047
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"); SH = W.SH
SETUP = {"U": (os.path.join(REL, "candidates_dr4.csv"), os.path.join(REL, "neighbours_manifest_dr4.json")), "R": (os.path.join(SH, "candidates_cs1_shell.csv"), os.path.join(SH, "neighbours_manifest_cs1_shell.json"))}
REGN = {"U": 7416, "R": 13111}; NSET, NTRIAL = 8, 1000
CLOSE = {"cU": os.path.join(W.W, "dr4_extract_bulk/sx1/sx1_sample_U.csv"), "cR": os.path.join(ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv")}
FIELDS = ("ra", "dec", "parallax", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error")
JOB = {}


def stars(sample, i1, i2, fields=FIELDS):
    S = np.load(os.path.join(W.EXT[sample], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); st = {}; k = {}
    for n, i in (("1", i1), ("2", i2)):
        k[n] = o[np.searchsorted(sid[o], i)]; assert np.all(sid[k[n]] == i); st["source_id" + n] = np.asarray(i)
    for f in fields:
        a = S[f]
        for n in "12":
            st[f + n] = a[k[n]].astype(float)
    return st


def one_set(j):
    return B.vt_error_mc(JOB["S"], JOB["a"], JOB["b"], JOB["th"], JOB["corr"], n_trials=JOB["n"][j], seed=B.SEED + j)


def trials(out, s):
    S = dict(np.load(os.path.join(W.EXT[s], "stage_A.npz"))); F = dict(np.load(os.path.join(ROOT, json.load(open(os.path.join(REL, "G8_primary_build.json")))["stage_F_dir"] if s == "U" else os.path.join(SH, "stage_F"), "stage_F.npz")))
    sid = S["source_id"]; fa, fb = sid[F["a"]], sid[F["b"]]; cand, man = SETUP[s]; want = {(int(r["source_id1"]), int(r["source_id2"])) for r in csv.DictReader(open(cand))}
    ci = np.array([i for i, x in enumerate(zip(fa.tolist(), fb.tolist())) if x in want]); assert len(ci) == len(want); m = json.load(open(man))[0]
    cones = cones_cut13.ConeTable.from_files([(os.path.join(ROOT, m["neighbours"]), os.path.join(ROOT, m["pairs"]))]); fl, _ = cones.flags(S, F["a"][ci], F["b"][ci], mode="literal", missing="error"); ix = ci[~fl]
    a, b, th = F["a"][ix], F["b"][ix], F["th"][ix]; av = np.load(os.path.join(W.EXT[s], "AV_sfd98.npz"))["av"]; av = (av[a] < .5) & (av[b] < .5)          # applied after the trials, as the builder does: the random numbers run over all candidates
    p1, p2 = S["parallax"][a], S["parallax"][b]; D = 500 / p1 + 500 / p2; sep = 1000 / p1 * th; Mt = sum(wbp.mass_of_MG(S["phot_g_mean_mag"][x] - 5 * np.log10(D / 10)) for x in (a, b))
    vt = K * np.hypot(S["pmra"][a] - S["pmra"][b], S["pmdec"][a] - S["pmdec"][b]) * D / np.sqrt(H.G * Mt * H.MSUN / (sep * 1.495978707e11))
    ids = np.unique(np.r_[a, b]); pos = np.zeros(len(sid), int); pos[ids] = np.arange(len(ids)); small = {f: S[f][ids] for f in ("source_id", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag")}
    JOB.update(S=small, a=pos[a], b=pos[b], th=th, corr=dict(np.load(os.path.join(W.EXT[s], "stage_G_corr_primary.npz"))), n=[212] + [NTRIAL] * NSET); del S
    with mp.get_context("fork").Pool(5) as P:
        sg = np.array(P.map(one_set, range(NSET + 1), chunksize=1))
    lim = .1 * np.maximum(1, vt / 2); reg = av & (sg[0] <= lim); many = av & (np.sqrt((sg[1:] ** 2).mean(0)) <= lim)
    print(s, "candidates", len(a), " registered seed keeps", int(reg.sum()), "(registered:", REGN[s], ")  many trials keep", int(many.sum()), " in both", int((reg & many).sum()), " single sets of 1,000 keep", [int((av & (x <= lim)).sum()) for x in sg[1:]])
    np.savez(os.path.join(out, "trials_%s.npz" % s), i1=small["source_id"][pos[a]], i2=small["source_id"][pos[b]], reg=reg, many=many)


# ------------------------------------------------------------------ the pairs again from the star table
def frame(ra, de):
    ra, de = np.radians(ra), np.radians(de); c, s, cd, sd, z = np.cos(ra), np.sin(ra), np.cos(de), np.sin(de), 0 * ra
    return np.stack([cd * c, cd * s, sd], 1), np.stack([-s, c, z], 1), np.stack([-sd * c, -sd * s, cd], 1)


dot = lambda a, b: (a * b).sum(1)


def motion(st, D, vector=True):
    """relative motion of star 2 against star 1 along and across the line between them (mas/yr); separation (radians). vector: subtracted as
    vectors in space, minus what the pair's common space motion (mean motion and measured radial speed) gives two stars in different directions."""
    r1, E1, N1 = frame(st["ra1"], st["dec1"]); r2, E2, N2 = frame(st["ra2"], st["dec2"]); w = r2 - r1; ch = np.linalg.norm(w, axis=1); es = w / ch[:, None]; rm = r1 + r2; rm /= np.linalg.norm(rm, axis=1)[:, None]; et = np.cross(rm, es)
    m1 = st["pmra1"][:, None] * E1 + st["pmdec1"][:, None] * N1
    if not vector:                                                       # the builder's: plain differences of pmra and pmdec, read in star 1's frame
        d = (st["pmra2"] - st["pmra1"])[:, None] * E1 + (st["pmdec2"] - st["pmdec1"])[:, None] * N1; return dot(d, es), dot(d, et), np.hypot(st["pmra2"] - st["pmra1"], st["pmdec2"] - st["pmdec1"]), 2 * np.arcsin(ch / 2)
    m2 = st["pmra2"][:, None] * E2 + st["pmdec2"][:, None] * N2; g = {n: np.isfinite(st["radial_velocity" + n]) & np.isfinite(st["radial_velocity_error" + n]) for n in "12"}
    wt = {n: np.where(g[n], np.nan_to_num(st["radial_velocity_error" + n], nan=1.) ** -2., 0) for n in "12"}; W_ = wt["1"] + wt["2"]; rv = np.where(W_ > 0, sum(np.nan_to_num(st["radial_velocity" + n]) * wt[n] for n in "12") / np.maximum(W_, 1e-30), 0)
    mean = (m1 + m2) / 2; V = mean - dot(mean, rm)[:, None] * rm + (rv / (K * D / 1000))[:, None] * rm       # common space motion over distance, mas/yr
    d = m2 - m1 - ((V - dot(V, r2)[:, None] * r2) - (V - dot(V, r1)[:, None] * r1)); al, ac = dot(d, es), dot(d, et)
    return al, ac, np.hypot(al, ac), 2 * np.arcsin(ch / 2)


def second_mass(MG):
    """a second mass relation for main sequence stars (rounded table, G band), used in one row."""
    m = [2.75, 2.18, 1.86, 1.61, 1.33, 1.18, 1.08, 1.0, .94, .88, .82, .78, .70, .64, .59, .50, .44, .37, .30, .23, .18, .16, .12]
    return np.exp(np.interp(MG, [.2, 1.0, 1.8, 2.5, 3.4, 3.95, 4.35, 4.67, 5.05, 5.5, 5.95, 6.35, 7.0, 7.6, 8.1, 8.95, 9.55, 10.25, 11.0, 11.85, 12.8, 13.4, 14.5], np.log(m)))


def pairs(st, bias, vector=True, mass=None):
    mass = mass or wbp.mass_of_MG; q1, q2 = st["parallax1"] - bias["1"], st["parallax2"] - bias["2"]; D = 500 / q1 + 500 / q2; al, ac, mu, th = motion(st, D, vector); c = {"source_id1": st["source_id1"], "source_id2": st["source_id2"]}
    c["sep_kAU"], c["d_pc"], c["v_perp_kms"] = th * 206264.80624709636 / q1, D, K * mu * D / 1000
    for n in "12":
        c["M%s_msun" % n] = mass(st["phot_g_mean_mag" + n] - 5 * np.log10(D / 10))
    ra = np.radians(st["ra2"] - st["ra1"]); d1, d2 = np.radians(st["dec1"]), np.radians(st["dec2"]); c["pa_deg"] = np.degrees(np.arctan2(np.sin(ra) * np.cos(d2), np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(ra))) % 360
    a0, d0, l0 = np.radians(192.85948), np.radians(27.12825), np.radians(122.93192); a, d = np.radians(st["ra1"]), d1; sb = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0)
    c["b_gal"] = np.degrees(np.arcsin(sb)); c["l_gal"] = np.degrees(l0 - np.arctan2(np.cos(d) * np.sin(a - a0), np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0))) % 360; c["q"] = 2 * al ** 2 / np.maximum(al ** 2 + ac ** 2, 1e-30) - 1; c["R_chance"] = np.zeros(len(D)); return c


def colours(s, st):
    """a star without a colour gets the median colour of the 201 nearest in absolute magnitude (only the parallax correction uses it)."""
    k = 0
    for n in "12":
        mg = st["phot_g_mean_mag" + n] + 5 * np.log10(st["parallax" + n] / 100); g = np.isfinite(st["bp_rp" + n]); k += int((~g).sum())
        for i in np.flatnonzero(~g):
            j = np.argsort(np.where(g, abs(mg - mg[i]), np.inf))[:201]; st["bp_rp" + n][i] = np.median(st["bp_rp" + n][j])
    print(s, "stars without a colour:", k)


def build(out):
    cU, sU = W.load("U"); bi = {int(r["source_id"]): float(r["tentative_parallax_bias"]) for r in csv.DictReader(open(W.BIAS))}; bU = {n: np.array([bi[i] for i in cU["source_id" + n]]) for n in "12"}; Z = {}; F = {}
    for s in "UR":
        t = np.load(os.path.join(out, "trials_%s.npz" % s)); st = stars(s, t["i1"], t["i2"]); colours(s, st); pr = W.predicted(sU, bU, st, False); z0 = {n: np.zeros(len(t["i1"])) for n in "12"}
        bias = {n: np.array([bi.get(int(i), p) for i, p in zip(st["source_id" + n], pr[n])]) for n in "12"} if s == "U" else pr
        for name, keep, kw in (("main", "many", {}), ("reglist", "reg", {}), ("plain", "many", dict(vector=False)), ("noplx", "many", dict(b=z0)), ("mass2", "many", dict(mass=second_mass)), ("registered", "reg", dict(b=z0, vector=False))):
            m = t[keep]; b = kw.pop("b", bias); c = pairs({k: v[m] for k, v in st.items()}, {n: b[n][m] for n in "12"}, **kw)
            for k, v in c.items():
                Z["%s_%s|%s" % (s, name, k)] = v
            for n in "12":
                Z["%s_%s|bias%s" % (s, name, n)] = b[n][m]
            if name == "registered":
                o = {k: c[k] for k in W.COLS}; f = W.cli(o, os.path.join(out, "reg_%s.csv" % s)); F[s] = {x: f[x]["g"] for x in W.FOOTS}; print(s, "pairs", int(m.sum()), " K1, the registered command line on the registered list rebuilt from the star table:", F[s])
        print(s, "median corrections (mas)", [round(float(np.median(bias[n])), 4) for n in "12"], " stars with their own:", sum(int(i) in bi for i in np.r_[st["source_id1"], st["source_id2"]]))
    for s in CLOSE:
        r = [r for r in csv.DictReader(open(CLOSE[s])) if .3 < float(r["sep_kAU"]) < 2.0]; st = stars(s[1], *[np.array([int(x["source_id" + n]) for x in r]) for n in "12"])
        colours(s, st)
        b = W.predicted(sU, bU, st, False); c = pairs(st, b)
        for k, v in c.items():
            Z["%s_main|%s" % (s, k)] = v
        for n in "12":
            Z["%s_main|bias%s" % (s, n)] = b[n]
        print(s, "close pairs", len(r))
    np.savez(os.path.join(out, "pairs.npz"), **Z)
    want = {"U": (1.1375, 1.1575), "R": (1.0525, 1.0450)}; k1 = all(abs(F[s][f] - w) <= .0051 for s in want for f, w in zip(W.FOOTS, want[s])); print("K1", k1); json.dump(dict(K1=k1, registered=F), open(os.path.join(HERE, "wbm2_data.json"), "w"), indent=1)


if __name__ == "__main__":
    os.makedirs(sys.argv[2], exist_ok=True)
    trials(sys.argv[2], sys.argv[3]) if sys.argv[1] == "trials" else build(sys.argv[2])
