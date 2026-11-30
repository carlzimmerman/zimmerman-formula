#!/usr/bin/env python3
"""RKB1 (CRITERIA.md, sha256 e13551073c..., sections 2, 3, 5, 6): a COPY of RGK1's rgk1_one1.py. Changes, and only these:
  --kernel L0 | A1 | L1 | L2 | L3   table size and neighbour-node spacing (section 2; L0 = RGK1's frozen 240 x 321, twin T1;
                                    A1 = 480 x 641; L1 960 x 1281; L2 1920 x 2561; L3 960 x 1281 on finer nodes)
  --stage kan                       KA-N only, both footings, layout A_c at PD1's share; no neighbour sum, fit or gate
  --stage grade --foot F --cfgs a,b[,..] [--share X]   graded configurations on one footing (Ec3_ownonly, ONE1_layout, A_c,
                                    A_m, A_p); with --share the layout file rkb1_layout_X<X>.npz and ONE1's lam_grid(X)
Outputs rkb1_one1_<kernel>_kan.json / .out, rkb1_one1_<kernel>_<foot>[_X<X>].json / .out (checkpointed, SIGTERM-safe).
Words are applied by rkb1_words.py. Adopts nothing. kappa = 1/2 and 5.41 FITTED. RGK1's docstring follows.
RGK1 row 13 (criteria 9d568f2392, section 3): ONE1's KiDS host-free chain with the adopted layout on every lens AND every
catalogued neighbour. Pattern of XJ1's xj1_lens3.py: SRH1's srh1_lens.py is executed read-only up to its "runs, checkpointed"
marker (that executes ONE1's one1_kids.py up to its "primary" marker: data side, estimator, fit, jackknife, masks, ONE1's
known answers KA2, KA3, KA4, KA6, KA7). New here, and only this:
  - the lens's own table from rgk1_layout.npz (XJ1's profile_E parameters at XJ1's grid nodes; rgk1_layout_eval.pieces/M3);
  - the neighbours' kernel: ONE1's annulus kernel H(rho, delta) (Qfun / build_H / H_eval, copied) for a unit-mass halo whose
    cold part is the layout's projected profile with its edge at r_ta, tabulated at nodes in (log M, z) and interpolated
    linearly in both at fixed rho / r_e; ONE1's tiered pair scan copied; neighbour mass k M_b,j as in ONE1; five shuffles.
Configurations per footing: ONE1_layout (KA-O1: ONE1's halo for lens and neighbours through this kernel), Ec3_ownonly
(KA-O2: layout A for the lens, ONE1's own neighbour function = XJ1's Ec3), A_c (graded), A_m / A_p (R_3 at M_b -/+0.2 dex).
  nice -n 19 python3 -I -B rgk1_one1.py            -> rgk1_one1.json / .out
  nice -n 19 python3 -I -B rgk1_one1.py --mutate   -> rgk1_one1_MUTATE.json / .out (reads the twin layout; must stop at KA-L1)
Checkpoint: rgk1_one1_partial.json (SIGTERM-safe; rerun resumes). Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math, time, io, contextlib, signal, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RGK1 = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule"); sys.path.insert(0, RGK1); import rgk1_layout_eval as E
def arg(k, d=None): return sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d
KERN = arg("--kernel"); STAGE = arg("--stage"); FT1 = arg("--foot"); CFGS = (arg("--cfgs") or "").split(","); SHARE = arg("--share")
RUNG = {"L0": (240, 321, 0.25, 0.2), "A1": (480, 641, 0.25, 0.2), "L1": (960, 1281, 0.25, 0.2), "L2": (1920, 2561, 0.25, 0.2), "L3": (960, 1281, 0.10, 0.1)}
assert KERN in RUNG and STAGE in ("kan", "grade")
MUT = False; TAG = ""; A1 = False
OTAG = (f"_{KERN}_kan" + (f"_{FT1}" if FT1 else "")) if STAGE == "kan" else f"_{KERN}_{FT1}" + (f"_X{float(SHARE):g}" if SHARE else "")
T0 = time.time(); CPU0 = time.process_time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def mem(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20
def tm(): return f"[{time.time() - T0:.0f} s, peak {mem():.0f} MB]"
FOOT = ("canonical", "alt")
RES = dict(lane="RKB1", row="13 KiDS host-free (ONE1), RGK1 chain copy", criteria="sha256 e13551073c", kernel=KERN, stage=STAGE, foot=FT1, share=SHARE, twin=MUT, note="Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
def finish(code=0):
    RES["runtime_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0; RES["peak_MB"] = mem()
    P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, peak {RES['peak_MB']:.0f} MB, one process.")
    P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
    json.dump(RES, open(os.path.join(HERE, f"rkb1_one1{OTAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"rkb1_one1{OTAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(code)

# ---------------- the layout file and KA-L1 / KA-L2 (the wrong twin must stop here)
LYF = os.path.join(HERE, f"rkb1_layout_X{float(SHARE):g}") if SHARE else os.path.join(RGK1, "rgk1_layout")
LY = np.load(LYF + ".npz")
LJ = json.load(open(LYF + ".json"))
P(f"RGK1 row 13{' (WRONG TWIN layout)' if MUT else ''}: layout file KA-L1 {LJ['KA']['KA-L1']}, KA-L2 {LJ['KA']['KA-L2']}")
RES["KA_layout"] = LJ["KA"]
if not LJ["KA_ok"]:
    P("A layout known answer fails: no label is printed."); RES["label"] = None; finish(0 if MUT else 1)

# ---------------- SRH1 prefix (which runs ONE1's prefix)
SRH = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history")
SRC = os.path.join(SRH, "srh1_lens.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S)
O = S["O"]
profile, dsig_prof, DINF_T, LMG, ZG, UT, own_S, nb_sums, fit, gate_of, MK, XP, table1 = (S[k] for k in (
    "profile", "dsig_prof", "DINF_T", "LMG", "ZG", "UT", "own_S", "nb_sums", "fit", "gate_of", "MK", "XP", "table"))
assert np.allclose(LMG, LY["LMG"]) and np.allclose(ZG, LY["ZG"])
MK.extend([("KO1R", 1.6, "late"), ("KO1R", 1.6, "early")])          # ONE1's KO1R bracket masks (ONE1 built them)
G_, Msun, A0, A0C, n1 = O["G"], O["Msun"], O["A0"], O["A0C"], O["n1"]
typ1 = np.asarray(O["typ1"])
OKA = {k: bool(v["ok"]) for k, v in O["KA"].items()}
P(f"SRH1 / ONE1 prefix executed {tm()}. Host-free lenses at 1.0 R_h {n1:,}. ONE1's own known answers recomputed: {sum(OKA.values())} of {len(OKA)} pass")
RES["ONE1_KA"] = OKA
STORED = json.load(open(os.path.join(REPO, "fable52_push", "ONE1_counted_once", "one1_kids.json")))
XJS = json.load(open(os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface", "xj1_lens3.json")))["cfg"]

# ---------------- own-lens tables from the layout file
VIX = {"c": 0, "m": 1, "p": 2}
def table_A(a, v):
    T = np.empty((len(LMG), len(ZG), len(UT)))
    for i in range(len(LMG)):
        for j in range(len(ZG)):
            p = E.node_params(LY, a, VIX[v], i, j); T[i, j] = dsig_prof(UT, E.pieces(p), (lambda x, p=p: E.M3(p, x))) / DINF_T
    return T

# ---------------- the generalised neighbour kernel (ONE1's Qfun / build_H / H_eval, copied with the table size as a parameter)
Qfun = O["Qfun"]; ND_G, NW_G, DLM_N, DZ_N = RUNG[KERN]
XI, WXI = np.polynomial.legendre.leggauss(64)
def sigma_gen(pcs, xe, X, n_log=2000, n_lin=6000):
    """projected cold surface density of a layout in units of its edge xe (r_M units); cumulative projected mass; unit mass."""
    s_rm = np.unique(np.concatenate([np.geomspace(1e-6 * xe, 0.05 * xe, n_log), np.linspace(0.05 * xe, xe, n_lin)]))
    Sg = np.zeros(len(s_rm))
    for a_, b_, fn in pcs:
        lo = np.maximum(s_rm, a_); act = b_ > lo
        if not act.any(): continue
        ss = s_rm[act]; ta = np.arccosh(np.maximum(lo[act] / ss, 1.0)); tb = np.arccosh(np.maximum(b_ / ss, 1.0))
        t = ta[:, None] + (tb - ta)[:, None] * (XI[None, :] + 1) / 2; w = (tb - ta)[:, None] * WXI[None, :] / 2
        Sg[act] += (fn(ss[:, None] * np.cosh(t)) / np.cosh(t) * w).sum(1) / (2 * math.pi * ss)
    s = np.concatenate([[0.0], s_rm / xe]); Sx = np.concatenate([[Sg[0]], Sg * xe * xe])
    dM = 2 * math.pi * s * Sx; Mc = np.concatenate([[0.0], np.cumsum(0.5 * (dM[1:] + dM[:-1]) * np.diff(s))]); tot = Mc[-1]
    return s, Sx / tot, Mc / tot, tot / X
def build_H_gen(s, Sx, Mc, nd=ND_G, NW=NW_G):
    w = np.linspace(0.0, 1.0, NW); DG = np.geomspace(1e-4, 300.0, nd)
    HL = np.zeros((nd, NW)); HU = np.zeros((nd, NW)); CC = np.zeros(nd)
    for i, dl in enumerate(DG):
        lo = max(0.0, dl - 1.0); rl = lo + w * (dl - lo); ru = dl + w
        rho = np.concatenate([rl, ru[1:]]); q = Qfun(rho, np.full(rho.size, dl), s, Sx, Mc)
        with np.errstate(divide="ignore", invalid="ignore"):
            integ = np.where(rho > 0, q / rho, 0.0)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(rho))])
        H = 2 * cum - q; HL[i] = H[:NW]; HU[i] = H[NW - 1:] - 2 * np.log1p(ru); CC[i] = H[-1] - 2 * math.log(dl + 1) + 1
    return HL.astype(np.float32), HU.astype(np.float32), CC, np.log(DG)
def H_gen(rho, dl, nd_, TB):
    """full H of the unit-mass halo (baryon point fb + cold part) for node indices nd_ (vectorised over all three)."""
    fb, HL, HU, CC, LD = TB["fb"], TB["HL"], TB["HU"], TB["CC"], TB["LD"]; NW = HL.shape[2]; dl = np.maximum(dl, 1e-12)
    Hpm = np.where(rho > dl, 2 * np.log(np.maximum(rho, 1e-300) / dl) - 1.0, 0.0)
    ld = np.clip(np.log(dl), LD[0], LD[-1]); fi = (ld - LD[0]) / (LD[1] - LD[0])
    i = np.clip(np.floor(fi).astype(np.int64), 0, len(LD) - 2); a = fi - i
    lo = np.maximum(0.0, dl - 1.0); above = rho >= dl + 1.0; below = rho <= lo; upper = (rho >= dl) & ~above
    with np.errstate(divide="ignore", invalid="ignore"):
        wl = np.clip(np.where(dl > lo, (rho - lo) / (dl - lo), 0.0), 0.0, 1.0)
    wu = np.clip(rho - dl, 0.0, 1.0)
    ww = np.where(upper, wu, wl) * (NW - 1); j = np.clip(np.floor(ww).astype(np.int64), 0, NW - 2); b = ww - j
    def row(ii):
        hl = (1 - b) * HL[nd_, ii, j] + b * HL[nd_, ii, j + 1]; hu = (1 - b) * HU[nd_, ii, j] + b * HU[nd_, ii, j + 1]
        return np.where(upper, hu, hl)
    hmid = (1 - a) * row(i) + a * row(i + 1) + np.where(upper, 2 * np.log1p(np.maximum(rho, 0.0)), 0.0)
    cc = (1 - a) * CC[nd_, i] + a * CC[nd_, i + 1]
    Hph = np.where(above, cc + 2 * np.log(np.maximum(rho, 1e-300)) - 1.0, np.where(below & (dl >= 1.0), 0.0, hmid))
    return fb * Hpm + (1 - fb) * Hph
NM = np.round(np.arange(7.0, 13.0001, DLM_N), 4); NZ = np.round(np.arange(0.0, 0.8001, DZ_N), 4)
def node_tables(a, v, X):
    """kernel tables at the neighbour nodes (log M in NM, z in NZ), node n = im * len(NZ) + iz; xe = r_ta / r_M of the node."""
    HLs, HUs, CCs, XE, NRM = [], [], [], [], []
    for lm in NM:
        for z in NZ:
            i = int(np.argmin(np.abs(LMG - lm))); j = int(np.argmin(np.abs(ZG - z))); assert abs(LMG[i] - lm) < 1e-9 and abs(ZG[j] - z) < 1e-9
            p = E.node_params(LY, a, VIX[v], i, j); s, Sx, Mc, nrm = sigma_gen(E.pieces(p), p["xta"], p["X"])
            HL, HU, CC, LD = build_H_gen(s, Sx, Mc); HLs.append(HL); HUs.append(HU); CCs.append(CC); XE.append(p["xta"]); NRM.append(nrm)
    return dict(HL=np.stack(HLs), HU=np.stack(HUs), CC=np.stack(CCs), LD=LD, XE=np.array(XE).reshape(len(NM), len(NZ)), fb=1.0 / (1 + X),
                NM=NM, NZ=NZ, norm=np.array(NRM))
def one1_tables(X):
    """ONE1's counted-once halo as one node (self-similar): edge x_t."""
    xt = math.sqrt(X * (X + 1)); s, Sx, Mc, nrm = sigma_gen([(0.0, xt, E.dMph)], xt, X); HL, HU, CC, LD = build_H_gen(s, Sx, Mc)
    return dict(HL=HL[None], HU=HU[None], CC=CC[None], LD=LD, XE=np.array([[xt]]), fb=1.0 / (1 + X), NM=np.array([10.0]), NZ=np.array([0.0]), norm=np.array([nrm]))
def node_corners(TB, lm, z):
    NMg, NZg = TB["NM"], TB["NZ"]; out = []
    if len(NMg) == 1: return [(np.zeros(len(lm), np.int64), np.ones(len(lm)), np.full(len(lm), TB["XE"][0, 0]))]
    fi = np.clip((lm - NMg[0]) / (NMg[1] - NMg[0]), 0, len(NMg) - 1 - 1e-9); im = np.floor(fi).astype(np.int64); aa = fi - im
    fj = np.clip((z - NZg[0]) / (NZg[1] - NZg[0]), 0, len(NZg) - 1 - 1e-9); iz = np.floor(fj).astype(np.int64); bb = fj - iz
    for di, wi in ((0, 1 - aa), (1, aa)):
        for dj, wj in ((0, 1 - bb), (1, bb)):
            n = (im + di) * len(NZg) + (iz + dj); out.append((n, wi * wj, TB["XE"][im + di, iz + dj]))
    return out
# neighbour redshifts from ONE1's comoving distances (its own DC)
_zz = np.linspace(0.0, 0.85, 8001); _ch = O["DC"](_zz); zN = np.interp(O["chiN"], _ch, _zz)
lmN = np.log10(O["mN"] / Msun); sqGm = np.sqrt(G_ * O["mN"] / A0C)
TIERS, xN, chiN, mN = O["TREES"], O["xN"], O["chiN"], O["mN"]
RH1, DAl1, chil1, R1e, R2e, OKC1 = O["RH1"], O["DAl1"], O["chil1"], O["R1e"], O["R2e"], O["OKC1"]
def scan_gen(Lx, Lself, ft, X, lams, TB, CH=400):
    """ONE1's scan (mode ext) with each neighbour's unit-mass halo from the node tables TB; per-unit-k term (n_lam, n1, 10)."""
    out = np.zeros((len(lams), n1, 10)); npair = 0; lmax = max(lams)
    lk = {il: math.log10(lam * lam * A0[ft] / A0C) for il, lam in enumerate(lams)}            # k = lambda^2 a0 / a0_canonical
    cmax = node_corners(TB, lmN + lk[len(lams) - 1 if lams[-1] == lmax else int(np.argmax(lams))], zN)
    re_max = lmax * sqGm * np.max(np.stack([c[2] for c in cmax]), axis=0) * 1.0001
    for (ii, tree) in TIERS:
        if tree is None: continue
        rext = float(re_max[ii].max())
        for i0 in range(0, n1, CH):
            i1 = min(i0 + CH, n1); th = (RH1[i0:i1] + rext) / DAl1[i0:i1]
            lists = tree.query_ball_point(Lx[i0:i1], r=2 * np.sin(np.minimum(th, math.pi) / 2))
            c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists)); tot = int(c.sum())
            if tot == 0: continue
            li = i0 + np.repeat(np.arange(len(c)), c); j = ii[np.fromiter((jj for x in lists for jj in x), dtype=np.int64, count=tot)]
            keep = (j != Lself[li]) & (np.abs(chiN[j] - chil1[li]) < 230.0); li, j = li[keep], j[keep]
            d = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[j] - Lx[li], axis=1) / 2, 1.0)) * DAl1[li]
            keep = d < (RH1[li] + re_max[j]); li, j, d = li[keep], j[keep], d[keep]; npair += len(j)
            if len(j) == 0: continue
            pref = 4 * G_ * (1 + X) * mN[j] / math.pi
            for il, lam in enumerate(lams):
                cor = node_corners(TB, lmN[j] + lk[il], zN[j])
                for cb in range(10):
                    r1, r2, okc = R1e[li, cb], R2e[li, cb], OKC1[li, cb]; K = np.zeros(len(j))
                    for (nd_, wc, xe) in cor:
                        rt = lam * xe * sqGm[j]; act = okc & (d < r2 + rt) & (wc > 0)
                        if not act.any(): continue
                        a_ = np.where(act)[0]; inside = r1[a_] > d[a_] + rt[a_]
                        K[a_[inside]] += wc[a_[inside]] * 2 * np.log(r2[a_[inside]] / r1[a_[inside]])
                        g_ = a_[~inside]
                        if len(g_):
                            K[g_] += wc[g_] * (H_gen(r2[g_] / rt[g_], d[g_] / rt[g_], nd_[g_], TB) - H_gen(r1[g_] / rt[g_], d[g_] / rt[g_], nd_[g_], TB))
                    val = np.where(okc, pref * K / (r2 ** 2 - r1 ** 2), 0.0)
                    out[il, :, cb] += np.bincount(li, weights=val, minlength=n1)
    return out, npair
XL1, SELF1, PERMS = O["XL1"], O["SELF1"], O["PERMS"]
def neighbours_gen(ft, X, lams, TB):
    t0 = time.time(); Tr, npr = scan_gen(XL1, SELF1, ft, X, lams, TB); Ssum = np.zeros_like(Tr)
    for p in PERMS:
        t_, _ = scan_gen(XL1[p], SELF1[p], ft, X, lams, TB); Ssum += t_
    P(f"   neighbour scan ({len(lams)} lambda, {TB['HL'].shape[0]} node tables): {npr:,} pairs, real + 5 shuffles {time.time() - t0:.0f} s")
    return Tr - Ssum / len(PERMS), npr

# ---------------- gates
def gate_tie(rn, tie):
    """ONE1's frozen gate (SRH1's gate_of, copied) on the masks of the tie rule 'KO1' or 'KO1R'."""
    ks = [(tie, 1.6, s) for s in ("all", "late", "early")]
    if any(rn.get(k) is None for k in ks): return dict(status="NOT EVALUABLE", lines={}, failing=["no k crossing"])
    g = {}
    for k in ks:
        q = rn[k]; g[f"G-K1 {k[2]}"] = dict(diff=q["diff"], sigma=q["s_diff"], z=q["z"], ok=bool(abs(q["diff"]) <= 2 * q["s_diff"]))
    qa = rn[ks[0]]; g["G-K2 all profile"] = dict(chi2=qa["chi2"], line=9.49, ok=bool(qa["chi2"] <= 9.49))
    qe, ql = rn[ks[2]], rn[ks[1]]; dd = qe["diff"] - ql["diff"]; sd = O["jk"](qe["diff_l"] - ql["diff_l"])
    g["G-K3 type difference"] = dict(diff=dd, sigma=sd, z=dd / sd, ok=bool(abs(dd) <= 2 * sd))
    return dict(status="PASS" if all(v["ok"] for v in g.values()) else "FAIL", lines=g, failing=[k for k, v in g.items() if not v["ok"]])
def k1_bracket(ft, T, net, lams):
    """ONE1's k = 1 bracket: catalogued masses, neighbours at k = 1, data-only sigma; the three G-K1 lines."""
    out = {}; lam1 = math.sqrt(A0C / A0[ft]); C1 = O["WW1"] * S["cells_S"](ft, 1.0, T)
    for sub in ("all", "late", "early"):
        mk = ("KO1", 1.6, sub); m = O["MASKS"][mk]; S1 = O["psum"](C1, m)
        cs = CubicSpline(np.log(lams), np.stack([O["psum"](O["WW1"] * net[il], m) for il in range(len(lams))]), axis=0)
        a2 = O["amps"](mk, ft, S1 + cs(math.log(lam1))); d = O["DAT"][(mk, ft)]
        Rm = a2["out"] / a2["in_"]; Rd = d["out"] / d["in_"]; sd = O["jk"](d["out_l"] / d["in_l"])
        out[sub] = dict(Rs_model=float(Rm), Rs_data=float(Rd), s_data=float(sd), z=float((Rd - Rm) / sd))
    out["status"] = "PASS" if all(abs(out[s]["z"]) <= 2 for s in ("all", "late", "early")) else "FAIL"
    return out
def slim(q): return None if q is None else {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in q.items() if k not in ("diff_l", "k_l")}
def grade(ft, T, net, lams, kval_net=None):
    OS = own_S(ft, T); SNB, kval = nb_sums(ft, net, lams)
    rn = {mk: fit(mk, ft, OS[mk] + SNB[mk], kvalid=kval) for mk in MK}
    g = gate_of(rn); gR = gate_tie(rn, "KO1R"); k1 = k1_bracket(ft, T, net, lams)
    L_ = g["lines"]
    row = dict(gate=g, gate_KO1R=gR, k1=k1, status=g["status"], failing=g["failing"],
               z=[L_["G-K1 all"]["z"], L_["G-K1 late"]["z"], L_["G-K1 early"]["z"], L_["G-K3 type difference"]["z"]] if L_ else None,
               chi2=L_["G-K2 all profile"]["chi2"] if L_ else None, Rs_model={s: rn[("KO1", 1.6, s)]["Rs_model"] for s in ("all", "late", "early") if rn[("KO1", 1.6, s)]},
               Rs_data={s: rn[("KO1", 1.6, s)]["Rs_data"] for s in ("all", "late", "early") if rn[("KO1", 1.6, s)]},
               k_fit={s: rn[("KO1", 1.6, s)]["k"] for s in ("all", "late", "early") if rn[("KO1", 1.6, s)]}, nb={"|".join(map(str, mk)): slim(rn[mk]) for mk in MK})
    return row
def line(ft, name, r):
    z = r["z"]; k1 = r["k1"]; gR = r["gate_KO1R"]
    return (f"[{ft}] {name:12s} gate {r['status']} {r['failing']}: z all / late / early {z[0]:+.4f} / {z[1]:+.4f} / {z[2]:+.4f}, chi2 {r['chi2']:.4f}, type diff z {z[3]:+.4f}; "
            f"model R_s {' / '.join(f'{v:.4f}' for v in r['Rs_model'].values())}; k {' / '.join(f'{v:.3f}' for v in r['k_fit'].values())} | KO1R {gR['status']} {gR['failing']} | "
            f"k = 1: {k1['status']} (z {k1['all']['z']:+.2f} / {k1['late']['z']:+.2f} / {k1['early']['z']:+.2f})  {tm()}")

# ---------------- KA-N: node-interpolated kernel against a direct evaluation with the exact layout (300 configurations)
def H_direct(rho, dl, s, Sx, Mc, fb):
    Hpm = 2 * math.log(rho / dl) - 1.0 if rho > dl else 0.0
    lo = max(0.0, dl - 1.0)
    if rho <= lo: Hph = 0.0 if dl >= 1.0 else None
    else: Hph = None
    if Hph is None:
        g = np.unique(np.concatenate([np.linspace(lo, min(rho, dl + 1.0), 6001), np.geomspace(max(dl + 1.0, 1e-9), max(rho, dl + 1.0), 400) if rho > dl + 1.0 else []]))
        g = g[g <= rho]; q = Qfun(g, np.full(g.size, dl), s, Sx, Mc)
        with np.errstate(divide="ignore", invalid="ignore"):
            integ = np.where(g > 0, q / g, 0.0)
        Hph = 2 * float(np.sum(0.5 * (integ[1:] + integ[:-1]) * np.diff(g))) - float(q[-1])
    return fb * Hpm + (1 - fb) * Hph
def ka_n(ft, a, X, TB):
    rng = np.random.default_rng(52 + a); vals = []
    for n in range(300):
        p = {k: float(LY[f"KAN_{k}"][a, n]) for k in E.KEYS}; lm, z = float(LY["KAN_lm"][n]), float(LY["KAN_z"][n])
        rM = math.sqrt(G_ * 10 ** lm * Msun / A0[ft]); re_x = p["xta"] * rM
        li = int(rng.integers(n1)); cbs = np.where(OKC1[li])[0]; cb = int(rng.choice(cbs)); r1, r2 = float(R1e[li, cb]), float(R2e[li, cb])
        d = math.exp(rng.uniform(math.log(0.02 * re_x), math.log(r2 + re_x)))
        s, Sx, Mc, _ = sigma_gen(E.pieces(p), p["xta"], p["X"])
        direct = H_direct(r2 / re_x, d / re_x, s, Sx, Mc, 1 / (1 + X)) - H_direct(r1 / re_x, d / re_x, s, Sx, Mc, 1 / (1 + X))
        tab = 0.0
        for (nd_, wc, xe) in node_corners(TB, np.array([lm]), np.array([z])):
            if wc[0] <= 0: continue
            rt = xe[0] * rM
            if r1 > d + rt: kk = 2 * math.log(r2 / r1)
            elif d >= r2 + rt: kk = 0.0
            else: kk = float(H_gen(np.array([r2 / rt]), np.array([d / rt]), nd_, TB)[0] - H_gen(np.array([r1 / rt]), np.array([d / rt]), nd_, TB)[0])
            tab += wc[0] * kk
        vals.append((tab, direct))
    v = np.array(vals); mx = float(np.max(np.abs(v[:, 1]))); bad = int((np.abs(v[:, 0] - v[:, 1]) > 1e-3 * np.abs(v[:, 1]) + 1e-4 * mx).sum())
    bad2 = int((np.abs(v[:, 0] - v[:, 1]) > 1e-2 * np.abs(v[:, 1]) + 3e-3 * mx).sum())             # A1: KO2's KA-2b line, reported beside the frozen one
    return dict(n_outside=bad, max_dev_over_max=float(np.max(np.abs(v[:, 0] - v[:, 1])) / mx), ok=bool(bad == 0), n_outside_KO2_line=bad2, ok_KO2_line=bool(bad2 == 0))

# ---------------- runs, checkpointed (RKB1)
PART = os.path.join(HERE, f"rkb1_one1{OTAG}_partial.json")
R = json.load(open(PART)) if os.path.exists(PART) else dict(cfg={}, KA={})
def save(): json.dump(R, open(PART, "w"), default=float)
def on_term(sig, frm):
    save(); print("SIGTERM: checkpoint written; rerun to resume", flush=True); sys.exit(143)
signal.signal(signal.SIGTERM, on_term)
XB = float(SHARE) if SHARE else None
if STAGE == "kan":
    for a, ft in enumerate(FOOT):
        if FT1 and ft != FT1: continue                                  # A3: one footing per process
        if ft not in R["KA"]:
            X = XP[ft]; t0 = time.time(); TB = node_tables(a, "c", X)
            R["KA"][ft] = dict(KA_N=ka_n(ft, a, X, TB), n_nodes=int(TB["HL"].shape[0]), table=list(TB["HL"].shape[1:]), build_s=time.time() - t0); save(); del TB
        kn = R["KA"][ft]["KA_N"]
        P(f"KA-N [{KERN}] [{ft}] tables {R['KA'][ft]['table']} x {R['KA'][ft]['n_nodes']} nodes: {kn['n_outside']} of 300 outside the frozen line, max |dev| {kn['max_dev_over_max']:.2e} of max -> {'PASS' if kn['ok'] else 'FAIL'}; "
          f"KO2's line: {kn['n_outside_KO2_line']} outside -> {'PASS' if kn['ok_KO2_line'] else 'FAIL'}  {tm()}")
    RES["KA_N"] = R["KA"]; RES["pass_both"] = all(R["KA"][ft]["KA_N"]["ok"] for ft in FOOT if ft in R["KA"])
    P(f"KA-N [{KERN}] both footings at the frozen line: {'PASS' if RES['pass_both'] else 'FAIL'}"); finish(0)
a = FOOT.index(FT1); ft = FT1
X = XB if XB is not None else XP[ft]; lams = O["lam_grid"](X, extra=[1.0, math.sqrt(A0C / A0["alt"])]); lams9 = sorted(set([0.65] + list(map(float, lams)) + [2.57]))
P(f"[{ft}] kernel {KERN} ({ND_G} x {NW_G}, nodes {DLM_N} / {DZ_N}); X {X:.4f}{' (share bracket)' if XB else ''}; lambda grid {np.round(lams9, 3).tolist()}  {tm()}")
for cfg in CFGS:
    key = f"{ft}|{cfg}"
    if key in R["cfg"]: continue
    if cfg == "Ec3_ownonly":
        assert XB is None
        with contextlib.redirect_stdout(io.StringIO()):
            Tr, Ts, npr = O["neighbours"](X, lams9, O["Htab_of"](X))
        net1 = Tr - Ts[2]; del Tr, Ts
        r = grade(ft, table_A(a, "c"), net1, lams9); st = XJS[f"{ft}|Ec3"]
        dv = max(max(abs(x - y) for x, y in zip(r["z"], st["z"])), abs(r["chi2"] - st["chi2"]))
        r.update(XJ1_stored=dict(z=st["z"], chi2=st["chi2"]), max_abs_dev=dv, ka_ok=bool(dv <= 1e-6), pairs=npr); del net1
    elif cfg == "ONE1_layout":
        assert XB is None
        TB = one1_tables(X); net, npr = neighbours_gen(ft, X, lams9, TB)
        T1, _ = table1(ft, math.inf, "ONE1"); r = grade(ft, T1, net, lams9)
        stp = STORED["readings"]["primary"]
        dR = max(abs(r["Rs_model"][s] - stp[f"{ft}|KO1|1.6|{s}"]["nb"]["Rs_model"]) for s in ("all", "late", "early"))
        dz = max(abs(x - stp[f"{ft}|KO1|1.6|{s}"]["nb"]["z"]) for x, s in zip(r["z"][:3], ("all", "late", "early")))
        r.update(norm=float(TB["norm"][0]), dRs=dR, dz=dz, stored_status=STORED["gate"][ft]["status"],
                 ka_ok=bool(dR <= 0.005 and dz <= 0.05 and r["status"] == STORED["gate"][ft]["status"]), pairs=npr); del net, TB, T1
    else:
        v = cfg.split("_")[1]
        TB = node_tables(a, v, X); P(f"   [{ft}] {cfg}: {TB['HL'].shape[0]} node tables, normalisation {TB['norm'].min():.5f} to {TB['norm'].max():.5f}  {tm()}")
        kn = ka_n(ft, a, X, TB) if v == "c" else None                        # KA-N before the neighbour sum
        if kn: P(f"   KA-N [{ft}] {cfg}: {kn['n_outside']} outside the frozen line, max {kn['max_dev_over_max']:.2e} of max; KO2's line {kn['n_outside_KO2_line']} outside  {tm()}")
        net, npr = neighbours_gen(ft, X, lams9, TB)
        r = grade(ft, table_A(a, v), net, lams9); r.update(pairs=npr, KA_N=kn, norm_range=[float(TB["norm"].min()), float(TB["norm"].max())]); del net, TB
    R["cfg"][key] = r; save()
    P(line(ft, cfg, r) + (f"  | KA ok {r.get('ka_ok')}" if "ka_ok" in r else ""))
RES["cfg"] = R["cfg"]; RES["ONE1_KA"] = OKA; RES["X"] = X; RES["lams9"] = lams9
P(f"ONE1's own known answers: {sum(OKA.values())} of {len(OKA)} pass")
finish(0)
