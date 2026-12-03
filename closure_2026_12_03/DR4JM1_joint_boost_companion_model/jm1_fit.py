#!/usr/bin/env python3
"""DR4JM1 fits (criteria FROZEN_CRITERIA.md, f9bd9def53).  POST HOC, information only, no weight for any registered label.

  data <combo>   : the data fit (f free per tercile; f equal; alpha split; grid check; corr(A, C); goodness of fit)
  cal <combo>    : 50 library count skies at each of the A = 0, A = 1 and A-free fits (LR and deviance calibration)
  power <foot>   : 100 library count skies at A = 1 (TP6) at the data's block totals x 1, x 2, x 5
  twins <foot>   : genuine conditioned mock skies (a)-(e) fitted with the library
  report         : words and tables -> jm1_results.json / jm1_results.out
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time, warnings
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(HERE, "lib")
OUT = os.path.join(HERE, "out")
NV, NA, NCELL_B, NBIN = 14, 6, 84, 12
NBLK = NBIN * 3
NCELL = NBLK * NCELL_B
KG = np.round(np.arange(0.99, 1.08001, 0.005), 4)          # D1 (was 0.98-1.10 step 0.01)
AG = np.round(np.arange(-1.0, 3.0001, 0.2), 4)
ALG = np.round(np.arange(1.0, 1.90001, 0.075), 4)          # D1 (was 0.8-2.0 step 0.15)
VCG = np.array([0.04, 0.06, 0.09, 0.13, 0.19, 0.28, 0.40, 0.60, 0.85, 1.2, 1.7, 2.4])   # D1 (was up to 0.60)
FG = np.round(np.arange(0.0, 0.70001, 0.0125), 5)          # D4 (was step 0.025)
FG_SKY = np.round(np.arange(0.0, 0.70001, 0.025), 4)       # D4: library-sky calibration and power keep step 0.025
UP = 4
CUR = {"AG": AG}


def ia0():
    return int(np.argmin(np.abs(CUR["AG"] - 0.0)))


def ia1():
    return int(np.argmin(np.abs(CUR["AG"] - 1.0)))
FOOTS = ("canonical", "alt")
TEMPL = {"canonical": ("TP6_canonical", "THAT_canonical", "G018t", "BL_canonical"), "alt": ("TP6_alt", "THAT_alt", "G018t", "BL_alt")}
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."
NCAL, NPOW, NCAL_D = 50, 100, 30

blk_of_cell = np.arange(NCELL) // NCELL_B
terc_of_cell = blk_of_cell % 3
grp_of_cell = terc_of_cell * 2 + ((blk_of_cell // 3) >= 5).astype(int)    # t*2 + (0 close, 1 wide)
vb_of_cell = (np.arange(NCELL) % NCELL_B) // NA
ab_of_cell = np.arange(NCELL) % NA
VEDGES = 0.1 * 60.0 ** (np.arange(NV + 1) / NV)


# ------------------------------------------------------------------ model and likelihood
_MC = {}


def model(combo, s="all"):
    key = (combo, s)
    if key not in _MC:
        if len(_MC) > 1:
            _MC.clear()
        z = np.load(os.path.join(LIB, f"model_{combo}{'' if s == 'all' else '_info'}.npz"))
        ag, M0, Mc = AG, z["M0_" + s].astype(np.float64), z["Mc_" + s].astype(np.float32)
        pm = os.path.join(LIB, f"model_{combo}_Amid.npz")
        if s == "all" and os.path.exists(pm):      # D2: A step 0.1 over [-0.6, 2.0]
            zm = np.load(pm)
            agm = zm["AG"]
            keep = (AG >= -0.6 - 1e-9) & (AG <= 2.0 + 1e-9)
            ag = np.concatenate([AG[keep], agm])
            o = np.argsort(ag)
            ag = np.round(ag[o], 4)
            M0 = np.concatenate([M0[:, keep], zm["M0_all"].astype(np.float64)], axis=1)[:, o]
            Mc = np.concatenate([Mc[:, keep], zm["Mc_all"].astype(np.float32)], axis=1)[:, o]
        _MC[key] = (M0, Mc, ag)
    M0, Mc, ag = _MC[key]
    CUR["AG"] = ag
    return M0, Mc


def counts_of(cells):
    return np.bincount(cells, minlength=NCELL).astype(float)


def lnL_tensor(M0, Mc, n, sl=None):
    """L[g6, k, A, alpha, vc, f]; g6 = tercile*2 + (close, wide).  Multinomial per block (models normalised per block)."""
    sl = sl or (slice(None),) * 4
    idx = np.flatnonzero(n > 0)
    Gm = np.zeros((len(idx), 6)); Gm[np.arange(len(idx)), grp_of_cell[idx]] = n[idx]
    m0 = M0[sl[0], sl[1], sl[2]][..., idx].astype(np.float32)
    kix = np.arange(Mc.shape[0])[sl[0]]
    nk, nA, nal, nv = len(kix), Mc.shape[1], Mc.shape[2], Mc.shape[3]
    L = np.zeros((6, nk, nA, nal, nv, len(FG)))
    for ik in range(nk):
        a0 = m0[ik][:, :, None, :]
        ac = Mc[kix[ik]][..., idx]
        for jf, f in enumerate(FG):
            P = (1.0 - f) * a0 + f * ac
            L[:, ik, :, :, :, jf] = np.moveaxis(np.log(np.maximum(P, 1e-9)) @ Gm, -1, 0)
    return L


def ups(arr, axis, grid, fac=UP, log=False):
    x = np.log(grid) if log else np.asarray(grid, float)
    xf = np.linspace(x[0], x[-1], (len(x) - 1) * fac + 1)
    cs = CubicSpline(x, arr, axis=axis)
    return cs(xf), (np.exp(xf) if log else xf)


def fmarg(Lt, fgrid=FG, mode="lse"):
    Lu, fu = ups(Lt, -1, fgrid)
    return logsumexp(Lu, axis=-1) if mode == "lse" else Lu.max(-1)


def quant(x, lp):
    p = np.exp(lp - lp.max()); p /= p.sum()
    cdf = np.cumsum(p) - 0.5 * p
    q = np.interp([0.16, 0.5, 0.84, 0.025, 0.975, 0.0015, 0.9985], cdf, x)
    return dict(q16=float(q[0]), med=float(q[1]), q84=float(q[2]), q025=float(q[3]), q975=float(q[4]), q0015=float(q[5]),
                q9985=float(q[6]), mean=float(np.sum(p * x)), sd=float(math.sqrt(max(np.sum(p * x * x) - np.sum(p * x) ** 2, 0))),
                p=p)


def edge_frac(x, p, step):
    return float(p[x <= x[0] + step + 1e-9].sum() + p[x >= x[-1] - step - 1e-9].sum())


def analyse(L, grids=None, equal_f=False, want_samples=False, wts=None, rng=None):
    """marginal posteriors of k, A, alpha, v_c, f_t from L[g6, k, A, alpha, vc, f]; profile maxima."""
    kg, ag, alg, vcg, fg = grids or (KG, CUR["AG"], ALG, VCG, FG)
    Lt = [L[2 * t] + L[2 * t + 1] for t in range(3)]
    if equal_f:
        Ls = Lt[0] + Lt[1] + Lt[2]
        m = fmarg(Ls, fg); prof = fmarg(Ls, fg, "max")
    else:
        mt = [fmarg(x, fg) for x in Lt]
        m = mt[0] + mt[1] + mt[2]
        prof = sum(fmarg(x, fg, "max") for x in Lt)
    out = {}
    fine = m
    xs = []
    for ax, (g, lg) in enumerate(((kg, False), (ag, False), (alg, False), (vcg, True))):
        fine, xf = ups(fine, ax, g, log=lg); xs.append(xf)
    pf = prof
    for ax, (g, lg) in enumerate(((kg, False), (ag, False), (alg, False), (vcg, True))):
        pf, _ = ups(pf, ax, g, log=lg)
    names = ("k", "A", "alpha", "vc")
    steps = (kg[1] - kg[0], ag[1] - ag[0], alg[1] - alg[0], None)
    for ax, nm in enumerate(names):
        lp = logsumexp(fine, axis=tuple(i for i in range(4) if i != ax))
        x = np.log(xs[ax]) if nm == "vc" else xs[ax]
        q = quant(x, lp)
        st = (np.log(vcg[1]) - np.log(vcg[0])) if nm == "vc" else steps[ax]
        q["edge_frac"] = edge_frac(x, q.pop("p"), st)
        if nm == "vc":
            for kq in ("q16", "med", "q84", "q025", "q975", "q0015", "q9985", "mean"):
                q[kq] = float(math.exp(q[kq]))
        out[nm] = q
    a = out["A"]
    A_ = a["med"]
    out["z0"] = A_ / max(A_ - a["q16"], 1e-12)
    out["z1"] = (A_ - 1) / max(a["q84"] - A_, 1e-12) if A_ < 1 else (A_ - 1) / max(A_ - a["q16"], 1e-12)
    out["sigA"] = 0.5 * (a["q84"] - a["q16"])
    xa = xs[1]
    j0 = int(np.argmin(np.abs(xa - 0.0))); j1 = int(np.argmin(np.abs(xa - 1.0)))
    out["prof_max"] = float(pf.max()); out["prof_A0"] = float(pf[:, j0].max()); out["prof_A1"] = float(pf[:, j1].max())
    out["LR0"] = 2 * (out["prof_max"] - out["prof_A0"]); out["LR1"] = 2 * (out["prof_max"] - out["prof_A1"])
    am = np.unravel_index(np.argmax(pf), pf.shape)
    out["prof_best"] = dict(k=float(xs[0][am[0]]), A=float(xa[am[1]]), alpha=float(xs[2][am[2]]), vc=float(xs[3][am[3]]))
    # f marginals per tercile on the coarse grid of theta (weights exp(m - m_t + L_t))
    if not equal_f:
        fu = ups(Lt[0], -1, fg)[1]
        out["f"] = []
        for t in range(3):
            Lu, _ = ups(Lt[t], -1, fg)
            lw = (m - mt[t])[..., None] + Lu
            lp = logsumexp(lw, axis=(0, 1, 2, 3))
            q = quant(fu, lp); q["edge_frac"] = edge_frac(fu, q.pop("p"), fg[1] - fg[0])
            out["f"].append(q)
    else:
        Ls = Lt[0] + Lt[1] + Lt[2]
        Lu, fu = ups(Ls, -1, fg)
        lp = logsumexp(Lu, axis=(0, 1, 2, 3))
        q = quant(fu, lp); q["edge_frac"] = edge_frac(fu, q.pop("p"), fg[1] - fg[0])
        out["f"] = [q]
    if want_samples and not equal_f:
        rng = rng or np.random.default_rng(20261209777)
        pfl = np.exp(fine - fine.max()).ravel(); pfl /= pfl.sum()
        ii = rng.choice(len(pfl), size=20000, p=pfl)
        ik, iA, ial, iv = np.unravel_index(ii, fine.shape)
        kS, AS, alS, vS = xs[0][ik], xs[1][iA], xs[2][ial], xs[3][iv]
        # f_t from its conditional at the nearest coarse theta node
        ck = np.abs(kS[:, None] - kg[None]).argmin(1); cA = np.abs(AS[:, None] - ag[None]).argmin(1)
        cal = np.abs(alS[:, None] - alg[None]).argmin(1); cv = np.abs(np.log(vS)[:, None] - np.log(vcg)[None]).argmin(1)
        fS = np.zeros((3, len(ii)))
        for t in range(3):
            Lu, fu = ups(Lt[t], -1, fg)
            lpc = Lu[ck, cA, cal, cv]
            pc = np.exp(lpc - lpc.max(1, keepdims=True)); pc /= pc.sum(1, keepdims=True)
            u = rng.random(len(ii))
            fS[t] = fu[np.minimum((pc.cumsum(1) < u[:, None]).sum(1), len(fu) - 1)]
        w = np.asarray(wts, float) / np.sum(wts)
        C = (w[:, None] * fS).sum(0) * vS ** 2
        out["corr_A_C"] = float(np.corrcoef(AS, C)[0, 1]); out["corr_A_k"] = float(np.corrcoef(AS, kS)[0, 1])
        out["corr_A_vc"] = float(np.corrcoef(AS, vS)[0, 1]); out["corr_A_fbar"] = float(np.corrcoef(AS, (w[:, None] * fS).sum(0))[0, 1])
        out["C_med"] = float(np.median(C)); out["C_q16_q84"] = [float(np.quantile(C, 0.16)), float(np.quantile(C, 0.84))]
    return out


def best_node(L, A_index=None):
    """coarse-grid profile maximum (optionally at a fixed A node) and f_t (upsampled f) there."""
    Lt = [L[2 * t] + L[2 * t + 1] for t in range(3)]
    prof = sum(fmarg(x, FG, "max") for x in Lt)
    if A_index is not None:
        pr = np.full_like(prof, -np.inf); pr[:, A_index] = prof[:, A_index]; prof = pr
    ik, iA, ial, iv = np.unravel_index(np.argmax(prof), prof.shape)
    fs = []
    for t in range(3):
        Lu, fu = ups(Lt[t][ik, iA, ial, iv], -1, FG)
        fs.append(float(fu[np.argmax(Lu)]))
    return dict(ik=int(ik), iA=int(iA), ial=int(ial), iv=int(iv), k=float(KG[ik]), A=float(CUR["AG"][iA]), alpha=float(ALG[ial]),
                vc=float(VCG[iv]), f=fs)


def probs_at(M0, Mc, nd):
    f = np.asarray(nd["f"])[terc_of_cell]
    return (1 - f) * M0[nd["ik"], nd["iA"], nd["ial"]] + f * Mc[nd["ik"], nd["iA"], nd["ial"], nd["iv"]].astype(np.float64)


def deviance(n, p):
    tot = np.bincount(blk_of_cell, weights=n, minlength=NBLK)[blk_of_cell]
    mu = np.maximum(tot * p, 1e-12)
    t = np.where(n > 0, n * np.log(np.maximum(n, 1e-300) / mu), 0.0) - (n - mu)
    return float(2 * t.sum())


def sky_counts(p, totals_blk, rng, scale=1.0):
    n = np.zeros(NCELL)
    for b in range(NBLK):
        sl = slice(b * NCELL_B, (b + 1) * NCELL_B)
        pb = p[sl] / p[sl].sum() if p[sl].sum() > 0 else np.full(NCELL_B, 1.0 / NCELL_B)
        n[sl] = rng.multinomial(int(round(totals_blk[b] * scale)), pb)
    return n


def summ(n):
    """per group (close, wide): binned median vtilde, q75/q25, angle histogram (fractions)."""
    out = {}
    for g in (0, 1):
        m = (grp_of_cell % 2) == g
        hv = np.bincount(vb_of_cell[m], weights=n[m], minlength=NV)
        ha = np.bincount(ab_of_cell[m], weights=n[m], minlength=NA)
        cdf = np.concatenate([[0], np.cumsum(hv)]) / hv.sum()
        lq = lambda q: float(np.exp(np.interp(q, cdf, np.log(VEDGES))))
        out[("close", "wide")[g]] = dict(med=lq(0.5), w=lq(0.75) / lq(0.25), ang=(ha / ha.sum()).tolist())
    return out


def summ_cmp(sd, sk_list, pexp):
    res = {}
    for g in ("close", "wide"):
        r = {}
        for st in ("med", "w"):
            v = np.array([s[g][st] for s in sk_list])
            r[st] = dict(data=sd[g][st], mock_mean=float(v.mean()), mock_sd=float(v.std()), z=float((sd[g][st] - v.mean()) / v.std()))
        ae = np.array(pexp[g]["ang"])
        x2 = lambda a: float(np.sum((np.array(a) - ae) ** 2 / ae))
        xs = np.array([x2(s[g]["ang"]) for s in sk_list])
        r["ang"] = dict(data=sd[g]["ang"], model=ae.tolist(), x2=x2(sd[g]["ang"]), p_cal=float((np.sum(xs >= x2(sd[g]["ang"])) + 1) / (len(xs) + 1)))
        res[g] = r
    return res


def pair_weights(n):
    return [float(n[terc_of_cell == t].sum()) for t in range(3)]


def jdump(obj, path):
    json.dump(obj, open(path, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))


# ------------------------------------------------------------------ modes
def data_counts():
    z = np.load(os.path.join(LIB, "data.npz"))
    return z


def fit_counts(combo, n, s="all", extras=False):
    M0, Mc = model(combo, s)
    L = lnL_tensor(M0, Mc, n)
    w = pair_weights(n)
    r = analyse(L, want_samples=extras, wts=w)
    if extras:
        r["equal_f"] = analyse(L, equal_f=True)
        sl = (slice(None, None, 2),) * 3
        L2 = L[:, ::2, ::2, ::2, :, ::2]
        r["grid_check"] = analyse(L2, grids=(KG[::2], CUR["AG"][::2], ALG[::2], VCG, FG[::2]))
        r["grid_check_shift_sig"] = (r["A"]["med"] - r["grid_check"]["A"]["med"]) / r["sigA"]
        r["alpha_split"] = alpha_split(L)
    return r, L


def alpha_split(L):
    """information variant: alpha_close and alpha_wide separate (k, A upsampled; alphas from 1-D splines)."""
    nk = L.shape[1]
    tot = np.zeros((nk, L.shape[2], L.shape[3], L.shape[3], L.shape[4]))
    for t in range(3):
        for ik in range(nk):
            a = L[2 * t, ik][:, :, None, :, :] + L[2 * t + 1, ik][:, None, :, :, :]     # A, al_c, al_w, vc, f
            tot[ik] += fmarg(a)
    res = {}
    for ax, nm in ((2, "alpha_close"), (3, "alpha_wide"), (1, "A")):
        lp = logsumexp(tot, axis=tuple(i for i in range(5) if i != ax))
        g = ALG if ax in (2, 3) else CUR["AG"]
        lpu, xu = ups(lp, 0, g)
        q = quant(xu, lpu); q.pop("p")
        res[nm] = q
    return res


def mode_data(combo):
    os.makedirs(OUT, exist_ok=True)
    Dz = data_counts()
    n = counts_of(Dz["cell"])
    t0 = time.time()
    r, L = fit_counts(combo, n, extras=True)
    M0, Mc = model(combo)
    nodes = {"free": best_node(L), "A0": best_node(L, ia0()), "A1": best_node(L, ia1())}
    r["nodes"] = nodes
    p = probs_at(M0, Mc, nodes["free"])
    r["deviance"] = deviance(n, p)
    r["n_pairs"] = int(n.sum()); r["n_cells_nonzero"] = int((n > 0).sum())
    r["summ_data"] = summ(n)
    r["sec"] = time.time() - t0
    info = {}
    if combo.startswith("TP6") and os.path.exists(os.path.join(LIB, f"model_{combo}_info.npz")):
        for s, msk in (("reg", Dz["reg"] & (Dz["sbin"] >= 5)), ("th4", Dz["th"] >= 4.0)):
            ns = counts_of(Dz["cell"][msk])
            ri, _ = fit_counts(combo, ns, s=s)
            ri["n_pairs"] = int(ns.sum())
            info[s] = ri
    r["info"] = info
    jdump(r, os.path.join(OUT, f"fit_{combo}.json"))
    print(f"[data {combo}] A = {r['A']['med']:+.3f} (+{r['A']['q84'] - r['A']['med']:.3f} / -{r['A']['med'] - r['A']['q16']:.3f}) "
          f"z0 {r['z0']:.2f} z1 {r['z1']:.2f}; equal-f A = {r['equal_f']['A']['med']:+.3f} +- {r['equal_f']['sigA']:.3f}; "
          f"k {r['k']['med']:.4f}; alpha {r['alpha']['med']:.3f}; vc {r['vc']['med']:.3f}; f {[round(x['med'], 3) for x in r['f']]}; "
          f"corr(A,C) {r['corr_A_C']:+.2f}; grid shift {r['grid_check_shift_sig']:+.3f} sig ({time.time() - t0:.0f} s)", flush=True)


def mode_info(combo):
    path = os.path.join(OUT, f"fit_{combo}.json")
    r = json.load(open(path))
    Dz = data_counts()
    info = {}
    for s, msk in (("reg", Dz["reg"] & (Dz["sbin"] >= 5)), ("th4", Dz["th"] >= 4.0)):
        ns = counts_of(Dz["cell"][msk])
        ri, _ = fit_counts(combo, ns, s=s)
        ri["n_pairs"] = int(ns.sum())
        info[s] = ri
    r["info"] = info
    jdump(r, path)
    print(f"[info {combo}] " + "; ".join(f"{s} A {v['A']['med']:+.3f} z0 {v['z0']:+.2f}" for s, v in info.items()), flush=True)


def jsonl_done(path):
    if not os.path.exists(path):
        return []
    return [json.loads(x) for x in open(path) if x.strip()]


def windowed(combo, node):
    """D3: sky fits on a window of alpha (+-4 nodes) and v_c (+-2 nodes) around a data-fit node; module grids narrowed."""
    global ALG, VCG
    M0, Mc = model(combo)
    a_sl = slice(max(0, node["ial"] - 4), min(len(ALG), node["ial"] + 5))
    v_sl = slice(max(0, node["iv"] - 2), min(len(VCG), node["iv"] + 3))
    M0w, Mcw = M0[:, :, a_sl], np.ascontiguousarray(Mc[:, :, a_sl, v_sl])
    _MC.clear()
    ALG, VCG = ALG[a_sl], VCG[v_sl]
    return M0w, Mcw


def wnode(nd, node0):
    """re-index a full-grid node into the window."""
    d = dict(nd)
    d["ial"] = nd["ial"] - max(0, node0["ial"] - 4); d["iv"] = nd["iv"] - max(0, node0["iv"] - 2)
    assert 0 <= d["ial"] < len(ALG) and 0 <= d["iv"] < len(VCG), "node outside the window"
    return d


def mode_cal(combo):
    global FG
    FG = FG_SKY
    r = json.load(open(os.path.join(OUT, f"fit_{combo}.json")))
    Dz = data_counts()
    n = counts_of(Dz["cell"])
    tot = np.bincount(blk_of_cell, weights=n, minlength=NBLK)
    node0 = r["nodes"]["free"]
    M0, Mc = windowed(combo, node0)
    r["nodes"] = {k_: wnode(v_, node0) for k_, v_ in r["nodes"].items()}
    path = os.path.join(OUT, f"cal_{combo}.jsonl")
    have = {(d["pt"], d["j"]) for d in jsonl_done(path)}
    t0 = time.time()
    for pi, pt in enumerate(("A0", "A1", "free")):
        p = probs_at(M0, Mc, r["nodes"][pt])
        for j in range(NCAL):
            if (pt, j) in have:
                continue
            ns = sky_counts(p, tot, np.random.default_rng([20261209100, pi, j]))
            L = lnL_tensor(M0, Mc, ns)
            a = analyse(L)
            d = dict(pt=pt, j=j, LR0=a["LR0"], LR1=a["LR1"], Amed=a["A"]["med"], z0=a["z0"], win_edge=max(a["alpha"]["edge_frac"], a["vc"]["edge_frac"]))
            if pt == "free":
                d["dev"] = deviance(ns, probs_at(M0, Mc, best_node(L)))
                d["summ"] = summ(ns)
            open(path, "a").write(json.dumps(d) + "\n")
        print(f"[cal {combo}] {pt} done ({time.time() - t0:.0f} s)", flush=True)


def mode_power(foot):
    global FG
    FG = FG_SKY
    combo = f"TP6_{foot}"
    r = json.load(open(os.path.join(OUT, f"fit_{combo}.json")))
    Dz = data_counts()
    n = counts_of(Dz["cell"])
    tot = np.bincount(blk_of_cell, weights=n, minlength=NBLK)
    M0, Mc = windowed(combo, r["nodes"]["free"])
    nd = wnode(r["nodes"]["free"], r["nodes"]["free"])
    nd["iA"] = ia1(); nd["A"] = 1.0
    path = os.path.join(OUT, f"power_{foot}.jsonl")
    have = {(d["scale"], d["j"]) for d in jsonl_done(path)}
    p = probs_at(M0, Mc, nd)
    t0 = time.time()
    for si, sc in enumerate((1, 2, 5)):
        for j in range(NPOW):
            if (sc, j) in have:
                continue
            ns = sky_counts(p, tot, np.random.default_rng([20261209200, si, j]), scale=sc)
            a = analyse(lnL_tensor(M0, Mc, ns))
            open(path, "a").write(json.dumps(dict(scale=sc, j=j, Amed=a["A"]["med"], sigA=a["sigA"], z0=a["z0"], node=nd,
                                                  win_edge=max(a["alpha"]["edge_frac"], a["vc"]["edge_frac"]))) + "\n")
        print(f"[power {foot}] x{sc} done ({time.time() - t0:.0f} s)", flush=True)


def mode_twins(foot):
    sys.path.insert(0, HERE)
    import jm1_lib as JL  # noqa: E402
    sys.path.pop(0)
    Dd = JL.load_inputs()
    rT = json.load(open(os.path.join(OUT, f"fit_TP6_{foot}.json")))
    Dz = data_counts()
    n = counts_of(Dz["cell"])
    # planted companions: the data's A = 0 TP6 fit (fine-grid profile maximum at A = 0 for k, alpha, v_c; f_t at that node)
    M0, Mc = model(f"TP6_{foot}")
    L = lnL_tensor(M0, Mc, n)
    nd0 = best_node(L, ia0())
    plant = dict(k=nd0["k"], alpha=nd0["alpha"], vc=nd0["vc"], f=nd0["f"])
    path = os.path.join(OUT, f"twins_{foot}.jsonl")
    have = {(d["tw"], d["j"], d["combo"]) for d in jsonl_done(path)}
    wts = None

    def fit_and_log(tw, j, cells, combos, extra=None):
        ns = counts_of(cells)
        for cb in combos:
            if (tw, j, cb) in have:
                continue
            M0c, Mcc = model(cb)
            Lc = lnL_tensor(M0c, Mcc, ns)
            a = analyse(Lc)
            d = dict(tw=tw, j=j, combo=cb, A=a["A"], z0=a["z0"], z1=a["z1"], sigA=a["sigA"], k=a["k"], alpha=a["alpha"], vc=a["vc"],
                     f=a["f"], plant=plant, n=int(ns.sum()))
            d["fbar"] = float(sum(w * x["med"] for w, x in zip(pair_weights(ns), a["f"])) / ns.sum())
            if extra:
                d.update(extra(Lc, ns, M0c, Mcc))
            open(path, "a").write(json.dumps(d, default=float) + "\n")
    t0 = time.time()
    tp = f"TP6_{foot}"
    cells, nu = JL.twin_sky(Dd, tp, 1.0, 1.0, 1.4, 0.0, [0, 0, 0], 20261209500)
    fit_and_log("a", 0, cells, [tp])
    print(f"[twins {foot}] a ({time.time() - t0:.0f} s, unresolved {nu})", flush=True)
    for j in range(4):
        cells, nu = JL.twin_sky(Dd, None, 0.0, plant["k"], plant["alpha"], plant["vc"], plant["f"], 20261209510 + j)
        fit_and_log("b", j, cells, TEMPL[foot])
    print(f"[twins {foot}] b ({time.time() - t0:.0f} s)", flush=True)
    cells_c, nu = JL.twin_sky(Dd, tp, 1.0, plant["k"], plant["alpha"], plant["vc"], plant["f"], 20261209520)
    fit_and_log("c", 0, cells_c, [tp])
    # (d) mutation of (c)'s sky: angle bins reversed in every cell with vtilde > 1
    nsc = counts_of(cells_c)
    mut = nsc.copy()
    hi = VEDGES[vb_of_cell] >= 1.0 - 1e-12
    base = np.arange(NCELL) - ab_of_cell
    for cidx in np.flatnonzero(hi):
        mut[cidx] = nsc[base[cidx] + (NA - 1 - ab_of_cell[cidx])]

    def dcal(Lc, ns, M0c, Mcc):
        nd = best_node(Lc)
        p = probs_at(M0c, Mcc, nd)
        dv = deviance(ns, p)
        tot = np.bincount(blk_of_cell, weights=ns, minlength=NBLK)
        devs = []
        for j in range(NCAL_D):
            sk = sky_counts(p, tot, np.random.default_rng([20261209300, j]))
            devs.append(deviance(sk, probs_at(M0c, Mcc, best_node(lnL_tensor(M0c, Mcc, sk)))))
        return dict(dev=dv, dev_cal=devs, p_cal=float((np.sum(np.array(devs) >= dv) + 1) / (NCAL_D + 1)))
    if ("d", 0, tp) not in have:
        cnt_cells = np.repeat(np.arange(NCELL), mut.astype(int))
        fit_and_log("d", 0, cnt_cells, [tp], extra=dcal)
    print(f"[twins {foot}] c, d ({time.time() - t0:.0f} s)", flush=True)
    cells, nu = JL.twin_sky(Dd, None, 0.0, plant["k"], 1.8, plant["vc"], plant["f"], 20261209530)
    fit_and_log("e", 0, cells, [tp])
    print(f"[twins {foot}] e ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    md = sys.argv[1]
    {"data": mode_data, "info": mode_info, "cal": mode_cal, "power": mode_power, "twins": mode_twins}[md](*sys.argv[2:])
