"""KXR1 test 2 on cached products (FROZEN_CRITERIA.md): known answer, covariance of the bin-6 / bin-7 slope, nulls,
random-subtraction and weighting variants, splits, MUTATE. Reads X7's per-cluster npz, M3A1's split and extended randoms
(read only). Optional argv[1]: KXR1's re-measurement npz (kxr1_measure.py) for the source-cut and centre splits.
Usage: python -I kxr1_internal.py [kxr1_measure.npz] [--mutate]
kappa = 1/2 FITTED; not theory closed; cold dark energy, never a particle."""
import os, sys, json, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22")
MUT = "--mutate" in sys.argv; ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]; TAG = "_MUTATE" if MUT else ""
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
X = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz")); N = len(X["name"])
RR = np.load(os.path.join(RB, "M3A1_outer_key_audit", "m3a1_randoms.npz"))
assert list(RR["name"]) == list(X["name"])
MB3 = json.load(open(os.path.join(RB, "M3A1_outer_key_audit", "m3a1_results.json")))["stability"]
HI = {"h0672": 1, "h0686": 2}; HX = {"h0672": 0, "h0686": 1}
EDGES = np.logspace(np.log10(0.15), np.log10(3.0), 9); RC = np.sqrt(EDGES[1:] * EDGES[:-1]); LR = math.log(RC[7] / RC[6])
Mg = np.asarray(X["Mgas500"], float); T3 = np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3])); M3 = np.where(T3 == 2)[0]
zc = np.asarray(X["z"], float); ra = np.asarray(X["ra"], float); dec = np.asarray(X["dec"], float)
RES = {"mutate": MUT}
# ---------------------------------------------------------------- per-cluster numerators / weights (the grader's nsum)
def parts(h, D=None, W=None, leak=True):
    i = HI[h]; E = X["E"][:, i]; W0 = np.where(E < 1e8, 1 / E ** 2, 0.0) if W is None else W
    B = X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0); D_ = X["D"][:, i] if D is None else D
    L = X["leakP"][:, HX[h], 0] if leak else 0.0
    return W0 * B[None, :] * (D_ - L), W0   # A1: boost-applied form d_j = B_j sum W (D - L) / sum W (the record's 43.2 / 37.4)
def dvec(n, w, sel): return n[sel].sum(0) / w[sel].sum(0)
def slope(n, w, sel): d = dvec(n, w, sel); return math.log(d[7] / d[6]) / LR if d[6] > 0 and d[7] > 0 else float("nan")
# ---------------------------------------------------------------- deterministic k-means sky patches
def patches(K, seed=20261119):
    v = np.c_[np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))]
    rg = np.random.default_rng(seed); best = None
    for _ in range(10):
        c = v[rg.choice(N, K, replace=False)]
        for _ in range(200):
            lab = np.argmax(v @ c.T, 1); c2 = np.array([v[lab == k].mean(0) if np.any(lab == k) else c[k] for k in range(K)]); c2 /= np.linalg.norm(c2, axis=1)[:, None]
            if np.allclose(c2, c): break
            c = c2
        cost = -(v * c[lab]).sum()
        if best is None or cost < best[0]: best = (cost, lab)
    return best[1]
PAT = {K: patches(K) for K in (12, 20, 30)}
P_SIZES = {K: np.bincount(PAT[K][np.where(np.digitize(np.asarray(X["Mgas500"], float), np.quantile(np.asarray(X["Mgas500"], float), [1 / 3, 2 / 3])) == 2)[0]], minlength=K).tolist() for K in PAT}
def jk(fn, sel, groups):
    g = groups[sel]; ug = np.unique(g); vals = np.array([fn(sel[g != u]) for u in ug]); n = len(ug)
    return float(np.sqrt((n - 1) / n * ((vals - vals.mean(0)) ** 2).sum(0))) if vals.ndim == 1 else np.sqrt((n - 1) / n * ((vals - vals.mean(0)) ** 2).sum(0)), vals
def cov_jk(fn, sel, groups):
    g = groups[sel]; ug = np.unique(g); vals = np.array([fn(sel[g != u]) for u in ug]); n = len(ug); d = vals - vals.mean(0); return (n - 1) / n * d.T @ d
def boot(fn, sel, nb=2000, seed=20261119):
    rg = np.random.default_rng(seed); return np.array([fn(sel[rg.integers(0, len(sel), len(sel))]) for _ in range(nb)])
def sig_all(n, w, sel, tag=""):
    """sigma(s_d): diagonal, cluster bootstrap, cluster jackknife, patch jackknife K 12 / 20 / 30; corr(6, 7)."""
    fs = lambda s: slope(n, w, s); fd = lambda s: dvec(n, w, s)[[6, 7]]
    d = dvec(n, w, sel); i = HI["h0672"]; Bj = X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0)
    sd_diag = Bj / np.sqrt(w[sel].sum(0))  # A1: var(d_j) = B_j^2 sum W^2 E^2 / (sum W)^2 = B_j^2 / sum W (W = 1/E^2)
    s_diag = math.sqrt((sd_diag[6] / d[6]) ** 2 + (sd_diag[7] / d[7]) ** 2) / LR
    bs = boot(fs, sel); s_boot = float(np.nanstd(bs, ddof=1))
    s_cj = jk(fs, sel, np.arange(N))[0]
    s_pj = {K: jk(fs, sel, PAT[K])[0] for K in PAT}
    C_b = np.cov(boot(fd, sel).T); C_p = cov_jk(fd, sel, PAT[20])
    r_b = C_b[0, 1] / math.sqrt(C_b[0, 0] * C_b[1, 1]); r_p = C_p[0, 1] / math.sqrt(C_p[0, 0] * C_p[1, 1])
    return dict(d6=d[6], d7=d[7], s_d=fs(sel), s_diag=s_diag, s_boot=s_boot, s_cjack=s_cj, s_pjack=s_pj, sig_d_diag=sd_diag[[6, 7]].tolist(),
                sig_d_boot=np.sqrt(np.diag(C_b)).tolist(), sig_d_pjack20=np.sqrt(np.diag(C_p)).tolist(), r67_boot=r_b, r67_pjack20=r_p,
                s_hon=max(s_boot, s_cj, *s_pj.values()), boot_q=np.nanpercentile(bs, [2.5, 16, 50, 84, 97.5]).tolist())
# ---------------------------------------------------------------- form B slope per cell (M3A1 split: pred_j = d_j x pred/A)
def formB(h, d6, d7):
    out = {}
    for f in ("0.034", "0.0615"):
        b = MB3[f"{f}|{h}"]["bins"]; p6 = d6 * b["6"][1] / b["6"][0]; p7 = d7 * b["7"][1] / b["7"][0]
        out[f] = dict(p6=p6, p7=p7, ratio7=b["7"][1] / b["7"][0], s_B=math.log(p7 / p6) / LR)
    return out
# ================================================================ KA1
P("KXR1 test 2 (cached products): the record's eRASS1 x KiDS-1000 stack, M3 (top MGAS500 tercile); kappa = 1/2 FITTED; not theory closed")
P(f"patch sizes (M3 members per patch): " + "; ".join(f"K{K}: {v}" for K, v in P_SIZES.items()))
P(f"M3 clusters {len(M3)}; bin centres 6, 7 = {RC[6]:.3f}, {RC[7]:.3f} Mpc; ln ratio {LR:.4f}")
n0, w0 = parts("h0672"); base = sig_all(n0, w0, M3); FB = {h: formB(h, *dvec(*parts(h), M3)[[6, 7]]) for h in HI}
P(f"KA1 data h 0.672: d6 {base['d6']:.2f} (record 43.2), d7 {base['d7']:.2f} (record 37.4); s_d {base['s_d']:+.3f} (record -0.39)")
P(f"KA1 form B h 0.672 f* 0.034: pred7/d7 {FB['h0672']['0.034']['ratio7']:.3f} (record 0.578), p6 {FB['h0672']['0.034']['p6']:.2f} (record 35.9), s_B {FB['h0672']['0.034']['s_B']:+.3f} (record -1.34)")
P(f"KA1 sigma(s_d) diagonal (1/sum W per bin) {base['s_diag']:.3f} (record 0.33)")
p6u = base["d6"] * MB3["0.034|h0672"]["bins"]["6"][1] / MB3["0.034|h0672"]["bins"]["6"][0]; P(f"KA1 (A1) p6 from unrounded inputs {p6u:.2f}; record 35.9 from rounded 43.2 x 1.23 / 1.48")
ka = (abs(base["d6"] / 43.2 - 1) < 0.01 and abs(base["d7"] / 37.4 - 1) < 0.01 and abs(base["s_d"] + 0.39) < 0.02 and abs(FB["h0672"]["0.034"]["ratio7"] - 0.578) < 0.006
      and abs(FB["h0672"]["0.034"]["p6"] / 35.9 - 1) < 0.01 and abs(FB["h0672"]["0.034"]["s_B"] + 1.34) < 0.02)
P(f"KA1 {'PASS' if ka else 'FAIL'} (sigma rule {'reproduced' if abs(base['s_diag'] - 0.33) <= 0.05 else 'NOT reproduced by 1/sum W; origin reported'})")
RES["KA1"] = dict(pass_=ka, base=base, formB=FB)
# ================================================================ C1 covariance
P("\nC1 covariance of (d6, d7) and sigma(s_d), M3")
for h in HI:
    n, w = parts(h); r = sig_all(n, w, M3); RES.setdefault("C1", {})[h] = r
    P(f"  {h}: d6 {r['d6']:.2f} d7 {r['d7']:.2f}; s_d {r['s_d']:+.3f}; sigma diag {r['s_diag']:.3f}, boot {r['s_boot']:.3f}, cluster jack {r['s_cjack']:.3f}, patch jack K12/20/30 "
      + "/".join(f"{v:.3f}" for v in r["s_pjack"].values()) + f"; s_hon {r['s_hon']:.3f}; corr(6,7) boot {r['r67_boot']:+.2f}, patch20 {r['r67_pjack20']:+.2f}")
    P(f"     per-bin sigma diag {np.round(r['sig_d_diag'], 2).tolist()}, boot {np.round(r['sig_d_boot'], 2).tolist()}, patch20 {np.round(r['sig_d_pjack20'], 2).tolist()}; bootstrap s_d quantiles {np.round(r['boot_q'], 3).tolist()}")
    for f, fb in FB[h].items():
        zz = {k: (r["s_d"] - fb["s_B"]) / v for k, v in (("diag", r["s_diag"]), ("record 0.33", 0.33), ("boot", r["s_boot"]), ("hon", r["s_hon"]))}
        RES["C1"][h][f"Z_B_{f}"] = zz; P(f"     f* {f} (canonical = alt footing, one number): s_B {fb['s_B']:+.3f}; Z_B " + ", ".join(f"{k} {v:+.2f}" for k, v in zz.items()))
c1 = RES["C1"]["h0672"]; RES["C1_word"] = "HONEST" if c1["s_hon"] <= 1.25 * 0.33 else "INFLATED"; P(f"  C1 word: {RES['C1_word']} (s_hon {c1['s_hon']:.3f} against 1.25 x 0.33 = 0.4125)")
# ================================================================ N1 nulls
P("\nN1 nulls in bins 6, 7, M3, h 0.672 (patch-jackknife K 20 errors)")
sB = FB["h0672"]["0.034"]["s_B"]; q = (RC[7] / RC[6]) ** sB
d = dvec(n0, w0, M3); exc_t = d[7] - d[6] * q; RES["N1"] = {"tangential_excess": exc_t}
i = HI["h0672"]; Wb = w0
for lab, A in (("cross Dx", X["Dx"][:, i]), ("random-random DRR", X["DRR"][:, i]), ("raw cross Drawx", X["Drawx"][:, i])):
    nn = Wb * A; fd = lambda s: dvec(nn, Wb, s)[[6, 7]]; v = fd(M3); C = cov_jk(fd, M3, PAT[20]); se = np.sqrt(np.diag(C))
    eff = v[1] - v[0] * q; fe = lambda s: (lambda x: x[1] - x[0] * q)(fd(s)); se_eff = jk(fe, M3, PAT[20])[0]
    ok = bool(np.all(np.abs(v / se) < 2.5) and abs(eff) < 0.5 * exc_t)
    RES["N1"][lab] = dict(v6=v[0], v7=v[1], se=se.tolist(), Z=(v / se).tolist(), slope_effect=eff, se_eff=se_eff, pass_=ok)
    P(f"  {lab}: bin6 {v[0]:+.2f} +- {se[0]:.2f}, bin7 {v[1]:+.2f} +- {se[1]:.2f} (Z {v[0]/se[0]:+.2f}, {v[1]/se[1]:+.2f}); slope effect {eff:+.2f} +- {se_eff:.2f} against half the tangential excess {0.5*exc_t:.2f}: {'PASS' if ok else 'FAIL'}")
P(f"  tangential excess d7 - d6 (RC7/RC6)^s_B = {exc_t:.2f} M_sun/pc^2")
# ================================================================ R1 / S1 variants
P("\nR1 / S1 pipeline variants, M3, h 0.672 (Z_B against s_B f* 0.034 / 0.0615 at each variant's own s_hon)")
Draw = X["Draw"][:, i]; Rt = RR["Rt"][:, HX["h0672"]]
E = X["E"][:, i]; Weq = np.where(E < 1e8, 1.0, 0.0)
VAR = {"baseline (F1 5-6 randoms)": parts("h0672"), "extended randoms (M3A1, 20/cluster)": parts("h0672", D=Draw - Rt), "no random subtraction (Draw)": parts("h0672", D=Draw),
       "no PSF-leakage term": parts("h0672", leak=False), "equal weights": parts("h0672", W=Weq)}
_nb, _wb = parts("h0672"); VAR["B = 1 (no boost)"] = (_nb / (X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0))[None, :], _wb)
# B = 1: the stack d_j = sum W B (D-L) / sum W B has B cancel within a bin; the boost-applied form d_j = sum W B (D-L) / sum W is reported
iB = X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0); RES["boost"] = iB[[6, 7]].tolist()
for lab, (n, w) in VAR.items():
    r = sig_all(n, w, M3); zz = [(r["s_d"] - FB["h0672"][f]["s_B"]) / r["s_hon"] for f in ("0.034", "0.0615")]
    RES.setdefault("R1", {})[lab] = dict(s_d=r["s_d"], s_hon=r["s_hon"], d6=r["d6"], d7=r["d7"], Z_B=zz)
    P(f"  {lab:38s}: d6 {r['d6']:6.2f} d7 {r['d7']:6.2f}; s_d {r['s_d']:+.3f} +- {r['s_hon']:.3f}; Z_B {zz[0]:+.2f} / {zz[1]:+.2f}")
P(f"  boost B6, B7 = {iB[6]:.4f}, {iB[7]:.4f}: as a multiplicative factor it moves s_d by {math.log(iB[7]/iB[6])/LR:+.3f} (applied form); cancels in the grader's per-bin ratio")
# ================================================================ P1 splits
P("\nP1 splits of M3, h 0.672 (s_d +- max(cluster jack, patch jack K20, bootstrap) within the half; Z_B at f* 0.034 / 0.0615; half-vs-half Z)")
def half_stats(n, w, sel):
    fs = lambda s: slope(n, w, s); sj = max(jk(fs, sel, np.arange(N))[0], jk(fs, sel, PAT[20])[0], float(np.nanstd(boot(fs, sel, 1000), ddof=1)))
    wt = w[sel][:, [6, 7]].sum() / w[M3][:, [6, 7]].sum(); return fs(sel), sj, wt
SPL = {"redshift": (zc < np.median(zc[M3]), "z low", "z high"), "sky": (dec > -15, "KiDS-N", "KiDS-S"), "MGAS500": (Mg < np.median(Mg[M3]), "gas low", "gas high")}
def run_split(name, n, w, a_sel, b_sel, la, lb):
    sa, ea, wa = half_stats(n, w, a_sel); sb, eb, wb_ = half_stats(n, w, b_sel); zd = (sa - sb) / math.hypot(ea, eb)
    za = [(sa - FB["h0672"][f]["s_B"]) / ea for f in ("0.034", "0.0615")]; zb = [(sb - FB["h0672"][f]["s_B"]) / eb for f in ("0.034", "0.0615")]
    RES.setdefault("P1", {})[name] = {la: dict(s_d=sa, sig=ea, wfrac=wa, Z_B=za, N=int(len(a_sel))), lb: dict(s_d=sb, sig=eb, wfrac=wb_, Z_B=zb, N=int(len(b_sel))), "Z_diff": zd}
    P(f"  {name:10s}: {la} (N {len(a_sel)}, weight {wa:.2f}) s_d {sa:+.3f} +- {ea:.3f} Z_B {za[0]:+.2f}/{za[1]:+.2f} | {lb} (N {len(b_sel)}, weight {wb_:.2f}) s_d {sb:+.3f} +- {eb:.3f} Z_B {zb[0]:+.2f}/{zb[1]:+.2f} | diff Z {zd:+.2f}")
for name, (m, la, lb) in SPL.items(): run_split(name, n0, w0, M3[m[M3]], M3[~m[M3]], la, lb)
# ---------------------------------------------------------------- re-measurement splits (source cut, centre)
if ARGS:
    R = np.load(ARGS[0]); assert list(R["name"]) == [str(x) for x in X["name"][M3]]
    P("\nP1b re-measured M3 (kxr1_measure.py, own 10 randoms per cluster at 1-3 deg, same positions for every variant), h 0.672")
    for v in [str(x) for x in R["variants"]]:
        Dv = R[f"{v}_D"]; Ev = R[f"{v}_E"]; Wv = np.where(Ev < 1e8, 1 / Ev ** 2, 0.0); Lk = X["leakP"][M3, HX["h0672"], 0]
        nn = np.zeros((N, 8)); ww = np.zeros((N, 8)); nn[M3] = Wv * iB[None, :] * (Dv - Lk); ww[M3] = Wv
        r = sig_all(nn, ww, M3); zz = [(r["s_d"] - FB["h0672"][f]["s_B"]) / r["s_hon"] for f in ("0.034", "0.0615")]
        RES.setdefault("P1b", {})[v] = dict(s_d=r["s_d"], s_hon=r["s_hon"], d6=r["d6"], d7=r["d7"], Z_B=zz, r67=r["r67_pjack20"])
        P(f"  {v:28s}: d6 {r['d6']:6.2f} d7 {r['d7']:6.2f}; s_d {r['s_d']:+.3f} +- {r['s_hon']:.3f}; Z_B {zz[0]:+.2f} / {zz[1]:+.2f}")
# ================================================================ MUTATE checks
P("\nMUTATE")
Dsw = X["D"][:, i].copy(); Dsw[:, [6, 7]] = Dsw[:, [7, 6]]; Lsw = X["leakP"][:, HX["h0672"], 0].copy(); Lsw[:, [6, 7]] = Lsw[:, [7, 6]]
Esw = X["E"][:, i].copy(); Esw[:, [6, 7]] = Esw[:, [7, 6]]; Wsw = np.where(Esw < 1e8, 1 / Esw ** 2, 0.0)
nsw = Wsw * iB[None, [0, 1, 2, 3, 4, 5, 7, 6]] * (Dsw - Lsw); wsw = Wsw
s_sw = slope(nsw, wsw, M3); mu1 = abs(s_sw - base["s_d"]) > 0.5; P(f"  MU1 bins 6/7 swapped: s_d {base['s_d']:+.3f} -> {s_sw:+.3f}: {'BITES' if mu1 else 'DOES NOT BITE'}")
d = dvec(n0, w0, M3); f7 = d[6] * q / d[7]; Dinj = X["D"][:, i].copy(); L0 = X["leakP"][:, HX["h0672"], 0]; Dinj[:, 7] = L0[:, 7] + f7 * (Dinj[:, 7] - L0[:, 7])
ni, wi = parts("h0672", D=Dinj); ri = sig_all(ni, wi, M3); zi = (ri["s_d"] - sB) / ri["s_hon"]; mu3 = abs(zi) < 0.5
P(f"  MU3 form-B shape injected (bin 7 x {f7:.3f}): s_d {ri['s_d']:+.3f}, Z_B {zi:+.2f}: {'PASS (returns ~0)' if mu3 else 'FAIL'}")
RES["MUTATE"] = dict(MU1=dict(s=s_sw, bites=mu1), MU3=dict(s=ri["s_d"], Z=zi, pass_=mu3))
if MUT:  # --mutate: run the whole C1 chain on the swapped stack (the words must change)
    r = sig_all(nsw, wsw, M3); P(f"  --mutate full chain: s_d {r['s_d']:+.3f} +- {r['s_hon']:.3f}, Z_B {(r['s_d'] - sB) / r['s_hon']:+.2f}")
json.dump(RES, open(os.path.join(HERE, f"kxr1_internal_results{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, f"kxr1_internal{TAG}.out"), "w").write("\n".join(OUT) + "\n")
