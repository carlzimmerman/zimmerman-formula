"""OPR7 ADDENDUM_A2: ordinary (NFW) halos through gate G6's own program. python3 -B opr7_a2.py own | nb <R200|3R200|2x> <kmin> <kmax> | join"""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR7_SCRATCH"]; mode, args = sys.argv[1], sys.argv[2:]
FORMS = {"R200": (1.0, 1.0), "3R200": (1.0, 3.0), "2x": (2.0, 3.0)}; FOOT = ("canonical", "alt"); NAME = {"R200": "cut at R200", "3R200": "out to 3 R200", "2x": "masses doubled, out to 3 R200"}
if mode == "join":
    O = json.load(open(f"{HERE}/parts/a2_own.json")); L = O["log"]; R = {"own": O["pts"], "nb": {}}; W = {}
    for f in FOOT:
        st = []
        for m in FORMS:
            p = f"{HERE}/parts/a2_nb_{m}.json"
            if os.path.exists(p): q = json.load(open(p)); r = q["pts"][f]; R["nb"][f"{f}|{m}"] = r; L.append(q["lines"][f]); st.append(r["status"])
        W[f] = "NOT EVALUABLE" if len(st) < 3 or not O["known"] else ("G6 SEPARATES" if "PASS" in st else "G6 DOES NOT SEPARATE"); L.append(f"WORD {f}: {W[f]}")
    R["word"] = W; json.dump(R, open(f"{HERE}/opr7_a2.json", "w"), indent=1); open(f"{HERE}/opr7_a2.out", "w").write("\n".join(L) + "\n"); print("\n".join(L)); sys.exit()
src = open(f"{HERE}/opr7_lensing.py").read(); a = src.index("src = open(MK"); b = src.index('if mode == "own":'); s = src[a:b]
def rep(o, n):
    global s; assert s.count(o) == 1, o; s = s.replace(o, n)
MK = os.path.abspath(os.path.join(HERE, "..", "..", "fable52_push", "MK1_one_dust_constant")); sys.path[:0] = [MK, os.path.join(HERE, "..", "CLF3_soft_where_held")]
rep("N = {\"__file__\"", 'sub("lam_of_k = np.sqrt(J.KGRID * A0C / A0[f])", "lam_of_k = np.sqrt(J.KGRID * (A0C / A0[f] if LAW_SIZES else 1.0))")\nN = {"LAW_SIZES": False, "__file__"'); rep("import numpy as np, clf3_term as T", "import numpy as np, clf3_term as T, math"); exec(compile(s, "opr7_lensing.py", "exec"), globals())
h, Z0 = 0.7, 0.25; GK = 4.30091e-6; H2 = (0.07) ** 2 * (0.3 * (1 + Z0) ** 3 + 0.7); RHOC = 3 * H2 / (8 * math.pi * GK); w_ = Z0 / (1 + Z0)                    # kpc, km/s, Msun
M1, NN, be, ga = 10 ** (11.590 + 1.195 * w_), 0.0351 - 0.0247 * w_, 1.376 - 0.826 * w_, 0.608 + 0.329 * w_
_lh = np.linspace(8, 17, 9001); _ls = _lh + np.log10(2 * NN / ((10 ** _lh / M1) ** -be + (10 ** _lh / M1) ** ga)); _s = np.linspace(2, 14, 12001); _b = np.log10(J.mgal_of(_s))
assert np.all(np.diff(_ls) > 0)
def halo(Mb, fac):
    """whole mass inside R200, R200 in kpc, concentration"""
    j = np.argmin(_b) if np.any(np.diff(_b) <= 0) else 0; ls = np.interp(np.log10(Mb), _b[j:], _s[j:]); M = min(fac * 10 ** np.interp(ls, _ls, _lh), 1e15); M = max(M, 1.5 * Mb); return M, (3 * M / (800 * math.pi * RHOC)) ** (1 / 3), 5.71 * (M * h / 2e12) ** -0.084 * (1 + Z0) ** -0.47
MSUN, KPC = 1.989e30, 3.0857e19
def nfw(Mb, a0, form):
    """profile in units of M_b and r_M(M_b; a0), as the gate's tables want it"""
    fac, ext = FORMS[form]; M, R, c = halo(Mb, fac); rM = math.sqrt(J.G * Mb * MSUN / a0) / KPC; xc = ext * R / rM; x = np.geomspace(min(LB.XMIN, 1e-4 * xc), xc, 4000); y = c * x * rM / R; mu = lambda q: np.log1p(q) - q / (1 + q); A = (M / Mb - 1) / mu(c); return dict(ok=True, x=x, ell=1 + A * mu(y), dell=A * y / (1 + y) ** 2 * c * rM / R, xc=xc)
MREF = 1e12; MU = lambda a0: 1 / math.sqrt(J.G * MREF * MSUN / a0)                                       # m = sqrt(k M_b / 1e12 Msun) in the gate's own index
def table(f, form):
    R = np.ones((NM + 1, len(UG))); xc = np.zeros(NM + 1)
    for i, m in enumerate(MG): p = nfw(MREF * m * m, J.A0[f], form); R[i + 1] = LB.dsig_profile(UG, p, nt=2001) / J.D_INF; xc[i + 1] = p["xc"]
    R[0] = R[1]; xc[0] = xc[1]; return dict(R=R, ok=np.ones(NM + 1, bool), xc=xc)
def words(r):
    g = r["lines"]; z = [g[f"G-K1 {q}"]["z"] for q in ("all", "late", "early")]; r["worst"] = max(map(abs, z + [g["G-K3 type difference"]["z"]])); return f"differences all/late/early {z[0]:+.2f}/{z[1]:+.2f}/{z[2]:+.2f} errors, type {g['G-K3 type difference']['z']:+.2f}, outer/inner {g['G-K1 all']['Rs_model']:.3f} against {g['G-K1 all']['Rs_data']:.3f}, chi2 {g['G-K2 all profile']['chi2']:.1f} (line 9.49), k {g['G-K1 all']['k']:.2f}/{g['G-K1 late']['k']:.2f}/{g['G-K1 early']['k']:.2f} -> {r['status']}"
def say(t): print(t, flush=True); return t
if mode == "own":
    log = []; pts = {}; known = True; zm = float(np.median(J.z1[J.HF[1.6][J.idx1]])); mb = float(np.median(J.Mg1[J.HF[1.6][J.idx1]]) / MSUN); log.append(say(f"lenses: median redshift {zm:.3f}, median ordinary mass {mb:.2e} Msun; neighbours' ordinary mass from {J.mN.min()/MSUN:.1e} to {J.mN.max()/MSUN:.1e}"))
    log.append(say("relation: ordinary mass -> M200c, R200 kpc, c: " + "; ".join(f"{q:.0e}: {v[0]:.2e}, {v[1]:.0f}, {v[2]:.1f}" for q in (1e8, 1e9, 1e10, 3e10, 1e11, 3e11, 1e12) for v in [halo(q, 1)])))
    for q in (1e10, 1e11): p = nfw(q, J.A0["canonical"], "R200"); log.append(say(f"check: mass at the edge {p['ell'][-1]*q/halo(q,1)[0]:.6f} of M200c; sum of the shells {(np.trapz(p['dell'], p['x']))/(p['ell'][-1]-p['ell'][0]):.6f}"))
    for f in FOOT:
        T0_ = N["own_table"](N["XP"][f], 1.0)
        for mu in (0.0, 3.0): r = N["grade_point"](f, N["XP"][f], mu / N["Mpc"], T0_, None, False); st = json.load(open(f"{MK}/parts/kids/pt_primary_own_{f}_{mu:.6g}.json")); d = max(abs(r["lines"][f"G-K1 {k}"]["z"] - st["lines"][f"G-K1 {k}"]["z"]) for k in ("all", "late", "early")); known &= d < 0.01; log.append(say(f"{'PASS' if d < 0.01 else 'FAIL'} known answer: MK1's own halo {f} mu {mu:g}, largest difference {d:.1e} errors"))
    for f in FOOT:
        for m in FORMS: r = N["clean"](N["grade_point"](f, 1.0, MU(J.A0[f]), table(f, m), None, False)); t = words(r) if "lines" in r else r["status"] + " " + r["reason"]; pts[f"{f}|{m}"] = r; log.append(say(f"OWN HALO {f:9s} {NAME[m]:30s}: {t}")); json.dump(dict(log=log, pts=pts, known=bool(known)), open(f"{HERE}/parts/a2_own.json", "w"))
if mode == "nb":
    form, k0, k1 = args[0], float(args[1]), float(args[2]); own = json.load(open(f"{HERE}/parts/a2_own.json")); log = []
    N["LMH0"], N["DLMH"], N["NMH"] = -1.9, 0.05, 41; MGH = 10 ** (-1.9 + 0.05 * np.arange(41)); N["LAMS"] = LAMS = list(np.geomspace(math.sqrt(k0), math.sqrt(k1), 5)); A0C = J.A0C
    assert k0 * J.mN.min() / MSUN > MREF * MGH[0] ** 2 / 1.13 and k1 * J.mN.max() / MSUN < MREF * MGH[-1] ** 2 * 1.13, "a neighbour lies outside the table"
    P_ = [nfw(MREF * m * m, A0C, form) for m in np.r_[MGH[0], MGH]]; HT = None
    for i, p in enumerate(P_):
        X = float(p["ell"][-1] - 1); q = LB.build_H_prof(p, X)
        if HT is None: nd = len(q["DG"]); HT = dict(HL=np.zeros((42, nd, LB.NW), np.float32), HU=np.zeros((42, nd, LB.NW), np.float32), CC=np.zeros((42, nd)), LD=q["LD"], fbt=np.zeros(42), Xt=np.zeros(42), xc=np.zeros(42), ok=np.ones(42, bool), fb=None)
        HT["HL"][i], HT["HU"][i], HT["CC"][i], HT["fbt"][i], HT["Xt"][i], HT["xc"][i] = q["HL"], q["HU"], q["CC"], q["fb"], X, p["xc"]
    worst = 0                                                                              # the kernel for a neighbour lying on the lens must give the own-halo projection
    for i in (5, 20, 35):
        p = P_[i]; r1, r2 = 0.2, 0.5; H_ = [float(LB.H_eval_multi(np.array([r]), np.array([1e-4]), dict(HT, fb=HT["fbt"][[i]]), np.array([i]))[0]) for r in (r1, r2)]; ker = (1 + HT["Xt"][i]) / math.pi * (H_[1] - H_[0]) / (r2 ** 2 - r1 ** 2) / p["xc"] ** 2; u = np.linspace(r1, r2, 41); d = LB.dsig_profile(u * p["xc"], p, nt=4001); worst = max(worst, abs(ker / (np.trapz(d * 2 * u, u) / (r2 ** 2 - r1 ** 2)) - 1))
    log.append(say(f"{'PASS' if worst < 0.01 else 'FAIL'} neighbour kernel at zero distance against the own-halo projection: {worst:.1e}"))
    end = np.array([HT["xc"][i] * math.sqrt(J.G * MREF * MSUN / A0C) * m for i, m in enumerate(np.r_[MGH[0], MGH])]); lm = np.log10(MGH); rend = lambda M: 1.15 * np.interp(0.5 * np.log10(M / MSUN / MREF), lm, end[1:])     # metres; 1.15 covers the nearest-entry rounding
    def pairs(X, pos):
        Lx = J.XL1 if pos is None else J.XL1[J.PERMS[pos]]; Ls = J.SELF1 if pos is None else J.SELF1[J.PERMS[pos]]; re = rend(k1 * J.mN)
        for ii, tree in J.TREES:
            if tree is None: continue
            for i0 in range(0, J.n1, 400):
                i1 = min(i0 + 400, J.n1); th = (J.RH1[i0:i1] + re[ii].max()) / J.DAl1[i0:i1]; lists = tree.query_ball_point(Lx[i0:i1], r=2 * np.sin(np.minimum(th, math.pi) / 2)); c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists)); tot = int(c.sum())
                if tot == 0: continue
                li = i0 + np.repeat(np.arange(len(c)), c); j = ii[np.fromiter((q for x in lists for q in x), dtype=np.int64, count=tot)]; keep = (j != Ls[li]) & (np.abs(J.chiN[j] - J.chil1[li]) < 230.0); li, j = li[keep], j[keep]; d = 2 * np.arcsin(np.minimum(np.linalg.norm(J.xN[j] - Lx[li], axis=1) / 2, 1.0)) * J.DAl1[li]; keep = d < J.RH1[li] + re[j]
                if keep.any(): yield li[keep], j[keep], d[keep]
    N["pair_chunks"] = pairs; mem = {}
    def nbt(X, mu, H):
        if not mem: mem["v"] = _nb(X, MU(A0C), H); np.savez_compressed(f"{SC}/a2_nbterm_{form}.npz", v=mem["v"][0].astype(np.float32))
        return mem["v"]
    N["nb_term"] = nbt; pts = {}; lines = {}
    for f in FOOT:
        r = N["clean"](N["grade_point"](f, 1.0, MU(J.A0[f]), table(f, form), HT, True)); pts[f] = r; t = words(r) if "lines" in r else r["status"] + " " + r["reason"]; lines[f] = say(f"WITH NEIGHBOURS {f:9s} {NAME[form]:30s}: {t}; k worked out from {k0:g} to {k1:g}, {r.get('nb_pairs')} pairs")
        json.dump(dict(pts=pts, lines=lines, log=log), open(f"{HERE}/parts/a2_nb_{form}.json", "w"))
if mode == "kwh":
    sys.path.insert(0, os.path.join(HERE, "..", "KWH1_whole_halo_of_the_soft_clock")); import kwh1_table as KT; XB = dict(canonical=(14.6, 7.7, 6.0, 16.2), alt=(14.6, 8.9, 7.0, 17.0)); out = {}; log = []
    for f in FOOT:
        a0 = J.A0[f]; pr = []; sm = np.interp(np.log10(MREF * MG ** 2), _b, _s); lo, hi = 0.25 * J.Mg1.min() / MSUN / MREF, 8 * J.Mg1.max() / MSUN / MREF; miss = 0; xb = []; prof_ = {}
        for i, m in enumerate(MG):
            if not lo * 0.7 < m * m < hi * 1.4: continue
            X = XB[f][int(np.searchsorted([10.7, 11.0, 11.2], sm[i]))]; mm = 5 / 3.0857e22 * math.sqrt(J.G * MREF * m * m * MSUN / a0); o, _ = KT.family(min(mm, 1.0), 0.5, X=np.array([X]))
            if not np.isfinite(o[0, 1]): miss += 1; continue
            q, _ = KT.halo(o[0, 4], min(mm, 1.0), 0.5); R = o[0, 1]; x = np.geomspace(LB.XMIN, R, 4000); M = np.interp(np.log(x), np.log(q[:, 0]), q[:, 1], left=1.0); prof_[i] = dict(ok=True, x=x, ell=M, dell=np.maximum(np.gradient(M, x), 0), xc=R); xb.append(abs(o[0, 6] / X - 1))
        k = np.array(sorted(prof_)); T_ = np.ones((NM + 1, len(UG)))
        for i in range(NM): T_[i + 1] = LB.dsig_profile(UG, prof_[int(k[np.argmin(abs(k - i))])], nt=2001) / J.D_INF if i in prof_ else np.nan
        for i in range(NM):
            if i not in prof_: T_[i + 1] = T_[int(k[np.argmin(abs(k - i))]) + 1]
        T_[0] = T_[1]; r = N["clean"](N["grade_point"](f, 1.0, MU(a0), dict(R=T_, ok=np.ones(NM + 1, bool), xc=np.ones(NM + 1)), None, False)); out[f] = r; log.append(say(f"NO VOTE, OWN HALO {f:9s} KWH1's whole halo, 5 per Mpc, theta 0.5: {words(r) if 'lines' in r else r['status'] + ' ' + r['reason']}; {len(k)} masses, {miss} without a halo, X met within {max(xb):.1%}"))
    json.dump(dict(pts=out, log=log), open(f"{HERE}/parts/a2_kwh.json", "w"))
