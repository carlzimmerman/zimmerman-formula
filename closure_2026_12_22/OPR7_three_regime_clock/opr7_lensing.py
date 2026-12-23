"""OPR7 G6: ONE1's frozen lensing gate as MK1 ran it (mk1_kids.py run read-only up to its scan, part files redirected), with this action's own largest halo for each lens.
A halo here is the law's own charge out to the edge R(M_b, mu_L, theta) of CLF3's halo and nothing beyond. python3 -B opr7_lensing.py own | nb <footing> <mu_L> | join"""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR7_SCRATCH"]; MK = os.path.abspath(os.path.join(HERE, "..", "..", "fable52_push", "MK1_one_dust_constant")); sys.path[:0] = [MK, os.path.join(HERE, "..", "CLF3_soft_where_held")]
MUL, THS, FOOT = (1, 2, 3, 4, 5, 6.3, 8, 10), (0.5, 0.8, 0.95), ("canonical", "alt"); mode = sys.argv[1]
if mode == "join":
    O = json.load(open(f"{SC}/kids_own.json")); L = O["log"]; R = {}
    def zs(r): return [r["lines"][f"G-K1 {s}"]["z"] for s in ("all", "late", "early")] + [r["lines"]["G-K3 type difference"]["z"]] if "lines" in r else None
    for key, r in O["pts"].items():
        z = zs(r); R[key] = dict(status=r["status"], worst=max(map(abs, z)) if z else None, z=z, Rs=r["lines"]["G-K1 all"]["Rs_model"] if z else None, chi2=r["lines"]["G-K2 all profile"]["chi2"] if z else None, reason=r.get("reason"))
    for f in FOOT:
        for th in THS: L.append(f"{f:9s} theta {th:4g}, own halo: " + "  ".join(f"mu {m:g}: {q['worst']:.1f} errors {q['status']}" if q["worst"] is not None else f"mu {m:g}: no fit FAIL" for m in MUL for q in [R[f'{f}|{th:g}|{m:g}']]))
        for m in (2, 6.3):
            p = f"{SC}/kids_nb_{f}_{m:g}.json"
            if os.path.exists(p): r = json.load(open(p)); z = zs(r); R[f"{f}|0.8|{m:g}|nb"] = dict(status=r["status"], worst=max(map(abs, z)), z=z); L.append(f"{f:9s} theta  0.8, mu {m:g}, with the neighbours' halos: z all/late/early {z[0]:+.2f}/{z[1]:+.2f}/{z[2]:+.2f}, type difference {z[3]:+.2f}, outer/inner {r['lines']['G-K1 all']['Rs_model']:.3f} against data {r['lines']['G-K1 all']['Rs_data']:.3f}, chi2 {r['lines']['G-K2 all profile']['chi2']:.1f} -> {r['status']}")
    print("\n".join(L)); json.dump(R, open(f"{HERE}/opr7_lensing.json", "w"), indent=1); open(f"{HERE}/opr7_lensing.out", "w").write("\n".join(L) + "\n"); sys.exit()
src = open(MK + "/mk1_kids.py").read(); src = src[:src.index("COARSE = [")]
def sub(a, b):
    global src; assert a in src, a; src = src.replace(a, b)
os.makedirs(f"{SC}/kids", exist_ok=True); KDIR = f"{SC}/kids"; sub('PARTS = os.path.join(HERE, "parts", "kids")', f'PARTS = {KDIR!r}')
sub("pref = 4 * G * (1 + X) * J.mN[j] / math.pi", "pref = 4 * G * J.mN[j] / math.pi"); sub("HT, ti[g_])", 'dict(HT, fb=HT["fbt"][ti[g_]]), ti[g_])'); sub("val = np.where(okc, pref * K", 'val = np.where(okc, pref * (1 + HT["Xt"][ti]) * K')
N = {"__file__": MK + "/mk1_kids.py", "__name__": "mk1_kids_setup"}; av, sys.argv = sys.argv, [MK + "/mk1_kids.py"]; exec(compile(src, MK + "/mk1_kids.py", "exec"), N); sys.argv = av
import numpy as np, clf3_term as T
LB, J, UG = N["LB"], N["J"], N["UG"]; NM, MG, NMH, MGH = N["NM"], N["MGRID"], N["NMH"], N["MGRID_H"]
_lm = np.linspace(np.log(J.Mg1.min()) - 1e-9, np.log(J.Mg1.max()) + 1e-9, 600); _LM = np.log(J.Mg1); _fr = (_LM - _lm[0]) / (_lm[1] - _lm[0]); _i = np.clip(_fr.astype(int), 0, 598); _a = _fr - _i; _slow = N["cells_dust"]
class JG: pass
_J = JG(); _J.n1 = 600; _J.Mg1 = np.exp(_lm); _lo = np.stack([J.G * _J.Mg1 / J.EDGES[b + 1] for b in J.USED], 1); _hi = np.stack([np.minimum(J.G * _J.Mg1 / J.EDGES[b], J.R3) for b in J.USED], 1); _J.OKC1 = np.ones_like(_lo, bool); _J.GB1 = J.G * _J.Mg1[:, None, None] / (_lo[:, :, None] + np.maximum(_hi - _lo, 0)[:, :, None] * (J.XG[None, None, :] + 1) / 2); _J.glaw, _J.WGL = J.glaw, J.WGL
def fast(a0, k, mu_m, TAB, CH=6000):
    """a cell depends on the lens only through its mass (one1_kids.py:154-156): tabulated at 600 masses, read off for each lens"""
    N["J"] = _J
    try: C, nf, nc = _slow(a0, k, mu_m, TAB)
    finally: N["J"] = J
    return np.where(J.OKC1, (1 - _a)[:, None] * C[_i] + _a[:, None] * C[_i + 1], 0.0), nf, nc
N["cells_dust"] = fast
_nb = N["nb_term"]
def nbc(X, mu_m, HT):                                                                      # no footing enters the neighbours' term: kept per mu
    fn = f"{SC}/kids_nbterm_{mu_m * N['Mpc']:.4g}.npz"
    if not os.path.exists(fn): v, nf, npair = _nb(X, mu_m, HT); np.savez(fn, v=v.astype(np.float32), nf=nf, npair=npair)
    d = np.load(fn); return d["v"].astype(float), int(d["nf"]), int(d["npair"])
N["nb_term"] = nbc
def prof(xc): x = np.geomspace(LB.XMIN, xc, 4000); return dict(ok=True, x=x, ell=0.5 + np.sqrt(0.25 + x * x), dell=x / np.sqrt(0.25 + x * x), xc=xc)
def xc_of(m, th, fam): R = T.halo(m * m, th, fam)[0]; return max(R / m, 2e-5)                       # edge over r_M; no halo -> a bare point
def own(th, fam):
    xc = np.array([xc_of(m, th, fam) for m in MG]); R = np.ones((NM + 1, len(UG)))
    for i in range(NM): R[i + 1] = LB.dsig_profile(UG, prof(xc[i]), nt=2001) / J.D_INF
    R[0] = R[1]; return dict(R=R, ok=np.ones(NM + 1, bool), xc=np.r_[xc[0], xc])
if mode == "own":
    log = []; pts = {}
    for f in FOOT:
        TAB = N["own_table"](N["XP"][f], 1.0)
        for mu in (0.0, 3.0):
            r = N["grade_point"](f, N["XP"][f], mu / N["Mpc"], TAB, None, False); s = json.load(open(f"{MK}/parts/kids/pt_primary_own_{f}_{mu:.6g}.json")); a, b = [[q["lines"][f"G-K1 {k}"]["z"] for k in ("all", "late", "early")] for q in (r, s)]; log.append(f"{'PASS' if max(abs(x-y) for x, y in zip(a, b)) < 0.01 else 'FAIL'} MK1's own-halo run {f} mu_K {mu:g}: z " + "/".join(f"{x:+.2f}" for x in a) + " (stored " + "/".join(f"{x:+.2f}" for x in b) + ")"); print(log[-1], flush=True)
    for th in THS:
        fam = T.family(th); TAB = own(th, fam); log.append(f"theta {th:g}: edge over r_M at mu_K r_M = 0.01, 0.03, 0.1, 0.3: " + ", ".join(f"{np.interp(math.log(q), np.log(MG), TAB['xc'][1:]):.1f}" for q in (0.01, 0.03, 0.1, 0.3)) + " (MK1's capped halo of 59.5 M_b, constant stiffness: 31.3, 18.2, 9.6, 4.3)"); print(log[-1], flush=True)
        for f in FOOT:
            for mu in MUL: r = N["clean"](N["grade_point"](f, 1.0, mu / N["Mpc"], TAB, None, False)); r["mu_K"] = mu; pts[f"{f}|{th:g}|{mu:g}"] = r; print(f, th, N["line_of"](r), flush=True); json.dump(dict(log=log, pts=pts), open(f"{SC}/kids_own.json", "w"))
if mode == "nb":
    f, mu, th = sys.argv[2], float(sys.argv[3]), 0.8; fam = T.family(th); TAB = own(th, fam); fn = f"{SC}/kids_nbtab.npz"
    if not os.path.exists(fn):
        A = [LB.build_H_prof(prof(x), float(0.5 + math.sqrt(0.25 + x * x) - 1)) for x in [xc_of(m, th, fam) for m in np.r_[MGH[0], MGH]]]; np.savez(fn, HL=np.array([a["HL"] for a in A], np.float32), HU=np.array([a["HU"] for a in A], np.float32), CC=np.array([a["CC"] for a in A]), LD=A[0]["LD"], fbt=np.array([a["fb"] for a in A]), Xt=np.array([a["X"] for a in A]), xc=np.array([a["xc"] for a in A]))
    d = np.load(fn); HT = {k: d[k] for k in d.files}; HT["ok"] = np.ones(len(HT["xc"]), bool); HT["fb"] = None; r = N["clean"](N["grade_point"](f, 59.5, mu / N["Mpc"], TAB, HT, True)); r["mu_K"] = mu; json.dump(r, open(f"{SC}/kids_nb_{f}_{mu:g}.json", "w")); print(N["line_of"](r))
if mode == "bare":                                                                         # ADDENDUM_A1: the limit of no halo at all, the end point of every larger mu
    b = LB.dsig_profile(UG, prof(2e-5), nt=2001) / J.D_INF; TAB = dict(R=np.tile(b, (NM + 1, 1)), ok=np.ones(NM + 1, bool), xc=np.full(NM + 1, 2e-5)); out = {}
    for f in FOOT: r = N["clean"](N["grade_point"](f, 1.0, 1.0 / N["Mpc"], TAB, None, False)); out[f] = dict(status=r["status"], z=[r["lines"][f"G-K1 {k}"]["z"] for k in ("all", "late", "early")]); print("no halo at all", f, out[f], flush=True)
    json.dump(out, open(f"{HERE}/opr7_a1_bare.json", "w"), indent=1)
