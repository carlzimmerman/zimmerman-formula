"""OPR6 step 2: what lensing should see. python3 -B opr6_model.py main | arms   (reads no shear)
main: ESD per ring of one lens, for log10 M_b = 10.10 to 11.90 and every mu_K; controls 2. -> opr6_model.npz, opr6_model.out
arms: the fixed additions of arms N (measured neighbours) and E (rule 6's layout outside R_3) -> opr6_arms.json, opr6_arms.out. Rules FROZEN_CRITERIA.md section 4."""
import os, sys, json, math, io, contextlib, time
from opr6_halo import *
REPO = os.path.abspath(os.path.join(HERE, "..", "..")); FOOTS = tuple(A0); T0 = time.time(); L = []; BAD = 0
RE = np.geomspace(0.03, 3.0, 16) * 1e3; NS_ = 40; RQ = np.array([np.geomspace(a, b, NS_ + 1) for a, b in zip(RE[:-1], RE[1:])]); AR = math.pi * (RE[1:] ** 2 - RE[:-1] ** 2)      # kpc
XF = np.concatenate([np.geomspace(1e-3, 0.02, 60)[:-1], np.linspace(0.02, 1, 700)])
def P(s): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; P(("PASS " if ok else "FAIL ") + s); BAD += not ok
def ring(r, M):
    """ESD per ring, Msun/pc^2, of mass M(r) given at shell edges r (kpc); M[0] sits at the centre; nothing outside r[-1]"""
    dM, rm = np.diff(M), np.sqrt(r[1:] * r[:-1]); R = RQ.ravel()[:, None]; q = np.clip(1 - (R / rm) ** 2, 0, None)
    M2 = (M[0] + (dM * (1 - np.sqrt(q))).sum(1)).reshape(RQ.shape); ln = np.log(RQ); I = (M2[:, 1:] + M2[:, :-1]) * np.diff(ln, axis=1)
    return (I.sum(1) - (M2[:, -1] - M2[:, 0])) / AR / 1e6
def mass(M, a0, F):
    """M(r) at XF R_3 from F/(G M_b) on XG"""
    r = XF * R3(M); GM = GM_of(M, a0); return r, law(np.interp(XF, XG, F) * GM / r ** 2) * r ** 2 / GM * M
if __name__ == "__main__":
    if sys.argv[1] == "main":
        Z = np.load(HERE + "/opr6_halo.npz"); TB, LM = Z["TB"], Z["LM"]; lm = np.round(np.arange(10.10, 11.901, 0.01), 3)
        e = ring(np.array([1e-3, 1e-2]), np.array([1e11, 1e11])); ref = 1e11 * (2 * np.log(RE[1:] / RE[:-1])) / AR / 1e6; ck(np.max(np.abs(e / ref - 1)) < 5e-3, f"point mass against its closed form: {np.max(np.abs(e/ref-1)):.1e}")
        Rt = 110.; r = np.concatenate([[1e-3], XF * Rt]); e = ring(r, 1e12 * r / Rt); fine = np.array([np.geomspace(a, b, 4001) for a, b in zip(RE[:-1], RE[1:])]); u = np.clip(fine / Rt, 0, 1)
        m2 = 1e12 * np.where(u < 1, 1 - np.sqrt(1 - u ** 2) + u * np.arccos(u), 1.0); ref = (np.trapz(2 * m2, np.log(fine), axis=1) - (m2[:, -1] - m2[:, 0])) / AR / 1e6
        ck(np.max(np.abs(e / ref - 1)) < 5e-3, f"isothermal sphere cut at 110 kpc against its closed form: {np.max(np.abs(e/ref-1)):.1e}")
        out = np.empty((2, len(GRID), len(lm), 15))
        for i, a0 in enumerate(A0.values()):
            for j in range(len(GRID)):
                t = np.log(TB[i, j]); w = np.clip((lm - LM[0]) / 0.1, 0, len(LM) - 1 - 1e-9); n = w.astype(int); w = (w - n)[:, None]; Fs = np.exp((1 - w) * t[n] + w * t[n + 1])
                for k, m in enumerate(lm): out[i, j, k] = ring(*mass(10 ** m, a0, Fs[k]))
        np.savez(HERE + "/opr6_model.npz", ESD=out, lm=lm, GRID=np.array(GRID, float)); k = int(np.argmin(abs(lm - 10.95)))
        for i, f in enumerate(FOOTS): P(f"{f}, log M_b 10.95, first 9 rings, Msun/pc^2: " + "; ".join(f"mu_K {GRID[j]:g}: " + " ".join(f"{v:.1f}" for v in out[i, j, k, :9]) for j in (0, 5, 9, 12)))
    else:
        KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py"); s = open(KRR).read(); s = s[:s.index("# ---------------- two-halo (a2)")]
        a = 'np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"))'; assert s.count(a) == 1
        s = s.replace(a, 'np.load(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz"))'); NS = {"__file__": KRR, "__name__": "krr1_lib"}; av = sys.argv; sys.argv = [KRR]
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, KRR, "exec"), NS)
        sys.argv = av; MJ = NS["MJ"] * 10 ** 0.095; use = [j for j in range(len(MJ)) if any(np.any(NS["NCNT"][b][:, j]) for b in (2, 3))]; O = dict(N={}, E={}, what="added ESD, Msun/pc^2, bins 3 and 4, 15 radii")
        P(f"neighbour masses used: 10^{np.log10(MJ[use[0]]):.2f} to 10^{np.log10(MJ[use[-1]]):.2f} Msun (counts of ISO1, masses + 0.095 dex to the published scale); excess baryons per lens, all distances: " + ", ".join(f"{(NS['NCNT'][b]*MJ[None,:]).sum():.2e}" for b in (2, 3)))
        sys.path.insert(0, os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")); import rgk1_layout_eval as EV
        LY = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz")); iz = int(np.argmin(abs(LY["ZG"] - 0.3)))
        for f, a0 in A0.items():
            O["N"][f] = {}
            for mu in GRID:
                fs = [None] * len(MJ)
                for j in use:
                    M = MJ[j]; F = halo(M, a0, mu); r, m = mass(M, a0, F); fs[j] = (lambda q, r=r / 1e3, m=m, M=M: np.where(np.asarray(q, float) < r[0], M, np.interp(q, r, m)))
                O["N"][f][f"{mu:g}"] = [NS["nb_esd"](NS["NCNT"][b], [x if x else (lambda q: np.zeros_like(np.asarray(q, float))) for x in fs]).tolist() for b in (2, 3)]
            O["E"][f] = []
            for m in (10.775, 10.953):
                p = {k: float(LY[k][list(LY["foots"]).index(f), list(LY["variants"]).index("c"), int(np.argmin(abs(LY["LMG"] - m))), iz]) for k in EV.KEYS}; M = 10 ** m; rM = math.sqrt(GM_of(M, a0)); r = np.geomspace(R3(M), max(p["xta"] * rM, 2 * R3(M)), 3000); d = (EV.M3(p, r / rM) - EV.M3(p, r[0] / rM)) * M; O["E"][f].append(ring(r, np.maximum(d, 0)).tolist())
                P(f"{f} log M_b {m}: layout's set radius {p['xset']*rM:.0f} kpc against R_3 {r[0]:.0f}; mass it adds out to 220 kpc {np.interp(220, r, d)/M:.1f} M_b, in all {d[-1]/M:.1f} M_b")
            for mu in ("0", "2.5", "6.3"): P(f"{f} arm N, mu_K {mu}, bin 3 | bin 4, first 9 rings: " + " | ".join(" ".join(f"{v:.2f}" for v in b[:9]) for b in O["N"][f][mu]))
            P(f"{f} arm E, bin 3 | bin 4, first 9 rings: " + " | ".join(" ".join(f"{v:.2f}" for v in b[:9]) for b in O["E"][f]))
        json.dump(O, open(HERE + "/opr6_arms.json", "w"), indent=0)
    P(("ALL PASS" if not BAD else f"{BAD} FAIL") + f" [{time.time()-T0:.0f} s]"); open(HERE + f"/opr6_{'model' if sys.argv[1]=='main' else 'arms'}.out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
