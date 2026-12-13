#!/usr/bin/env python3
"""QW12_SHARE_NINE Arm C, row G14: the record's Planck 2018 Plik-lite v22 likelihood (read-only) on lensed CLASS
spectra with omega_cdm = X omega_b, omega_b fixed (BBN), profiled over h, n_s, ln A_s by Gauss-Newton on the
whitened bands (A_planck profiled by the record's own score()). Report-only beside: omega_b also free.
  python3 -B sn_cmb.py            -> sn_cmb.json / sn_cmb.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, math, os, sys, time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SPEC = os.path.join(REPO, "closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/even_frame/einstein/spectra")
sys.path.insert(0, SPEC); sys.path.insert(0, os.path.join(SPEC, "likelihood"))
import run as primary          # noqa: E402  (record module, read-only: paths only)
import score as S              # noqa: E402  (record likelihood, read-only)

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
XS = [None, 7.0, 8.0, 8.9683, 9.8998]          # None = the record fit's own ratio (control)
LINE = 6.18
FIT = {f: r["inputs"]["fit"] for f, r in json.loads(primary.GROW.read_text())["footings"].items()}
YHE = {f: r["zero"]["Y4"] for f, r in json.loads(primary.BBN.read_text())["footings"].items()}
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def spectra(foot, h, ob, oc, lnA, ns):
    from classy import Class
    fit = FIT[foot]; M = Class()
    M.set(dict(output="tCl,pCl,lCl", lensing="yes", l_max_scalars=3000, h=h, omega_b=ob, omega_cdm=oc,
               A_s=math.exp(lnA) * 1e-10, n_s=ns, tau_reio=fit["tau"], N_ur=3.046, T_cmb=2.7255, YHe=YHE[foot]))
    M.compute()
    got = (M.omega_b(), M.Omega0_cdm() * M.h() ** 2)
    cl = M.lensed_cl(2508); M.struct_cleanup(); M.empty()
    l = np.arange(2, 2509); f = l * (l + 1) / (2 * np.pi) * (2.7255e6) ** 2
    arr = np.column_stack([l, cl["tt"][2:] * f, cl["te"][2:] * f, cl["ee"][2:] * f])
    return arr, got

LIKE = None
def like():
    global LIKE
    if LIKE is None: LIKE = S.Likelihood()
    return LIKE

def white(foot, p, X, free_ob):
    h, ns, lnA = p[:3]; ob = p[3] if free_ob else FIT[foot]["ob"]
    oc = (X if X is not None else FIT[foot]["oc"] / FIT[foot]["ob"]) * ob
    arr, got = spectra(foot, h, ob, oc, lnA, ns)
    L = like(); band = L.bins(arr)
    from scipy.linalg import solve_triangular
    return solve_triangular(L.L, band, lower=True), arr, got, oc / ob

def job(args):
    foot, X, free_ob = args
    t0 = time.time(); fit = FIT[foot]; L = like()
    p = np.array([fit["h"], fit["ns"], fit["lnA"]] + ([fit["ob"]] if free_ob else []), float)
    steps = np.array([2e-3, 3e-3, 5e-3] + ([1e-4] if free_ob else []))
    hist = []
    for it in range(10):
        w0, arr, got, ratio = white(foot, p, X, free_ob)
        r0 = L.data_white - w0; c0 = float(r0 @ r0); hist.append(c0)
        J = np.empty((len(r0), len(p)))
        for k in range(len(p)):
            q = p.copy(); q[k] += steps[k]; J[:, k] = (white(foot, q, X, free_ob)[0] - w0) / steps[k]
        dp = np.linalg.lstsq(J, r0, rcond=None)[0]
        lam = 1.0; acc = False
        for _ in range(6):
            q = p + lam * dp
            if free_ob and not (0.005 < q[3] < 0.05): lam /= 2; continue
            if not (0.4 < q[0] < 1.0): lam /= 2; continue
            wq = white(foot, q, X, free_ob)[0]; rq = L.data_white - wq; cq = float(rq @ rq)
            if cq < c0: p = q; acc = True; break
            lam /= 2
        if not acc or abs(c0 - cq) < 0.01: break
    w, arr, got, ratio = white(foot, p, X, free_ob)
    sc, _ = L.score(arr)
    return dict(foot=foot, X=X, free_ob=free_ob, params=dict(zip(["h", "ns", "lnA", "ob"], map(float, p))),
                chi2_prof=sc["profile_chi2"], A=sc["A_planck"], chi2_A1=sc["chi2_calibration_one"],
                ratio_out=float(got[1] / got[0]), ratio_req=float(ratio), iters=it + 1, hist=hist, sec=round(time.time() - t0, 1))

if __name__ == "__main__":
    T0 = time.time()
    P("QW12_SHARE_NINE Arm C / G14: Plik-lite v22 (record score.py, read-only), CLASS (classy), omega_cdm = X omega_b; line Delta chi2 <=", LINE)
    L = like()
    ref = L.score(np.loadtxt(S.REFERENCE))[0]; ll = -ref["chi2_calibration_one"] / 2
    k1 = abs(ll - (-291.33481235418026)) < 1e-9
    P(f"K1 Plik-lite known answer loglike {ll:.12f} vs -291.33481235418026 -> {'PASS' if k1 else 'FAIL'}")
    if not k1: sys.exit(1)
    # K2 at the record fit, no profiling over cosmology
    k2 = {}
    for f in FIT:
        fit = FIT[f]; arr, got = spectra(f, fit["h"], fit["ob"], fit["oc"], fit["lnA"], fit["ns"])
        sc = L.score(arr)[0]; ref = {"canonical": 585.784, "alt": 585.398}[f]
        k2[f] = dict(chi2_prof=sc["profile_chi2"], record=ref, d=sc["profile_chi2"] - ref, pass_=abs(sc["profile_chi2"] - ref) <= 2.0)
        P(f"K2 [{f}] classy at the record fit: chi2_prof {sc['profile_chi2']:.3f} vs record dust {ref} (d {sc['profile_chi2']-ref:+.3f}) -> {'PASS' if k2[f]['pass_'] else 'DEPARTURE'}")
    # T1 twin: labelled X = 9.8998, computed at the control ratio -> K5 must catch it
    f = "canonical"; fit = FIT[f]; arr, got = spectra(f, fit["h"], fit["ob"], fit["oc"], fit["lnA"], fit["ns"])
    t1 = abs(got[1] / got[0] - 9.8998) > 1e-6
    P(f"T1 twin (label 9.8998, spectrum at ratio {got[1]/got[0]:.6f}): K5 label check {'DETECTED' if t1 else 'MISSED'}")
    jobs = [(f, X, False) for f in FIT for X in XS] + [(f, X, True) for f in FIT for X in XS]
    with Pool(min(10, len(jobs))) as pool:
        res = pool.map(job, jobs)
    out = dict(lane="QW12_SHARE_NINE", arm="C", row="G14", line=LINE, K1=k1, K2=k2, T1=t1, runs=res, words={})
    for free in (False, True):
        P(f"\n{'GRADED: omega_b fixed (BBN)' if not free else 'REPORT ONLY: omega_b free (enters no word)'}")
        for f in FIT:
            rows = [r for r in res if r["foot"] == f and r["free_ob"] == free]
            c0 = [r for r in rows if r["X"] is None][0]["chi2_prof"]
            for r in rows:
                k5 = abs(r["ratio_out"] / r["ratio_req"] - 1) < 1e-9
                d = r["chi2_prof"] - c0; r["dchi2"] = d; r["K5"] = k5
                word = "PASSES" if d <= LINE else "FAILS"
                if not free and r["X"] is not None: out["words"][f"{f}|{r['X']}"] = word
                pp = r["params"]
                P(f"  [{f}] X {r['ratio_out']:.4f} (K5 {'ok' if k5 else 'BAD'}): chi2_prof {r['chi2_prof']:.2f}  Delta {d:+.2f}  "
                  f"h {pp['h']:.4f} ns {pp['ns']:.4f} lnA {pp['lnA']:.4f}" + (f" ob {pp['ob']:.5f} {'in' if 0.0207 <= pp['ob'] <= 0.0237 else 'OUTSIDE'} BBN window" if free else "")
                  + f"  iters {r['iters']}  -> {word if r['X'] is not None else 'control'}")
    P(f"\ndone [{time.time()-T0:.0f} s]"); P(TERM)
    json.dump(out, open(os.path.join(HERE, "sn_cmb.json"), "w"), indent=1)
    open(os.path.join(HERE, "sn_cmb.out"), "w").write("\n".join(LOG) + "\n")
