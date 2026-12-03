#!/usr/bin/env python3
"""DR4MJ1 (POST HOC consolidation, information only): joint odds of form B against LCDM's halo predicted in advance over
four Gaia DR4 Milky Way probes, shared nuisances (baryon scale s, halo mass M, R0) marginalised once.
Criteria: FROZEN_CRITERIA.md (committed alone, 9cbc1ba4cb). Changes no label. Self-built curve and vertical force are not
independent of the theory's author. kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.

  python3 -I -B dr4mj1.py              data, per-probe, joint, twins T1-T3 (needs the mocks), checks  -> dr4mj1.out/.json
  python3 -I -B dr4mj1.py --mocks      posterior-predictive mocks (checkpointed per job in mocks/)
  python3 -I -B dr4mj1.py --t4         twin T4 (mutated curve point; pin must catch it)
Environment: DR4MJ1_CURVE=<path> scores another curve file (pin check stops unless DR4MJ1_NOPIN=1; twin T4 only).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, importlib.util
import numpy as np
from scipy.special import logsumexp
from scipy.stats import chi2 as chi2dist, gaussian_kde

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
F_LFL1 = "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"
F_CURVE = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json"
F_KZD = "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json"
F_KZP = "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_predictions.json"
F_OCR = "closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/ocr1_dr4_prexm_results.json"
F_QAC = "closure_2026_12_02/QAC1_quasar_solar_acceleration/qac1_dr4.json"
PINS = {F_LFL1: "32ca3d1f9f3f0f90", F_CURVE: "d0a4780b5c06ea0a", F_KZD: "6066389e6a286b10", F_KZP: "11ff66f712c1e675",
        F_OCR: "22edf528cb9599d7", F_QAC: "c43556a0cf1a2235"}
CURVE_PATH = os.environ.get("DR4MJ1_CURVE", os.path.join(ROOT, F_CURVE))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def check_pins():
    bad = []
    for rel, pre in PINS.items():
        p = CURVE_PATH if rel == F_CURVE else os.path.join(ROOT, rel)
        if not sha(p).startswith(pre):
            bad.append(rel)
    return bad


_bad = check_pins()
if _bad and os.environ.get("DR4MJ1_NOPIN") != "1":
    print("PIN CHECK FAILED (input differs from the frozen sha256): " + ", ".join(_bad)); sys.exit(3)

_spec = importlib.util.spec_from_file_location("lfl1_score", os.path.join(ROOT, F_LFL1))
L1 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(L1)
MW = L1.MW
S = MW.Sealed(MW.load_sealed()); H = L1.Halo(S)
FL = S.floors["P2"]; SG = np.asarray(S.sg); NS = len(SG)
MASSES = L1.MASSES; NM = len(MASSES)
R0S = [8.122, 8.178, 8.275, 8.34]; NR = len(R0S); IR_C, IR_Q = 1, 0       # analysis R0: curve 8.178, glide 8.122
FOOTS = ("canonical", "alt")
KPC = 3.0856775814913673e19
GAP, EXCL = 9.0, 0.0027
VALID = {(6.0, 1.1), (7.0, 1.1), (7.0, 2.0), (8.0, 1.1), (8.0, 2.0), (9.0, 1.1), (9.0, 2.0), (10.0, 1.1), (10.0, 2.0)}
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)


# ------------------------------------------------------------------ data
def load_data():
    A = json.load(open(CURVE_PATH)); c = A["curve"]; R0f = float(A["R0_kpc"])
    Rm = np.array(c["R"], float); V = np.array(c["V"], float); st = np.array(c["sigma_stat"], float); nf = float(c.get("norm_frac", 0.0))
    Rr = [Rm * 8.122 / r0 for r0 in R0S]
    keep = (Rr[1] >= S.Rc[0]) & (Rr[1] <= S.Rc[-1])
    for r in Rr:
        assert np.array_equal(keep, (r >= S.Rc[0]) & (r <= S.Rc[-1]))
    d = dict(R=[r[keep] for r in Rr], V=V[keep], st=st[keep], nf=nf, R0_file=R0f)
    K = json.load(open(os.path.join(ROOT, F_KZD))); KP = json.load(open(os.path.join(ROOT, F_KZP)))
    grid = [tuple(g) for g in K["grid_cells"]]
    idx = [i for i, g in enumerate(grid) if g in VALID and K["Kz_grid"][i] is not None]
    assert len(idx) == 9
    st_k = np.array([K["Kz_grid_stat"][i] for i in idx])
    sysv = [np.array(v, float)[idx] for v in K["systematics"].values()]
    d["K"] = np.array([K["Kz_grid"][i] for i in idx]); d["covK"] = np.diag(st_k ** 2) + sum(np.outer(x, x) for x in sysv)
    d["K_idx"] = idx; d["K_stored"] = {f: K["primary_detail"][f]["vector"] for f in FOOTS}
    d["KP"] = KP
    O = json.load(open(os.path.join(ROOT, F_OCR)))["headline"]
    assert O["canonical"]["s_corr"] == O["alt"]["s_corr"]
    d["O"], d["sO"] = float(O["canonical"]["s_corr"]), float(O["canonical"]["sig_corr"]); d["O_stored"] = O
    Q = json.load(open(os.path.join(ROOT, F_QAC)))
    d["Q"], d["sQ"] = float(Q["score"]["g_R"]), float(Q["score"]["sigma_total"])
    b = Q["budget"]; d["sQ_meas"] = math.sqrt(b["s_stat"] ** 2 + b["s_lmax"] ** 2 + b["s_mag"] ** 2)
    d["Q_stored"] = Q["score"]["rows"]
    return d


# ------------------------------------------------------------------ models: index 0 = form B (RM-v), 1..4 = halo masses
def models(d, foot):
    m = {}
    m["C"] = np.array([[S.curve("RMv", foot, R)] + [H.curve(str(i), foot, R) for i in range(NM)] for R in d["R"]])  # (NR,5,NS,39)
    KP = d["KP"]; S_LIST = KP["s_list"]; VARS = [f"B1_{l}" for l in KP["s_labels"]]
    def ktab(mm):
        nodes = np.array([np.array(mm[v]["Kz_grid"], float).ravel()[d["K_idx"]] for v in VARS])     # (5 nodes, 9)
        return np.array([np.interp(SG, S_LIST, nodes[:, j]) for j in range(nodes.shape[1])]).T     # (NS, 9)
    m["K"] = np.array([ktab(KP["predictions"][foot]["RMv"])] + [ktab(KP["predictions"]["footing_independent"]["LCDM_predicted"][f"M{i}"]) for i in range(NM)])
    r = np.array([30.0, 60.0]); v = [S.curve("RMv", foot, r)] + [H.curve(str(i), foot, r) for i in range(NM)]
    m["O"] = np.array([np.log(x[:, 1] / x[:, 0]) / math.log(2) for x in v])                         # (5, NS)
    r = np.array([8.122]); v = np.array([S.curve("RMv", foot, r)[:, 0]] + [H.curve(str(i), foot, r)[:, 0] for i in range(NM)])
    m["Q"] = np.array([(v * 1e3) ** 2 / (r0 * KPC) for r0 in R0S])                                  # (NR,5,NS)
    # KZD1 covariance per model and s (data-independent): inverse and ln det
    CK = d["covK"][None, None] + np.einsum("abi,ij->abij", (0.05 * m["K"]) ** 2, np.eye(9))
    m["CKinv"] = np.linalg.inv(CK); m["CKld"] = np.linalg.slogdet(CK)[1]
    m["Dc"] = d["st"][None, None, None, :] ** 2 + (FL * m["C"]) ** 2                               # curve diag part
    return m


def chi2_parts(m, V, K, O, Q, st, nf):
    """chi2 per probe, shapes C (NR,5,NS), K (5,NS), O (5,NS), Q (NR,5,NS); plus ln det of C and K (information)."""
    D = st[None, None, None, :] ** 2 + (FL * m["C"]) ** 2 if st is not None else m["Dc"]
    u = nf * V; r = V[None, None, None, :] - m["C"]
    a = np.sum(r * r / D, -1); b = np.sum(u * r / D, -1); c = np.sum(u * u / D, -1)
    cC = a - b * b / (1.0 + c); ldC = np.sum(np.log(D), -1) + np.log1p(c)
    rk = K[None, None, :] - m["K"]; cK = np.einsum("abi,abij,abj->ab", rk, m["CKinv"], rk)
    cO = ((O - m["O"]) / D_O) ** 2
    cQ = ((Q - m["Q"]) / D_Q) ** 2
    return dict(C=cC, K=cK, O=cO, Q=cQ, ldC=ldC, ldK=m["CKld"])


D_O = D_Q = None


def lnBF(cF, cL, axesF, axesL):
    """cF over (r?, s); cL over (r?, m, s): uniform priors; returns ln <L_F> - ln <L_L>."""
    return (logsumexp(-0.5 * cF) - math.log(cF.size)) - (logsumexp(-0.5 * cL) - math.log(cL.size))


def joint_arrays(ch, probes, det=False):
    F = np.zeros((NR, NS)); L = np.zeros((NR, NM, NS))
    for p in probes:
        x = ch[p] + (ch["ldC"] if (det and p == "C") else 0) + (ch["ldK"] if (det and p == "K") else 0)
        if x.ndim == 3:
            F += x[:, 0]; L += x[:, 1:]
        else:
            F += x[0][None]; L += x[1:][None]
    return F, L


def word(minF, minL, delta, N):
    pF, pL = chi2dist.sf(minF, N), chi2dist.sf(minL, N)
    if pF < EXCL and pL < EXCL: return "BOTH EXCLUDED"
    if delta >= GAP: return "FORM B PREFERRED"
    if delta <= -GAP: return "PREDICTED HALO PREFERRED"
    return "LEVEL"


NPTS = {"C": 39, "K": 9, "O": 1, "Q": 1}
JOINTS = {"J4": ("C", "K", "O", "Q"), "J3": ("C", "K", "O")}


def score_joint(ch, probes):
    F, L = joint_arrays(ch, probes)
    N = sum(NPTS[p] for p in probes)
    deltas = [float(L[r].min() - F[r].min()) for r in range(NR)]
    words = [word(F[r].min(), L[r].min(), deltas[r], N) for r in range(NR)]
    w = words[0] if len(set(words)) == 1 else "LEVEL (R0 dependent)"
    return dict(lnBF=float(lnBF(F, L, 0, 0)), delta=deltas, words=words, word=w, N=N)


def per_probe(ch, p, ir):
    x = ch[p]
    if x.ndim == 3:
        Fa, La = x[ir, 0], x[ir, 1:]; Fm, Lm = x[:, 0], x[:, 1:]
    else:
        Fa, La = x[0], x[1:]; Fm, Lm = Fa, La
    delta = float(La.min() - Fa.min())
    return dict(delta=delta, profile_LR=math.exp(0.5 * delta), lnBF_at_R0=float(lnBF(Fa, La, 0, 0)), lnBF_R0marg=float(lnBF(Fm, Lm, 0, 0)),
                minF=float(Fa.min()), minL=float(La.min()))


def product_lnBF(ch, probes):
    return float(sum(per_probe(ch, p, 0)["lnBF_R0marg"] for p in probes))


def score_all(m, V, K, O, Q, st, nf):
    ch = chi2_parts(m, V, K, O, Q, st, nf)
    out = {}
    for j, pr in JOINTS.items():
        s = score_joint(ch, pr); s["lnBF_product"] = product_lnBF(ch, pr); out[j] = s
    return out, ch


# ------------------------------------------------------------------ mocks
def posterior_draws(rng, ch, probes, truth, n):
    F, L = joint_arrays(ch, probes)
    if truth == "F":
        w = np.exp(-0.5 * (F - F.min())).ravel(); w /= w.sum(); k = rng.choice(w.size, n, p=w)
        r, s = np.unravel_index(k, F.shape); return r, np.zeros(n, int), s
    w = np.exp(-0.5 * (L - L.min())).ravel(); w /= w.sum(); k = rng.choice(w.size, n, p=w)
    r, mm, s = np.unravel_index(k, L.shape); return r, mm + 1, s


def run_job(args):
    foot, truth, jname, n, seed = args
    fn = os.path.join(HERE, "mocks", f"mocks_{foot}_{truth}_{jname}.npz")
    if os.path.exists(fn):
        return fn
    global D_O, D_Q
    d = load_data(); D_O, D_Q = d["sO"], d["sQ"]
    m = models(d, foot); rng = np.random.default_rng(seed)
    _, ch0 = score_all(m, d["V"], d["K"], d["O"], d["Q"], d["st"], d["nf"])
    r, mi, s = posterior_draws(rng, ch0, JOINTS[jname], truth, n)
    LK = np.linalg.cholesky(d["covK"])
    res = {k: [] for k in ("J4_lnBF", "J3_lnBF", "J4_prod", "J3_prod", "J4_word", "J3_word", "J4_delta", "J3_delta")}
    for i in range(n):
        T = m["C"][r[i], mi[i], s[i]]
        Vm = T * (1.0 + d["nf"] * rng.standard_normal()) + d["st"] * rng.standard_normal(len(T))
        Km = m["K"][mi[i], s[i]] + LK @ rng.standard_normal(9)
        Om = m["O"][mi[i], s[i]] + d["sO"] * rng.standard_normal()
        Qm = m["Q"][r[i], mi[i], s[i]] + d["sQ_meas"] * rng.standard_normal()
        o, _ = score_all(m, Vm, Km, Om, Qm, None, d["nf"])
        for j in ("J4", "J3"):
            res[f"{j}_lnBF"].append(o[j]["lnBF"]); res[f"{j}_prod"].append(o[j]["lnBF_product"])
            res[f"{j}_word"].append(o[j]["word"]); res[f"{j}_delta"].append(o[j]["delta"])
    os.makedirs(os.path.join(HERE, "mocks"), exist_ok=True)
    np.savez_compressed(fn, r=r, m=mi, s=s, **{k: np.array(v) for k, v in res.items()})
    return fn


def mocks(n=2000):
    from multiprocessing import Pool
    jobs = []; seed = 20261203
    for fi, foot in enumerate(FOOTS):
        for ti, truth in enumerate(("F", "L")):
            for ji, j in enumerate(("J3", "J4")):
                jobs.append((foot, truth, j, n, seed + 100 * fi + 10 * ti + ji))
    with Pool(4) as pool:
        for fn in pool.imap_unordered(run_job, jobs):
            print("done", os.path.relpath(fn, ROOT), flush=True)


# ------------------------------------------------------------------ main
def main():
    global D_O, D_Q
    d = load_data(); D_O, D_Q = d["sO"], d["sQ"]
    P("DR4MJ1, POST HOC consolidation of four Gaia DR4 Milky Way probes. Information only; changes no registered or lane label.")
    P("Form B (RM-v) against LCDM's halo predicted in advance (LFL1; four masses). Self-built curve and vertical force: not independent of the theory's author.")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    P(f"pins: {'all match' if not _bad else 'MISMATCH ' + ', '.join(_bad)}; curve file R0 {d['R0_file']}; 39 points; KZD1 9 cells; OCR1 s {d['O']:+.4f} +- {d['sO']:.4f}; QAC1 g {d['Q']*1e10:.3f} +- {d['sQ']*1e10:.3f} (meas only {d['sQ_meas']*1e10:.3f}) e-10")
    res = {"per_probe": {}, "joint": {}, "checks": {}, "twins": {}, "calibration": {}}
    allok = True
    for foot in FOOTS:
        m = models(d, foot)
        o, ch = score_all(m, d["V"], d["K"], d["O"], d["Q"], d["st"], d["nf"])
        P(f"\n===== [{foot}] per probe (profile Delta = chi2_halo - chi2_formB; LR = exp(Delta/2); BF = <L_F>/<L_L>, uniform s, masses, R0)")
        pp = {}
        for p, ir in (("C", IR_C), ("K", 0), ("O", 0), ("Q", IR_Q)):
            x = per_probe(ch, p, ir); pp[p] = x
            P(f"  {p}: chi2 F {x['minF']:7.3f}  halo {x['minL']:7.3f}  Delta {x['delta']:+7.3f}  profile LR F:L {x['profile_LR']:6.3f}  "
              f"BF at lane R0 {math.exp(x['lnBF_at_R0']):7.3f}  BF R0-marginal {math.exp(x['lnBF_R0marg']):7.3f}")
        res["per_probe"][foot] = pp
        # K checks
        kd = d["K_stored"][foot]; kdel = kd["chi2_LCDM"][kd["LCDM_best_mass_index"]] - kd["chi2"]["RMv"]
        Oc = d["O_stored"][foot]
        dF_O = math.sqrt(ch["O"][0].min()); dL_O = math.sqrt(ch["O"][1:].min())
        dF_Q = math.sqrt(ch["Q"][IR_Q, 0].min()); dL_Q = math.sqrt(ch["Q"][IR_Q, 1:].min())
        ref = {"canonical": (-0.48, 2.35, 3.92), "alt": (0.23, 3.41, 3.08)}[foot]
        ck = {"C Delta": (pp["C"]["delta"], ref[0], 0.01), "C BF": (math.exp(pp["C"]["lnBF_at_R0"]), ref[1], 0.01),
              "K Delta": (pp["K"]["delta"], kdel, 0.05), "O d_B": (dF_O, Oc["d_B"], 0.01), "O d_L": (dL_O, Oc["d_L"], 0.01),
              "Q d_F": (dF_Q, ref[2], 0.05), "Q d_L": (dL_Q, 1.25, 0.05)}
        for k, (got, want, tol) in ck.items():
            ok = abs(got - want) <= tol + 5e-3 * (k in ("C Delta", "C BF"))   # stored references are rounded to 2 decimals
            allok &= ok; res["checks"][f"{foot}|{k}"] = dict(got=got, want=want, tol=tol, ok=bool(ok))
        P("  K checks: " + "; ".join(f"{k} {v[0]:+.3f} vs {v[1]:+.3f} {'PASS' if res['checks'][f'{foot}|{k}']['ok'] else 'FAIL'}" for k, v in ck.items()))
        P(f"  [{foot}] joint (shared s, M, R0 once):")
        res["joint"][foot] = {}
        for j in ("J3", "J4"):
            x = o[j]; Fdet, Ldet = joint_arrays(ch, JOINTS[j], det=True)
            x["lnBF_det_info"] = float(lnBF(Fdet, Ldet, 0, 0))
            P(f"    {j} {'(carries the word)' if j == 'J3' else '(printed beside)'}: BF F:L {math.exp(x['lnBF']):8.3f} (ln {x['lnBF']:+.3f}); "
              f"Delta at R0 8.122/8.178/8.275/8.34 " + " / ".join(f"{v:+.2f}" for v in x["delta"]) + f" -> {x['word']}; "
              f"product of per-probe BFs (wrong on purpose) {math.exp(x['lnBF_product']):8.3f} (ln {x['lnBF_product']:+.3f}); with determinant (information) {math.exp(x['lnBF_det_info']):.3f}")
            res["joint"][foot][j] = x
        # twins T1, T2 (noise-free universes)
        ir = 1; js = int(np.argmin(np.abs(SG - 1.0)))
        for tag, mi in (("T1 form-B universe", 0), ("T2 halo universe (1.17e12)", 3)):
            Vt = m["C"][ir, mi, js]; o2, _ = score_all(m, Vt, m["K"][mi, js], m["O"][mi, js], m["Q"][ir, mi, js], d["st"], d["nf"])
            good = all((o2[j]["lnBF"] > 0 and min(o2[j]["delta"]) > 0) if mi == 0 else (o2[j]["lnBF"] < 0 and max(o2[j]["delta"]) < 0) for j in JOINTS)
            res["twins"][f"{foot}|{tag}"] = dict(ok=bool(good), **{j: dict(lnBF=o2[j]["lnBF"], delta=o2[j]["delta"], word=o2[j]["word"]) for j in JOINTS})
            P(f"  {tag}: " + "; ".join(f"{j} ln BF {o2[j]['lnBF']:+.2f}, Delta {min(o2[j]['delta']):+.2f}..{max(o2[j]['delta']):+.2f} ({o2[j]['word']})" for j in ("J3", "J4"))
              + f" -> {'PASS' if good else 'FAIL'}")
    # calibration
    P("\n===== calibration (posterior-predictive mocks; floors not drawn; mocks cannot carry a model-mapping failure like QAC1's)")
    have = all(os.path.exists(os.path.join(HERE, "mocks", f"mocks_{f}_{t}_{j}.npz")) for f in FOOTS for t in "FL" for j in JOINTS)
    if not have:
        P("  mocks missing: run --mocks first")
    else:
        for foot in FOOTS:
            for j in ("J3", "J4"):
                A = {t: np.load(os.path.join(HERE, "mocks", f"mocks_{foot}_{t}_{j}.npz")) for t in "FL"}
                xF, xL = A["F"][f"{j}_lnBF"], A["L"][f"{j}_lnBF"]; obs = res["joint"][foot][j]["lnBF"]
                fF, fL = float(gaussian_kde(xF)(obs)[0]), float(gaussian_kde(xL)(obs)[0])
                inside = min(xF.min(), xL.min()) <= obs <= max(xF.max(), xL.max())
                odds = fF / fL if (inside and fL > 0) else float("nan")
                wF = {w: float(np.mean(A["F"][f"{j}_word"] == w)) for w in set(A["F"][f"{j}_word"])}
                wL = {w: float(np.mean(A["L"][f"{j}_word"] == w)) for w in set(A["L"][f"{j}_word"])}
                pF = wF.get("FORM B PREFERRED", 0.0); pL = wL.get("PREDICTED HALO PREFERRED", 0.0)
                tailF, tailL = float(np.mean(xF <= obs)), float(np.mean(xL >= obs))
                # T3: product vs joint over the mocks (1:1, both truths)
                def logloss(a, b):
                    return float(np.mean(np.concatenate([np.logaddexp(0, -a), np.logaddexp(0, b)])))
                pa, pb = A["F"][f"{j}_prod"], A["L"][f"{j}_prod"]
                ll_j, ll_p = logloss(xF, xL), logloss(pa, pb)
                mj, mp = float(np.mean(np.abs(np.concatenate([xF, xL])))), float(np.mean(np.abs(np.concatenate([pa, pb]))))
                dobs = abs(res["joint"][foot][j]["lnBF_product"] - obs)
                t3 = dobs >= 0.1 and mp > mj and ll_p > ll_j
                # empirical calibration of the nominal BF: fraction form-B-true among mocks with ln BF near obs
                c = dict(lnBF_obs=obs, n=(len(xF), len(xL)), kde_F=fF, kde_L=fL, calibrated_odds=odds,
                         P_formB_calibrated=odds / (1 + odds) if odds == odds else float("nan"), P_formB_nominal=1 / (1 + math.exp(-obs)),
                         lnBF_q_F=np.percentile(xF, [16, 50, 84]).tolist(), lnBF_q_L=np.percentile(xL, [16, 50, 84]).tolist(),
                         words_F=wF, words_L=wL, power_F=pF, power_L=pL, tail_F_below=tailF, tail_L_above=tailL,
                         T3=dict(ok=bool(t3), d_obs=dobs, mean_abs_joint=mj, mean_abs_product=mp, logloss_joint=ll_j, logloss_product=ll_p))
                res["calibration"][f"{foot}|{j}"] = c
                med_ok = float(np.median(xF)) > 0 and float(np.median(xL)) < 0
                res["twins"][f"{foot}|{j}|T1/T2 mock medians"] = dict(ok=bool(med_ok), med_F=float(np.median(xF)), med_L=float(np.median(xL)))
                res["twins"][f"{foot}|{j}|T3"] = c["T3"]
                P(f"  [{foot}] {j}: ln BF obs {obs:+.3f}; form-B-true ln BF 16/50/84 % " + "/".join(f"{v:+.2f}" for v in c["lnBF_q_F"])
                  + "; halo-true " + "/".join(f"{v:+.2f}" for v in c["lnBF_q_L"]))
                P(f"      calibrated odds F:L (1:1 prior) {odds:.3f} -> P(form B) {c['P_formB_calibrated']:.3f} (nominal {c['P_formB_nominal']:.3f}); "
                  f"tails: form-B-true below obs {tailF:.3f}, halo-true above obs {tailL:.3f}")
                P(f"      power: FORM B PREFERRED when form B true {pF:.3f} (wrong side {wF.get('PREDICTED HALO PREFERRED', 0):.3f}); "
                  f"PREDICTED HALO PREFERRED when halo true {pL:.3f} (wrong side {wL.get('FORM B PREFERRED', 0):.3f}); words F-true {wF}; L-true {wL}")
                P(f"      T3 product vs joint: |d ln BF| at data {dobs:.3f}; mean |ln BF| joint {mj:.3f} product {mp:.3f}; log-loss joint {ll_j:.4f} product {ll_p:.4f} -> {'BITES' if t3 else 'FAILS'}; "
                  f"T1/T2 mock medians {'PASS' if med_ok else 'FAIL'}")
    res["checks_all_pass"] = bool(allok)
    P(f"\nreproduction checks: {'ALL PASS' if allok else 'SOME FAIL (see above)'}")
    json.dump(res, open(os.path.join(HERE, "dr4mj1.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))
    open(os.path.join(HERE, "dr4mj1.out"), "w").write("\n".join(OUT) + "\n")


def t4():
    """Twin T4: mutate one curve point in a scratch copy; the pin must stop the run; with the pin bypassed, ln BF_J3 moves."""
    import subprocess, tempfile
    A = json.load(open(os.path.join(ROOT, F_CURVE))); R = np.array(A["curve"]["R"]); k = int(np.argmin(np.abs(R - 16.24)))
    A["curve"]["V"][k] = float(A["curve"]["V"][k]) * 1.10
    tmp = os.path.join(tempfile.gettempdir(), "dr4mj1_t4_curve.json"); json.dump(A, open(tmp, "w"))
    env = dict(os.environ, DR4MJ1_CURVE=tmp)
    a = subprocess.run([sys.executable, "-I", "-B", __file__, "--joint-only"], env=env, capture_output=True, text=True)
    b = subprocess.run([sys.executable, "-I", "-B", __file__, "--joint-only"], env=dict(env, DR4MJ1_NOPIN="1"), capture_output=True, text=True)
    c = subprocess.run([sys.executable, "-I", "-B", __file__, "--joint-only"], capture_output=True, text=True)
    jb, jc = json.loads(b.stdout.strip().splitlines()[-1]), json.loads(c.stdout.strip().splitlines()[-1])
    caught = a.returncode == 3 and "PIN CHECK FAILED" in a.stdout
    lines = [f"T4 mutated point: R = {R[k]:.2f} kpc, V x 1.10 (scratch copy, not in the record)",
             f"  pin check: return code {a.returncode}; {a.stdout.strip().splitlines()[-1] if a.stdout.strip() else ''} -> {'CAUGHT' if caught else 'NOT CAUGHT'}"]
    ok = caught
    for foot in FOOTS:
        dd = jb[foot]["J3"] - jc[foot]["J3"]; ok &= abs(dd) >= 0.1
        lines.append(f"  [{foot}] ln BF_J3 clean {jc[foot]['J3']:+.3f}, mutated {jb[foot]['J3']:+.3f} (moves {dd:+.3f}); J4 {jc[foot]['J4']:+.3f} -> {jb[foot]['J4']:+.3f}")
    lines.append(f"T4 -> {'PASS' if ok else 'FAIL'}")
    os.remove(tmp)
    print("\n".join(lines)); open(os.path.join(HERE, "dr4mj1_t4.out"), "w").write("\n".join(lines) + "\n")


def joint_only():
    global D_O, D_Q
    d = load_data(); D_O, D_Q = d["sO"], d["sQ"]; out = {}
    for foot in FOOTS:
        m = models(d, foot); o, _ = score_all(m, d["V"], d["K"], d["O"], d["Q"], d["st"], d["nf"])
        out[foot] = {j: o[j]["lnBF"] for j in JOINTS}; out[foot]["delta"] = {j: o[j]["delta"] for j in JOINTS}
    print(json.dumps(out))


if __name__ == "__main__":
    if "--mocks" in sys.argv: mocks()
    elif "--t4" in sys.argv: t4()
    elif "--joint-only" in sys.argv: joint_only()
    else: main()
