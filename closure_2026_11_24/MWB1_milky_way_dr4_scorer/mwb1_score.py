#!/usr/bin/env python3
"""MWB1: score form B's sealed Milky Way rows (CFG553, sealed 2026-10-10) on Gaia DR4 analyses.

Criteria: FROZEN_CRITERIA.md (committed alone, 4126da29dc). Decision: prep_2026/gaia_dr4_prep/
OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md. Offline. kappa = 1/2 FITTED; footings never pooled; not theory closed.

Usage:
  python3 -B mwb1_score.py --selftest                    checks C1-C7 (exit 1 if any fails)
  python3 -B mwb1_score.py --dr3-rehearsal               Ou+24 and Eilers+19 through the scorer: DR3, NON-SCORING
  python3 -B mwb1_score.py --score A.json [B.json ...]   score DR4 analyses (each separately, then the common label)
  MWB1_MUTATE=1 / =2: the twins of criteria section 5 (exit 1 = DETECTED).

Measurement file schema (JSON):
  {"id": "...", "R0_kpc": 8.2, "gaia_release": "DR4", "published": "YYYY-MM-DD", "ref": "arXiv:...",
   "curve": {"R": [...], "V": [...], "sigma_stat": [...], "norm_frac": 0.0, "R_stretch_frac": 0.0},
   "scalars": {"P1_Kz11_R0": {"value": v, "sigma_stat": s, "sigma_sys": t}, ...}}
Scalar names are CFG553's band names (P1_Kz11_R0, P2_V20, P2_Vc_R0, P2_slope_15_22, P2_slope_15_27.5, P3_*, P4_sigz_thin_R0,
P5_V30 ... P5_mean_30_60).
"""
import hashlib, json, math, os, shutil, sys, tempfile
import numpy as np
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SEALED = os.path.join(REPO, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")
DECISION = os.path.join(REPO, "prep_2026", "gaia_dr4_prep", "OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md")
SEALED_SHA = "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9"
DECISION_SHA = "f060081b6fe77b3555539f178026cf4192040d917626525750e2fc86951da667"
DATA = os.path.join(REPO, "real_research", "data")
MUTATE = os.environ.get("MWB1_MUTATE", "0")
FOOTS = ("canonical", "alt")
R0_SET = (8.122, 8.178, 8.275, 8.34)
VAR = ["B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"]
VERTICAL = ("P1_", "P3_", "P4_")
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def load_sealed(path=SEALED):
    if sha(path) != SEALED_SHA:
        raise SystemExit(f"REFUSED: {os.path.basename(path)} sha256 is not the sealed {SEALED_SHA[:12]}")
    if sha(DECISION) != DECISION_SHA:
        raise SystemExit(f"REFUSED: the decision file sha256 is not {DECISION_SHA[:12]}")
    return json.load(open(path))


# ------------------------------------------------------------------ the sealed models
class Sealed:
    def __init__(self, d):
        self.d = d
        self.s = np.array(d["settings"]["s_list"])
        self.R2 = np.array(d["grids"]["P2_R"]); self.R5 = np.array(d["grids"]["P5_R"])
        self.Rc = np.concatenate([self.R2, self.R5])
        self.floors = d["settings"]["floors"]
        self.sg = np.linspace(self.s[0], self.s[-1], 201)

    def name(self, model):   # MUTATE 1 swaps the framework's in-plane model and the rival
        if MUTATE == "1":
            return {"RMv": "NFW", "NFW": "RMv"}.get(model, model)
        return model

    def var(self, model, foot, v):
        m = self.name(model)
        if m == "NFW":
            return self.d["predictions"]["footing_independent"]["NFW"][v]
        return self.d["predictions"][foot][m][v]

    def band(self, model, foot, q):
        m = self.name(model)
        b = self.d["bands"][foot][m][q]
        a = np.array(b["at_s"]); return float(a.min()), float(a.max()), np.array(a)

    def curve_at_s(self, model, foot):
        """(5, len(Rc)) in-plane V_c on the combined P2 + P5 grid at the five tabulated s."""
        return np.array([np.concatenate([np.array(self.var(model, foot, v)["P2"]["Vc"]),
                                         np.array(self.var(model, foot, v)["P5"]["Vc"])]) for v in VAR])

    def curve(self, model, foot, R):
        """(201, len(R)) model V on the fine s grid at radii R (linear in s, linear in R)."""
        C = self.curve_at_s(model, foot)
        CR = np.array([np.interp(R, self.Rc, c) for c in C])
        return np.array([[np.interp(s, self.s, CR[:, j]) for j in range(len(R))] for s in self.sg])


# ------------------------------------------------------------------ rules
def dist(m, sig, lo, hi):
    if lo <= m <= hi:
        return 0.0
    return min(abs(m - lo), abs(m - hi)) / sig


def label(cons_F, excl_F, cons_R, excl_R):
    if cons_F and excl_R:
        return "FRAMEWORK-SUPPORTED"
    if excl_F and cons_R:
        return "FRAMEWORK-EXCLUDED"
    if excl_F and excl_R:
        return "BOTH EXCLUDED"
    return "NOT DIAGNOSTIC"


def scalar_label(m, sig, F, R):
    dF, dR = dist(m, sig, *F), dist(m, sig, *R)
    return label(dF <= 2, dF >= 3, dR <= 2, dR >= 3), dF, dR


def vertical_scalar(m, sig, bands):
    ds = [dist(m, sig, lo, hi) for lo, hi in bands]
    return ("EXCLUDED (vertical)" if min(ds) >= 3 else "NO VERDICT FOR FORM B"), min(ds)


def slope(R, V, E, lo, hi):   # CFG532's weighted log-log estimator
    m = (R >= lo) & (R <= hi)
    if m.sum() < 3:
        return None
    x, y, w = np.log(R[m]), np.log(V[m]), (V[m] / E[m]) ** 2
    A = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    b = C @ (A.T @ (w * y))
    return float(b[1]), float(math.sqrt(C[1, 1])), int(m.sum())


def chi2_min(S, model, foot, R, V, stat, norm_frac, floor):
    M = S.curve(model, foot, R)
    best = None
    for k in range(len(S.sg)):
        u = norm_frac * V
        C = np.diag(stat ** 2 + (floor * M[k]) ** 2) + np.outer(u, u)
        r = V - M[k]
        c2 = float(r @ np.linalg.solve(C, r))
        if best is None or c2 < best[0]:
            best = (c2, float(S.sg[k]))
    return best


def score_curve(S, A, foot, R0_used):
    c = A["curve"]
    R = np.array(c["R"]) * 8.122 / R0_used
    V = np.array(c["V"]); st = np.array(c["sigma_stat"]); nf = float(c.get("norm_frac", 0.0))
    keep = (R >= S.Rc[0]) & (R <= S.Rc[-1])
    out = {"dropped_outside_grid": int((~keep).sum())}
    R, V, st = R[keep], V[keep], st[keep]
    res = {}
    for model in ("RMv", "NFW", "PD"):
        if model == "PD":
            res[model] = chi2_min(S, model, foot, R, V, st, nf, S.floors["P2"]); continue
        res[model] = chi2_min(S, model, foot, R, V, st, nf, S.floors["P2"])
    N = len(R)
    pF, pR = chi2dist.sf(res["RMv"][0], N), chi2dist.sf(res["NFW"][0], N)
    out["P2_vector"] = dict(N=N, chi2_RMv=res["RMv"][0], s_RMv=res["RMv"][1], p_RMv=float(pF),
                            chi2_NFW=res["NFW"][0], s_NFW=res["NFW"][1], p_NFW=float(pR), chi2_PD_info=res["PD"][0],
                            dchi2_NFW_minus_RMv=res["NFW"][0] - res["RMv"][0],
                            label=label(pF >= 0.0455, pF < 0.0027, pR >= 0.0455, pR < 0.0027))
    # curve-derived scalars
    E = np.hypot(st, nf * V)
    for q, (lo, hi) in (("P2_slope_15_22", (15.0, 22.0)), ("P2_slope_15_27.5", (15.0, 27.5))):
        sl = slope(R, V, st, lo, hi)
        if sl:
            out[q] = dict(value=sl[0], sigma=sl[1], n=sl[2])
    for q, r in (("P2_V20", 20.0), ("P2_Vc_R0", 8.122), ("P5_V30", 30.0), ("P5_V40", 40.0), ("P5_V50", 50.0), ("P5_V60", 60.0)):
        if R.min() <= r <= R.max():
            out[q] = dict(value=float(np.interp(r, R, V)), sigma=float(np.interp(r, R, E)))
    return out


def score_analysis(S, A):
    """-> {footing: {row: label}} plus the detail; R0 robustness applied to every in-plane row."""
    result = {}
    for foot in FOOTS:
        rows, detail = {}, {}
        r0s = [float(A["R0_kpc"])] + [r for r in R0_SET if abs(r - float(A["R0_kpc"])) > 1e-9]
        per_r0 = []
        for r0 in (r0s if "curve" in A else [float(A["R0_kpc"])]):
            lab = {}
            if "curve" in A:
                sc = score_curve(S, A, foot, r0)
                lab["P2_vector"] = sc["P2_vector"]["label"]
                for q, v in sc.items():
                    if q.startswith(("P2_slope", "P2_V", "P5_")):
                        lab[q] = scalar_label(v["value"], v["sigma"], S.band("RMv", foot, q)[:2], S.band("NFW", foot, q)[:2])[0]
                if r0 == r0s[0]:
                    detail["curve"] = sc
            per_r0.append(lab)
        if per_r0 and per_r0[0]:
            for q in per_r0[0]:
                labs = {p.get(q) for p in per_r0}
                rows[q] = per_r0[0][q] if len(labs) == 1 else "NOT DIAGNOSTIC (R0 dependent)"
        for q, v in A.get("scalars", {}).items():
            sig = math.hypot(v["sigma_stat"], v.get("sigma_sys", 0.0))
            if q.startswith(VERTICAL):
                bands = [S.band(m, foot, q)[:2] for m in ("RMv", "RMphi", "PD")]
                rows[q], d = vertical_scalar(v["value"], sig, bands)
                detail[q] = dict(value=v["value"], sigma=sig, d_bracket=d, bracket=bands)
            elif q not in rows:
                lab, dF, dR = scalar_label(v["value"], sig, S.band("RMv", foot, q)[:2], S.band("NFW", foot, q)[:2])
                rows[q] = lab; detail[q] = dict(value=v["value"], sigma=sig, d_F=dF, d_R=dR)
        result[foot] = dict(labels=rows, detail=detail)
    return result


def common(results):
    out = {}
    for foot in FOOTS:
        keys = set().union(*[r[foot]["labels"].keys() for r in results])
        out[foot] = {}
        for q in sorted(keys):
            labs = {r[foot]["labels"].get(q) for r in results if q in r[foot]["labels"]}
            out[foot][q] = labs.pop() if len(labs) == 1 else "NOT DIAGNOSTIC (analysis dependent)"
    return out


# ------------------------------------------------------------------ checks
def selftest(S, sealed_path):
    ok = []
    def check(c, msg):
        ok.append(bool(c)); P(("PASS " if c else "FAIL ") + msg)
    # C1
    tmp = tempfile.mkdtemp(); bad = os.path.join(tmp, "x.json"); shutil.copy(sealed_path, bad)
    b = bytearray(open(bad, "rb").read()); b[-2] ^= 1; open(bad, "wb").write(bytes(b))
    try:
        load_sealed(bad); refused = False
    except SystemExit:
        refused = True
    check(sha(sealed_path) == SEALED_SHA and refused, "C1 hash gate: sealed JSON and decision accepted; one changed byte refused")
    # C2
    dev = 0.0
    for foot in FOOTS:
        for m in ("RMv", "NFW"):
            for q in ("P2_V20", "P2_slope_15_27.5"):
                lo, hi, _ = S.band(m, foot, q); b0 = S.d["bands"][foot][S.name(m)][q]
                dev = max(dev, abs(lo - b0["lo"]), abs(hi - b0["hi"]))
    check(dev < 1e-12, f"C2 census bands equal CFG553's lo/hi (max dev {dev:.1e})")
    # C3 / C4 injections on the sealed radii
    R = S.Rc.copy()
    c3, c4 = True, True
    for foot in FOOTS:
        truthF = S.curve_at_s("RMv", foot)[2] if MUTATE != "1" else Sealed.curve_at_s(S, "RMv", foot)[2]
        A = {"id": "inj", "R0_kpc": 8.122, "curve": {"R": list(R), "V": list(truthF), "sigma_stat": list(0.01 * truthF), "norm_frac": 0.0}}
        sc = score_curve(S, A, foot, 8.122)["P2_vector"]
        P(f"    C3 {foot}: RM-v truth -> chi2 RMv {sc['chi2_RMv']:.2f} (p {sc['p_RMv']:.3f}), NFW {sc['chi2_NFW']:.2f}; label {sc['label']}")
        c3 &= sc["p_RMv"] >= 0.0455
        truthR = np.array(S.d["predictions"]["footing_independent"]["NFW"]["B1_s1"]["P2"]["Vc"] + S.d["predictions"]["footing_independent"]["NFW"]["B1_s1"]["P5"]["Vc"])
        A["curve"].update(V=list(truthR), sigma_stat=list(0.01 * truthR))
        sc = score_curve(S, A, foot, 8.122)["P2_vector"]
        P(f"    C4 {foot}: NFW truth -> dchi2 (NFW - RMv) {sc['dchi2_NFW_minus_RMv']:+.2f}; label {sc['label']}")
        c4 &= sc["dchi2_NFW_minus_RMv"] <= -9
    check(c3, "C3 an RM-v-truth curve (1 % errors) reads consistent for RM-v on both footings")
    check(c4, "C4 an NFW-truth curve (1 % errors) prefers the NFW by dchi2 <= -9 on both footings")
    # C5
    Rt = np.linspace(15, 27.5, 12)
    k = slope(Rt, 200 * (Rt / 15) ** -0.5, np.full(12, 5.0), 15, 27.5)[0]; f = slope(Rt, np.full(12, 200.0), np.full(12, 5.0), 15, 27.5)[0]
    check(abs(k + 0.5) < 1e-6 and abs(f) < 1e-6, f"C5 slope estimator: Kepler {k:+.7f}, flat {f:+.7f}")
    # C6
    c6 = True
    for foot in FOOTS:
        bands = [S.band(m, foot, "P1_Kz11_R0")[:2] for m in ("RMv", "RMphi", "PD")]
        top_round = max(bands[0][1], bands[1][1]); pd_lo = bands[2][0]
        if pd_lo > top_round:
            mid, gap = 0.5 * (top_round + pd_lo), pd_lo - top_round
            l1, _ = vertical_scalar(mid, gap / 4, bands)
            l2, _ = vertical_scalar(min(b[0] for b in bands) - 10.0, 2.0, bands)
            P(f"    C6 {foot}: gap {top_round:.2f}-{pd_lo:.2f}; midpoint at sigma gap/4 -> {l1}; 10 below the bracket at sigma 2 -> {l2}")
            c6 &= l1 == "NO VERDICT FOR FORM B" and l2 == "EXCLUDED (vertical)"
        else:
            P(f"    C6 {foot}: no gap between the round bands and PD")
    check(c6, "C6 vertical bracket: inside the gap reads NO VERDICT; far below reads EXCLUDED (vertical); never SUPPORTED")
    # C7
    G, Ms, kpc = 6.674e-11, 1.989e30, 3.0857e19
    nu = lambda y: 1.0 / (1.0 - np.exp(-np.sqrt(y)))
    Mb = (S.d["settings"]["census_stars"] + 1.2e10) * Ms
    worst, worst_avg = 0.0, 0.0
    th = np.linspace(0.0, math.pi, 2001); wt = np.sin(th) / np.sin(th).sum()
    for foot, eN in (("canonical", 0.000160), ("alt", 0.000110)):
        a0 = S.d["settings"]["a0_SI"][foot]
        for r in [15.0, 20.0, 27.0, 30.0, 40.0, 50.0, 60.0]:
            gN = G * Mb / (r * kpc) ** 2; ge = eN * a0
            g0 = nu(gN / a0) * gN
            g1 = nu((gN + ge) / a0) * (gN + ge) - nu(ge / a0) * ge
            if r >= 27.0:
                worst = max(worst, abs(math.sqrt(g1 / g0) - 1))
            gx, gy = gN + ge * np.cos(th), ge * np.sin(th)
            gr = nu(np.hypot(gx, gy) / a0) * gx - nu(ge / a0) * ge * np.cos(th)
            avg = math.sqrt(float((wt * gr).sum()) / g0) - 1
            worst_avg = max(worst_avg, abs(avg))
            P(f"    C7 info {foot:<9} r {r:4.0f} kpc: dipole dV/V {math.sqrt(gr.min() / g0) - 1:+.2%} .. {math.sqrt(gr.max() / g0) - 1:+.2%}; "
              f"direction average {avg:+.4%}")
    c7 = worst < 0.01
    ok_c7 = ("PASS " if c7 else "FAILED AS FROZEN (A1: information) ")
    P(ok_c7 + f"C7 actual-field external field, aligned 1-D formula: max |dV/V| {worst:.2%} at 27-60 kpc, both footings (< 1 %)")
    check(worst_avg < 0.001, f"C7b (A1) direction-averaged dV/V below 0.1 % at 15-60 kpc, both footings (max {worst_avg:.4%})")
    return all(ok)


# ------------------------------------------------------------------ DR3 rehearsal
def load_tsv(path):
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    hdr = rows[0]; arr = np.array([[float(x) for x in r] for r in rows[1:]])
    return {h: arr[:, i] for i, h in enumerate(hdr)}


def dr3(S):
    ou = load_tsv(os.path.join(DATA, "mw_rc_ou2024_table1.tsv"))
    el = load_tsv(os.path.join(DATA, "mw_rc_eilers2019_table1.tsv"))
    ouR, ouV, ouE = ou["R_kpc"], ou["vc_kms"], 0.5 * (ou["sig_plus"] + ou["sig_minus"])
    elR, elV, elE = el["R_kpc"], el["vc_kms"], 0.5 * (el["sig_plus"] + el["sig_minus"])
    A = [{"id": "Ou+24 (Gaia DR3) REHEARSAL", "R0_kpc": 8.178,
          "curve": {"R": list(ouR), "V": list(ouV), "sigma_stat": list(np.hypot(ouE, np.where(ouR <= 22.0, 0.03, 0.15) * ouV)), "norm_frac": 0.03},
          "scalars": {"P1_Kz11_R0": {"value": 66.4, "sigma_stat": 2.2, "sigma_sys": 0.0}}},
         {"id": "Eilers+19 (Gaia DR2) REHEARSAL", "R0_kpc": 8.122,
          "curve": {"R": list(elR), "V": list(elV), "sigma_stat": list(np.hypot(elE, 0.03 * elV)), "norm_frac": 0.03}}]
    res = []
    for a in A:
        r = score_analysis(S, a); res.append(r)
        P(f"\n== {a['id']}: DR3-era data, NON-SCORING (a code-path rehearsal) ==")
        for foot in FOOTS:
            P(f"  [{foot}]")
            sc = r[foot]["detail"].get("curve", {})
            if sc:
                v = sc["P2_vector"]
                P(f"    P2 vector: N {v['N']} (dropped {sc['dropped_outside_grid']}), chi2 RM-v {v['chi2_RMv']:.1f} (p {v['p_RMv']:.2e}, s {v['s_RMv']:.3f}), "
                  f"NFW {v['chi2_NFW']:.1f} (p {v['p_NFW']:.2e}), dchi2 NFW-RMv {v['dchi2_NFW_minus_RMv']:+.1f}; PD info {v['chi2_PD_info']:.1f}")
                for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0", "P5_V30"):
                    if q in sc:
                        F = S.band("RMv", foot, q)[:2]; R = S.band("NFW", foot, q)[:2]
                        P(f"    {q}: data {sc[q]['value']:.4g} +- {sc[q]['sigma']:.3g}; RM-v band {F[0]:.4g}..{F[1]:.4g}; NFW {R[0]:.4g}..{R[1]:.4g}")
            for q, l in sorted(r[foot]["labels"].items()):
                P(f"    {q:<18} {l}")
    P("\n== common label across the two rehearsal curves (DR3-era, NON-SCORING) ==")
    for foot, rows in common(res).items():
        P(f"  [{foot}] " + "; ".join(f"{q}: {l}" for q, l in rows.items()))
    return res


def main():
    sealed_path = SEALED
    if MUTATE == "2":
        tmp = tempfile.mkdtemp(); sealed_path = os.path.join(tmp, "cfg553_predictions.json"); shutil.copy(SEALED, sealed_path)
        b = bytearray(open(sealed_path, "rb").read()); b[100] ^= 1; open(sealed_path, "wb").write(bytes(b))
        try:
            load_sealed(sealed_path)
        except SystemExit as e:
            P(f"MUTATE 2: {e} -> DETECTED"); sys.exit(1)
        P("MUTATE 2: tampered JSON accepted -> NOT DETECTED"); sys.exit(0)
    S = Sealed(load_sealed(sealed_path))
    P(f"MWB1 scorer. sealed CFG553 {SEALED_SHA[:12]}, decision {DECISION_SHA[:12]}. kappa = 1/2 FITTED; footings never pooled; not theory closed.")
    if "--selftest" in sys.argv or MUTATE == "1":
        good = selftest(S, sealed_path)
        if MUTATE == "1":
            P("MUTATE 1 (RM-v <-> NFW swapped): " + ("NOT DETECTED" if good else "DETECTED")); sys.exit(0 if good else 1)
        P("SELFTEST " + ("ALL PASS" if good else "FAILED")); sys.exit(0 if good else 1)
    if "--dr3-rehearsal" in sys.argv:
        res = dr3(S)
        json.dump(res, open(os.path.join(HERE, "mwb1_dr3_rehearsal.json"), "w"), indent=1, default=float)
        return
    if "--score" in sys.argv:
        files = sys.argv[sys.argv.index("--score") + 1:]
        res = []
        for f in files:
            A = json.load(open(f))
            if A.get("gaia_release") != "DR4":
                raise SystemExit(f"REFUSED: {f} is not a Gaia DR4 analysis (decision 2026-11-24b section 4)")
            res.append(score_analysis(S, A)); P(f"{A['id']}: " + json.dumps({k: v['labels'] for k, v in res[-1].items()}))
        P("COMMON: " + json.dumps(common(res)))


if __name__ == "__main__":
    main()
