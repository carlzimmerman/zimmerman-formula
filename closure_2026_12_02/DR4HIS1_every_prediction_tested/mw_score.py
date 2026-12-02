#!/usr/bin/env python3
"""DR4HIS1, Milky Way rows: every Gaia DR4 Milky Way prediction of the record, classified and, where today's data allow,
scored as HISTORY by its own seal's rule. Lane criteria: FROZEN_CRITERIA.md (this folder). Governing decision:
prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02g_DR4_TEST_EVERY_PREDICTION.md.

kappa = 1/2 FITTED; canonical and alt footings never pooled; not theory closed. Self-built only: every measured number
below rests on the record's own DR4 curve (SB1), the only DR4 curve so far, not independent of the theory's author.
HISTORY rows are scored for the version that sealed them; they carry no weight for the adopted theory in either
direction. Nothing here says the data favour the framework.

Run (from the repository root, offline):  nice -n 15 python3 -B closure_2026_12_02/DR4HIS1_every_prediction_tested/mw_score.py
Writes, in this folder only: mw_score.out, mw_rows.json. Reads everything else read-only. The sealed MWB1 scorer is run
from a byte copy in a temporary directory (hash checked), never from its lane folder, never with --score/--dr3-rehearsal.
"""
import hashlib, importlib.util, json, math, os, re, shutil, socket, sys, tempfile


# ---- no network: every socket constructor refuses (set before anything else is imported)
def _no_net(*a, **k):
    raise OSError("network disabled in DR4HIS1 mw_score.py")


socket.socket = _no_net
socket.create_connection = _no_net

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT_TXT = os.path.join(HERE, "mw_score.out")
OUT_JSON = os.path.join(HERE, "mw_rows.json")

P_ = lambda *p: os.path.join(REPO, *p)
MWB1_SRC = P_("closure_2026_11_24", "MWB1_milky_way_dr4_scorer", "mwb1_score.py")
MWB1_SHA = "661cc415"                       # prefix pinned by the DR4TL1 inventory and DR4MWV1
CFG553 = P_("campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")
CFG553_SHA = "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9"
DECISION_24B = P_("prep_2026", "gaia_dr4_prep", "OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md")
S3 = P_("rebuild_2026_10_22", "S3_v3_mw_seals", "SEALED_V3_MW_DR4.json")
S3_SHA = "15b7e6ffb0a340248e111d83a4dd214492f0f2e3b2294e5ff23d6542da3b6160"
REL = P_("dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02", "milky_way")
CURVES = [("FROZEN (registered, scored)", os.path.join(REL, "frozen", "sb1_dr4_mwb1.json")),
          ("POST HOC DIAGNOSTIC (information only; h fit below 34.5 kpc)", os.path.join(REL, "diag_h_fit_lt_34p5", "sb1_dr4_mwb1.json"))]
SB1_OUT = P_("closure_2026_11_25", "SB1_self_built_dr4_curve", "sb1_dr4.out")
GD1_OS1 = {"V_last 173": P_("rebuild_2026_10_22", "GD1_route_e_mw_dr4", "gd1_route_e_mw_OS1_V173.out"),
           "V_last 229": P_("rebuild_2026_10_22", "GD1_route_e_mw_dr4", "gd1_route_e_mw_OS1_V229.out")}
FOOTS = ("canonical", "alt")
R0_SET = (8.122, 8.178, 8.275, 8.34)
HIST = "HISTORY: scored for the version that sealed it; no weight for the adopted theory"

LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ---------------------------------------------------------------- the sealed scorer, from a byte copy
def load_mwb1():
    if not sha(MWB1_SRC).startswith(MWB1_SHA):
        raise SystemExit("REFUSED: mwb1_score.py is not the pinned file")
    tmp = tempfile.mkdtemp(prefix="dr4his1_mwb1_")
    dst = os.path.join(tmp, "mwb1_score.py")
    shutil.copy(MWB1_SRC, dst)
    assert sha(dst) == sha(MWB1_SRC)
    spec = importlib.util.spec_from_file_location("mwb1_copy", dst)
    M = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(M)
    # the copy computes REPO from its own location; point its two read-only inputs at the repository files
    M.SEALED, M.DECISION = CFG553, DECISION_24B
    return M, tmp


# ---------------------------------------------------------------- S3 (v3) seal through the same interface
class S3Sealed:
    """Exposes SEALED_V3_MW_DR4.json with MWB1's Sealed interface (s grid, Rc, curve, band) so that MWB1's
    chi2_min and label functions run on it unmodified. S3 FROZEN_CRITERIA.md line 139: 'CFG553 s4-s5 adopted
    verbatim with framework band F = the v3 census band (primary EFE), rival R = the NFW census band'."""
    KEYS = {"v3": ("v3", "P2_Vc_anticentre_wedge", "P2_slope_15_22", "P2_slope_15_27p5"),          # primary (A3/C5)
            "v3_mean": ("v3", "P2_Vc_azimuthal_mean", "P2_slope_15_22", "P2_slope_15_27p5"),
            "v3_gamma0": ("v3", "P2_Vc_gamma0_exact", "P2_slope_15_22_gamma0", "P2_slope_15_27p5_gamma0"),
            "v3_isolated": ("v3_isolated", "P2_Vc", "P2_slope_15_22", "P2_slope_15_27p5"),
            "NFW": ("NFW_Ou24", "P2_Vc", "P2_slope_15_22", "P2_slope_15_27p5")}

    def __init__(self, d):
        self.d = d
        self.skeys = sorted(d["v3"]["canonical"].keys(), key=float)
        self.s = np.array([float(k) for k in self.skeys])
        self.Rc = np.arange(5.0, 28.0, 1.0)
        self.floors = {"P2": 0.02}                       # CFG553 s4: "V_c 2 % as CFG514/516"
        self.sg = np.linspace(self.s[0], self.s[-1], 201)

    def _blk(self, model, foot, sk):
        top, *_ = self.KEYS[model]
        return self.d[top][sk] if top == "NFW_Ou24" else self.d[top][foot][sk]

    def curve_at_s(self, model, foot):
        vk = self.KEYS[model][1]
        return np.array([[self._blk(model, foot, sk)[vk][f"R{int(r)}"] for r in self.Rc] for sk in self.skeys])

    def curve(self, model, foot, R):
        C = self.curve_at_s(model, foot)
        CR = np.array([np.interp(R, self.Rc, c) for c in C])
        return np.array([[np.interp(s, self.s, CR[:, j]) for j in range(len(R))] for s in self.sg])

    def band(self, model, foot, q):
        if q == "P2_V20":
            a = self.curve_at_s(model, foot)[:, list(self.Rc).index(20.0)]
        else:
            k = self.KEYS[model][2] if q == "P2_slope_15_22" else self.KEYS[model][3]
            a = np.array([self._blk(model, foot, sk)[k] for sk in self.skeys])
        return float(a.min()), float(a.max()), a


# ---------------------------------------------------------------- one curve, one footing, one R0
def measure(M, S, A, foot, r0, models):
    """MWB1's own steps (score_curve): radii to the model frame R * 8.122 / R0, keep the sealed grid, chi2 minimised
    over s with the 2 % floor and the rank-1 normalisation term, CFG532's slope estimator on sigma_stat, and the
    interpolated scalar V(r) with E = stat (+) norm_frac * V."""
    c = A["curve"]
    R = np.array(c["R"]) * 8.122 / r0
    V = np.array(c["V"]); st = np.array(c["sigma_stat"]); nf = float(c.get("norm_frac", 0.0))
    keep = (R >= S.Rc[0]) & (R <= S.Rc[-1])
    R, V, st = R[keep], V[keep], st[keep]
    out = {"N": int(len(R)), "chi2": {}, "s_best": {}}
    for m in models:
        c2, sb = M.chi2_min(S, m, foot, R, V, st, nf, S.floors["P2"])
        out["chi2"][m] = c2; out["s_best"][m] = sb
    for q, (lo, hi) in (("P2_slope_15_22", (15.0, 22.0)), ("P2_slope_15_27.5", (15.0, 27.5))):
        sl = M.slope(R, V, st, lo, hi)
        out[q] = dict(value=sl[0], sigma=sl[1], n=sl[2])
    E = np.hypot(st, nf * V)
    for q, r in (("P2_V20", 20.0), ("P2_Vc_R0", 8.122)):
        out[q] = dict(value=float(np.interp(r, R, V)), sigma=float(np.interp(r, R, E)))
    return out


def pair_labels(M, S, meas, foot, F, Rv):
    """CFG553 s4 for one framework form F against one rival Rv: the vector rule and the two slope scalars."""
    from scipy.stats import chi2 as chi2dist
    N = meas["N"]
    pF, pR = chi2dist.sf(meas["chi2"][F], N), chi2dist.sf(meas["chi2"][Rv], N)
    lab = {"P2_vector": dict(label=M.label(pF >= 0.0455, pF < 0.0027, pR >= 0.0455, pR < 0.0027),
                             chi2_F=meas["chi2"][F], p_F=float(pF), s_F=meas["s_best"][F],
                             chi2_R=meas["chi2"][Rv], p_R=float(pR), s_R=meas["s_best"][Rv], N=N,
                             dchi2_R_minus_F=meas["chi2"][Rv] - meas["chi2"][F])}
    for q in ("P2_slope_15_22", "P2_slope_15_27.5"):
        m, sg = meas[q]["value"], meas[q]["sigma"]
        bF, bR = S.band(F, foot, q)[:2], S.band(Rv, foot, q)[:2]
        l, dF, dR = M.scalar_label(m, sg, bF, bR)
        lab[q] = dict(label=l, value=m, sigma=sg, band_F=bF, band_R=bR, d_F=dF, d_R=dR)
    return lab


def score_pairs(M, S, A, pairs, models):
    """Per footing: every pair's labels at the analysis's own R0 and at the four model R0s; the R0 rule of CFG553 s4
    (line 100): a label that changes with R0 reads 'NOT DIAGNOSTIC (R0 dependent)'."""
    res = {}
    r0_own = float(A["R0_kpc"])
    r0s = [r0_own] + [r for r in R0_SET if abs(r - r0_own) > 1e-9]
    for foot in FOOTS:
        meas = [measure(M, S, A, foot, r0, models) for r0 in r0s]
        res[foot] = {"meas_own_R0": meas[0], "pairs": {}}
        for (F, Rv) in pairs:
            per = [pair_labels(M, S, ms, foot, F, Rv) for ms in meas]
            rows = {}
            for q in per[0]:
                labs = [p[q]["label"] for p in per]
                final = labs[0] if len(set(labs)) == 1 else "NOT DIAGNOSTIC (R0 dependent)"
                rows[q] = dict(per[0][q], label_per_R0=dict(zip([f"{r:.3f}" for r in r0s], labs)), final=final)
            res[foot]["pairs"][f"{F} vs {Rv}"] = rows
    return res


def fmt_band(b):
    return f"{b[0]:.4g}..{b[1]:.4g}"


def print_pairs(tag, res, names):
    for foot in FOOTS:
        P(f"  [{foot}]")
        for key, rows in res[foot]["pairs"].items():
            F, Rv = key.split(" vs ")
            v = rows["P2_vector"]
            P(f"    {names[F]} vs {names[Rv]}:")
            P(f"      P2 vector (N {v['N']}): chi2 {names[F]} {v['chi2_F']:.2f} (p {v['p_F']:.3f}, s {v['s_F']:.3f}); "
              f"chi2 {names[Rv]} {v['chi2_R']:.2f} (p {v['p_R']:.3f}, s {v['s_R']:.3f}); consistent if p >= 0.0455, excluded if p < 0.0027 "
              f"-> {v['final']}")
            for q in ("P2_slope_15_22", "P2_slope_15_27.5"):
                r = rows[q]
                P(f"      {q}: measured {r['value']:+.4f} +- {r['sigma']:.4f}; {names[F]} band {fmt_band(r['band_F'])} (d {r['d_F']:.2f}); "
                  f"{names[Rv]} band {fmt_band(r['band_R'])} (d {r['d_R']:.2f}) -> {r['final']}")
            changed = [q for q in rows if len(set(rows[q]["label_per_R0"].values())) > 1]
            if changed:
                P(f"      R0 check: labels change with R0 for {changed}: {[rows[q]['label_per_R0'] for q in changed]}")


# ---------------------------------------------------------------- class B comparisons
def gd1_numbers():
    """GD1 A1 (OS1), background A (the README A1 table's choice): V8 (= V_c at R0 8.122), V20, slope 15-27.5."""
    out = {}
    for tag, path in GD1_OS1.items():
        txt = open(path).read().split("\n")
        cur = None
        for line in txt:
            m = re.match(r"\[(canonical|alt) \| bg (\w)", line)
            if m:
                cur = (m.group(1), m.group(2)); continue
            m = re.match(r"\s+(V8|V20|slope_15_27p5)\s+(\S+)\s+\((\S+) – (\S+)\)", line)
            if m and cur and cur[1] == "A":
                out.setdefault(cur[0], {}).setdefault(tag, {})[m.group(1)] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
    return out


def classB_line(M, name, meas, lo, hi):
    d = M.dist(meas["value"], meas["sigma"], lo, hi)
    return dict(measured=meas["value"], sigma=meas["sigma"], predicted=[lo, hi], distance=d,
                text=f"{name}: measured {meas['value']:.4g} +- {meas['sigma']:.3g}; predicted {lo:.4g}..{hi:.4g}; distance {d:.2f} sigma (no label)")


# ---------------------------------------------------------------- star counts (no star-level file opened)
def sb1_counts():
    rows = []
    for line in open(SB1_OUT):
        m = re.match(r"\s+R\s+(\S+)\s+\[(\S+),(\S+)\)\s+v_c\s+(\S+).*N\s+(\d+)", line)
        if m:
            rows.append(dict(R=float(m.group(1)), lo=float(m.group(2)), hi=float(m.group(3)), vc=float(m.group(4)), N=int(m.group(5))))
    return rows


def main():
    P("DR4HIS1 Milky Way rows (mw_score.py). kappa = 1/2 FITTED; footings never pooled; not theory closed.")
    P("Self-built only: every measured number rests on SB1, the record's own Gaia DR4 curve (not independent of the theory's author).")
    P(HIST + ".")
    # pins
    for name, path, want in (("CFG553 sealed JSON", CFG553, CFG553_SHA), ("S3 v3 seal", S3, S3_SHA)):
        h = sha(path)
        if h != want:
            raise SystemExit(f"REFUSED: {name} sha256 {h[:12]} is not {want[:12]}")
        P(f"pin OK: {name} sha256 {h[:16]}")
    M, tmp = load_mwb1()
    P(f"pin OK: mwb1_score.py sha256 {sha(MWB1_SRC)[:16]} (run from a byte copy in a temporary directory, functions only)")
    S = M.Sealed(M.load_sealed(CFG553))
    S3d = json.load(open(S3))
    T = S3Sealed(S3d)
    names553 = {"RMv": "RM-v", "RMphi": "RM-phi", "PD": "PD", "NFW": "NFW(fit DR3)"}
    namesS3 = {"v3": "v3 (EFE, anticentre wedge)", "v3_mean": "v3 (EFE, azimuthal mean)", "v3_gamma0": "v3 (EFE, gamma 0 exact)",
               "v3_isolated": "v3 isolated", "NFW": "NFW(fit DR3, S3's refit)"}
    pairs553 = [("RMphi", "NFW"), ("RMphi", "PD"), ("RMv", "PD"), ("RMv", "NFW")]
    pairsS3 = [("v3", "NFW"), ("v3_mean", "NFW"), ("v3_gamma0", "NFW"), ("v3_isolated", "NFW")]
    results = {}
    for ctag, cpath in CURVES:
        A = json.load(open(cpath))
        assert A["gaia_release"] == "DR4"
        P("")
        P("=" * 118)
        P(f"CURVE: {ctag}: {os.path.relpath(cpath, REPO)} sha256 {sha(cpath)[:16]}; {len(A['curve']['R'])} bins "
          f"{min(A['curve']['R']):.2f}-{max(A['curve']['R']):.2f} kpc; R0 {A['R0_kpc']}; norm_frac {A['curve']['norm_frac']}. Self-built only.")
        P("=" * 118)
        r553 = score_pairs(M, S, A, pairs553, ["RMv", "RMphi", "PD", "NFW"])
        rS3 = score_pairs(M, T, A, pairsS3, ["v3", "v3_mean", "v3_gamma0", "v3_isolated", "NFW"])
        P(f"\n-- M6 / CFG553 retired round-rule readings, P2 (CFG553 FROZEN_CRITERIA.md s4). {HIST}.")
        P("   RM-v vs NFW(fit DR3) is form B's MW1/MW4/MW5 computation (decision 11-24b); printed only as the identity check, NOT rescored here.")
        print_pairs("CFG553", r553, names553)
        P(f"\n-- M7 / S3 v3 seal, P2 (S3 FROZEN_CRITERIA.md line 139: CFG553 s4-s5 verbatim, F = v3 band, R = NFW band). {HIST}.")
        P("   Primary = EFE, anticentre wedge (S3 A3 / C5 validated); azimuthal mean, gamma-0 and the isolated v3 are sealed variants, never pooled.")
        print_pairs("S3", rS3, namesS3)
        # class B
        P(f"\n-- Class B (a number without a rule of its own; no label). Self-built only.")
        B = {}
        for foot in FOOTS:
            m = r553[foot]["meas_own_R0"]
            for model in ("RMphi", "PD"):
                for q in ("P2_V20", "P2_Vc_R0"):
                    lo, hi, _ = S.band(model, foot, q)
                    B[f"CFG553 {names553[model]} {q} [{foot}]"] = classB_line(M, f"CFG553 {names553[model]} {q} [{foot}]", m[q], lo, hi)
            mt = rS3[foot]["meas_own_R0"]
            for model in ("v3", "v3_isolated"):
                lo, hi, _ = T.band(model, foot, "P2_V20")
                B[f"S3 {namesS3[model]} P2_V20 [{foot}]"] = classB_line(M, f"S3 {namesS3[model]} V(20 kpc) [{foot}]", mt["P2_V20"], lo, hi)
        g = gd1_numbers()
        for foot in FOOTS:
            m = r553[foot]["meas_own_R0"]
            for tag in GD1_OS1:
                v8, v20, sl = g[foot][tag]["V8"], g[foot][tag]["V20"], g[foot][tag]["slope_15_27p5"]
                B[f"GD1 OS1 {tag} V_c(R0) [{foot}]"] = classB_line(M, f"GD1 route E OS1 {tag} V_c(R0 8.122) [{foot}]", m["P2_Vc_R0"], v8[1], v8[2])
                B[f"GD1 OS1 {tag} V20 [{foot}]"] = classB_line(M, f"GD1 route E OS1 {tag} V(20 kpc) [{foot}]", m["P2_V20"], v20[1], v20[2])
                B[f"GD1 OS1 {tag} slope_15_27.5 [{foot}]"] = classB_line(M, f"GD1 route E OS1 {tag} slope 15-27.5 [{foot}]", m["P2_slope_15_27.5"], sl[1], sl[2])
        for k in B:
            P("   " + B[k]["text"])
        results[ctag] = dict(file=os.path.relpath(cpath, REPO), sha256=sha(cpath), CFG553=r553, S3=rS3, classB=B)
    # counts
    P("\n-- Star counts per bin of the DR4 curve (sb1_dr4.out; no star-level file opened)")
    cnt = sb1_counts()
    n_in = sum(r["N"] for r in cnt if r["hi"] <= 27.5 + 1e-9)
    n_15 = sum(r["N"] for r in cnt if r["lo"] >= 15.0 - 1e-9 and r["hi"] <= 27.5 + 1e-9)
    n_22 = sum(r["N"] for r in cnt if r["lo"] >= 22.0 - 1e-9 and r["hi"] <= 27.5 + 1e-9)
    outer = [r for r in cnt if r["lo"] >= 27.5 - 1e-9]
    P(f"   bins {len(cnt)}; stars in the 39 scored bins (6-27.5 kpc) {n_in}; 15-27.5 kpc {n_15} in "
      f"{sum(1 for r in cnt if r['lo'] >= 15 - 1e-9 and r['hi'] <= 27.5 + 1e-9)} bins; 22-27.5 kpc {n_22}")
    for r in outer:
        P(f"   outer bin [{r['lo']}, {r['hi']}) R {r['R']:.2f} kpc: N {r['N']} stars, v_c {r['vc']:.1f} km/s (dropped by SMF1 at 27.5 kpc)")
    P(f"   beyond 27.5 kpc: {len(outer)} bins, {sum(r['N'] for r in outer)} stars (one bin of 5 stars at 27.5-34.5 kpc and one of 5 stars spanning 34.5-82 kpc).")
    results["counts"] = dict(bins=cnt, n_scored=n_in, n_15_27p5=n_15, n_22_27p5=n_22,
                             outer=[dict(r) for r in outer])
    shutil.rmtree(tmp, ignore_errors=True)
    return results


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    res = main()
    # the row table (classes, deciding sentences) is assembled by mw_rows.py from these results
    sys.path.insert(0, HERE)
    import mw_rows  # noqa: E402
    rows = mw_rows.build(res, P)
    json.dump(dict(lane="DR4HIS1 Milky Way rows", written="2026-12-02",
                   words="kappa = 1/2 FITTED; footings never pooled; self-built only; " + HIST,
                   rows=rows, scored=res), open(OUT_JSON, "w"), indent=1, default=float)
    open(OUT_TXT, "w").write("\n".join(LOG) + "\n")
