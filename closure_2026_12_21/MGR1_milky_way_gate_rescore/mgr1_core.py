"""MGR1 core: SB1's curve for any density slope, the gate's scorers (LFL1, MWB1; pinned, unedited), and the same chi-squared with a full covariance.
kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import hashlib, importlib.util, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as X2
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); P = lambda *a: os.path.join(ROOT, *a); sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
PIN = {"closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py": "32ca3d1f9f3f0f907067975c29e6f97ec588add7e0739e96eb5cd5069ceb1411", "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py": "661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd",
       "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/diag_h_fit_lt_34p5/sb1_curve_a2_DIAG_COPY.py": "21078b9e51270fbf51c96e6729857610314792a7448a1d89811a9ed1aba3ed2f", "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/smf1_build.py": "4b290aaefee99d30b650ab90b49b5ed0d9a35a196fb7796967d050d78a8f6c00"}
for r, h in PIN.items(): assert sha(P(r)) == h, f"{r} is not the pinned file"
def mod(name, rel):
    a, sys.argv = sys.argv, [P(rel)]; s = importlib.util.spec_from_file_location(name, P(rel)); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); sys.argv = a; return m
LF = mod("lfl1_score", "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"); MW = LF.MW; SM = mod("smf1_build", "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/smf1_build.py")
B = mod("sb1_diag", "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/diag_h_fit_lt_34p5/sb1_curve_a2_DIAG_COPY.py")      # SB1's code plus one switch: DIAG_RMAX leaves bins beyond it out of the fit of <vR^2>
S = MW.Sealed(MW.load_sealed()); H = LF.Halo(S); FT = MW.FOOTS
class Rate:                                      # stands where SB1's code has its constant 3 kpc: R / Rate = R x (1/h)(R)
    __array_ufunc__ = None
    def __init__(s, f): s.f = f
    def __rtruediv__(s, R): return R * s.f(np.asarray(R, float))
def step(o, i=1 / 3, rb=12., w=.4, end=None): return lambda R: (lambda y: y if end is None else np.where(R > end, i, y))(i + (o - i) / (1 + np.exp(-(R - rb) / w)))
def sb1(Z, f=None, rmax=34.5):
    """SB1's curve and its 100 bootstrap curves with 1/h = f(R); f None = the constant 3 kpc as frozen; rmax None = the fit as frozen."""
    old = B.HNU; B.HNU = 3.0 if f is None else Rate(f); os.environ.pop("DIAG_RMAX", None)
    if rmax: os.environ["DIAG_RMAX"] = str(rmax)
    e = [tuple(x) for x in Z["edges"]]; q = [Z[k] for k in ("R", "vR", "vphi", "CRR", "Cpp")]; Rm, vc, h = B.curve(*q, e); bt = np.array([B.curve(*(x[i] for x in q), e)[1] for i in Z["boots"]]); lo, hi = np.nanpercentile(bt, 16, axis=0), np.nanpercentile(bt, 84, axis=0); B.HNU = old
    s = np.array([B.slope(Rm, b) for b in bt]); return dict(R=Rm.tolist(), vc=vc.tolist(), lo=lo.tolist(), hi=hi.tolist(), h_vR2=h, n_disc=len(Z["R"]), slope_15_27p5=B.slope(Rm, vc), slope_err=float(np.nanstd(s)), slope_15_22=B.slope(Rm, vc, 15., 22.)), bt
def gate(A):                                     # both scorers as they stand
    l, m = LF.score(S, H, A), MW.score_analysis(S, A); return l, m
def chi_full(model, foot, R, V, C, src, ring):   # MWB1's chi2_min with a full data covariance C in place of diag(stat^2) + (norm V)(norm V)^T; the 2 % model floor is shared by points with the same ring number
    M = src.curve(model, foot, R); same = ring[:, None] == ring[None, :]; best = None
    for k in range(len(src.sg)):
        r = V - M[k]; c = float(r @ np.linalg.solve(C + S.floors["P2"] ** 2 * np.outer(M[k], M[k]) * same, r))
        if best is None or c < best[0]: best = (c, float(src.sg[k]))
    return best
def compare(foot, R, V, C, ring=None):
    ring = np.arange(len(R)) if ring is None else ring; f, n, L = chi_full("RMv", foot, R, V, C, S, ring), chi_full("NFW", foot, R, V, C, S, ring), [chi_full(str(i), foot, R, V, C, H, ring) for i in range(len(LF.MASSES))]; k = int(np.argmin([x[0] for x in L])); N = len(R); pf, pl, pn = (float(X2.sf(x, N)) for x in (f[0], L[k][0], n[0])); d = L[k][0] - f[0]
    return dict(N=N, F=f, L=L, best=k, delta=d, pF=pf, pL=pl, label=LF.lfl_label(pf, pl, d), NFW=n, pN=pn, mwb1=MW.label(pf >= .0455, pf < .0027, pn >= .0455, pn < .0027))
