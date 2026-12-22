"""NWT30 library: pair sums -> profiles, shape noise, jackknife; the test of agreement of CANDIDATES.md section 2. No model is loaded."""
import os, sys, glob, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; warnings.filterwarnings("ignore", message=".*encountered in matmul")
import numpy as np
from scipy.stats import chi2 as CH
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..", "..")); C = os.path.join(H, "cache"); B21 = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar"); KG = (3.0857e16) ** 2 / 1.989e30; MUT = os.environ.get("NWT30_MUTATE") == "1"
A_ = np.array([np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt")) for i in (1, 2, 3, 4)]); RR = A_[0, :, 0]; BIAS = A_[:, :, 4]; dP = (A_[:, :, 1] / BIAS).ravel(); xP = -(A_[:, :, 2] / BIAS).ravel(); eP = (A_[:, :, 3] / BIAS).ravel(); WK2, W2K2 = A_[:, :, 6], A_[:, :, 7]
cv = np.loadtxt(os.path.join(B21, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")); CP = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60); sP = np.sqrt(np.diag(CP)); RP = CP / np.outer(sP, sP)
IX = np.array([b * 15 + i for b in range(4) for i in range(15) if RR[i] >= 0.08]); BIN = IX // 15; _J = {}   # cross shear of the published files has the opposite sign convention (DEPARTURES D2)
def load(job):
    if job not in _J:
        f = sorted(glob.glob(os.path.join(C, f"sum_{job}_[0-9]*of*.npz"))); z = [np.load(x) for x in f]; assert z, job; _J[job] = (sum(q["out"] for q in z), sum(q["n"] for q in z).astype(float), [str(v) for v in z[0]["var"]])
    return _J[job]
class Est:
    """d (60,), x cross, sh shape-noise sigma, reps (200, 60) leave-one-patch-out, W sum of w k^2 in published units"""
    def __init__(s, lens, var="pt", rand=None, boost=False, m=None, d8=False):
        if MUT and lens in ("W", "B_om", "V8", "V8_om"): lens += "_mut"
        o, n, V = load(lens); i = V.index(var); L = o[:, :, i]; s.W = L[:, :, 2].sum(1) / KG ** 2; s.N = L[:, :, 5].sum(1); s.n = n.sum(1); s.w2 = L[:, :, 4].sum(1) / KG ** 2; s.R = L[:, :, 6].sum(1) / L[:, :, 2].sum(1); s.sig = np.sqrt(L[:, :, 3].sum(1) / L[:, :, 4].sum(1))
        def prof(L, n, R, nr):
            g = L[:, 0] / L[:, 2] * KG; x = L[:, 1] / L[:, 2] * KG; v = L[:, 3] / L[:, 2] ** 2 * KG ** 2
            if rand:
                B = (L[:, 2] / n[:, None]) / (R[:, 2] / nr[:, None]) if boost else 1.0; g = B * g - R[:, 0] / R[:, 2] * KG; x = B * x - R[:, 1] / R[:, 2] * KG; v = B ** 2 * v + R[:, 3] / R[:, 2] ** 2 * KG ** 2; s.B = B
            f = 1 / (1 + (L[:, 7] / L[:, 2] if m == "tomo" else (m or 0.0))); return np.concatenate([(g * f).ravel(), (x * f).ravel(), (v * f ** 2).ravel()])
        if rand:
            r, nr, V2 = load(rand); R = r[:, :, V2.index(var)]; hl = np.stack([n[:, :100].sum(1), n[:, 100:].sum(1)], 1); hr = np.stack([nr[:, :100].sum(1), nr[:, 100:].sum(1)], 1); f = (hl / hl.sum(1, keepdims=True)) / (hr / hr.sum(1, keepdims=True)); fp = np.repeat(f if d8 else np.ones((4, 2)), 100, 1); R = R * fp[:, :, None, None] * np.array([1, 1, 1, 0, 0, 1, 1, 1])[None, None, :, None] + R * (fp ** 2)[:, :, None, None] * np.array([0, 0, 0, 1, 1, 0, 0, 0])[None, None, :, None]; nr = nr * fp; Rt, nrt = R.sum(1), nr.sum(1)
        else: R = nr = Rt = nrt = None
        t = prof(L.sum(1), n.sum(1), Rt, nrt); s.B = getattr(s, "B", None); B = s.B; j = np.array([prof(L.sum(1) - L[:, q], n.sum(1) - n[:, q], None if R is None else Rt - R[:, q], None if R is None else nrt - nr[:, q]) for q in range(200)]); s.B = B; s.d, s.x, s.sh = t[:60], t[60:120], np.sqrt(t[120:]); s.reps = j[:, :60]; s.xreps = j[:, 60:120]; y = s.reps - s.reps.mean(0); s.CJ = 199 / 200 * y.T @ y; s.jk = np.sqrt(np.diag(s.CJ))
def rho_of(e): u, v = xP[IX] / sP[IX], e.x[IX] / e.sh[IX]; r = float(np.corrcoef(u, v)[0, 1]); return r, (1 - r * r) / np.sqrt(len(IX) - 2)
ii = np.ix_(IX, IX); SP = np.linalg.cholesky(CP[ii]); RPc = np.linalg.cholesky(RP[ii])
def agree(e, rho=None, jack=False, d=None, free=True):
    """levels L of published = L x ours, their errors, chi2 of the shape; noise of the difference as fixed in CANDIDATES.md"""
    X = (e.d if d is None else d)[IX]; r0 = min(max(rho_of(e)[0] if rho is None else rho, 0.0), 0.98); SX = np.linalg.cholesky(e.CJ[ii]) if jack else e.sh[IX][:, None] * RPc; L = np.ones(4); y = dP[IX]; A = np.array([(BIN == b) * X for b in range(4)]).T
    for _ in range(80): T = L[BIN][:, None] * SX; CD = SP @ SP.T + T @ T.T - r0 * (SP @ T.T + T @ SP.T); P = np.linalg.inv(CD); F = A.T @ P @ A; L = np.linalg.solve(F, A.T @ P @ y)
    r = y - A @ L; c = float(r @ P @ r); s = np.sqrt(np.diag(np.linalg.inv(F))); ok = (np.abs(L - 1) <= 0.05) | (np.abs(L - 1) <= 2 * s); return dict(L=L, s=s, chi2=c, p=float(CH.sf(c, 44)), ok=ok, rho=r0, pass_=bool(ok.all() and CH.sf(c, 44) >= 0.01), res=r / np.sqrt(np.diag(CD)))
def row(nm, e, **k):
    a = agree(e, **k); r, er = rho_of(e); return f"{nm:46s} rho_x {r:+.2f}+-{er:.2f}  levels " + " ".join(f"{l:.3f}+-{q:.3f}{'' if o else '*'}" for l, q, o in zip(a["L"], a["s"], a["ok"])) + f"  shape {a['chi2']:6.1f} p {a['p']:.2g}  {'AGREES' if a['pass_'] else '-'}", a
