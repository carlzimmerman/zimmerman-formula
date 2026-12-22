"""NWT20 shared code: patched CLASS runs (env NWT20_BUILD = folder made by build_class.py), F1A's data reader (read only), Gauss-Newton.
kappa = 1/2, 5.41 and L* FITTED. One thread."""
import os, sys, json, math, time, hashlib, subprocess
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
np.seterr(all="ignore")   # Accelerate raises spurious matmul flags; results are checked finite by the controls
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../../.."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit"))
import f1a
BUILD = os.environ["NWT20_BUILD"]; RUN = os.path.join(os.path.dirname(BUILD), "runs"); os.makedirs(RUN, exist_ok=True)
FID = json.load(open(os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json")))
OC1 = FID["pars"]["oc"]; LMAX = 4300; LACT = 4000
NAMES = ["ob", "h", "lnA", "ns", "tau", "cc1", "cc2", "cc3", "cc4", "cb1", "cb2", "nur"]
P0 = dict(ob=FID["pars"]["ob"], h=FID["pars"]["h"], lnA=FID["pars"]["lnA"], ns=FID["pars"]["ns"], tau=FID["pars"]["tau"],
          cc1=0., cc2=0., cc3=0., cc4=0., cb1=0., cb2=0., nur=3.046)
STEP = dict(ob=1e-4, h=0.005, lnA=0.01, ns=0.005, tau=0.005, cc1=0.05, cc2=0.05, cc3=0.05, cc4=0.05, cb1=0.02, cb2=0.02, nur=0.05)
NCALL = [0]

def run_class(p, oc, extra=None, gauge="newtonian", binary=None):
    ini = {"output": "tCl,pCl,lCl", "lensing": "yes", "l_max_scalars": LMAX + 500, "h": repr(p["h"]), "omega_b": repr(p["ob"]), "omega_cdm": repr(oc),
           "A_s": repr(math.exp(p["lnA"]) * 1e-10), "n_s": repr(p["ns"]), "tau_reio": repr(p["tau"]), "N_ur": repr(p["nur"]), "T_cmb": 2.7255,
           "gauge": gauge, "overwrite_root": "yes", "write_parameters": "no", "headers": "yes", "format": "class",
           "tight_coupling_trigger_tau_c_over_tau_h": 0.003, "tight_coupling_trigger_tau_c_over_tau_k": 0.002}
    if extra: ini.update(extra)
    env = dict(os.environ, NWT20=" ".join(repr(float(p[k])) for k in ("cc1", "cc2", "cc3", "cc4", "cb1", "cb2")))
    key = hashlib.md5((json.dumps(ini, sort_keys=True, default=str) + env["NWT20"] + str(binary)).encode()).hexdigest()[:16]
    root = os.path.join(RUN, key + "_"); ini["root"] = os.path.join(RUN, key)
    if not os.path.exists(root + "done"):
        open(root + ".ini", "w").write("".join(f"{a} = {b}\n" for a, b in ini.items()))
        r = subprocess.run(["nice", "-n", "10", binary or os.path.join(BUILD, "class"), root + ".ini"], capture_output=True, text=True, env=env)
        NCALL[0] += 1
        if r.returncode: raise RuntimeError((r.stdout + r.stderr)[-400:])
        open(root + "done", "w").write("ok")
    return root

def cls(p, oc, **kw):
    c = np.loadtxt(run_class(p, oc, **kw) + "cl_lensed.dat"); f = (2.7255e6) ** 2; out = {}
    for k, j in (("tt", 1), ("ee", 2), ("te", 3)):
        a = np.zeros(LMAX + 1); a[2:LMAX + 1] = c[:LMAX - 1, j] * f; out[k] = a      # file: l(l+1)C_l/2pi, dimensionless
    return out

_A = {}
def act():
    if not _A:
        A = f1a.ACT(); C = np.linalg.inv(A.Ci); keep = []; i = 0
        for b in range(len(A.blocks)):
            pol, ls, W, ix = A.blocks[b]; leff = (W * ls[:, None]).sum(0) / W.sum(0); k = leff <= LACT
            keep += list(i + np.where(k)[0]); i += W.shape[1]; A.blocks[b] = (pol, ls, W[:, k], ix[k])
        A.d = A.d[keep]; A.Ci = np.linalg.inv(C[np.ix_(keep, keep)]); _A["A"] = A
    return _A["A"]
f1a._L["A"] = None
_B = {}
def base():
    if not _B:
        q = {k: FID["pars"][k] for k in ("h", "ob", "oc", "lnA", "ns", "tau")}
        _B["camb"] = f1a.camb_theory(**q); _B["cls"] = cls(P0, OC1)
    return _B
def D_of(p, oc, **kw):
    b = base(); c = cls(p, oc, **kw); D = {}
    for k in ("tt", "ee", "te"):
        D[k] = b["camb"][k].copy(); D[k][:LMAX + 1] += c[k] - b["cls"][k]
    return D
X0N = {k: np.array(v) for k, v in FID["chi2"]["nuis"].items()}
def chi(D, x0=None):                      # D1: nuisances also started from F1A's stored best fit
    f1a._L["A"] = act(); g = f1a.PA(D, X0N)
    if x0 is not None:
        g2 = f1a.PA(D, x0); g = g2 if g2["PA"] < g["PA"] else g
    return g

def fit(oc, p, free, maxit=6, log=print):
    """Gauss-Newton with step halving on (free parameters + 11 nuisances); returns best p and chi2 (nuisances re-profiled exactly)."""
    p = dict(p); D = D_of(p, oc); g = chi(D); best = g["PA"]; log(f"    start chi2 {best:.2f}")
    P = f1a.lik("Pcut"); A = act(); cov = None
    for it in range(maxit):
        x0 = {k: np.array(v) for k, v in g["nuis"].items()}; nP, nA = x0["Pcut"], x0["A"]
        rP, rA = P.resid(D, nP), A.d - A.model(D, *nA); JP, JA = [], []
        for k in free:
            q = dict(p); q[k] += STEP[k]; D2 = D_of(q, oc)
            JP.append((rP - P.resid(D2, nP)) / STEP[k]); JA.append((rA - (A.d - A.model(D2, *nA))) / STEP[k])
        for j in range(9):
            y = nP.copy(); e = 1e-3 * max(1, abs(y[j])); y[j] += e; JP.append((rP - P.resid(D, y)) / e); JA.append(0 * rA)
        for j in range(2):
            y = nA.copy(); y[j] += 1e-3; JP.append(0 * rP); JA.append((rA - (A.d - A.model(D, *y))) / 1e-3)
        JP, JA = np.array(JP).T, np.array(JA).T; n = len(free)
        F = JP.T @ P.Ci @ JP + JA.T @ A.Ci @ JA; b = JP.T @ P.Ci @ rP + JA.T @ A.Ci @ rA
        for j, s, c in ((0, .0025, 1.), (7, .01, 1.), (8, .01, 1.)): F[n + j, n + j] += 1 / s ** 2; b[n + j] += (c - nP[j]) / s ** 2
        for j, (lo, hi) in enumerate(P.BOUNDS):                       # D2: a nuisance sitting on its bound stays there
            if min(nP[j] - lo, hi - nP[j]) < 1e-6: F[n + j, n + j] += 1e12
        for j in range(1, 7): F[n + j, n + j] += 1e-4                                       # keeps the flat foreground directions finite
        sc = np.sqrt(np.diag(F)); cov = np.linalg.inv(F / np.outer(sc, sc)) / np.outer(sc, sc)
        first = best; ok = False
        for chord in range(5):                                   # D2: several steps with one set of derivatives, one CLASS run each
            x0 = {k: np.array(v) for k, v in g["nuis"].items()}
            if chord:
                rP, rA = P.resid(D, x0["Pcut"]), A.d - A.model(D, *x0["A"]); b = JP.T @ P.Ci @ rP + JA.T @ A.Ci @ rA
                for j, s, c in ((0, .0025, 1.), (7, .01, 1.), (8, .01, 1.)): b[n + j] += (c - x0["Pcut"][j]) / s ** 2
            step = False
            for lam in (0, 1e-3, 1e-2, 1e-1, 1, 10):
                M = F / np.outer(sc, sc) + lam * np.eye(len(sc)); dx = np.linalg.solve(M, b / sc) / sc; q = dict(p)
                for k, d in zip(free, dx): q[k] += d
                if not (0.01 < q["ob"] < 0.05 and 0.3 < q["h"] < 3 and 0.01 <= q["tau"] < 0.3 and 0.5 < q["nur"] < 12): continue
                try: D2 = D_of(q, oc); g2 = chi(D2, x0)
                except Exception as e: log("      step refused: " + str(e)[-80:].replace("\n", " ")); continue
                if g2["PA"] < best - 1e-3: step = True; break
                if chord: break
            if not step: break
            gain = best - g2["PA"]; p, D, g, best, ok = q, D2, g2, g2["PA"], True
            log(f"    it {it}.{chord}: chi2 {best:.2f} (damping {lam}) " + " ".join(f"{k} {p[k]:.4g}" for k in free))
            if gain < 0.1 or lam: break
        if not ok: log(f"    it {it}: no better step"); break
        if first - best < max(0.3, 0.005 * (best - 3690)): break   # D7
    return p, g, best, dict(zip(free, np.sqrt(np.diag(cov))[:len(free)])) if cov is not None else {}
