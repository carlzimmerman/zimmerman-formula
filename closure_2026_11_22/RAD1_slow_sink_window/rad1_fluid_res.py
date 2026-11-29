"""RAD1 reported resolution check of the S-FL (ii) source (not graded): SHK1 S1 BASE canonical log M_b 10.45 at
N_z = 200, 400, 800 (recorder copy; N400 is the graded run). For p3 (coupling ii) and kin (ii'): the margin (frozen
bounds) at the escape-allowed c_psi, and the coupling-free efficiency eta(c_psi) at beta = beta_loc, whose shape
versus Mach number M = v_f/c_psi feeds the cluster paragraph. Machinery copied from rad1_window.py.
Usage: nice -n 19 python3 -I -B rad1_fluid_res.py SCRATCH OUT.json > rad1_fluid_res.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = sys.argv[1]; OUT = sys.argv[2]
C_KMS = 299792.458; GRID = np.geomspace(0.3, C_KMS, 61); TLINE = 2.0
st = [c for c in json.load(open(os.path.join(HERE, "rad1_static.json")))["cells"] if c["footing"] == "canonical" and c["logMb"] == 10.45 and c["k"] == 2][0]
cd, vf, tu = st["cd"], st["v_f_kms"], st["t_unit_Gyr"]
def Jbin(k, edges):
    rlo = edges[:-1]; rhi = edges[1:]; xh = np.outer(k, rhi); xl = np.outer(k, rlo)
    def g(x): return np.where(x < 2e-2, x**3 / 3 - x**5 / 30 + x**7 / 840, np.sin(x) - x * np.cos(x))
    den = (xh**3 - xl**3) / 3
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 1e-30, (g(xh) - g(xl)) / den, 1.0)
def spectrum(Q, ts):
    dt = ts[1] - ts[0]; D = np.diff(Q, axis=0) / dt
    Npad = 1 << int(math.ceil(math.log2(2 * D.shape[0])))
    X = dt * np.fft.rfft(D, n=Npad, axis=0); om = 2 * np.pi * np.fft.rfftfreq(Npad, dt)
    cw = np.ones(om.size); cw[0] = 0.5; cw[-1] = 0.5
    return X, om, cw, om[1] - om[0]
def Iof(spec, edges, cpd):
    X, om, cw, dom = spec; F = np.sum(X * Jbin(om / cpd, edges), axis=1)
    return float(np.sum(cw * np.abs(F)**2) * dom / np.pi)
EPS2 = 0.265 * (300.0 / C_KMS)**2; BCOS2_C = math.sqrt(1e-3 / (2 * EPS2 * 1.6247))
out = {}
for N, path in ((200, os.path.join(SCR, "fl_res", "rec_base_canonical_10.45_N200.npz")), (400, os.path.join(SCR, "fl", "rec_base_canonical_10.45_N400.npz")),
                (800, os.path.join(SCR, "fl_res", "rec_base_canonical_10.45_N800.npz"))):
    z = np.load(path); ts = z["ts"]; edges = z["edges"]; U = z["U"]; n0 = int(np.argmax(U >= 0.01 * U[-1]))
    rcb = np.sqrt(edges[:-1] * edges[1:]); o = {}
    for src in ("p3", "kin"):
        Q = z[src]; Phi = max(abs(np.sum(Q[-1] / np.maximum(r, rcb))) for r in rcb); bloc = math.sqrt(0.124 * cd**4 / (4 * Phi))
        spec = spectrum(Q[n0:], ts[n0:]); Twin = ts[-1] - ts[n0]; Eref = float(np.mean(U[n0:]))
        eta = []; marg = []
        for ck in GRID:
            cpd = ck / vf; I = Iof(spec, edges, cpd); b = min(bloc, BCOS2_C * cd / cpd)
            eta.append(2 * bloc**2 / (cd**4 * cpd) * I / (Eref * Twin) * TLINE / tu); marg.append(2 * b * b / (cd**4 * cpd) * I / (Eref * Twin) * TLINE / tu)
        eta = np.array(eta); marg = np.array(marg); Mach = vf / GRID
        lm = lambda M: float(np.exp(np.interp(math.log(M), np.log(Mach[::-1]), np.log(eta[::-1]))))
        o[src] = dict(beta_loc=bloc, eta=eta.tolist(), margin=marg.tolist(), eta_M4_over_M1=lm(4) / lm(1), eta_M10_over_M1=lm(10) / lm(1),
                      margin_at_190kms=float(np.interp(math.log(189.2260819967547), np.log(GRID), marg)))
        P(f"N_z {N} source {src}: beta_loc {bloc:.3e}; margin at 189 km/s (escape edge) {o[src]['margin_at_190kms']:.2e}; eta(M=4)/eta(M=1) {o[src]['eta_M4_over_M1']:.2f}; eta(M=10)/eta(M=1) {o[src]['eta_M10_over_M1']:.2f}")
    out[N] = o
json.dump(dict(lane="RAD1", part="S-FL resolution check (reported)", rows=out, log=LOG, seconds=round(time.time() - T0, 1)), open(OUT, "w"), indent=1)
P(f"done in {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
