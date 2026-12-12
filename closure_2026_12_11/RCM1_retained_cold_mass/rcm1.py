#!/usr/bin/env python3
"""RCM1 (FROZEN_CRITERIA.md, commit cafcfcd453): the cold mass a galaxy host retains at the forest-range members
(constant comoving k_c = 15, 30, 100 per Mpc), computed by spherical infall from a cosmological start.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy throughout (a gravitating field component). Footings never pooled.

Engine: QX10's one-dimensional Lagrangian hydro (qx10_i2_hydro.run: n = 1 barotrope p = K rho^2, von Neumann-Richtmyer
viscosity Cq = 2, kick-drift-kick leapfrog) copied into `run` below and extended by switches that are all off by default
(argument X = None): with X None the function executes QX10's arithmetic line for line (known answer KA1). Switches:
  bg     cosmological background (QX10's corner: h 0.65, omega_b 0.0215, omega_d 0.11958, radiation 4.1834e-5 / h^2,
         flat); every shell feels (a''/a) r; the mean cold density is subtracted, Delta M(<r) = M_cold(<r) - (4 pi/3)
         rho_cold,mean(t) r^3; the uniform baryon background stays in a''/a.
  kc     K(a) = G lambda(a)^2 / (2 pi), lambda = 2 pi a / k_c physical (kpc), k_c comoving per Mpc; kmul multiplies K.
  arm    N: g_pec = G (M_h + dM) / r^2.  L: the law (QX10's glaw, made odd: sign(x) glaw(|x|)) of G (M_h + dM) / r^2.
         LB: glaw(G M_h / r^2) + G dM / r^2.  T (known answer KA3 only): glaw(G M_h / r^2), no dM (test field).
  host   point host M_h(t) = M_b min(1, (t - t_start) / t_ramp) (t_ramp <= 0: full mass from the start).
  r0/v0/dm  given initial state with unequal-mass shells: interface weights 0.5 (dm_i + dm_{i+1}), outer 0.5 dm_N
         (QX10's formula when the masses are equal).
  dust   K = 0 runs (delta_i check, KA2, KA3): no pressure, no viscosity; shells may cross; enclosed mass by sorting;
         a shell falling inside r_abs = 1 kpc is absorbed at the centre (its mass stays inside every outer shell);
         in the test-field mode (arm T) a shell is frozen at its turnaround (it no longer matters for the count).

Numerics chosen here (stated before any member number):
  - Time: cosmic time from the bang, unit kpc/(km/s) = 0.97779 Gyr. t(a) = int d ln a / H on 400,001 points in
    ln a from -20 to ln 1.05 (trapezoid), a(t) by linear interpolation of ln a in t: this covers a < 0.05, where QX10's
    own table stops. (QX10's own table is used only when X is None.)
  - Shell layout: N = 400 boundaries (800 in the resolution bracket), geometric in enclosed cold mass from 1e-2 of the
    sphere's mass (the innermost ball around the host) to M_out; the sphere's edge (cold mass R M_b) is a boundary.
    M_out = 60 / 600 / 768000 sphere masses for arms N / LB / L (arm L gathers without bound on smaller grids), raised
    by factors of 4 (at most 3 times) until the outermost shell turned around by z 0 lies inside 0.8 of the grid's
    initial outer radius (the stricter, radius reading of section 1.4).
  - Inner treatment: boundary 0 is fixed at r = 0; the point host sits there; the innermost shell is a ball around it
    held by its own pressure (as in QX10's code, no softening).
  - Outer boundary: pressure K rho_cold,mean^2 (the background's), so a uniform medium feels no edge force.
  - Initial state at z_i: inside the sphere density (1 + delta_i) times the mean, velocity H r times the growing-mode
    factor of the exact matter-era cycloid, 3 (th - sin th) sin th / (2 (1 - cos th)^2) with
    1 + delta = 9 (th - sin th)^2 / (2 (1 - cos th)^3); outside, mean density and Hubble flow.
  - delta_i: bisection (to 1e-10 relative) on the sphere edge's own equation in arm N with K = 0 (closed there:
    r'' = (a''/a) r - G (M_h(t) + R M_b - (4 pi/3) rho_mean r^3) / r^2, DOP853 rtol 1e-11) so that the edge turns around
    at t(z_coll) / 2 (cosmic time); then the full engine is run in arm N, K = 0 (dust mode) as a check (printed).
    In arm N the edge equation is scale free in M_b, so one delta_i serves every host (checked at two hosts, printed).
  - Host ramp: literal reading, t counted from the start and t_ramp = t(z_coll), the cosmic time at z_coll.
  - Time step: 0.25 min (dr / (c_s + |dv|)), 0.02 min sqrt(r / |g_tot|) (g_tot including the background term), and at
    most 0.01 / H(a); snapshots land exactly on t(z 0.3) and t(z 0). A shell crossing in a K > 0 run stops the run
    (as QX10); it is retried once with the Courant factor 0.1; if it crosses again the run is NO RUN. A run that needs
    more than 4e8 steps is rerun once with a cap of 1e9 steps; if it reaches that too it is NO RUN (step cap).
  - Speed: K > 0 runs execute the switched-on branch in a small C kernel (run_c) compiled into the KHL1_CACHE folder;
    the Python branch is the specification and the kernel is checked against it (KA0: same steps, radii to round-off).
  - Turnaround of the sphere's edge: first step with v_edge < 0 (time interpolated linearly in v); collapse epoch: the
    first time after turnaround that v_edge returns to >= 0 (bounce); "none" if not by z 0.
  - Retained: M_cold(< r) interpolated linearly in r^3 between boundaries (uniform density inside a shell).

Modes (one thread per process; a part file per run or point; SIGTERM stops cleanly between runs; reruns resume):
    python3 rcm1.py --ka            known answers KA1 to KA3, KA4 G5 part, delta_i table
    python3 rcm1.py --ka4kids       KA4 KiDS part (one KiDS point)
    python3 rcm1.py --time          time one primary run
    python3 rcm1.py --mut           mutation runs M1 to M3 (and the unmutated member-30 run)
    python3 rcm1.py --work GROUP I N   engine runs of GROUP (primary / unpert / bracket), worker I of N
    python3 rcm1.py --kids GROUP I N   KiDS points of GROUP, worker I of N (needs KHL1_CACHE in the environment)
    python3 rcm1.py --final         grade; write rcm1.out / rcm1.json and rcm1_MUT.out / rcm1_MUT.json
"""
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
import os, sys
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import json, math, time, signal, resource, importlib.util, io, contextlib, warnings
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
QXD = os.path.join(REPO, "closure_2026_11_06", "QX10_window_hardening", "iter_2_capture_dynamics")
FLH1P = os.path.join(REPO, "closure_2026_11_28", "FLH1_field_law_cold_part_not_gathering", "flh1_numbers.py")
KHL1P = os.path.join(REPO, "closure_2026_12_11", "KHL1_kids_host_line", "khl1.py")
PARTS = os.environ.get("RCM1_PARTS") or os.path.join(HERE, "rcm1_parts"); os.makedirs(PARTS, exist_ok=True)   # override: tests only
NOTE = "Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
CRIT = "cafcfcd453"
T0 = time.time()
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.update(flag=True))
def tm(): return f"[{time.time() - T0:.0f} s, {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.3f} GB]"
def P(s=""): print(s, flush=True)

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return [clean(v) for v in o.tolist()]
    if isinstance(o, (np.floating, float)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o

def save_json(fn, obj):
    tmp = fn + ".tmp"; json.dump(clean(obj), open(tmp, "w"), indent=1); os.replace(tmp, fn)

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m; spec.loader.exec_module(m); return m

# ------------------------------------------------------------------ QX10's static and hydro modules, read-only
with contextlib.redirect_stdout(io.StringIO()):
    S = load_module(os.path.join(QXD, "qx10_i2.py"), "qx10_i2")
    _argv = sys.argv; sys.argv = [_argv[0]]
    H = load_module(os.path.join(QXD, "qx10_i2_hydro.py"), "qx10_i2_hydro_readonly")
    sys.argv = _argv
GK, glaw = S.GK, S.glaw
R = S.R
A0K = S.A0K                                     # footing -> a0 in (km/s)^2 / kpc
KPC_S = 3.0856775814913673e16                   # s per kpc/(km/s)
GYR_U = 3.15576e16 / KPC_S                      # 1 Gyr in time units
MG_MED = 8.96e10                                # KiDS median catalogue mass (Msun), for r_c
MEMBERS = (15.0, 30.0, 100.0)                   # comoving k_c per Mpc
LOGMB = (10.0, 10.5, 11.0, 11.5, 12.0); LOGMB_MED = 11.0
ARMS = ("N", "L", "LB"); FOOTS = ("canonical", "alt")
MOUT0 = {"N": 60.0, "LB": 600.0, "L": 768000.0}
Z_SNAP = (0.3, 0.0)


# ------------------------------------------------------------------ background
class Bg:
    """flat background in kpc, km/s, Msun: H0 = 0.1 h km/s/kpc; cold mean density Oc rho_crit0 / a^3."""
    def __init__(self, h, Om, Oc, Orad, OL=None, name=""):
        self.h, self.Om, self.Oc, self.Orad = h, Om, Oc, Orad
        self.OL = (1 - Om - Orad) if OL is None else OL
        self.H0 = 0.1 * h; self.name = name
        self.rho_crit0 = 3 * self.H0 ** 2 / (8 * math.pi * GK); self.rho_c0 = Oc * self.rho_crit0
        la = np.linspace(-20.0, math.log(1.05), 400001); a = np.exp(la)
        Hh = self.H0 * np.sqrt(self.Orad / a ** 4 + self.Om / a ** 3 + self.OL)
        inv = 1.0 / Hh; t = np.concatenate([[0.0], np.cumsum(0.5 * (inv[1:] + inv[:-1]) * np.diff(la))])
        t += 1.0 / Hh[0] * 0.5 if self.Orad > 0 else (2.0 / 3.0) / Hh[0]   # t below a = e^-20 (radiation era: 1/(2H); matter: 2/(3H))
        self.LA, self.TT = la, t
    def H(self, a): return self.H0 * math.sqrt(self.Orad / a ** 4 + self.Om / a ** 3 + self.OL)
    def addot_a(self, a): return -self.H0 ** 2 * (0.5 * self.Om / a ** 3 + self.Orad / a ** 4 - self.OL)
    def rho_c(self, a): return self.rho_c0 / a ** 3
    def t_of(self, a): return float(np.interp(math.log(a), self.LA, self.TT))
    def a_of(self, t): return math.exp(float(np.interp(t, self.TT, self.LA)))

OMQ = (S.OB + S.OD) / 0.65 ** 2
BGQ = Bg(0.65, OMQ, S.OD / 0.65 ** 2, 4.1834e-5 / 0.65 ** 2, name="QX10 corner")


def K_member(a, kc, kmul=1.0):
    lam = 2 * math.pi * a / kc * 1e3                # physical kpc
    return kmul * GK * lam ** 2 / (2 * math.pi)


# ------------------------------------------------------------------ the engine: QX10's run, extended by switches
def run(Mb_fn, sol0, N, l0, p, a0k, a_start, a_end=1.0, freeze_K=None, law=True, host=True, t_span=None, rec_R=None, X=None):
    if X is None:
        # ---- switches off: QX10's qx10_i2_hydro.run, line for line
        r, dm = H.shells_from_static(sol0, N); v = np.zeros(N + 1); m_in = dm * np.arange(N + 1)
        Mb = (lambda x: np.array([Mb_fn(y) for y in x])) if host else (lambda x: np.zeros_like(x))
        tab_r = np.geomspace(1e-3, 1e5, 3000); tab_M = np.array([Mb_fn(y) for y in tab_r]) if host else np.zeros(3000)
        def Mbar(x): return np.interp(np.log(np.maximum(x, 1e-3)), np.log(tab_r), tab_M)
        t0 = H.t_of(a_start); t1 = H.t_of(a_end) if t_span is None else t0 + t_span
        t = t0; Cq = 2.0; steps = 0; hist = []
        def accel(r, v, t):
            K = freeze_K if freeze_K is not None else H.K_t(H.a_of(t), l0, p)
            vol = 4 * math.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3); rho = dm / vol
            dv = v[1:] - v[:-1]; q = np.where(dv < 0, Cq ** 2 * rho * dv ** 2, 0.0)
            Pr = K * rho ** 2 + q; Pn = np.concatenate([Pr, [0.0]])
            ri = r[1:]; gN = GK * (Mbar(ri) + m_in[1:]) / ri ** 2
            g = glaw(gN, a0k) if law else gN
            dmavg = np.concatenate([0.5 * (dm + dm) * np.ones(N - 1), [0.5 * dm]])
            acc = -4 * math.pi * ri ** 2 * (Pn[1:] - Pn[:-1]) / dmavg - g
            cs = np.sqrt(2 * K * rho)
            dt = 0.25 * float(np.min((r[1:] - r[:-1]) / (cs + np.abs(dv) + 1e-30)))
            dt = min(dt, 0.02 * float(np.min(np.sqrt(ri / np.maximum(g, 1e-30)))))
            return np.concatenate([[0.0], acc]), dt
        acc, dt = accel(r, v, t)
        while t < t1 and steps < 3_000_000:
            dt = min(dt, t1 - t)
            v_half = v + 0.5 * dt * acc; r = r + dt * v_half; r[0] = 0.0
            if np.any(np.diff(r) <= 0): return dict(ok=False, reason="shell crossing", t=t, steps=steps)
            t += dt; acc, dtn = accel(r, v_half, t); v = v_half + 0.5 * dt * acc; dt = dtn; steps += 1
            if rec_R is not None and steps % 20 == 0: hist.append((t, float(np.interp(0.5, m_in / m_in[-1], r))))
        return dict(ok=True, r=r, v=v, dm=dm, m_in=m_in, steps=steps, t=t, hist=hist)

    # ---- switches on
    bg = X["bg"]; kc = X.get("kc", 0.0); kmul = X.get("kmul", 1.0); arm = X["arm"]; a0x = X.get("a0k", 1.0)
    Mh0, t_ramp = X["host"]; dust = kc <= 0; supply = X.get("supply", 1.0); cfl = X.get("cfl", 0.25)
    r = np.array(X["r0"], float); v = np.array(X["v0"], float); dm = np.array(X["dm"], float); N = len(dm)
    m_in = np.concatenate([[0.0], np.cumsum(dm)])
    dmavg = np.concatenate([0.5 * (dm[:-1] + dm[1:]), [0.5 * dm[-1]]])
    t0 = X["t0"]; t1 = X["t1"]; t = t0; Cq = 2.0; steps = 0
    snaps = sorted(X.get("snaps", [])); snap_out = {}; ie = X.get("edge")
    r_abs = X.get("r_abs", 1.0); test = arm == "T"; stop_turn = X.get("stop_edge_turn", False); diag = X.get("diag")
    alive = np.ones(N + 1, bool); alive[0] = False; M_abs = 0.0
    turned = np.zeros(N + 1, bool); t_turn = np.full(N + 1, np.nan); r_turn = np.full(N + 1, np.nan)
    edge = dict(t_turn=None, r_turn=None, t_coll=None, rmin=None)
    def Mh(t): return Mh0 if t_ramp <= 0 else Mh0 * min(1.0, (t - t0) / t_ramp)
    def gpec(ri, dM, t):
        mh = Mh(t)
        if arm == "N": return GK * (mh + dM) / ri ** 2
        if arm == "L":
            x = GK * (mh + dM) / ri ** 2; return np.sign(x) * glaw(np.abs(x), a0x)
        if arm == "LB": return glaw(GK * mh / ri ** 2, a0x) + GK * dM / ri ** 2
        if arm == "T": return glaw(GK * mh / ri ** 2, a0x)
        raise ValueError(arm)
    def accel(r, v, t):
        a = bg.a_of(t); ad = bg.addot_a(a); rbar = supply * bg.rho_c(a)
        if not dust:
            K = K_member(a, kc, kmul)
            vol = 4 * math.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3); rho = dm / vol
            dv = v[1:] - v[:-1]; q = np.where(dv < 0, Cq ** 2 * rho * dv ** 2, 0.0)
            Pr = K * rho ** 2 + q; Pn = np.concatenate([Pr, [K * rbar ** 2]])
            ri = r[1:]; dM = m_in[1:] - 4 * math.pi / 3 * rbar * ri ** 3
            gp = gpec(ri, dM, t)
            acc = -4 * math.pi * ri ** 2 * (Pn[1:] - Pn[:-1]) / dmavg - gp + ad * ri
            cs = np.sqrt(2 * K * rho)
            c1 = (r[1:] - r[:-1]) / (cs + np.abs(dv) + 1e-30); c2 = np.sqrt(ri / np.maximum(np.abs(gp - ad * ri), 1e-30))
            dt = min(cfl * float(np.min(c1)), 0.02 * float(np.min(c2)), 0.01 / bg.H(a))
            if diag is not None:      # diagnostics only (which limiter binds, at which shell)
                cand = (cfl * float(np.min(c1)), 0.02 * float(np.min(c2)), 0.01 / bg.H(a)); w = int(np.argmin(cand))
                diag.setdefault("lim", [0, 0, 0])[w] += 1; jj = int(np.argmin(c1) if w == 0 else np.argmin(c2)); diag.setdefault("shell", {}); diag["shell"][jj] = diag["shell"].get(jj, 0) + 1
            return np.concatenate([[0.0], acc]), dt
        acc = np.zeros(N + 1); idx = np.where(alive)[0]
        if len(idx) == 0: return acc, 0.01 / bg.H(a)
        ri = r[idx]
        if test: dM = np.zeros(len(idx))
        else:
            o = np.argsort(ri, kind="stable"); cm = np.cumsum(dm[idx - 1][o]) + M_abs; menc = np.empty(len(idx)); menc[o] = cm
            dM = menc - 4 * math.pi / 3 * rbar * ri ** 3
        gp = gpec(ri, dM, t)
        acc[idx] = -gp + ad * ri
        dt = min(0.02 * float(np.min(np.sqrt(ri / np.maximum(np.abs(gp - ad * ri), 1e-30)))), 0.01 / bg.H(a))
        return acc, dt
    acc, dt = accel(r, v, t)
    snap_i = 0; ve_prev = float(v[ie]) if ie is not None else 0.0
    while t < t1 and steps < 20_000_000:
        dt = min(dt, t1 - t)
        if snap_i < len(snaps) and t + dt >= snaps[snap_i]: dt = snaps[snap_i] - t
        v_half = v + 0.5 * dt * acc
        if dust: v_half[~alive] = 0.0
        r = r + dt * v_half; r[0] = 0.0
        if not dust and np.any(np.diff(r) <= 0): return dict(ok=False, reason="shell crossing", t=t, steps=steps, edge=edge)
        t += dt; dt_used = dt
        if dust:
            gone = alive & (r < r_abs) & (v_half < 0)
            if gone.any():
                if not test: M_abs += float(dm[np.where(gone)[0] - 1].sum())
                ii = np.where(gone & ~turned)[0]; turned[ii] = True; t_turn[ii] = t; r_turn[ii] = 0.0     # fell in: it has turned
                alive[gone] = False; r[gone] = 0.0; v_half[gone] = 0.0
        acc, dtn = accel(r, v_half, t); v = v_half + 0.5 * dt * acc; dt = dtn; steps += 1
        if dust: v[~alive] = 0.0
        newt = (v < 0) & ~turned
        if newt.any():
            ii = np.where(newt)[0]; turned[ii] = True; t_turn[ii] = t; r_turn[ii] = r[ii]
            if test:
                alive[ii] = False; v[ii] = 0.0
        if ie is not None:
            if edge["t_turn"] is None and v[ie] < 0:
                w = ve_prev / (ve_prev - v[ie]) if ve_prev > v[ie] else 1.0       # linear in v within the step
                edge["t_turn"] = t - (1 - w) * dt_used; edge["r_turn"] = float(r[ie] - (1 - w) * dt_used * v_half[ie])
                if stop_turn: break
            elif edge["t_turn"] is not None and edge["t_coll"] is None and v[ie] >= 0:
                edge["t_coll"] = t; edge["rmin"] = float(r[ie])
            ve_prev = float(v[ie])
        if snap_i < len(snaps) and t >= snaps[snap_i] - 1e-12:
            snap_out[snap_i] = dict(t=t, r=r.copy(), v=v.copy(), turned=turned.copy(), M_abs=M_abs)
            snap_i += 1
    return dict(ok=True, r=r, v=v, dm=dm, m_in=m_in, steps=steps, t=t, snaps=snap_out, turned=turned, t_turn=t_turn,
                r_turn=r_turn, edge=edge, M_abs=M_abs, alive=alive)


# ------------------------------------------------------------------ the same switched-on hydro branch in C (speed only)
# The Python branch of `run` above is the specification; `run_c` executes the same arithmetic (operation order kept, no
# fused multiply-add; r^3 as r*r*r where numpy calls pow, so agreement is to round-off) and is checked against it (own
# check KA0 in --ka: same step count, end radii to 1e-6 relative). Dust mode
# (K = 0) stays in Python. The shared library is compiled into the folder named by KHL1_CACHE.
C_SRC = r"""
#include <math.h>
#include <string.h>
static const double GKc = 4.30091e-6, PI = 3.141592653589793;
static long jhint = 0;
static double interp_la(double t, const double *TT, const double *LA, long n) {
    if (t <= TT[0]) return LA[0];
    if (t >= TT[n - 1]) return LA[n - 1];
    long lo, hi;
    if (jhint >= 0 && jhint < n - 1 && TT[jhint] <= t && t < TT[jhint + 1]) lo = jhint;
    else {
        lo = 0; hi = n - 1;
        while (hi - lo > 1) { long mid = (lo + hi) / 2; if (TT[mid] <= t) lo = mid; else hi = mid; }
    }
    jhint = lo;
    double slope = (LA[lo + 1] - LA[lo]) / (TT[lo + 1] - TT[lo]);
    return slope * (t - TT[lo]) + LA[lo];
}
static double glaw1(double g, double a0) { double gp = g > 0 ? g : 0.0; return 0.5 * g + sqrt(0.25 * (g * g) + a0 * gp); }
typedef struct { int N, arm; double a0, Mh0, t_ramp, t0, kc, kmul, supply, cfl, H0, Om, Orad, OL, rho_c0; const double *TT, *LA; long ntab;
                 const double *dm, *m_in, *dmavg; double *Pn, *r3; } P_t;
static double accel(const P_t *p, const double *r, const double *v, double t, double *acc) {
    int N = p->N; double la = interp_la(t, p->TT, p->LA, p->ntab); double a = exp(la);
    double ad = -pow(p->H0, 2.0) * (0.5 * p->Om / pow(a, 3.0) + p->Orad / pow(a, 4.0) - p->OL);
    double Ha = p->H0 * sqrt(p->Orad / pow(a, 4.0) + p->Om / pow(a, 3.0) + p->OL);
    double rbar = p->supply * (p->rho_c0 / pow(a, 3.0));
    double lam = 2 * PI * a / p->kc * 1e3; double K = p->kmul * GKc * pow(lam, 2.0) / (2 * PI);
    double c43 = 4 * PI / 3, m1 = 1e300, m2 = 1e300; double *r3 = p->r3;
    for (int i = 0; i <= N; i++) r3[i] = r[i] * r[i] * r[i];        /* numpy's r ** 3 is pow(r, 3): agreement to round-off, checked */
    for (int j = 0; j < N; j++) {
        double vol = c43 * (r3[j + 1] - r3[j]); double rho = p->dm[j] / vol;
        double dv = v[j + 1] - v[j];
        double q = dv < 0 ? (4.0 * rho) * (dv * dv) : 0.0;     /* Cq ** 2 * rho * dv ** 2, Cq = 2 */
        p->Pn[j] = K * (rho * rho) + q;
        double cs = sqrt(2 * K * rho); double c1 = (r[j + 1] - r[j]) / (cs + fabs(dv) + 1e-30); if (c1 < m1) m1 = c1;
    }
    p->Pn[N] = K * pow(rbar, 2.0);
    double mh = p->t_ramp <= 0 ? p->Mh0 : p->Mh0 * fmin(1.0, (t - p->t0) / p->t_ramp);
    double cr = c43 * rbar, s4 = -4 * PI;
    acc[0] = 0.0;
    for (int i = 1; i <= N; i++) {
        double ri = r[i], ri2 = ri * ri; double dM = p->m_in[i] - cr * r3[i]; double gp;
        if (p->arm == 0) gp = GKc * (mh + dM) / ri2;
        else if (p->arm == 1) { double x = GKc * (mh + dM) / ri2; double sg = x > 0 ? 1.0 : (x < 0 ? -1.0 : 0.0); gp = sg * glaw1(fabs(x), p->a0); }
        else gp = glaw1(GKc * mh / ri2, p->a0) + GKc * dM / ri2;
        acc[i] = s4 * ri2 * (p->Pn[i] - p->Pn[i - 1]) / p->dmavg[i - 1] - gp + ad * ri;
        double ga = fabs(gp - ad * ri); if (ga < 1e-30) ga = 1e-30; double c2 = sqrt(ri / ga); if (c2 < m2) m2 = c2;
    }
    double dt = p->cfl * m1; if (0.02 * m2 < dt) dt = 0.02 * m2; if (0.01 / Ha < dt) dt = 0.01 / Ha;
    return dt;
}
/* returns 0 ok, 1 shell crossing, 2 step cap */
int run_hydro(int N, double *r, double *v, const double *dm, const double *m_in, const double *dmavg, double *Pn, double *acc, double *vh,
              double t0, double t1, const double *snaps, int nsnap, double *snap_r, double *snap_v, unsigned char *snap_turned, double *snap_t,
              int ie, double *edge, int arm, double a0, double Mh0, double t_ramp, double kc, double kmul, double supply, double cfl,
              const double *LA, const double *TT, long ntab, double H0, double Om, double Orad, double OL, double rho_c0,
              long maxsteps, long *steps_out, double *t_out, unsigned char *turned) {
    P_t p = {N, arm, a0, Mh0, t_ramp, t0, kc, kmul, supply, cfl, H0, Om, Orad, OL, rho_c0, TT, LA, ntab, dm, m_in, dmavg, Pn, Pn + (N + 1)};
    jhint = 0;
    double t = t0; long steps = 0; int si = 0; double dt = accel(&p, r, v, t, acc), dt_used = 0;
    double ve_prev = ie >= 0 ? v[ie] : 0.0; int have_turn = 0, have_coll = 0;
    edge[0] = edge[1] = edge[2] = edge[3] = NAN;
    while (t < t1 && steps < maxsteps) {
        if (t1 - t < dt) dt = t1 - t;
        if (si < nsnap && t + dt >= snaps[si]) dt = snaps[si] - t;
        for (int i = 0; i <= N; i++) { vh[i] = v[i] + 0.5 * dt * acc[i]; r[i] = r[i] + dt * vh[i]; }
        r[0] = 0.0;
        for (int i = 0; i < N; i++) if (r[i + 1] - r[i] <= 0) { *steps_out = steps; *t_out = t; return 1; }
        t += dt; dt_used = dt;
        double dtn = accel(&p, r, vh, t, acc);
        for (int i = 0; i <= N; i++) { v[i] = vh[i] + 0.5 * dt * acc[i]; if (v[i] < 0 && !turned[i]) turned[i] = 1; }
        dt = dtn; steps++;
        if (ie >= 0) {
            if (!have_turn && v[ie] < 0) {
                double w = ve_prev > v[ie] ? ve_prev / (ve_prev - v[ie]) : 1.0;
                edge[0] = t - (1 - w) * dt_used; edge[1] = r[ie] - (1 - w) * dt_used * vh[ie]; have_turn = 1;
            } else if (have_turn && !have_coll && v[ie] >= 0) { edge[2] = t; edge[3] = r[ie]; have_coll = 1; }
            ve_prev = v[ie];
        }
        if (si < nsnap && t >= snaps[si] - 1e-12) {
            memcpy(snap_r + (long)si * (N + 1), r, sizeof(double) * (N + 1)); memcpy(snap_v + (long)si * (N + 1), v, sizeof(double) * (N + 1));
            memcpy(snap_turned + (long)si * (N + 1), turned, N + 1); snap_t[si] = t; si++;
        }
    }
    *steps_out = steps; *t_out = t;
    return (t < t1) ? 2 : 0;
}
"""
_CLIB = None
def clib():
    global _CLIB
    if _CLIB is None:
        import ctypes, hashlib, subprocess, tempfile
        cache = os.environ.get("KHL1_CACHE"); assert cache, "KHL1_CACHE must be set"
        os.makedirs(cache, exist_ok=True); hsh = hashlib.sha256(C_SRC.encode()).hexdigest()[:16]
        so = os.path.join(cache, f"rcm1_kernel_{hsh}.so")
        if not os.path.exists(so):
            src = os.path.join(cache, f"rcm1_kernel_{hsh}_{os.getpid()}.c"); open(src, "w").write(C_SRC)
            tmp = so + f".{os.getpid()}.tmp"
            subprocess.check_call(["cc", "-O2", "-ffp-contract=off", "-fno-fast-math", "-shared", "-fPIC", "-o", tmp, src]); os.replace(tmp, so)
        L = ctypes.CDLL(so); d = ctypes.POINTER(ctypes.c_double); u = ctypes.POINTER(ctypes.c_ubyte)
        L.run_hydro.restype = ctypes.c_int
        L.run_hydro.argtypes = ([ctypes.c_int] + [d] * 8 + [ctypes.c_double, ctypes.c_double, d, ctypes.c_int, d, d, u, d, ctypes.c_int, d, ctypes.c_int]
                                + [ctypes.c_double] * 7 + [d, d, ctypes.c_long] + [ctypes.c_double] * 5 + [ctypes.c_long, ctypes.POINTER(ctypes.c_long), d, u])
        _CLIB = (L, ctypes)
    return _CLIB

def run_c(X, maxsteps=400_000_000):
    """the switched-on hydro branch of `run` (K > 0) in C; same inputs (X) and the same outputs."""
    L, ct = clib()
    bg = X["bg"]; arm = {"N": 0, "L": 1, "LB": 2}[X["arm"]]
    r = np.ascontiguousarray(X["r0"], float).copy(); v = np.ascontiguousarray(X["v0"], float).copy(); dm = np.ascontiguousarray(X["dm"], float); N = len(dm)
    m_in = np.concatenate([[0.0], np.cumsum(dm)]); dmavg = np.concatenate([0.5 * (dm[:-1] + dm[1:]), [0.5 * dm[-1]]])
    Pn = np.zeros(2 * (N + 1)); acc = np.zeros(N + 1); vh = np.zeros(N + 1)     # Pn holds P and r^3
    snaps = np.ascontiguousarray(sorted(X.get("snaps", [])), float); ns = len(snaps)
    sr = np.zeros(max(ns, 1) * (N + 1)); sv = np.zeros_like(sr); stn = np.zeros(max(ns, 1) * (N + 1), np.uint8); st = np.zeros(max(ns, 1))
    edge = np.zeros(4); turned = np.zeros(N + 1, np.uint8); steps = ct.c_long(0); tout = ct.c_double(0.0)
    ie = X.get("edge"); ie = -1 if ie is None else int(ie)
    Mh0, t_ramp = X["host"]
    def P_(a): return a.ctypes.data_as(ct.POINTER(ct.c_double))
    def U_(a): return a.ctypes.data_as(ct.POINTER(ct.c_ubyte))
    LA = np.ascontiguousarray(bg.LA); TT = np.ascontiguousarray(bg.TT)
    rc = L.run_hydro(N, P_(r), P_(v), P_(dm), P_(m_in), P_(dmavg), P_(Pn), P_(acc), P_(vh), X["t0"], X["t1"], P_(snaps), ns, P_(sr), P_(sv), U_(stn), P_(st),
                     ie, P_(edge), arm, X.get("a0k", 1.0), Mh0, t_ramp, X["kc"], X.get("kmul", 1.0), X.get("supply", 1.0), X.get("cfl", 0.25),
                     P_(LA), P_(TT), len(LA), bg.H0, bg.Om, bg.Orad, bg.OL, bg.rho_c0, maxsteps, ct.byref(steps), ct.byref(tout), U_(turned))
    e = dict(t_turn=None if np.isnan(edge[0]) else float(edge[0]), r_turn=None if np.isnan(edge[1]) else float(edge[1]),
             t_coll=None if np.isnan(edge[2]) else float(edge[2]), rmin=None if np.isnan(edge[3]) else float(edge[3]))
    if rc != 0:
        return dict(ok=False, reason="shell crossing" if rc == 1 else "step cap", t=tout.value, steps=steps.value, edge=e)
    snap_out = {k: dict(t=float(st[k]), r=sr[k * (N + 1):(k + 1) * (N + 1)].copy(), v=sv[k * (N + 1):(k + 1) * (N + 1)].copy(),
                        turned=stn[k * (N + 1):(k + 1) * (N + 1)].astype(bool)) for k in range(ns)}
    return dict(ok=True, r=r, v=v, dm=dm, m_in=m_in, steps=steps.value, t=tout.value, snaps=snap_out, turned=turned.astype(bool), edge=e)


# ------------------------------------------------------------------ initial state, delta_i
def cycloid_theta(delta):
    if delta <= 0: return 0.0
    f = lambda th: 9 * (th - math.sin(th)) ** 2 / (2 * (1 - math.cos(th)) ** 3) - 1 - delta
    return brentq(f, 1e-6, math.pi - 1e-12, xtol=1e-15, rtol=1e-15)

def growing_vfac(delta):
    """v / (H r) of the exact matter-era cycloid with mean overdensity delta (pure growing mode)."""
    if delta <= 0: return 1.0
    th = cycloid_theta(delta)
    return 3 * (th - math.sin(th)) * math.sin(th) / (2 * (1 - math.cos(th)) ** 2)

def mass_grid(Ms, Mout, N, m1_frac=1e-2):
    m1 = m1_frac * Ms; L = math.log(Mout / m1); nin = int(round(N * math.log(Ms / m1) / L))
    b1 = np.geomspace(m1, Ms, nin); b2 = np.geomspace(Ms, Mout, N - nin + 1)[1:]
    mb = np.concatenate([[0.0], b1, b2]); return mb, nin       # boundaries m_0 = 0 .. m_N; edge index nin

def make_ic(bg, a_i, Mb_sphere, delta, Mout, N, supply=1.0, test_x=None):
    """boundaries r (physical kpc), v, shell masses dm, edge index; sphere cold mass R Mb_sphere supply."""
    H_i = bg.H(a_i); rbar = supply * bg.rho_c(a_i)
    if test_x is not None:                      # KA3: comoving radii given, Hubble flow
        x = np.concatenate([[0.0], np.asarray(test_x, float)]); r = a_i * x
        m = 4 * math.pi / 3 * bg.rho_c0 * x ** 3; return r, H_i * r, np.diff(m), None
    Ms = supply * R * Mb_sphere
    mb, ie = mass_grid(Ms, Mout * Ms, N)
    rs = (3 * Ms / (4 * math.pi * rbar * (1 + delta))) ** (1 / 3)
    r = np.where(mb <= Ms * (1 + 1e-12), (3 * mb / (4 * math.pi * rbar * (1 + delta))) ** (1 / 3),
                 (rs ** 3 + 3 * (mb - Ms) / (4 * math.pi * rbar)) ** (1 / 3))
    fv = growing_vfac(delta); v = np.where(mb <= Ms * (1 + 1e-12), fv * H_i * r, H_i * r); r[0] = 0.0; v[0] = 0.0
    return r, v, np.diff(mb), ie

def edge_turn_time(bg, a_i, Mb, delta, t_ramp, t_max, Ms=None):
    """arm N, K = 0: the sphere edge's closed equation; returns the cosmic time of its turnaround (or None)."""
    Ms = R * Mb if Ms is None else Ms; rbar = bg.rho_c(a_i); t0 = bg.t_of(a_i)
    r0 = (3 * Ms / (4 * math.pi * rbar * (1 + delta))) ** (1 / 3); v0 = growing_vfac(delta) * bg.H(a_i) * r0
    def mh(t): return Mb if t_ramp <= 0 else Mb * min(1.0, (t - t0) / t_ramp)
    def rhs(t, y):
        a = bg.a_of(t); return [y[1], bg.addot_a(a) * y[0] - GK * (mh(t) + Ms - 4 * math.pi / 3 * bg.rho_c(a) * y[0] ** 3) / y[0] ** 2]
    ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1
    s = solve_ivp(rhs, (t0, t_max), [r0, v0], method="DOP853", rtol=1e-11, atol=1e-12, events=[ev])
    return (float(s.t_events[0][0]), float(s.y_events[0][0][0])) if len(s.t_events[0]) else (None, None)

def bisect_delta(bg, a_i, Mb, t_target, t_ramp):
    lo, hi = 1e-5, 3.0
    def late(d):
        tt, _ = edge_turn_time(bg, a_i, Mb, d, t_ramp, 2.0 * t_target); return tt is None or tt > t_target
    assert late(lo) and not late(hi)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if late(mid): lo = mid
        else: hi = mid
        if hi / lo - 1 < 1e-10: break
    return math.sqrt(lo * hi)


# ------------------------------------------------------------------ one lane run
def r_c_of(Mb, kc, z):
    return max(100.0 * math.sqrt(Mb / MG_MED), math.pi / (1 + z) / kc * 1e3)

def m_at(r, m_in, x):
    """cold mass inside radius x, linear in r^3 between boundaries (monotone r)."""
    if x >= r[-1]: return float(m_in[-1])
    return float(np.interp(x ** 3, r ** 3, m_in))

def delta_key(zcoll, ramp, zi): return f"delta_zc{zcoll:g}_{'ramp' if ramp else 'once'}_zi{zi:g}"

def get_delta(zcoll, ramp, zi):
    fn = os.path.join(PARTS, delta_key(zcoll, ramp, zi) + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    a_i = 1 / (1 + zi); tc = BGQ.t_of(1 / (1 + zcoll)); tr = tc if ramp else 0.0
    d = bisect_delta(BGQ, a_i, 10 ** LOGMB_MED, tc / 2, tr)
    chk = {}
    for lm in (10.0, 12.0):
        tt, _ = edge_turn_time(BGQ, a_i, 10 ** lm, d, tr, tc); chk[f"{lm:g}"] = tt / (tc / 2) - 1
    # engine check: arm N, K = 0, dust mode, median host, N 400, to the edge's turnaround
    Mb = 10 ** LOGMB_MED; r0, v0, dm, ie = make_ic(BGQ, a_i, Mb, d, 4.0, 400)
    o = run(None, None, None, None, None, None, None, X=dict(bg=BGQ, kc=0.0, arm="N", host=(Mb, tr), r0=r0, v0=v0, dm=dm,
            t0=BGQ.t_of(a_i), t1=tc, edge=ie, stop_edge_turn=True))
    eng = (o["edge"]["t_turn"] / (tc / 2) - 1) if o["edge"]["t_turn"] else None
    res = dict(delta_i=d, z_coll=zcoll, ramp=ramp, z_i=zi, t_coll=tc, t_target=tc / 2, z_target=1 / BGQ.a_of(tc / 2) - 1,
               scale_free_check_rel=chk, engine_check_rel=eng, engine_steps=o["steps"], note=NOTE)
    save_json(fn, res); return res

def lane_run(spec):
    """spec: arm, foot, kc, logMb, zcoll, ramp, zi, nfac, unpert, mut (None / M1 / M2 / M3), cfl."""
    arm, foot, kc, lm = spec["arm"], spec["foot"], spec["kc"], spec["logMb"]
    zcoll, ramp, zi = spec.get("zcoll", 2.0), spec.get("ramp", True), spec.get("zi", 10.0)
    Nsh = int(400 * spec.get("nfac", 1)); mut = spec.get("mut")
    Mb0 = 10 ** lm; Mb = 2 * Mb0 if mut == "M3" else Mb0
    supply = 0.5 if mut == "M2" else 1.0; kmul = 1e4 if mut == "M1" else 1.0
    dl = get_delta(zcoll, ramp, zi); delta = 0.0 if spec.get("unpert") else dl["delta_i"]
    a_i = 1 / (1 + zi); t0 = BGQ.t_of(a_i); t1 = BGQ.t_of(1.0); tc = BGQ.t_of(1 / (1 + zcoll)); tr = tc if ramp else 0.0
    tsn = [BGQ.t_of(1 / (1 + z)) for z in Z_SNAP]
    a0k = A0K[foot] if foot else 1.0
    Mout = MOUT0[arm]; tries = []; tw = time.time()
    for ext in range(4):
        r0, v0, dm, ie = make_ic(BGQ, a_i, Mb, delta, Mout, Nsh, supply=supply)
        X = dict(bg=BGQ, kc=kc, kmul=kmul, arm=arm, a0k=a0k, host=(Mb, tr), r0=r0, v0=v0, dm=dm, t0=t0, t1=t1, snaps=tsn,
                 edge=ie, supply=supply, cfl=spec.get("cfl", 0.25))
        engine = run_c if kc > 0 else (lambda X: run(None, None, None, None, None, None, None, X=X))
        o = engine(X)
        if not o["ok"] and o["reason"] == "shell crossing" and X["cfl"] > 0.1:
            X["cfl"] = 0.1; o = engine(X); o["retried_cfl"] = 0.1
        if not o["ok"] and o["reason"] == "step cap" and kc > 0:      # honest effort: once more with 2.5x the step cap
            o = run_c(X, maxsteps=1_000_000_000); o["retried_step_cap"] = 1_000_000_000
        if not o["ok"]:
            return dict(spec=spec, ok=False, reason=o["reason"], t_fail=o["t"], z_fail=1 / BGQ.a_of(o["t"]) - 1, steps=o["steps"],
                        Mout=Mout, seconds=time.time() - tw, note=NOTE)
        # 0.8 rule: outermost shell turned by z 0, initial comoving radius vs the grid's
        tz = o["snaps"][1]["turned"]; jt = int(np.max(np.where(tz)[0])) if tz.any() else 0
        frac = (r0[jt] / r0[-1]) if jt > 0 else 0.0
        tries.append(dict(Mout=Mout, outer_turned_radius_frac=frac, steps=o["steps"]))
        if frac <= 0.8: break
        Mout *= 4.0
    out = dict(spec=spec, ok=True, delta_i=delta, Mb=Mb, Mout=Mout, tries=tries, grid_ok=bool(frac <= 0.8), N=Nsh,
               steps=o["steps"], seconds=time.time() - tw, retried_cfl=o.get("retried_cfl"), retried_step_cap=o.get("retried_step_cap"))
    e = o["edge"]
    out["edge"] = dict(t_turn=e["t_turn"], z_turn=(1 / BGQ.a_of(e["t_turn"]) - 1) if e["t_turn"] else None, r_turn_kpc=e["r_turn"],
                       t_coll=e["t_coll"], z_coll_found=(1 / BGQ.a_of(e["t_coll"]) - 1) if e["t_coll"] else None, r_min_kpc=e["rmin"])
    m_in = o["m_in"]; Ms_unmut = R * Mb0
    for k, z in enumerate(Z_SNAP):
        sn = o["snaps"][k]; r = sn["r"]; v = sn["v"]
        rc = r_c_of(Mb0, kc, z)
        row = dict(z=z, r_c_kpc=rc)
        for lab, x in (("0.5rc", 0.5 * rc), ("rc", rc), ("2rc", 2 * rc)):
            mc = m_at(r, m_in, x); row[f"M_{lab}"] = mc; row[f"F_{lab}"] = mc / Ms_unmut
        neg = np.where(v[1:] <= 0)[0]
        if len(neg):
            j = int(neg.max()) + 1; row["r_zero_velocity_kpc"] = float(r[j]); row["M_in_zero_velocity"] = float(m_in[j])
            row["F_in_zero_velocity"] = float(m_in[j]) / Ms_unmut
        else:
            row["r_zero_velocity_kpc"] = None; row["M_in_zero_velocity"] = 0.0; row["F_in_zero_velocity"] = 0.0
        tj = np.where(sn["turned"])[0]
        row["M_ever_turned"] = float(m_in[tj.max()]) if len(tj) else 0.0
        if z == 0.0:
            for ro in (10.0, 20.0): row[f"Mcold_in_{ro:g}kpc_over_Mb"] = m_at(r, m_in, ro) / Mb0
        out[f"z{z:g}"] = row
    out["F_c"] = {f"z{z:g}": out[f"z{z:g}"]["F_rc"] for z in Z_SNAP}
    out["note"] = NOTE
    return out

def run_id(spec):
    s = f"{spec['group']}_{spec['arm']}_{spec['foot'] or 'nofoot'}_kc{spec['kc']:g}_lm{spec['logMb']:g}"
    for k, d in (("zcoll", 2.0), ("ramp", True), ("zi", 10.0), ("nfac", 1)):
        if spec.get(k, d) != d: s += f"_{k}{spec[k]}"
    if spec.get("unpert"): s += "_unpert"
    if spec.get("mut"): s += f"_{spec['mut']}"
    return s

def arm_foots(arm): return (None,) if arm == "N" else FOOTS

def group_specs(group, nfac=1):
    L = []
    if group in ("primary", "unpert", "primary2"):
        for kc in MEMBERS:
            for arm in ARMS:
                for f in arm_foots(arm):
                    for lm in LOGMB:
                        L.append(dict(group=group, arm=arm, foot=f, kc=kc, logMb=lm, unpert=(group == "unpert"), nfac=(2 if group == "primary2" else 1)))
    elif group == "bracket":
        for br in (dict(zcoll=0.5), dict(zcoll=1.0), dict(zcoll=3.0), dict(ramp=False), dict(zi=20.0), dict(nfac=2)):
            for kc in MEMBERS:
                for arm in ARMS:
                    f = None if arm == "N" else "canonical"
                    d = dict(group="bracket", arm=arm, foot=f, kc=kc, logMb=LOGMB_MED); d.update(br); L.append(d)
    elif group == "mut":
        L.append(dict(group="mut", arm="N", foot=None, kc=30.0, logMb=LOGMB_MED))
        for m in ("M1", "M2", "M3"): L.append(dict(group="mut", arm="N", foot=None, kc=30.0, logMb=LOGMB_MED, mut=m))
    return L

def do_spec(spec):
    fn = os.path.join(PARTS, "run_" + run_id(spec) + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    o = lane_run(spec); o["peak_GB_process"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30
    save_json(fn, o); return json.load(open(fn))

def short_run(o):
    s = o["spec"]; hd = f"{run_id(s)}"
    if not o.get("ok"): return f"{hd}: NO RUN ({o.get('reason')} at z {o.get('z_fail'):.3f}, {o.get('steps')} steps)"
    e = o["edge"]
    def zf(x): return "none" if x is None else f"{x:.3f}"
    a, b = o["z0.3"], o["z0"]
    return (f"{hd}: delta_i {o['delta_i']:.6g}; edge turn z {zf(e['z_turn'])}, collapse (bounce) z {zf(e['z_coll_found'])}; "
            f"F_c z0.3 {a['F_0.5rc']:.4g}/{a['F_rc']:.4g}/{a['F_2rc']:.4g} (0.5rc/rc/2rc, r_c {a['r_c_kpc']:.1f} kpc), "
            f"z0 {b['F_0.5rc']:.4g}/{b['F_rc']:.4g}/{b['F_2rc']:.4g} (r_c {b['r_c_kpc']:.1f}); in zero-velocity radius "
            f"{a['F_in_zero_velocity']:.4g}/{b['F_in_zero_velocity']:.4g} R M_b (r {a['r_zero_velocity_kpc'] or 0:.0f}/{b['r_zero_velocity_kpc'] or 0:.0f} kpc); "
            f"M(<10, 20 kpc, z0)/M_b {b['Mcold_in_10kpc_over_Mb']:.4g}/{b['Mcold_in_20kpc_over_Mb']:.4g}; M_out {o['Mout']:g} grid_ok {o['grid_ok']}; "
            f"{o['steps']} steps, {o['seconds']:.0f} s")


# ------------------------------------------------------------------ known answers KA1 to KA3, KA4 (G5)
def ka_engine():
    res = {}
    # KA1: switches off vs the unmodified module, same session
    lam = 100.0; K = S.K_of(lam); s0 = S.solve_static(S.pointmass(0.0), 1e10, K, 5 * lam, 1.0, law=False, host=False, n=4000)
    sol = dict(s0); sol["r"] = s0["r"] * 1.1; sol["Rs"] = s0["Rs"] * 1.1
    rhm = float(np.interp(0.5 * s0["Md"][-1], s0["Md"], s0["r"])); tsc = (lam / 2) / math.sqrt(2 * K * float(s0["rho"][0]))
    vals = {}
    for lab, fn_ in (("unmodified", H.run), ("engine", run)):
        o = fn_(S.pointmass(0.0), sol, 200, lam, 0.0, 1.0, 1.0, freeze_K=K, law=False, host=False, t_span=10 * tsc, rec_R=True)
        hh = np.array([x for x in o["hist"] if x[0] - o["hist"][0][0] >= 5 * tsc]); ka3 = float(hh[:, 1].mean()) / rhm
        l0, p = S.CELLS["C1"]; l0k = l0 * 1e3; a_s = brentq(lambda a: H.lamJ(a, l0k, p) / 2 - 10.0, 0.05, 1.0)
        a0k = A0K["canonical"]; hfn = S.expdisc(1e10, 10.0); Mt = S.FCAP * S.R * 1e10; rta = S.r_ta(1e10)
        st0 = S.solve_static(hfn, Mt, H.K_t(a_s, l0k, p), rta, a0k, n=4000)
        rr = fn_(hfn, st0, 200, l0k, p, a0k, a_s)
        vals[lab] = dict(KA3=ka3, KA3_steps=o["steps"], C1_M10=H.M_inside(rr, 10.0), C1_Rout=float(rr["r"][-1]), C1_steps=rr["steps"])
    u, e = vals["unmodified"], vals["engine"]
    rel = max(abs(e[k] / u[k] - 1) for k in ("KA3", "C1_M10", "C1_Rout"))
    res["KA1"] = dict(vals=vals, max_rel=rel, logged=dict(KA3=1.0067, C1_M10=9.291e7, C1_Rout=228), ok=bool(rel <= 1e-6))
    P(f"KA1 switches off: unmodified KA3 {u['KA3']:.6f}, C1 M(<10 kpc) {u['C1_M10']:.6e}, R_out {u['C1_Rout']:.3f} kpc ({u['C1_steps']} steps); "
      f"engine {e['KA3']:.6f}, {e['C1_M10']:.6e}, {e['C1_Rout']:.3f} ({e['C1_steps']} steps); max rel {rel:.2e} (line 1e-6) -> {'PASS' if res['KA1']['ok'] else 'FAIL'} {tm()}")
    # KA0 (own check, not frozen): the C kernel against the Python branch of `run` on the same input
    k0 = {}
    dl = get_delta(2.0, True, 10.0)["delta_i"]; a_i = 1 / 11; t0 = BGQ.t_of(a_i); tc = BGQ.t_of(1 / 3)
    for arm, f, zend in (("N", None, 0.3), ("L", "canonical", 3.0), ("LB", "alt", 3.0)):
        r0, v0, dm, ie = make_ic(BGQ, a_i, 1e11, dl, MOUT0[arm], 400)
        X = dict(bg=BGQ, kc=30.0, arm=arm, a0k=A0K[f] if f else 1.0, host=(1e11, tc), r0=r0, v0=v0, dm=dm, t0=t0, t1=BGQ.t_of(1 / (1 + zend)), edge=ie)
        tw = time.time(); oc = run_c(X); t_c = time.time() - tw; tw = time.time(); op = run(None, None, None, None, None, None, None, X=X); t_p = time.time() - tw
        rel = float(np.max(np.abs(oc["r"][1:] / op["r"][1:] - 1))); Fc = m_at(oc["r"], oc["m_in"], 105.6); Fp = m_at(op["r"], op["m_in"], 105.6)
        k0[arm] = dict(z_end=zend, steps_c=oc["steps"], steps_py=op["steps"], max_rel_r=rel, M105_c=Fc, M105_py=Fp, seconds_c=t_c, seconds_py=t_p,
                       ok=bool(oc["steps"] == op["steps"] and rel <= 1e-6))
        P(f"KA0 C kernel vs Python branch, arm {arm}, k_c 30, log M_b 11, to z {zend:g}: steps {oc['steps']} / {op['steps']}; max rel r {rel:.2e}; "
          f"M_cold(<105.6 kpc) {Fc!r} / {Fp!r}; {t_c:.1f} s / {t_p:.1f} s -> {'PASS' if k0[arm]['ok'] else 'FAIL'} {tm()}")
    res["KA0"] = dict(rows=k0, ok=bool(all(v["ok"] for v in k0.values())))
    # KA2: EdS dust top-hat, arm N, K 0, all matter cold, no Lambda, no radiation, no host
    bge = Bg(0.65, 1.0, 1.0, 0.0, OL=0.0, name="EdS")
    a_i = 1 / 11; t_i = bge.t_of(a_i); t_ta = bge.t_of(1 / 3) / 2
    th = brentq(lambda th: (th - math.sin(th)) / math.pi - t_i / t_ta, 1e-6, math.pi)
    d_an = 9 * (th - math.sin(th)) ** 2 / (2 * (1 - math.cos(th)) ** 3) - 1
    Mb = 1e11
    # the bisection itself in this background (host of zero mass: edge equation)
    lo, hi = 1e-5, 3.0
    def late(d):
        tt, _ = edge_turn_time(bge, a_i, 0.0, d, 0.0, 2 * t_ta, Ms=R * Mb); return tt is None or tt > t_ta
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if late(mid): lo = mid
        else: hi = mid
        if hi / lo - 1 < 1e-10: break
    d_bis = math.sqrt(lo * hi)
    r0, v0, dm, ie = make_ic(bge, a_i, Mb, d_an, 4.0, 400)
    o = run(None, None, None, None, None, None, None, X=dict(bg=bge, kc=0.0, arm="N", host=(0.0, 0.0), r0=r0, v0=v0, dm=dm,
            t0=t_i, t1=2 * t_ta, edge=ie, stop_edge_turn=True))
    tt = o["edge"]["t_turn"]; rt = o["edge"]["r_turn"]; a_t = bge.a_of(tt)
    dens = (R * Mb / (4 * math.pi / 3 * rt ** 3)) / bge.rho_c(a_t)
    res["KA2"] = dict(delta_analytic=d_an, delta_bisection=d_bis, t_turn_over_target=tt / t_ta, density_over_bg=dens, line=9 * math.pi ** 2 / 16,
                      steps=o["steps"], ok=bool(abs(tt / t_ta - 1) <= 0.01 and abs(dens / (9 * math.pi ** 2 / 16) - 1) <= 0.02))
    P(f"KA2 EdS dust top-hat: delta_i analytic {d_an:.8f}, by bisection {d_bis:.8f}; engine edge turns at {tt / t_ta:.5f} of the target (1 %), "
      f"mean density there {dens:.4f} x background vs 9 pi^2/16 = {9 * math.pi ** 2 / 16:.4f} (2 %); {o['steps']} steps -> {'PASS' if res['KA2']['ok'] else 'FAIL'} {tm()}")
    # KA3: dust test field in the law of the host alone, FLH1's background and conventions, canonical, log M_b 9.4, z 0
    with contextlib.redirect_stdout(io.StringIO()):
        src = open(FLH1P).read(); cut = src.index("# ---------------------------------------------------------------- M0 and M1")
        NS = dict(__file__=FLH1P, __name__="flh1_readonly"); _argv = sys.argv; sys.argv = [FLH1P]
        exec(compile(src[:cut], FLH1P, "exec"), NS); sys.argv = _argv
    fb = NS["Bg"]("canonical"); a0U = NS["A0"]["canonical"] * NS["GYR"] ** 2 / NS["MPC"]; Mb = 10 ** 9.4
    own = {}
    for rl, trr in (("ramp", 1.0), ("once", 0.0)):
        xt = NS["x_bisect"](lambda xx: NS["shell"](fb, xx, Mb, a0U, True, trr, 1.0)[0])
        own[rl] = fb.Od * fb.rho_c0 * 4 * math.pi / 3 * xt ** 3 / Mb
    bgf = Bg(fb.h, fb.Om, fb.Od, fb.Or, OL=fb.OL, name="FLH1 canonical")
    a0k = 9.3603e-11 / S.ACC
    eng = {}
    for rl, trr in (("ramp", 1.0 * GYR_U), ("once", 0.0)):
        a_i = 1 / 11.; t_i = bgf.t_of(a_i); xs = np.geomspace(0.5, 2.0e4, 3000)
        r0, v0, dm, _ = make_ic(bgf, a_i, Mb, 0.0, 0, 0, test_x=xs)
        o = run(None, None, None, None, None, None, None, X=dict(bg=bgf, kc=0.0, arm="T", a0k=a0k, host=(Mb, trr), r0=r0, v0=v0, dm=dm,
                t0=t_i, t1=bgf.t_of(1.0)))
        tj = np.where(o["turned"][1:])[0]; j = int(tj.max()); contiguous = bool(len(tj) == j + 1)
        xa = xs[j]; xb = xs[min(j + 1, len(xs) - 1)]; xt = math.sqrt(xa * xb)
        eng[rl] = dict(Q=bgf.rho_c0 * 4 * math.pi / 3 * xt ** 3 / Mb, Q_lo=bgf.rho_c0 * 4 * math.pi / 3 * xa ** 3 / Mb,
                       Q_hi=bgf.rho_c0 * 4 * math.pi / 3 * xb ** 3 / Mb, contiguous=contiguous, steps=o["steps"])
    ok3 = all(abs(eng[k]["Q"] / own[k] - 1) <= 0.03 for k in own)
    res["KA3"] = dict(flh1_own=own, engine=eng, logged=dict(ramp=308.89, once=354.99), ok=bool(ok3))
    P(f"KA3 dust test field (FLH1 conventions, canonical, log M_b 9.4, z 0): FLH1's own code {own['ramp']:.4f} / {own['once']:.4f} M_b (ramp / once; logged 308.89 / 354.99); "
      f"engine {eng['ramp']['Q']:.4f} / {eng['once']['Q']:.4f} (bracket {eng['ramp']['Q_lo']:.2f}-{eng['ramp']['Q_hi']:.2f}, {eng['once']['Q_lo']:.2f}-{eng['once']['Q_hi']:.2f}; "
      f"contiguous {eng['ramp']['contiguous']}/{eng['once']['contiguous']}); rel {eng['ramp']['Q'] / own['ramp'] - 1:+.4f} / {eng['once']['Q'] / own['once'] - 1:+.4f} (3 %) "
      f"-> {'PASS' if ok3 else 'FAIL'} {tm()}")
    return res


# ------------------------------------------------------------------ hand-offs: G5 and KiDS
def Fc_interp(Fmap):
    """Fmap {logMb: F}; linear in (log M_b, log F), constant outside the hosts."""
    lms = np.array(sorted(Fmap)); lF = np.log10(np.array([max(Fmap[k], 1e-300) for k in lms]))
    def F(M):
        lm = math.log10(M); return float(10 ** np.interp(lm, lms, lF))    # np.interp holds the end values outside
    return F

def g5_class(F, kc, foot):
    K = S.K_of(2 * math.pi / kc * 1e3); a0k = A0K[foot]; rows = []
    for nm, Mb, Ro in S.G5SYS:
        Mt = F(Mb) * R * Mb
        s = S.solve_static(S.expdisc(Mb, Ro), Mt, K, S.r_ta(Mb), a0k)
        rows.append(dict(name=nm, Mb=Mb, Ropt=Ro, F=F(Mb), ratio=S.Mdust_at(s, Ro) / Mb, Rs_kpc=s["Rs"], bound=s["bound"]))
    mx = max(x["ratio"] for x in rows)
    return dict(rows=rows, max_ratio=mx, status="PASS" if all(x["ratio"] <= 0.3 for x in rows) else "FAIL")

KH = None; CTX = {"key": None, "F": None}
def load_khl1():
    global KH
    if KH is None:
        assert os.environ.get("KHL1_CACHE"), "KHL1_CACHE must be set"
        with contextlib.redirect_stdout(io.StringIO()):
            KH = load_module(KHL1P, "khl1_readonly")
        orig = KH.b_profile
        def b_profile(m, mu, f, fcap, kind, X, n_out=6000):
            """KHL1's b_profile with the core's mass M_t = F_c(M) R M (F_c from this lane); everything else unchanged."""
            J, QX, LB = KH.J, KH.QX, KH.LB
            a0 = J.A0[f]; rM = m / (mu / J.Mpc); M = a0 * rM ** 2 / J.G / J.Msun
            a0k = QX.A0K[f]; rMq = math.sqrt(QX.GK * M / a0k)
            meta = dict(m=m, M_b=M, rM_kpc=rMq)
            Mt = CTX["F"](M) * QX.R * M
            s = QX.solve_static(QX.pointmass(M), Mt, QX.K_of(2 * math.pi / mu * 1e3), QX.r_ta(M), a0k)
            meta.update(Rs_kpc=s["Rs"], rta_kpc=QX.r_ta(M), bound=bool(s["bound"]), retained_over_target=s["retained"] / Mt, its=int(s["its"]), err=float(s["err"]))
            rr = s["r"] / rMq; KK = s["Md"] / M; RHO = s["rho"] * rMq ** 3 / M; xs = s["Rs"] / rMq
            lrr = np.log(rr)
            def kap(x):
                x = np.asarray(x, float); lx = np.log(x)
                v = np.interp(lx, lrr, KK); v = np.where(x < rr[0], KK[0] * (x / rr[0]) ** 3, v); return np.where(x > xs, KK[-1], v)
            def dkap(x):
                x = np.asarray(x, float); v = np.interp(np.log(x), lrr, RHO); v = np.where(x > xs, 0.0, v); return 4 * math.pi * x * x * v
            xt = math.sqrt(X * (X + 1))
            def ph(x):
                ms = 1.0 + kap(x); return LB.ell_of(ms, x) - ms
            xg = np.geomspace(LB.XMIN, xt * (1 + 1e-9), 40000); pg = ph(xg); i = int(np.argmax(pg >= X))
            if pg[i] < X: xc = xt
            else: xc = brentq(lambda z: float(ph(np.array([z]))[0]) - X, xg[max(i - 1, 0)], xg[i], xtol=1e-13 * xt, rtol=1e-13)
            xend = max(xc, xs)
            x = np.geomspace(LB.XMIN, xend, n_out)
            extra = [xc] + ([xs * (1 - 1e-6)] if 0 < xs < xend else [])
            x = np.unique(np.concatenate([x, np.array(extra)])); x = x[x <= xend]
            k_ = kap(x); dk = dkap(x); ms = 1.0 + k_
            Sq = np.sqrt(0.25 * ms * ms + ms * x * x)
            inside = x <= xc
            ell = np.where(inside, LB.ell_of(ms, x), ms + X)
            dell = np.where(inside, dk * (0.5 + (0.5 * ms + x * x) / (2 * Sq)) + ms * x / Sq, dk)
            meta.update(x_cap=xc, x_core=xs, x_end=xend, ell_end=float(ell[-1]), kappa_end=float(k_[-1]), F_c=CTX["F"](M))
            return dict(ok=True, x=x, ell=ell, dell=dell, xc=xend), meta, kap
        KH.b_profile = b_profile
        KH.tkey = lambda f, mu, fcap, kind: CTX["key"]
        KH.load_kids()
    return KH

def kids_point(key, F, foot, kc):
    """one KiDS point, KHL1 picture (B) with M_t = F(M) R M; member at the lens epoch mu = 1.3 k_c."""
    K = load_khl1(); CTX["key"] = "RCM1_" + key; CTX["F"] = F
    t = dict(pic="B", f=foot, mu=round(1.3 * kc, 6), fcap=1.0, kind="core", role="rcm1")
    r = K.run_B(t); p = r["readings"]["primary"]
    out = dict(key=key, foot=foot, kc=kc, mu_lens=t["mu"], status=p["status"], status_strict=p.get("status_strict"), k=p.get("k"))
    if "lines" in p:
        g = p["lines"]
        out.update(z_all=g["G-K1 all"]["z"], z_late=g["G-K1 late"]["z"], z_early=g["G-K1 early"]["z"], Rs_model=g["G-K1 all"]["Rs_model"],
                   Rs_data=g["G-K1 all"]["Rs_data"], chi2=g["G-K2 all profile"]["chi2"], z_type=g["G-K3 type difference"]["z"],
                   log10k=p["band"]["log10k"], band=p["band"]["band"], failing=p["failing"])
    else:
        out.update(reason=p.get("reason"))
    out["median_lens"] = r.get("median_lens"); out["own_nodes_off_table"] = r.get("own_nodes_off_table"); out["KA5b"] = r.get("KA5b")
    return out

def kids_task_list(group):
    """KiDS points needed by GROUP: primary 18; unpert / bracket where the threshold rule does not decide."""
    T = []
    if group == "ka4":
        T.append(dict(key="KA4_canonical_kc100", Fmap={lm: 0.76 for lm in LOGMB}, foot="canonical", kc=100.0)); return T
    if group == "primary":
        for kc in MEMBERS:
            for arm in ARMS:
                for f in FOOTS:
                    fa = None if arm == "N" else f; Fm = {}
                    for lm in LOGMB:
                        fn = os.path.join(PARTS, "run_" + run_id(dict(group="primary", arm=arm, foot=fa, kc=kc, logMb=lm)) + ".json")
                        if not os.path.exists(fn): Fm = None; break
                        o = json.load(open(fn))
                        if o.get("ok"): Fm[lm] = o["F_c"]["z0.3"]
                    if Fm: T.append(dict(key=f"primary_{arm}_kc{kc:g}_{f}", Fmap=Fm, foot=f, kc=kc))
    if group == "unpert":
        for kc in MEMBERS:
            for arm in ARMS:
                for f in FOOTS:
                    fa = None if arm == "N" else f; Fm = {}
                    for lm in LOGMB:
                        fn = os.path.join(PARTS, "run_" + run_id(dict(group="unpert", arm=arm, foot=fa, kc=kc, logMb=lm, unpert=True)) + ".json")
                        if os.path.exists(fn):
                            o = json.load(open(fn))
                            if o.get("ok"): Fm[lm] = o["F_c"]["z0.3"]
                    if Fm and not (all(v >= 0.25 for v in Fm.values()) or all(v <= 0.05 for v in Fm.values())):
                        T.append(dict(key=f"unpert_{arm}_kc{kc:g}_{f}", Fmap=Fm, foot=f, kc=kc))
    if group == "bracket":
        for s in group_specs("bracket"):
            fn = os.path.join(PARTS, "run_" + run_id(s) + ".json")
            if os.path.exists(fn):
                o = json.load(open(fn))
                if o.get("ok"):
                    Fv = o["F_c"]["z0.3"]
                    if 0.05 < Fv < 0.25: T.append(dict(key="bracket_" + run_id(s), Fmap={lm: Fv for lm in LOGMB}, foot="canonical", kc=s["kc"]))
                    for lab in ("0.5rc", "2rc"):
                        Fv = o["z0.3"][f"F_{lab}"]
                        if s.get("nfac", 1) == 1 and s.get("zcoll", 2.0) == 2.0 and s.get("ramp", True) and s.get("zi", 10.0) == 10.0:
                            pass
        # r_c halved and doubled, read from the primary median-host runs
        for kc in MEMBERS:
            for arm in ARMS:
                fa = None if arm == "N" else "canonical"
                fn = os.path.join(PARTS, "run_" + run_id(dict(group="primary", arm=arm, foot=fa, kc=kc, logMb=LOGMB_MED)) + ".json")
                if os.path.exists(fn):
                    o = json.load(open(fn))
                    if o.get("ok"):
                        for lab in ("0.5rc", "2rc"):
                            Fv = o["z0.3"][f"F_{lab}"]
                            if 0.05 < Fv < 0.25: T.append(dict(key=f"bracket_rc{lab}_{arm}_kc{kc:g}", Fmap={lm: Fv for lm in LOGMB}, foot="canonical", kc=kc))
    return T

def do_kids(task):
    fn = os.path.join(PARTS, "kids_" + task["key"] + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    t0 = time.time(); o = kids_point(task["key"], Fc_interp(task["Fmap"]), task["foot"], task["kc"])
    o["Fmap"] = {f"{k:g}": v for k, v in task["Fmap"].items()}; o["seconds"] = time.time() - t0
    o["peak_GB_process"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30; o["note"] = NOTE
    save_json(fn, o); return json.load(open(fn))

def short_kids(o):
    if "z_all" not in o: return f"KiDS {o['key']}: {o['status']} ({o.get('reason')})"
    return (f"KiDS {o['key']} (mu {o['mu_lens']:g}): z {o['z_all']:+.3f}/{o['z_late']:+.3f}/{o['z_early']:+.3f}; R_s {o['Rs_model']:.4f} (data {o['Rs_data']:.3f}); "
            f"chi2 {o['chi2']:.3f}; k {o['k']!r}; log10 k {o['log10k']:+.4f}; band {o['band']}; -> {o['status']}")


# ------------------------------------------------------------------ modes
def mode_ka():
    fn = os.path.join(PARTS, "ka.json")
    if os.path.exists(fn): P("ka.json exists"); return
    P(f"RCM1 known answers. {NOTE}")
    res = ka_engine()
    g5 = {}
    for kc in MEMBERS:
        for f in FOOTS:
            g5[f"kc{kc:g}|{f}"] = g5_class(lambda M: 0.76, kc, f)
    ok4 = all(abs(g5[f"kc{kc:g}|canonical"]["max_ratio"] - v) <= 0.002 for kc, v in zip(MEMBERS, (0.132, 0.482, 3.586)))
    res["KA4_G5"] = dict(rows={k: v["max_ratio"] for k, v in g5.items()}, ok=bool(ok4))
    P("KA4 G5 path, F_c 0.76: canonical " + " / ".join(f"{g5[f'kc{kc:g}|canonical']['max_ratio']:.4f}" for kc in MEMBERS)
      + " (0.132 / 0.482 / 3.586, 0.002); alt " + " / ".join(f"{g5[f'kc{kc:g}|alt']['max_ratio']:.4f}" for kc in MEMBERS) + f" -> {'PASS' if ok4 else 'FAIL'}")
    for zc, rp, zi in ((2.0, True, 10.0),):
        d = get_delta(zc, rp, zi)
        P(f"delta_i (z_coll {zc:g}, {'ramp' if rp else 'once'}, z_i {zi:g}): {d['delta_i']:.10g}; target t {d['t_target']:.5f} (z {d['z_target']:.4f}); "
          f"scale-free check (log M_b 10, 12) {d['scale_free_check_rel']}; engine (dust, N 400) turn time rel {d['engine_check_rel']:+.2e} ({d['engine_steps']} steps)")
    res["note"] = NOTE; save_json(fn, res); P(f"done {tm()}")

def mode_ka4kids():
    t = kids_task_list("ka4")[0]; o = do_kids(t); P(short_kids(o)); P(f"done {tm()}")

def mode_work(group, I, Nw):
    if group == "prep":
        for zc, rp, zi in ((2.0, True, 10.0), (0.5, True, 10.0), (1.0, True, 10.0), (3.0, True, 10.0), (2.0, False, 10.0), (2.0, True, 20.0)):
            d = get_delta(zc, rp, zi)
            P(f"delta_i (z_coll {zc:g}, {'ramp' if rp else 'once'}, z_i {zi:g}): {d['delta_i']:.10g}; target z {d['z_target']:.4f}; "
              f"scale-free {d['scale_free_check_rel']}; engine rel {d['engine_check_rel']}")
        return
    L = group_specs(group)
    for i, s in enumerate(L):
        if i % Nw != I: continue
        if STOP["flag"]: P("SIGTERM: stopping between runs"); return
        o = do_spec(s); P(short_run(o) + f" {tm()}")
    P(f"worker done {tm()}")

def mode_kids(group, I, Nw):
    L = kids_task_list(group)
    for i, t in enumerate(L):
        if i % Nw != I: continue
        if STOP["flag"]: P("SIGTERM: stopping between points"); return
        o = do_kids(t); P(short_kids(o) + f" {tm()}")
    P(f"kids worker done ({len(L)} points in group) {tm()}")


# ------------------------------------------------------------------ final assembly and grading (reads part files only, plus G5)
def load_part(name):
    fn = os.path.join(PARTS, name + ".json"); return json.load(open(fn)) if os.path.exists(fn) else None

def kids_class_rule(Fv):
    return "FAIL" if Fv >= 0.25 else ("PASS" if Fv <= 0.05 else None)

def mode_final():
    OUT, OUTM = [], []
    def W(s=""): print(s, flush=True); OUT.append(str(s))
    def WM(s=""): print("[MUT] " + s, flush=True); OUTM.append(str(s))
    RES = dict(lane="RCM1", criteria=CRIT, note=NOTE); MUTR = dict(lane="RCM1 mutations", criteria=CRIT, note=NOTE)
    W(f"RCM1 numbers (criteria {CRIT}). {NOTE}")
    W("Engine: QX10's 1D Lagrangian n = 1 hydro extended (cosmological start, K(a) for constant comoving k_c, point host on a ramp, "
      "three force readings); numerics in rcm1.py's docstring. Cold dark energy; footings never pooled.")
    # ---------------------------------------------------------------- known answers
    KA = load_part("ka"); k4 = load_part("kids_KA4_canonical_kc100"); kao = {}
    if KA:
        kao["KA0 (own)"] = KA["KA0"]["ok"]
        for arm, v in KA["KA0"]["rows"].items():
            W(f"KA0 (own check) C kernel vs Python branch, arm {arm} to z {v['z_end']:g}: steps {v['steps_c']} / {v['steps_py']}, max rel r {v['max_rel_r']:.2e}, "
              f"M_cold(<105.6 kpc) {v['M105_c']!r} / {v['M105_py']!r} -> {'PASS' if v['ok'] else 'FAIL'}")
        kao["KA1"] = KA["KA1"]["ok"]; kao["KA2"] = KA["KA2"]["ok"]; kao["KA3"] = KA["KA3"]["ok"]; kao["KA4_G5"] = KA["KA4_G5"]["ok"]
        u, e = KA["KA1"]["vals"]["unmodified"], KA["KA1"]["vals"]["engine"]
        W(f"KA1 switches off vs unmodified qx10_i2_hydro (same session): KA3 {u['KA3']!r} / {e['KA3']!r}; C1 M(<10 kpc) {u['C1_M10']!r} / {e['C1_M10']!r}; "
          f"R_out {u['C1_Rout']!r} / {e['C1_Rout']!r}; max rel {KA['KA1']['max_rel']:.2e} (1e-6; logged 1.0067, 9.291e7, 228) -> {'PASS' if kao['KA1'] else 'FAIL'}")
        k2 = KA["KA2"]
        W(f"KA2 EdS dust top-hat: turnaround at {k2['t_turn_over_target']!r} of the target (1 %); mean density {k2['density_over_bg']!r} x background vs "
          f"{k2['line']:.4f} (2 %); delta_i analytic {k2['delta_analytic']:.8f}, bisection {k2['delta_bisection']:.8f} -> {'PASS' if kao['KA2'] else 'FAIL'}")
        k3 = KA["KA3"]
        W(f"KA3 dust test field, FLH1 conventions, canonical, log M_b 9.4, z 0: FLH1's own code {k3['flh1_own']['ramp']:.4f} / {k3['flh1_own']['once']:.4f} M_b "
          f"(logged 308.89 / 354.99); engine {k3['engine']['ramp']['Q']:.4f} / {k3['engine']['once']['Q']:.4f} (3 %) -> {'PASS' if kao['KA3'] else 'FAIL'}")
        W("KA4 G5 path at F_c 0.76: canonical " + " / ".join(f"{KA['KA4_G5']['rows'][f'kc{kc:g}|canonical']:.4f}" for kc in MEMBERS) + " (0.132 / 0.482 / 3.586, 0.002) -> "
          + ("PASS" if kao["KA4_G5"] else "FAIL"))
    if k4:
        okk = bool(k4.get("k") is not None and abs(k4["k"] / 0.5054993984466515 - 1) <= 1e-6 and abs(k4["z_all"] - 4.32) <= 0.01
                   and abs(k4["z_late"] + 0.19) <= 0.01 and abs(k4["z_early"] - 4.45) <= 0.01)
        kao["KA4_KiDS"] = okk
        W(f"KA4 KiDS path at F_c 0.76 (member 130, canonical): k {k4['k']!r} (0.5054993984466515, 1e-6); z {k4['z_all']:+.4f} / {k4['z_late']:+.4f} / {k4['z_early']:+.4f} "
          f"(+4.32 / -0.19 / +4.45, 0.01) -> {'PASS' if okk else 'FAIL'}")
    KA_OK = bool(KA and k4 and all(kao.values()))
    RES["known_answers"] = dict(ok=KA_OK, each=kao)
    W(f"known answers all pass: {KA_OK}")
    dl = load_part(delta_key(2.0, True, 10.0))
    if dl:
        W(f"delta_i (primary, z_coll 2, ramp, z_i 10): {dl['delta_i']!r}; edge turnaround target t(z_coll)/2 = {dl['t_target']:.5f} (z {dl['z_target']:.4f}); "
          f"engine check (arm N, K 0, dust, N 400) turn time rel {dl['engine_check_rel']:+.2e}; scale-free check {dl['scale_free_check_rel']}")
    RES["delta_primary"] = dl
    # ---------------------------------------------------------------- mutations
    MS = {s.get("mut") or "base": load_part("run_" + run_id(s)) for s in group_specs("mut")}
    mut_ok = False
    if all(MS.values()) and all(v.get("ok") for v in MS.values()):
        b = MS["base"]["z0.3"]
        F0, F1 = b["F_rc"], MS["M1"]["z0.3"]["F_rc"]; M0 = b["M_rc"]; M2 = MS["M2"]["z0.3"]["M_rc"]; M3 = MS["M3"]["z0.3"]["M_rc"]
        m1 = 1 - F1 / F0; m2 = 1 - M2 / M0; m3 = M3 / M0 - 1
        bites = dict(M1=bool(m1 >= 0.5), M2=bool(m2 >= 0.2), M3=bool(m3 >= 0.2)); mut_ok = all(bites.values())
        MUTR.update(base=MS["base"], M1=MS["M1"], M2=MS["M2"], M3=MS["M3"], fall_M1=m1, fall_M2=m2, rise_M3=m3, bites=bites, all_bite=mut_ok)
        WM(f"RCM1 mutations (criteria {CRIT}), arm N, median host, member 30, z 0.3, inside the unmutated r_c {b['r_c_kpc']:.3f} kpc. {NOTE}")
        WM(f"unmutated: F_c {F0!r}, M_cold(<r_c) {M0!r} Msun; {short_run(MS['base'])}")
        WM(f"M1 K x 1e4: F_c {F1!r}; falls by {m1!r} (line >= 0.5) -> {'BITES' if bites['M1'] else 'DOES NOT BITE'}; {short_run(MS['M1'])}")
        WM(f"M2 supply halved: M_cold(<r_c) {M2!r} Msun; falls by {m2!r} (line >= 0.2) -> {'BITES' if bites['M2'] else 'DOES NOT BITE'}; {short_run(MS['M2'])}")
        WM(f"M3 host and sphere doubled: M_cold(<r_c) {M3!r} Msun; rises by {m3!r} (line >= 0.2) -> {'BITES' if bites['M3'] else 'DOES NOT BITE'}; {short_run(MS['M3'])}")
        WM(f"all bite: {mut_ok}")
    else:
        WM("mutation runs missing or NO RUN: " + ", ".join(k for k, v in MS.items() if not v or not v.get("ok")))
    W(f"mutations all bite: {mut_ok} (rcm1_MUT.out)")
    RES["mutations_all_bite"] = mut_ok
    # ---------------------------------------------------------------- primary grid
    PR = {}; norun = []
    for s in group_specs("primary"):
        o = load_part("run_" + run_id(s)); PR[run_id(s)] = o
        if o is None or not o.get("ok"): norun.append(run_id(s))
    RES["primary_runs"] = PR; RES["primary_no_run"] = norun
    W(""); W("Primary runs (top-hat, delta_i above, z_coll 2, ramp, z_i 10, N 400):")
    for s in group_specs("primary"):
        o = PR[run_id(s)]; W(short_run(o) if o else f"{run_id(s)}: MISSING")
    W(""); W("F_c = M_cold(<r_c)/(R M_b), z 0.3 / z 0 (hosts log M_b 10, 10.5, 11, 11.5, 12):")
    FT = {}
    for kc in MEMBERS:
        for arm in ARMS:
            for f in arm_foots(arm):
                row = []
                for lm in LOGMB:
                    o = PR.get(run_id(dict(group="primary", arm=arm, foot=f, kc=kc, logMb=lm)))
                    row.append((o["F_c"]["z0.3"], o["F_c"]["z0"]) if o and o.get("ok") else (None, None))
                FT[f"{arm}|{f or 'nofoot'}|{kc:g}"] = row
                W(f"  k_c {kc:g} arm {arm} {f or '(no footing)'}: " + "; ".join(("%.4g / %.4g" % x) if x[0] is not None else "NO RUN" for x in row))
    RES["F_table"] = FT
    # ---------------------------------------------------------------- hand-offs (primary)
    W(""); W("Hand-offs, primary: KiDS (KHL1 picture (B), M_t = F_c(M; z 0.3) R M) and G5 (QX10's six systems, M_t = F_c(M_b; z 0) R M_b):")
    CL = {}
    for kc in MEMBERS:
        for arm in ARMS:
            for f in FOOTS:
                fa = None if arm == "N" else f
                Fm3 = {}; Fm0 = {}
                for lm in LOGMB:
                    o = PR.get(run_id(dict(group="primary", arm=arm, foot=fa, kc=kc, logMb=lm)))
                    if o and o.get("ok"): Fm3[lm] = o["F_c"]["z0.3"]; Fm0[lm] = o["F_c"]["z0"]
                kp = load_part(f"kids_primary_{arm}_kc{kc:g}_{f}")
                g5 = g5_class(Fc_interp(Fm0), kc, f) if Fm0 else None
                kcls = kp["status"] if kp else None
                CL[f"{arm}|{kc:g}|{f}"] = dict(kids=kp, kids_class=kcls, g5=g5, g5_class=g5["status"] if g5 else None)
                W(("  " + short_kids(kp)) if kp else f"  KiDS primary_{arm}_kc{kc:g}_{f}: MISSING")
                if g5: W(f"  G5 {arm} k_c {kc:g} {f}: " + ", ".join(f"{x['name']} {x['ratio']:.4g} (F {x['F']:.4g})" for x in g5["rows"]) + f" -> max {g5['max_ratio']:.4g}: {g5['status']}")
    PASS = {}
    W(""); W("A member passes in an arm iff KiDS and G5 PASS on both footings:")
    for kc in MEMBERS:
        for arm in ARMS:
            ok = all(CL[f"{arm}|{kc:g}|{f}"]["kids_class"] == "PASS" and CL[f"{arm}|{kc:g}|{f}"]["g5_class"] == "PASS" for f in FOOTS)
            PASS[f"{kc:g}|{arm}"] = bool(ok)
            W(f"  member {kc:g} arm {arm}: KiDS " + " / ".join(str(CL[f'{arm}|{kc:g}|{f}']['kids_class']) for f in FOOTS)
              + "; G5 " + " / ".join(str(CL[f'{arm}|{kc:g}|{f}']['g5_class']) for f in FOOTS) + f" (canonical / alt) -> {'PASSES' if ok else 'does not pass'}")
    RES["classes"] = CL; RES["member_passes"] = PASS
    # ---------------------------------------------------------------- resolution (shell count doubled, median host, canonical)
    W(""); W("Resolution (median host, canonical, N 800 vs 400; line 10 per cent on F_c at z 0.3 and z 0):")
    unconv = []; RESO = {}
    for kc in MEMBERS:
        for arm in ARMS:
            fa = None if arm == "N" else "canonical"
            a_ = PR.get(run_id(dict(group="primary", arm=arm, foot=fa, kc=kc, logMb=LOGMB_MED)))
            b_ = load_part("run_" + run_id(dict(group="bracket", arm=arm, foot=fa, kc=kc, logMb=LOGMB_MED, nfac=2)))
            if a_ and b_ and a_.get("ok") and b_.get("ok"):
                d = {z: b_["F_c"][z] / a_["F_c"][z] - 1 for z in ("z0.3", "z0")}; RESO[f"{kc:g}|{arm}"] = d
                bad = any(abs(x) > 0.10 for x in d.values())
                if bad: unconv.append(f"{kc:g}|{arm}")
                W(f"  member {kc:g} arm {arm}: F_c 400 -> 800: z0.3 {a_['F_c']['z0.3']!r} -> {b_['F_c']['z0.3']!r} ({d['z0.3']:+.4f}); z0 {a_['F_c']['z0']!r} -> {b_['F_c']['z0']!r} ({d['z0']:+.4f})"
                  + (" MOVES > 10 %" if bad else ""))
            else:
                W(f"  member {kc:g} arm {arm}: missing"); unconv.append(f"{kc:g}|{arm} missing")
    RES["resolution"] = dict(rel=RESO, over_10pc=unconv)
    UNCONVERGED = False
    if unconv:
        P2 = {run_id(s): load_part("run_" + run_id(s)) for s in group_specs("primary2")}
        moved = [u for u in unconv if not u.endswith("missing")]; miss = [u for u in unconv if u.endswith("missing")]
        if moved: W("  doubling moved F_c by more than 10 per cent (" + ", ".join(moved) + "): the primary grid at N 800 is " + ("present" if all(P2.values()) else "NOT present (rerun required)"))
        if miss: W("  resolution test missing (" + ", ".join(miss) + "): counted as UNCONVERGED (strict reading)")
        UNCONVERGED = True   # resolved below only if the N 800 grid and its re-test exist
    # ---------------------------------------------------------------- unperturbed rows (no word)
    W(""); W("Unperturbed rows (delta_i = 0; no word):")
    UR = {}
    for s in group_specs("unpert"):
        o = load_part("run_" + run_id(s)); UR[run_id(s)] = o
        W(short_run(o) if o else f"{run_id(s)}: MISSING")
    UC = {}
    for kc in MEMBERS:
        for arm in ARMS:
            for f in FOOTS:
                fa = None if arm == "N" else f; Fm3 = {}; Fm0 = {}
                for lm in LOGMB:
                    o = UR.get(run_id(dict(group="unpert", arm=arm, foot=fa, kc=kc, logMb=lm, unpert=True)))
                    if o and o.get("ok"): Fm3[lm] = o["F_c"]["z0.3"]; Fm0[lm] = o["F_c"]["z0"]
                if not Fm3: UC[f"{arm}|{kc:g}|{f}"] = None; continue
                if all(v >= 0.25 for v in Fm3.values()): kc_ = "FAIL"; src = "rule (all hosts F_c >= 0.25)"
                elif all(v <= 0.05 for v in Fm3.values()): kc_ = "PASS"; src = "rule (all hosts F_c <= 0.05)"
                else:
                    kp = load_part(f"kids_unpert_{arm}_kc{kc:g}_{f}"); kc_ = kp["status"] if kp else None; src = short_kids(kp) if kp else "KiDS point MISSING"
                g5 = g5_class(Fc_interp(Fm0), kc, f)
                UC[f"{arm}|{kc:g}|{f}"] = dict(F_z03=Fm3, F_z0=Fm0, kids_class=kc_, kids_source=src, g5_max=g5["max_ratio"], g5_class=g5["status"])
                W(f"  unpert k_c {kc:g} arm {arm} {f}: F_c z0.3 " + ", ".join(f"{v:.4g}" for v in Fm3.values()) + "; z0 " + ", ".join(f"{v:.4g}" for v in Fm0.values())
                  + f"; KiDS {kc_} [{src}]; G5 max {g5['max_ratio']:.4g} {g5['status']}")
    RES["unperturbed"] = dict(runs=UR, classes=UC)
    # ---------------------------------------------------------------- brackets (median host, canonical)
    W(""); W("Brackets (median host, canonical; KiDS class from KHL1's rows: F_c(z 0.3) >= 0.25 FAIL, <= 0.05 PASS, between a KiDS point):")
    BR = {}; fragile = []; br_missing = []
    def bclass(Fv, key):
        c = kids_class_rule(Fv)
        if c: return c, "rule"
        kp = load_part("kids_" + key); return (kp["status"] if kp else None), (short_kids(kp) if kp else "KiDS point MISSING")
    for s in group_specs("bracket"):
        o = load_part("run_" + run_id(s)); lab = run_id(s)
        if not o or not o.get("ok"):
            br_missing.append(lab); W(f"  {lab}: " + ("NO RUN" if o else "NOT RUN")); continue
        c, src = bclass(o["F_c"]["z0.3"], "bracket_" + lab)
        prim = CL[f"{s['arm']}|{s['kc']:g}|canonical"]["kids_class"]
        BR[lab] = dict(F_z03=o["F_c"]["z0.3"], F_z0=o["F_c"]["z0"], kids_class=c, source=src, primary_class=prim, changes=bool(c != prim))
        if c != prim: fragile.append(lab)
        W(f"  {short_run(o)}; KiDS {c} [{src}] vs primary {prim}" + (" CHANGES" if c != prim else ""))
    for kc in MEMBERS:
        for arm in ARMS:
            fa = None if arm == "N" else "canonical"
            o = PR.get(run_id(dict(group="primary", arm=arm, foot=fa, kc=kc, logMb=LOGMB_MED)))
            if not o or not o.get("ok"): continue
            for lab in ("0.5rc", "2rc"):
                Fv = o["z0.3"][f"F_{lab}"]; c, src = bclass(Fv, f"bracket_rc{lab}_{arm}_kc{kc:g}")
                prim = CL[f"{arm}|{kc:g}|canonical"]["kids_class"]; key = f"r_c x {0.5 if lab == '0.5rc' else 2} {arm} kc{kc:g}"
                BR[key] = dict(F_z03=Fv, kids_class=c, source=src, primary_class=prim, changes=bool(c != prim))
                if c != prim: fragile.append(key)
                W(f"  {key}: F_c(z 0.3) {Fv!r}; KiDS {c} [{src}] vs primary {prim}" + (" CHANGES" if c != prim else ""))
    RES["brackets"] = dict(rows=BR, changes=fragile, missing=br_missing)
    # ---------------------------------------------------------------- word
    n_prim = len(group_specs("primary"))
    if not KA_OK or not mut_ok: word = "NOT EVALUABLE"
    elif len(norun) > n_prim / 3: word = "NOT EVALUABLE"
    else:
        any_all = any(all(PASS[f"{kc:g}|{arm}"] for arm in ARMS) for kc in MEMBERS)
        any_one = any(PASS.values())
        word = ("A MEMBER SURVIVES IN EVERY FORCE READING (a hit awaiting re-check, not a pass)" if any_all else
                "RETENTION DEPENDS ON THE FORCE READING" if any_one else "RETAINED MASS EXCLUDES THE MEMBERS")
    suf = []
    if word != "NOT EVALUABLE":
        if fragile: suf.append("FRAGILE")
        if UNCONVERGED: suf.append("UNCONVERGED")
        if norun: suf.append("INCOMPLETE")
        if br_missing: suf.append("BRACKETS INCOMPLETE")
    RES["word"] = word; RES["suffixes"] = suf
    why = []
    if not KA_OK: why.append("known answer failed: " + ", ".join(k for k, v in kao.items() if not v))
    if not mut_ok: why.append("a mutation did not bite")
    W(""); W(f"LANE WORD: {word}" + (" " + ", ".join(suf) if suf else "") + (f" ({'; '.join(why)})" if why else ""))
    RES["seconds_final"] = time.time() - T0
    save_json(os.path.join(HERE, "rcm1.json"), RES); open(os.path.join(HERE, "rcm1.out"), "w").write("\n".join(OUT) + "\n")
    save_json(os.path.join(HERE, "rcm1_MUT.json"), MUTR); open(os.path.join(HERE, "rcm1_MUT.out"), "w").write("\n".join(OUTM) + "\n")

if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: print(__doc__); sys.exit(0)
    if a[0] == "--ka": mode_ka()
    elif a[0] == "--ka4kids": mode_ka4kids()
    elif a[0] == "--time":
        s = dict(group="time", arm=a[1] if len(a) > 1 else "N", foot=None if (len(a) < 3 or a[2] == "none") else a[2], kc=float(a[3]) if len(a) > 3 else 30.0, logMb=float(a[4]) if len(a) > 4 else 11.0)
        o = lane_run(s); P(short_run(o) + f" {tm()}")
    elif a[0] == "--work": mode_work(a[1], int(a[2]) if len(a) > 2 else 0, int(a[3]) if len(a) > 3 else 1)
    elif a[0] == "--kids": mode_kids(a[1], int(a[2]), int(a[3]))
    elif a[0] == "--final": mode_final()
