#!/usr/bin/env python3
"""BL2D2 copy of BL2D1's bl2d1.py (unchanged except: the angular hourglass viscosity of BL2D2 FROZEN_CRITERIA.md
section 3, coefficient C_s given on the command line (0 = off, the twin TB); outputs in this folder).
Usage: python3 -I -B bl2d2.py job KIND ROW GEOM N CS   (CS = 0 writes parts_TB_KIND.jsonl, else parts_KIND.jsonl)

BL2D1: axisymmetric (r, theta) Lagrangian crossing ladder for the PN charge-velocity system with the
transverse stiffness switch, on a NON-SPHERICAL switch surface r = 1 + eps P_l(cos theta), l = 1, 2.
Criteria: FROZEN_CRITERIA.md (committed alone before this script). BL3's scheme (bl3.py) generalised to a
logically rectangular 2-D label mesh (a, alpha); at eps = 0 it reduces to BL3's d = 3 scheme in exact arithmetic.

Run from repo root, one job per process:
  python3 -I -B closure_2026_12_04/BL2D1_blend_nonspherical_switch_crossing/bl2d1.py job KIND ROW GEOM N
      KIND = D (stop at t_meas) or E (events, to T0 or t_max)
  python3 -I -B .../bl2d1.py grade
Each job appends one JSON line to parts_D.jsonl / parts_E.jsonl. Long E jobs checkpoint to work/ every
CKPT_S seconds and on SIGTERM, and stop after WALL_S seconds (exit 3, resume by rerunning the same job).
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, sys, time, signal
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
FORM = json.load(open(os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay",
                                   "form.json")))
q, tl = sp.Symbol("q"), sp.Symbol("t")
FP = []; acc_ = sp.Integer(0)
for lo, hi, e in [(sp.Rational(a), sp.Rational(b), sp.sympify(c, locals={"q": q})) for a, b, c in FORM["pieces"]]:
    anti = sp.integrate(e, (q, lo, q)) + acc_
    cf = [float(c) for c in sp.Poly(sp.expand(anti.subs(q, tl + lo)), tl).all_coeffs()]
    FP.append((float(lo), float(hi), cf)); acc_ = sp.expand(anti.subs(q, hi))
assert acc_ == 1


def fprime(qv):  # identical to bl3.py
    qv = np.asarray(qv, float); out = np.where(qv >= 1.0, qv, 0.0)
    for lo, hi, cf in FP:
        m = (qv > lo) & (qv <= hi) if lo > 0 else (qv > 0) & (qv <= hi)
        out = np.where(m, np.polyval(cf, np.clip(qv, lo, hi) - lo), out)
    return out


def hfun(kind, b):
    if kind == "form": return lambda P: b * fprime(np.asarray(P) / b)
    if kind == "twin": return lambda P: b * fprime(np.asarray(P) / b) + np.asarray(P) ** 4  # planted: order lowered to m = 5
    if kind == "n3": return lambda P: P ** 2
    if kind == "m4": return lambda P: P ** 3
    if kind == "m5": return lambda P: P ** 4
    if kind == "m6": return lambda P: P ** 5
    if kind == "v3s": return lambda P: P
    raise ValueError(kind)


Pi0f = lambda x: np.tanh(2.5 * x) + 0.1 * np.sin(2 * x)  # x = a - 1 (BL3's v3s data)
v0f = lambda x: 0.1 * np.cos(1.3 * x) + 0.05

ROWS = {"form_b0.4": ("form", 0.4), "form_b0.8": ("form", 0.8), "twin_b0.8": ("twin", 0.8),
        "m4": ("m4", 0.0), "m5": ("m5", 0.0), "m6": ("m6", 0.0), "n3": ("n3", 0.0), "v3smax": ("v3s", 0.0)}
GEOMS = {"sph": (0.0, 0), "l1": (0.1, 1), "l2": (0.1, 2)}
NTH = {800: 32, 1600: 64, 3200: 128, 6400: 256, 12800: 256}
LADDER_D = (800, 1600, 3200, 6400, 12800)
LADDER_E = (800, 1600, 3200)
DOM_D = (0.5, 1.5)
DOM_E = (0.5, 2.5)
T_MEAS, T_MAX_E = 0.01, 0.5
CKPT_S, WALL_S = 120.0, 780.0


def Pl(l, x):
    return {0: np.ones_like(x), 1: x, 2: 0.5 * (3 * x * x - 1)}[l]


def dPl(l, th):  # d/dtheta P_l(cos theta)
    return {0: 0 * th, 1: -np.sin(th), 2: -3 * np.cos(th) * np.sin(th)}[l]


def moment(R, Z):
    """signed int rho dA of each quad (i,j)->(i+1,j)->(i+1,j+1)->(i,j+1) (2 pi dropped)."""
    P = [(R[:-1, :-1], Z[:-1, :-1]), (R[1:, :-1], Z[1:, :-1]), (R[1:, 1:], Z[1:, 1:]), (R[:-1, 1:], Z[:-1, 1:])]
    s = 0.0
    for k in range(4):
        (r1, z1), (r2, z2) = P[k], P[(k + 1) % 4]
        s = s + (r1 + r2) * (r1 * z2 - r2 * z1)
    return -s / 6.0  # the label order (a out, alpha from +z toward +rho) is clockwise in (rho, z): flip to positive (D2)


class Sim:
    def __init__(self, row, geom, N, dom, Cs=0.0):
        kind, b = ROWS[row]; eps, l = GEOMS[geom]
        self.Cs = float(Cs)
        self.hprime = hfun(kind, b)
        an_full = np.linspace(0.25, 3.25, N + 1); da = an_full[1] - an_full[0]
        sel = (an_full >= dom[0] - 1e-9) & (an_full <= dom[1] + 1e-9)
        an = an_full[sel]; self.an, self.da = an, da
        self.i0 = int(np.argmin(np.abs(an - 1.0))); assert abs(an[self.i0] - 1.0) < 1e-12
        Nth = NTH[N]; al = np.linspace(0.0, np.pi, Nth + 1); self.al, self.dal = al, al[1] - al[0]
        self.eps, self.l = eps, l
        r0 = an[:, None] + eps * Pl(l, np.cos(al))[None, :]
        R = r0 * np.sin(al)[None, :]; Z = r0 * np.cos(al)[None, :]
        R[:, 0] = 0.0; R[:, -1] = 0.0
        self.vol0 = moment(R, Z)
        am = 0.5 * (an[1:] + an[:-1]); self.am = am
        P0 = Pi0f(am - 1.0)
        self.on = (P0 > 0)[:, None] & np.ones((1, Nth), bool)
        self.m = P0[:, None] * self.vol0
        self.near = (np.abs(am - 1.0) < 0.5)
        V0 = v0f(an - 1.0)[:, None]
        self.X = np.stack([R, Z]); self.V = np.stack([V0 * np.sin(al)[None, :], V0 * np.cos(al)[None, :]])
        self.X[0, :, 0] = self.X[0, :, -1] = 0.0; self.V[0, :, 0] = self.V[0, :, -1] = 0.0
        self.dt = 0.1 * da

    def stab(self, X, V, a):
        """BL2D2 angular hourglass viscosity: nu (L u_r e_r + L u_t e_alpha), each node in its own frame, second
        differences in alpha at fixed label a (mirror ghosts: u_r even, u_t odd), nu = min(C_s sqrt(|a| / dr), 0.6 / dt).
        Identically zero when every node of a ring has the same u_r and u_t = 0 (spherical data)."""
        out = np.zeros_like(X)
        if self.Cs == 0.0: return out
        R, Z = X; rn = np.hypot(R, Z); eR, eZ = R / rn, Z / rn           # e_r; e_alpha = (eZ, -eR)
        ur = V[0] * eR + V[1] * eZ; ut = V[0] * eZ - V[1] * eR
        urg = np.concatenate([ur[:, 1:2], ur, ur[:, -2:-1]], axis=1)
        utg = np.concatenate([-ut[:, 1:2], ut, -ut[:, -2:-1]], axis=1)
        Lur = urg[:, 2:] - 2 * ur + urg[:, :-2]; Lut = utg[:, 2:] - 2 * ut + utg[:, :-2]
        dr = 0.5 * np.hypot(R[2:] - R[:-2], Z[2:] - Z[:-2])
        nu = np.minimum(self.Cs * np.sqrt(np.hypot(a[0, 1:-1], a[1, 1:-1]) / dr), 0.6 / self.dt)
        out[0, 1:-1] = nu * (Lur[1:-1] * eR[1:-1] + Lut[1:-1] * eZ[1:-1])
        out[1, 1:-1] = nu * (Lur[1:-1] * eZ[1:-1] - Lut[1:-1] * eR[1:-1])
        out[0, :, 0] = out[0, :, -1] = 0.0
        return out

    def acc_total(self, X, V):
        a = self.acc(X)
        return a + self.stab(X, V, a)

    def acc(self, X):
        R, Z = X
        vol = moment(R, Z)
        Pc = np.where(self.on, self.m / np.where(vol > 0, vol, np.inf), 0.0)
        h = np.where(self.on, self.hprime(np.maximum(Pc, 0.0)), 0.0)
        hp = np.concatenate([h[:, :1], h, h[:, -1:]], axis=1)          # mirror cells across the axis
        ha = 0.5 * ((hp[1:, :-1] - hp[:-1, :-1]) + (hp[1:, 1:] - hp[:-1, 1:])) / self.da   # nodes i = 1..Ni-1
        hb = 0.5 * ((hp[:-1, 1:] - hp[:-1, :-1]) + (hp[1:, 1:] - hp[1:, :-1])) / self.dal
        Ra = (R[2:] - R[:-2]) / (2 * self.da); Za = (Z[2:] - Z[:-2]) / (2 * self.da)
        Rg = np.concatenate([-R[:, 1:2], R, -R[:, -2:-1]], axis=1)    # mirror ghost nodes
        Zg = np.concatenate([Z[:, 1:2], Z, Z[:, -2:-1]], axis=1)
        Rb = (Rg[1:-1, 2:] - Rg[1:-1, :-2]) / (2 * self.dal); Zb = (Zg[1:-1, 2:] - Zg[1:-1, :-2]) / (2 * self.dal)
        det = Ra * Zb - Rb * Za
        a = np.zeros_like(X)
        a[0, 1:-1] = -(Zb * ha - Za * hb) / det
        a[1, 1:-1] = -(-Rb * ha + Ra * hb) / det
        a[0, :, 0] = a[0, :, -1] = 0.0
        return a

    def stats(self):
        """per-ray jump statistics at the switch node i0 (BL3's stencils), in the local normal frame."""
        X, V, i0 = self.X, self.V, self.i0
        Rg = np.concatenate([-X[0, :, 1:2], X[0], -X[0, :, -2:-1]], axis=1)
        Zg = np.concatenate([X[1, :, 1:2], X[1], X[1, :, -2:-1]], axis=1)
        tR = Rg[i0, 2:] - Rg[i0, :-2]; tZ = Zg[i0, 2:] - Zg[i0, :-2]; tn = np.hypot(tR, tZ)
        tR, tZ = tR / tn, tZ / tn
        nR, nZ = tZ, -tR
        sgn = np.sign((X[0, i0 + 1] - X[0, i0]) * nR + (X[1, i0 + 1] - X[1, i0]) * nZ)
        nR, nZ = nR * sgn, nZ * sgn
        out = {k: [] for k in ("D", "D2", "D3", "D4", "Dt", "D2t")}
        for j in range(X.shape[2]):
            s = (X[0, :, j] - X[0, i0, j]) * nR[j] + (X[1, :, j] - X[1, i0, j]) * nZ[j]
            un = V[0, :, j] * nR[j] + V[1, :, j] * nZ[j]
            ut = V[0, :, j] * tR[j] + V[1, :, j] * tZ[j]

            def jump(u, k, w):
                Rr, Ll = slice(i0, i0 + w + 1), slice(i0 - w, i0 + 1)
                return float(np.polyfit(s[Rr], u[Rr], k)[0] - np.polyfit(s[Ll], u[Ll], k)[0])
            out["D"].append(jump(un, 1, 4)); out["D2"].append(2 * jump(un, 2, 8))
            out["D3"].append(6 * jump(un, 3, 12)); out["D4"].append(24 * jump(un, 4, 16))
            out["Dt"].append(jump(ut, 1, 4)); out["D2t"].append(2 * jump(ut, 2, 8))
        return out

    def J(self):
        return moment(self.X[0], self.X[1]) / self.vol0

    def tangle(self):
        """min over corner triangles of signed area / initial (report only)."""
        R, Z = self.X
        c = (R[1:, :-1] - R[:-1, :-1]) * (Z[:-1, 1:] - Z[:-1, :-1]) - (Z[1:, :-1] - Z[:-1, :-1]) * (R[:-1, 1:] - R[:-1, :-1])
        return c


def run_job(kind, row, geom, N, Cs):
    tag = f"{kind}_{row}_{geom}_{N}_Cs{Cs:g}"
    dom = DOM_D if kind == "D" else DOM_E
    S = Sim(row, geom, N, dom, Cs)
    t_max = T_MEAS if kind == "D" else T_MAX_E
    dt = 0.1 * S.da; nmeas = int(round(T_MEAS / dt)); dt_m = T_MEAS / nmeas
    ck = os.path.join(WORK, f"ckpt_{tag}.npz")
    tcur, step, st, T0, Th, Tt, locs = 0.0, 0, None, None, None, None, {}
    tang0 = S.tangle(); near = S.near
    if os.path.exists(ck):
        z = np.load(ck, allow_pickle=True); S.X, S.V = z["X"], z["V"]; meta = json.loads(str(z["meta"]))
        tcur, step, st, T0, Th, Tt, locs = meta["t"], meta["step"], meta["st"], meta["T0"], meta["Th"], meta["Tt"], meta["locs"]
    t_start = time.time(); t_ck = t_start
    stop = {"flag": False}
    signal.signal(signal.SIGTERM, lambda s, f: stop.__setitem__("flag", True))

    def save():
        np.savez(ck, X=S.X, V=S.V, meta=json.dumps(dict(t=tcur, step=step, st=st, T0=T0, Th=Th, Tt=Tt, locs=locs)))
    while tcur < t_max - 1e-14:
        hs = dt_m if step < nmeas else dt
        X, V = S.X, S.V
        k1x, k1v = V, S.acc_total(X, V)
        k2x = V + 0.5 * hs * k1v; k2v = S.acc_total(X + 0.5 * hs * k1x, k2x)
        k3x = V + 0.5 * hs * k2v; k3v = S.acc_total(X + 0.5 * hs * k2x, k3x)
        k4x = V + hs * k3v; k4v = S.acc_total(X + hs * k3x, k4x)
        S.X = X + hs / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); S.V = V + hs / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        del k1x, k1v, k2x, k2v, k3x, k3v, k4x, k4v
        tcur += hs; step += 1
        if step == nmeas:
            st = S.stats()
            if kind == "D": break
        Jn = S.J()[near]
        if Th is None and np.any(Jn <= 0.5):
            Th = tcur; idx = np.unravel_index(np.argmin(Jn), Jn.shape); locs["half"] = [float(S.am[near][idx[0]]), int(idx[1])]
        if T0 is None and np.any(Jn <= 0.0):
            T0 = tcur; idx = np.unravel_index(np.argmin(Jn), Jn.shape); locs["zero"] = [float(S.am[near][idx[0]]), int(idx[1])]
        if Tt is None and np.any((S.tangle() / tang0)[near] <= 0.0): Tt = tcur
        if T0 is not None and st is not None: break
        now = time.time()
        if stop["flag"] or now - t_start > WALL_S:
            save(); print(f"{tag}: checkpoint at t={tcur:.5f} step {step}; rerun to resume", flush=True); sys.exit(3)
        if now - t_ck > CKPT_S: save(); t_ck = now
    rec = dict(kind=kind, row=row, geom=geom, N=N, Nth=NTH[N], Cs=Cs, t_end=tcur, steps=step, T0=T0, Th=Th, T_tangle=Tt,
               locs=locs, stats=st, wall_s=round(time.time() - t_start, 1))
    with open(os.path.join(HERE, f"parts_{kind}.jsonl" if Cs > 0 else f"parts_TB_{kind}.jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    if os.path.exists(ck): os.remove(ck)
    print(f"{tag}: done wall {rec['wall_s']} s T0 {T0} Th {Th}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "job":
        run_job(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), float(sys.argv[6]))
    elif sys.argv[1] == "bench":  # timing of acc() on initial data only; no evolution, no statistic
        N = int(sys.argv[2]); dom = DOM_D if sys.argv[3] == "D" else DOM_E
        S = Sim("form_b0.4", "l2", N, dom); t = time.time()
        for _ in range(5): S.acc(S.X)
        print(N, NTH[N], S.X.shape, "s per acc", (time.time() - t) / 5)
