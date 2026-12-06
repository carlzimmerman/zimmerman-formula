#!/usr/bin/env python3
"""SHR1 detectors (FROZEN_CRITERIA.md sections 2 and 3). Written for this lane; post hoc in design.
- shocks_x: SHK1's cluster finder (copied rule: d6 >= 0.005 and d6 >= 0.75 d12) to LOCATE shocks; the strength is then
  read by one-sided linear extrapolation of v and Pi from windows outside the shock layer to the fitted position.
- dPi_rel: (Pi_in - Pi_out) / (Pi_in + Pi_out), the replacement of SHK1's Pi ratio (finite at a vacuum side).
- conv: the frozen ladder convergence rule for a scalar.
- burgers_exact: exact inviscid Burgers shock for u0 = U + A sin(2 pi x) (known answer KA-S1).
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import numpy as np
from scipy.optimize import brentq

THETA, MARGIN, KCAP, LWIN, MINW, DEG = 0.003, 2, 6, 8, 4, 2
# shock layer: from the steepest face, cells are added on each side while the cell-to-cell |dv| exceeds THETA x the
# steepest face's |dv| (at most KCAP cells); MARGIN more cells are skipped; the fit window is the next LWIN cells, fitted by a
# polynomial of degree DEG (least squares) evaluated at the shock position; at least MINW charged cells are needed.


def clusters(r, v, lo, hi):
    n = len(v)
    if n < 20: return []
    d6 = np.zeros(n); d12 = np.zeros(n)
    d6[3:-3] = v[:-6] - v[6:]; d12[6:-6] = v[:-12] - v[12:]
    sh = (d6 >= 0.005) & (d6 >= 0.75 * d12) & (r >= lo) & (r <= hi)
    sh[:6] = False; sh[-6:] = False
    idx = np.where(sh)[0]
    if len(idx) == 0: return []
    groups, cur = [], [idx[0]]
    for k in idx[1:]:
        if k - cur[-1] <= 3: cur.append(k)
        else: groups.append(cur); cur = [k]
    groups.append(cur)
    return [(np.array(g), d6, d12) for g in groups]


def _fit(r, y, sel, r0):
    if len(sel) < MINW: return None
    c = np.polyfit(r[sel] - r0, y[sel], DEG)
    return float(c[-1])


def layer(v, jf, theta=THETA, cap=KCAP):
    """number of cells of the shock layer on the inner side (k_in) and the outer side (k_out) of face jf|jf+1."""
    n = len(v); dmax = abs(v[jf] - v[jf + 1])
    k_in = 0
    while k_in < cap and jf - k_in - 1 >= 0 and abs(v[jf - k_in] - v[jf - k_in - 1]) > theta * dmax: k_in += 1
    k_out = 0
    while k_out < cap and jf + k_out + 2 < n and abs(v[jf + 1 + k_out + 1] - v[jf + 1 + k_out]) > theta * dmax: k_out += 1
    return k_in, k_out


def shocks_x(r, v, Pi, lo, hi, L=LWIN, charged=None, mode="x"):
    """Every shock in [lo, hi]: position r (d6-weighted centroid), steepest face, one-sided extrapolated states and
    strength dv = v_in - v_out (in = smaller r). mode 'x' (frozen detector), 'x0' (mutation twin: no exclusion,
    kex = 0, and no extrapolation: window means), 'd12' (SHK1's detector strength, for continuity)."""
    n = len(v)
    if charged is None: charged = Pi > 1e-6 * max(float(Pi.max()), 1e-300)
    out = []
    for g, d6, d12 in clusters(r, v, lo, hi):
        w = d6[g]
        pos = float(np.sum(w * r[g]) / np.sum(w))
        a, b = int(g[0]), int(g[-1])
        jf = a + int(np.argmax(v[a:b + 1] - v[a + 1:b + 2]))          # face between jf and jf + 1
        rec = dict(r=pos, r_face=float(0.5 * (r[jf] + r[jf + 1])), d12=float(np.max(d12[g])), ncell=int(len(g)))
        if mode == "x0":
            ki, ko = -1, -1          # mutation twin: no layer excluded, window starts at the steepest face
        else:
            ki, ko = layer(v, jf); ki += MARGIN; ko += MARGIN
        iin = np.arange(jf - ki - L, jf - ki); iout = np.arange(jf + 2 + ko, jf + 2 + ko + L)
        iin = iin[(iin >= 0) & (iin < n)]; iout = iout[(iout >= 0) & (iout < n)]
        # stay on the charged side and inside the contiguous charged region of this shock
        iin = iin[charged[iin]]; iout = iout[charged[iout]]
        if mode == "x0":
            vin = float(np.mean(v[iin])) if len(iin) >= MINW else None
            vout = float(np.mean(v[iout])) if len(iout) >= MINW else None
            pin = float(np.mean(Pi[iin])) if len(iin) >= MINW else None
            pout = float(np.mean(Pi[iout])) if len(iout) >= MINW else None
        else:
            vin, vout = _fit(r, v, iin, pos), _fit(r, v, iout, pos)
            pin, pout = _fit(r, Pi, iin, pos), _fit(r, Pi, iout, pos)
        rec.update(v_in=vin, v_out=vout, Pi_in=pin, Pi_out=pout, n_in=int(len(iin)), n_out=int(len(iout)), k_in=int(ki), k_out=int(ko))
        if vin is not None and vout is not None:
            rec["dv"] = vin - vout
        else:
            rec["dv"] = None
        if pin is not None and pout is not None:
            pin_, pout_ = max(pin, 0.0), max(pout, 0.0)
            rec["dPi_rel"] = (pin_ - pout_) / (pin_ + pout_) if pin_ + pout_ > 0 else None
        else:
            rec["dPi_rel"] = None
        out.append(rec)
    return out


def lead(sh, key="dv"):
    c = [x for x in sh if x.get(key) is not None]
    return max(c, key=lambda x: x[key]) if c else None


# ---------------------------------------------------------------- the frozen ladder rule (FROZEN_CRITERIA section 3)
PMIN = 0.75


def conv(Q, tol, rel, pmin=PMIN):
    """Q: values on the ladder, coarse -> fine (at least 3). The last three decide.
    CONVERGES iff (a) all three exist, and either
      (b) d23 <= tol/10 (settled to well inside the tolerance), or
      (c) d23 < d12, the last two differences have the same sign (monotone), the observed order
          p = log2(d12/d23) >= pmin, and the Richardson error E = d23 / (2^p - 1) (p clipped to [pmin, 3]) <= tol.
    Returns the Richardson value Q_inf (finest value when (b) holds and p is undefined)."""
    Q = list(Q)
    if len(Q) < 3 or any(q is None for q in Q[-3:]):
        return dict(Q=Q, ok=False, note="missing on one of the three finest rungs")
    Q1, Q2, Q3 = Q[-3:]
    T = tol * abs(Q3) if rel else tol
    d12, d23 = Q2 - Q1, Q3 - Q2
    a12, a23 = abs(d12), abs(d23)
    p = float(np.log2(a12 / a23)) if a12 > 0 and a23 > 0 else None
    pc = min(max(p, pmin), 3.0) if p is not None else None
    E = a23 / (2 ** pc - 1) if pc is not None else (0.0 if a23 == 0 else None)
    Qinf = Q3 + (np.sign(d23) * E if E is not None else 0.0)
    settled = a23 <= T / 10
    mono = d12 * d23 > 0
    rule_c = (a23 < a12) and mono and (p is not None and p >= pmin) and (E is not None and E <= T)
    ok = bool(settled or rule_c)
    # orders from earlier triples (information)
    ps = []
    for k in range(len(Q) - 2):
        if all(q is not None for q in Q[k:k + 3]):
            x, y = abs(Q[k + 1] - Q[k]), abs(Q[k + 2] - Q[k + 1])
            ps.append(float(np.log2(x / y)) if x > 0 and y > 0 else None)
    return dict(Q=Q, d12=a12, d23=a23, p=p, E=E, Qinf=float(Qinf), tol=T, settled=bool(settled), mono=bool(mono),
                ok=ok, orders=ps)


# ---------------------------------------------------------------- Burgers known answer
def burgers_exact(A, U, t):
    """u0 = U + A sin(2 pi x) on [0, 1). For t > t_b = 1 / (2 pi A): shock at x_s = 0.5 + U t (mod 1), states U +- w with
    w = A sin(2 pi xi), 0.5 = xi + A sin(2 pi xi) t, xi < 0.5. Returns (x_s, jump 2w, t_b)."""
    tb = 1.0 / (2 * np.pi * A)
    if t <= tb: return (0.5 + U * t) % 1.0, 0.0, tb
    f = lambda xi: xi + A * np.sin(2 * np.pi * xi) * t - 0.5
    # the nontrivial root lies in (0, 0.5): f(0) = -0.5 < 0; just below 0.5, f > 0 when t > t_b
    lo = 0.0; hi = 0.5 - 1e-12
    xs = np.linspace(lo, hi, 200001); fs = xs + A * np.sin(2 * np.pi * xs) * t - 0.5
    k = np.where(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]
    k = k[0]
    xi = brentq(f, xs[k], xs[k + 1], xtol=1e-15)
    w = A * np.sin(2 * np.pi * xi)
    return (0.5 + U * t) % 1.0, 2 * w, tb


def burgers_u(A, U, t, x):
    """exact solution u(x, t) (cell-centre point values) after breaking, by characteristics on the shifted frame."""
    xs, J, tb = burgers_exact(A, U, t)
    xp = (x - U * t - 0.5) % 1.0 - 0.5          # coordinate relative to the shock, in (-0.5, 0.5]
    out = np.empty_like(xp)
    for i, y in enumerate(xp):
        # u' = A sin(2 pi xi), y + 0.5 = xi + A sin(2 pi xi) t (frame of the shock at 0.5); xi on the correct side
        target = y + 0.5
        f = lambda xi: xi + A * np.sin(2 * np.pi * xi) * t - target
        if y < 0:
            xs_ = np.linspace(target - A * t - 1e-9, min(target + A * t, 0.5), 401)
        else:
            xs_ = np.linspace(max(target - A * t, 0.5), target + A * t + 1e-9, 401)
        fs = f(xs_)
        k = np.where(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]
        k = k[0] if y < 0 else k[-1]
        xi = brentq(f, xs_[k], xs_[k + 1], xtol=1e-15)
        out[i] = U + A * np.sin(2 * np.pi * xi)
    return out
