"""LSB1 M2: independent shooting in arbitrary precision (mpmath). First-order system in t = ln s:
    dY/dt = s Z(Phi) - 2 Y,    dPhi/dt = 2 s (Wp(Y) - Y - gN),    Phi = F'(Z),  Z(Phi) = F'^-1(Phi)
with the action's odd Wp(Y) - Y = Y|Y|/(1 - |Y|), a uniform-ball Sun (sharp edge), and the regular centre series
Y = Phi_c s/3 - y* s^3/(5 Sh^3) (raw branch, Z >> Z_b in the core). Bisection on Phi_c by the sign of the blow-up.
RK4 in t, step dt = min(dt_max, c_fast / rate), rate = s / lambda, lambda^2 = F''(Z) / (2 dW(Y)).
Criteria FROZEN_CRITERIA.md (a61670c4bb). kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
Usage: nice -n 10 python3 -I -B lsb1_shoot.py <foot> <theta> [dps] [s_max]  -> lsb1_shoot_<foot>_<theta>.json"""
import os, sys, json, time, signal
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mpmath as mp
import sympy as sp
from lsb1_core import FOOT, Zb_of, G_SI, MSUN, PC, R_SUN, A6
from ssg1_common import FORMJ

foot = sys.argv[1]; theta = sys.argv[2]; dps = int(sys.argv[3]) if len(sys.argv) > 3 else 60
s_max = float(sys.argv[4]) if len(sys.argv) > 4 else 4000.0
mp.mp.dps = dps
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))

a0, Lpc = FOOT[foot]
L = mp.mpf(Lpc) * mp.mpf(PC)
ystar = mp.mpf(G_SI) * mp.mpf(MSUN) / (L ** 2 * mp.mpf(a0))
Sh = mp.mpf(R_SUN) / L
Zb = mp.mpf(Zb_of(a0, Lpc)) * mp.mpf(sp.Rational(theta)) if theta != "0" else mp.mpf(0)

# ---- f' pieces exact (sympy from form.json), converted to mp polynomials in (q - lo)
form = json.load(open(FORMJ))
qq, tt = sp.symbols("q t")
PIECES = []; fp_lo = sp.Integer(0)
for lo, hi, e in form["pieces"]:
    lo_, hi_ = sp.Rational(lo), sp.Rational(hi)
    fpp_t = sp.expand(sp.sympify(e, locals={"q": qq}).subs(qq, lo_ + tt))
    fp_t = sp.expand(fp_lo + sp.integrate(fpp_t, tt))
    PIECES.append((mp.mpf(lo_.p) / lo_.q, mp.mpf(hi_.p) / hi_.q,
                   [mp.mpf(c.p) / c.q for c in sp.Poly(fp_t, tt).all_coeffs()],
                   [mp.mpf(c.p) / c.q for c in sp.Poly(fpp_t, tt).all_coeffs()]))
    fp_lo = fp_t.subs(tt, hi_ - lo_)
assert fp_lo == 1
C6 = 6 * mp.mpf(sp.Rational(A6).p) / sp.Rational(A6).q


def fp_q(q):
    for lo, hi, cp, cpp in PIECES:
        if q <= hi: return mp.polyval(cp, q - lo), mp.polyval(cpp, q - lo)
    return q, mp.mpf(1)


def Z_of_Phi(Phi):
    """returns Z, F''(Z)."""
    if Zb == 0 or Phi >= Zb:
        return Phi, mp.mpf(1)
    if Phi <= 0:
        return mp.mpf(0), mp.mpf(0)
    u = Phi / Zb
    q = (u / C6) ** (mp.mpf(1) / 5)          # pure-power branch
    if q <= mp.mpf(1) / 2:
        return Zb * q, fp_q(q)[1]
    lo_q, hi_q = mp.mpf(1) / 2, mp.mpf(1)    # monotone f': safeguarded Newton
    q = (lo_q + hi_q) / 2
    for _ in range(200):
        v, d = fp_q(q)
        if v > u: hi_q = q
        else: lo_q = q
        qn = q - (v - u) / d if d > 0 else (lo_q + hi_q) / 2
        if not (lo_q < qn < hi_q): qn = (lo_q + hi_q) / 2
        if abs(qn - q) < mp.mpf(10) ** (-dps + 5) * q: q = qn; break
        q = qn
    return Zb * q, fp_q(q)[1]


def gN_of(s):
    return ystar * s / Sh ** 3 if s < Sh else ystar / s ** 2


def YS_of(s):
    g = gN_of(s); return (-g + mp.sqrt(g * g + 4 * g)) / 2


def rhs(t, Y, Phi):
    s = mp.e ** t
    Z, Fpp = Z_of_Phi(Phi)
    aY = abs(Y)
    return s * Z - 2 * Y, 2 * s * (Y * aY / (1 - aY) - gN_of(s)), Fpp, s


def shoot(Phic, record=False, dt_max=mp.mpf("0.01"), cfast=mp.mpf("0.05")):
    s0 = Sh * mp.mpf("1e-3")
    Y = Phic * s0 / 3 - ystar * s0 ** 3 / (5 * Sh ** 3)
    Phi = Phic - ystar * s0 ** 2 / Sh ** 3
    t, tmax = mp.log(s0), mp.log(s_max)
    tedge = mp.log(Sh)
    rec = []; nst = 0
    while t < tmax:
        s = mp.e ** t
        Z, Fpp = Z_of_Phi(Phi)
        aY = abs(Y)
        dW = aY * (2 - aY) / (1 - aY) ** 2
        rate = s * mp.sqrt(2 * dW / Fpp) if Fpp > 0 and dW > 0 else mp.mpf(1)
        dt = min(dt_max, cfast / max(rate, mp.mpf("1e-30")))
        if t < tedge < t + dt: dt = tedge - t + mp.mpf(10) ** (-dps // 2)   # land on the ball edge
        dt = min(dt, tmax - t)
        k1 = rhs(t, Y, Phi)
        k2 = rhs(t + dt / 2, Y + dt / 2 * k1[0], Phi + dt / 2 * k1[1])
        k3 = rhs(t + dt / 2, Y + dt / 2 * k2[0], Phi + dt / 2 * k2[1])
        k4 = rhs(t + dt, Y + dt * k3[0], Phi + dt * k3[1])
        Y += dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        Phi += dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        t += dt; nst += 1
        s = mp.e ** t
        if record and (nst % 4 == 0): rec.append((float(s), Y, Phi))
        if s > 10 * Sh:
            YS = YS_of(s)
            if Y > 3 * YS or Y >= mp.mpf("0.5"):
                return +1, float(s), rec, nst
            if Y < 0 or Phi < 0:
                return -1, float(s), rec, nst
    return 0, float(mp.e ** t), rec, nst


if __name__ == "__main__":
    T0 = time.time()
    lo = mp.mpf(3) * ystar / Sh * mp.mpf("0.5"); hi = mp.mpf(3) * ystar / Sh * 3     # bracket from the hedgehog scale only
    slo, _, _, _ = shoot(lo); shi, _, _, _ = shoot(hi)
    log = [f"bracket signs {slo} {shi}"]
    assert slo == -1 and shi == +1, (slo, shi)
    reach = []
    for it in range(int(dps * 3.4)):
        if STOP["flag"]: break
        mid = (lo + hi) / 2
        sg, sb, _, nst = shoot(mid)
        if sg > 0: hi = mid
        elif sg < 0: lo = mid
        else: lo = hi = mid; break
        reach.append(sb)
        if (hi - lo) / hi < mp.mpf(10) ** (-dps + 3): break
    # the two bracketing solutions: record both and keep the radii where they agree
    _, blo, rlo, _ = shoot(lo, record=True); _, bhi, rhi, _ = shoot(hi, record=True)
    n = min(len(rlo), len(rhi))
    out = []
    for i in range(n):
        s, Y1, P1 = rlo[i]; _, Y2, _ = rhi[i]
        g = gN_of(mp.mpf(s)); YS = YS_of(mp.mpf(s))
        r1 = (g + Y1) / (g + YS); r2 = (g + Y2) / (g + YS)
        out.append((s, float(r1), float(r2), float(abs(r1 - r2))))
    good = [o for o in out if o[3] < 1e-7]
    s_reach = max([o[0] for o in good]) if good else 0.0
    res = dict(foot=foot, theta=theta, dps=dps, s_max=s_max, Phic=mp.nstr(lo, 30), bisect_iters=it + 1,
               blow_lo=blo, blow_hi=bhi, s_reach_agree_1e7=s_reach,
               profile=[o for o in out[::max(1, len(out) // 1500)]], seconds=round(time.time() - T0, 1), log=log)
    json.dump(res, open(os.path.join(HERE, f"lsb1_shoot_{foot}_{theta.replace('/', '_')}.json"), "w"), indent=0)
    print(f"[{foot}] theta {theta} dps {dps}: Phi_c {mp.nstr(lo, 20)}; bracket solutions agree (1e-7) to s = {s_reach:.1f} L*; "
          f"blow-up at {blo:.1f} / {bhi:.1f}; {res['seconds']} s", flush=True)
