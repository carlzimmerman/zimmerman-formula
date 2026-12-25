#!/usr/bin/env python3
"""STA1: the second-order action of RFM3 with P^m (D_m y + c y a_m) in place of P^m D_m y. c = 0 is the action on record, c = 1 the candidate, 1/2 and -1 are sabotages.
With Z = N^c y the slope is D Z/N^c and the charge's energy m N^(1-c) Z. Metric, dust, matrix, count and roots are EWG1's program (imported, read only).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, pickle, hashlib; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); _a = sys.argv; sys.argv = sys.argv[:1]; sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "EWG1_extra_wave_around_a_galaxy"))
import sympy as sp, mpmath as mp, ewg1_every_direction as E; sys.argv = _a
from sympy import Rational as Q
f, ep, t, z = E.f, E.ep, E.t, E.z
def second(c, F0=E.F0):
    """order ep^2 of the whole action per volume, z along the ripple"""
    c = sp.nsimplify(c); al = f["al"]; pw = lambda p: 1 + p * ep * al + p * (p - 1) / 2 * ep ** 2 * al ** 2
    H = sp.Matrix([[f["a"], f["b"], 0], [f["b"], f["d"], 0], [0, 0, 0]]); h = sp.eye(3) + ep * H; hi = (sp.eye(3) - ep * H + ep ** 2 * H * H).applyfunc(sp.expand); X = sp.expand(h.det()) - 1; rt = E.cut(1 + X / 2 - X ** 2 / 8); N = pw(1)
    s0, p0, K, sn, cs, nu = E.s0, E.p0, E.K, E.sn, E.cs, E.nu
    D = [s0 * sn, 0, s0 * cs + ep * sp.diff(f["u"], z)]; q = E.cut(pw(-2 * c) * sum(hi[i, j] * D[i] * D[j] for i in range(3) for j in range(3))); w = sp.expand((q - s0 ** 2) / s0 ** 2); ds = E.cut(s0 * (w / 2 - w ** 2 / 8))
    new = E.cut(N * rt * (F0 + p0 * ds + K * ds ** 2 / 2) + pw(1 - c) * rt * nu * ep * f["u"])
    Dy = [s0 * sn, 0, s0 * cs + ep * sp.diff(f["u"], z)]; q = E.cut(sum(hi[i, j] * Dy[i] * Dy[j] for i in range(3) for j in range(3))); w = sp.expand((q - s0 ** 2) / s0 ** 2); ds = E.cut(s0 * (w / 2 - w ** 2 / 8)); old = E.cut(N * rt * (F0 + p0 * ds + K * ds ** 2 / 2 + nu * ep * f["u"]))
    xi = [f[n + "0"] for n in "XYZ"]; at = lambda g: ep * g + ep ** 2 * sp.diff(g, z) * xi[2]; y_ = at(f["u"]) + ep * s0 * (sn * xi[0] + cs * xi[2]); n1 = at(al)          # the calm charge's place
    dn = lambda p: 1 + p * n1 + p * (p - 1) / 2 * n1 ** 2; dust = E.cut(-E.rho[0] * (dn(1 - c) - dn(1)) * y_)
    return sp.expand(new - old + dust).coeff(ep, 2)
def base():
    """EWG1's own second-order action, kept between runs outside the repository"""
    src = open(E.__file__, "rb").read(); p = os.path.join(os.path.expanduser("~"), ".cache", "sta1_work"); os.makedirs(p, exist_ok=True); p = os.path.join(p, "ewg1_%s.txt" % hashlib.sha1(src).hexdigest()[:12]); ns = {n: sp.Function(n) for n in E.NAMES}; ns.update({str(s): s for s in (E.t, E.z, *E.ORDER)})
    if not os.path.exists(p): open(p, "w").write(str(E.second()))
    return sp.sympify(open(p).read(), locals=ns)
def action(c): return sp.expand(base() + second(c))
