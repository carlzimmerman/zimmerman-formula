"""
ECS3 L7, case C with a smooth core: the first light, up to v = eps, is replaced by one thin shell of the same total mass.  Inside the
shell space is flat and has a smooth centre; the shell's own end is inside a horizon from the start, so no light leaves it.
On the shell r and the slice's direction against the falling light (E - n) run through, so the slice with a smooth centre arrives at
v = eps with Z = 1/2.  Such a slice is looked for from outside: at a given far time, C is moved until the slice followed inwards has
Z = 1/2 at v = eps.  (From the centre outwards it cannot be found: its place at the centre is frozen to more digits than a computer
number has.)        argument: inverse of lambda
"""
import sys, warnings
import numpy as np
from ecs3_lib import *
from ecs3_caseC import *
from ecs3_caseC_after import Free, first_ray
from ecs3_caseA import vac_vol_diff
warnings.filterwarnings('ignore')


def to_eps(c, T, C, le):
    """(ln x, ln Z, volume outside v = eps) of the slice (T, C) at ln v = le; None if it falls on r = 0 first"""
    M = c.M
    f = lambda lr: far_T(1.0, np.exp(lr), C, M)-T
    if abs(C) > CMAX*M*M*(1+1e-9):
        if f(np.log(1e-7*M)) < 0: return None                   # already on r = 0 outside the light
        r1 = np.exp(brentq(f, np.log(1e-7*M), np.log(1e5), xtol=1e-15)); n = -C/r1**2; E = np.sqrt(1-2*M/r1+n*n); Z = (E-n)**2/2
    else:
        ro = 1.0; n = -C/ro**2; E = np.sqrt(1-2*M/ro+n*n); v0 = T-far_T(0.0, ro, C, M)
        q = ode(lambda v, Y: [0.5-M/Y[0]+Y[1], (2*Y[1]/Y[0])*(1-M/Y[0]-2*Y[1])], v0, 1.0, [ro, (E-n)**2/2], rtol=1e-12, atol=1e-15)
        r1, Z = q.y[:, -1]
    e1 = lambda u, Y: max(Y[0]-np.log(10*c.xB), Y[1]-np.log(1e5))
    e1.terminal = True
    s = ode(lambda u, Y: c.rhs(u, [Y[0], Y[1], 0.0])[:2], 0.0, le, [-np.log(r1), np.log(Z)], events=e1, rtol=3e-12, atol=1e-14)
    return None if len(s.t_events[0]) else s.y[:, -1]


if __name__ == '__main__':
    inv = float(sys.argv[1]) if len(sys.argv) > 1 else 32.0
    c = CaseC(1/inv); M = c.M; mu, n, Cp, Tp = c.cone_state(); F = Free(c); hu = first_ray(c)
    print('ECS3 case C with a smooth core, lambda = 1/%.0f: the light up to v = eps in one thin shell' % inv)
    print('  a check first: slices from the smooth centre outwards, eps = 0.5 and 0.3 of the gas; growth of the volume against C, own clock against the clock\'s equation')
    for eps in (0.5, 0.3):
        le = np.log(eps)
        def out(r1, clock=False):
            Y = [le-np.log(r1), np.log(0.5), (r1/eps)**3/3]+([1.0, 0.0, 1.0, 0.0] if clock else [])
            if clock:
                # the thin shell's own share in the clock's equation: a jump of N_l, source 8 pi S integrated over the shell
                dm = c.lam*eps; Y[4] = 2*dm/r1*1.0; Y[6] = dm/r1*1.0
            q = ode(c.rhs, le, 0.0, Y, rtol=1e-12, atol=1e-16).y[:, -1]; r, n, E, C, T = c.at1(q); return r, C, T, q[2], q, n
        r1 = 3.0*eps
        h = 1e-3*r1; z = [out(r1+j*h) for j in (-2, -1, 1, 2)]; m = out(r1, True)
        D = lambda i: (z[0][i]-8*z[1][i]+8*z[2][i]-z[3][i])/(12*h)
        dv = [z[k][3]+vac_vol_diff(z[k][0], z[k][1], m[0], m[1], M) for k in range(4)]; dV = (dv[0]-8*dv[1]+8*dv[2]-dv[3])/(12*h)/D(2)
        rate = -1/D(2); CC = m[1]; r = m[0]
        fN = lambda u, W: [-W[1]/np.sqrt(1-2*M*u+CC**2*u**4), -6*CC*CC*u*u*W[0]/np.sqrt(1-2*M*u+CC**2*u**4)]
        N = [1/ode(fN, 1/r, 0.0, [m[4][j], m[4][j+1]*r]).y[0, -1] for j in (3, 5)]
        print('     eps %.1f: dVolume/dT %.9f, C %.9f;  dt_c/dT from the slices %.8f, from the clock\'s equation %.8f, without the gas pressure %.8f' % (eps, dV, CC, rate, N[0], N[1]))
    for dT in (1.0, 10.0):
        T = Tp+dT*M; Cf = F.at_T(T)[1]; Ch = hu.at(hu.find(T, 0.0, 47.0))[1]; w = Cf-Ch
        print('  T_p %+.0f M: without pull C/M^2 %.9f, first ray %.9f' % (dT, Cf/M**2, Ch/M**2))
        for eps in ((0.5, 0.3, 0.1, 0.05, 0.03, 0.02, 0.01) if dT == 1.0 else (0.5, 0.3, 0.2, 0.1)):
            le = np.log(eps)
            def g(x):
                z = to_eps(c, T, Cf+np.exp(x), le); return 50.0 if z is None else z[1]-np.log(0.5)
            lo, hi = np.log(1e-13*abs(Cf)), np.log(20*abs(Cf))
            a, b = g(lo), None
            if a > 0: print('     eps = %.2f v_0: gap below %.0e of the way to the first ray (cannot be told apart from zero)' % (eps, 1e-13*abs(Cf)/w)); continue
            xs = np.linspace(lo, hi, 30); gs = [g(x) for x in xs]; k = next((i for i in range(29) if gs[i] < 0 < gs[i+1]), None)
            if k is None: print('     eps = %.2f v_0: no slice with a smooth centre at this time on this side' % eps); continue
            l, u = xs[k], xs[k+1]
            for _ in range(36):
                m = 0.5*(l+u)
                if g(m) < 0: l = m
                else: u = m
            z = to_eps(c, T, Cf+np.exp(l), le); gap = np.exp(l)
            print('     eps = %.2f v_0: C/M^2 %.9f, gap %.3e of the way to the first ray; own time left at the centre before the shell arrives %.4e M' % (eps, (Cf+gap)/M**2, gap/w, np.exp(le-z[0])/M))
