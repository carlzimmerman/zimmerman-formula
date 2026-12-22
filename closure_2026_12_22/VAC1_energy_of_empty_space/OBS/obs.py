"""VAC1 OBS: how kappa spreads when rho_vac varies and a0 does not. MUTATE=1: growth does not freeze (must fail)."""
import os, sys
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid as ct
from scipy.special import hyp2f1, gammaincc, ndtr, erfc, gamma
from scipy.optimize import brentq
if not hasattr(np, "trapezoid"): np.trapezoid = np.trapz
MUT = os.environ.get('MUTATE') == '1'
OL, OM, h = .685, .315, .674; OB = OM/6.41; fb = 1/6.41; ns = .965; s8 = .811
G = 6.674e-11; c = 2.998e8; Msun = 1.989e30; Mpc = 3.0857e22; Gyr = 3.1557e16
H0 = h*1e5/Mpc; rc = 3*H0**2/(8*np.pi*G); rv0 = OL*rc; r0 = OL/OM
A0 = .456*c*np.sqrt(G*rv0)               # LCK3
fails = []
def chk(n, v, ok):
    print(f"CHECK {'PASS' if ok else 'FAIL'} {n}: {v}")
    if not ok: fails.append(n)
# ---------- power spectrum
def T_eh(k):  # k in 1/Mpc, Eisenstein-Hu 1998 no-wiggle
    om = OM*h*h; ob = OB*h*h; th = 2.7255/2.7
    s = 44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75)
    a = 1-.328*np.log(431*om)*OB/OM+.38*np.log(22.3*om)*(OB/OM)**2
    g = OM*h*(a+(1-a)/(1+(.43*k*s)**4)); q = k*th**2/g/h
    L = np.log(2*np.e+1.8*q); C = 14.2+731/(1+62.5*q)
    return L/(L+C*q*q)
lk = np.linspace(np.log(1e-5), np.log(3e3), 6000); k = np.exp(lk); Pk = k**ns*T_eh(k)**2
def sig(R):
    x = k*R; W = 3*(np.sin(x)-x*np.cos(x))/x**3
    return np.sqrt(np.trapezoid(k**3*Pk*W**2, lk))
rhom = OM*rc*Mpc**3/Msun
lM = np.linspace(np.log(1e7), np.log(1e16), 400); M = np.exp(lM)
NRM = s8/sig(8/h)
S0 = np.array([sig((3*m/(4*np.pi*rhom))**(1/3)) for m in M])*NRM
S0q = np.array([sig((3*m/2.2/(4*np.pi*rhom))**(1/3)) for m in M])*NRM
lnsig = lambda m: np.exp(np.interp(np.log(m), lM, np.log(S0)))
dls = -np.gradient(np.log(S0), lM)
# ---------- growth and threshold; y = rho_v/rho_m
def Da(a, x):
    return a if MUT else a*hyp2f1(1/3, 1, 11/6, -r0*x*a**3)
def Dinf(x):
    if MUT: return 50.*np.ones_like(np.asarray(x, float))
    return (r0*x)**(-1/3)*gamma(11/6)*gamma(2/3)/gamma(1.5)
D1 = hyp2f1(1/3, 1, 11/6, -r0)
def dc_table():
    kmin = 3/2**(2/3); lya = []; d = []
    for K in kmin*(1+np.geomspace(1e-9, 1e4, 160)):
        rt = min(r.real for r in np.roots([1, 0, -K, 1]) if abs(r.imag) < 1e-4 and r.real > 0)
        def f(u):
            r = rt*np.sin(u)**2
            return 2*rt*np.sin(u)**2/np.sqrt(max(1/rt-r*r-rt*r, 1e-300))
        t = 2*quad(f, 0, np.pi/2, limit=400)[0]
        y = np.sinh(1.5*t)**2; a = y**(1/3)
        lya.append(np.log(y)); d.append(.6*K*a*hyp2f1(1/3, 1, 11/6, -y))
    o = np.argsort(lya)
    return np.array(lya)[o], np.array(d)[o]
LY, DC = dc_table()
dc = lambda y: np.interp(np.log(y), LY, DC)
DCI = .6*3/2**(2/3)*gamma(11/6)*gamma(2/3)/gamma(1.5)
chk("threshold early 1.686, late 1.629", (round(DC[0], 4), round(DC[-1], 4), round(DCI, 4)),
    abs(DCI-1.6293) < 2e-3 and abs(DC[-1]-1.6293) < 4e-3 and abs(DC[0]-1.6865) < 2e-3)
g_ = float(Da(3e3, 1.)/Dinf(1.)); chk("growth stops at its limit", round(g_, 5), abs(g_-1) < 1e-3)
# ---------- mass function
def f_st(nu):
    a, p, A = .707, .3, .3222; v = a*nu*nu
    return A*np.sqrt(2*v/np.pi)*(1+v**-p)*np.exp(-v/2)
def F_gt(nu, ps=False):
    if ps: return erfc(nu/np.sqrt(2))
    A, p = .3222, .3; v = .707*nu*nu/2
    up = lambda s, z: gammaincc(s, z)*gamma(s)
    return A/np.sqrt(np.pi)*(up(.5, v)+2**-p*up(.5-p, v))
chk("all mass in halos", round(float(F_gt(1e-9)), 4), abs(F_gt(1e-9)-1) < .01)
nu_ = 1.3; num = quad(lambda q: f_st(q)/q, nu_, 40)[0]
chk("share above a threshold, two ways", (round(num, 6), round(float(F_gt(nu_)), 6)), abs(num-F_gt(nu_)) < 1e-6)
X = np.geomspace(1e-5, 1e7, 481)
def Wcoll(Mm, ps=False): return F_gt(DCI*D1/(lnsig(Mm)*Dinf(X)), ps)
# ---------- star formation
HL = lambda x: H0*np.sqrt(OL*x)
def eff(m, M1=10**11.8):
    u = m/M1
    return .7/(u**-1.3+u)
def grid(x, n):
    a = np.geomspace(min(.02, (1e-3/(r0*x))**(1/3)), (1e6/(r0*x))**(1/3), n); y = r0*x*a**3
    return a, y, 2/(3*HL(x))*np.arcsinh(np.sqrt(y)), Da(a, x)/D1
BN = lambda O: 18*np.pi**2+82*(O-1)-39*(O-1)**2
def hist(x, a0=A0, mmin=0., wells='law', disc=None, md=1., spin=.035, M1=10**11.8, n=260, out=False):
    """star formation per unit matter against time"""
    a, y, t, D = grid(x, n); H = HL(x)*np.sqrt(1+1/y)
    w = dc(np.maximum(y, np.exp(LY[0])))/D
    wd = np.maximum(-np.gradient(np.log(w), np.log(t))*w/t, 0)
    f = f_st(w[:, None]/S0[None, :])*dls
    acc = np.sqrt(2/np.pi)*wd[:, None]/np.sqrt(S0q**2-S0**2)
    R = (2*G*M*Msun/(BN(1/(1+y))*H**2)[:, None])**(1/3); Vv = np.sqrt(G*M*Msun/R)
    if wells == 'law': e = eff(M*a0/A0, M1)[None, :]*np.ones_like(R)
    else:  # usual wells: the mass that has this circular speed at z = 1 in our region
        y1 = r0/8; H1 = HL(1)*np.sqrt(1+1/y1)
        e = eff(Vv**3/(G*H1*np.sqrt(BN(1/(1+y1))/2))/Msun, M1)
    e = e*(M >= mmin); g = f*acc*e
    if disc:
        e = np.maximum(e, 1e-12)
        m = md*np.minimum(e, 1)*fb*M*Msun; Vf = (G*m*a0)**.25
        rd = spin*R*Vv/(np.sqrt(2)*Vf)
        b = .387*G*m/(2.2*rd**2)            # Newton's pull of a thin exponential disc at 2.2 rd, median spin
        if out: return t, a, b/a0, R, Vv, Vf, acc
        g = g*ndtr(-np.log(b/(disc*a0))/(2*.5))
    if out: return t, a, None, R, Vv, None, acc
    return t, np.trapezoid(g, lM, axis=1), a, y
XS = X[::4]
spread = lambda r: np.exp(np.interp(np.log(X), np.log(XS), np.log(np.array(r)+1e-300)))
def Wstar(**kw):
    r = []
    for x in XS:
        t, s, _, _ = hist(x, **kw); r.append(np.trapezoid(s*t, np.log(t)))
    return spread(r)
def patch(x, T):
    xx = 1.5*HL(x)*T
    lna = np.where(xx < 300, 2/3*np.log(np.sinh(np.minimum(xx, 300))), 2/3*(xx-np.log(2)))-np.log(r0*x)/3
    inv = np.exp(-lna); I = ct(inv, T, initial=0)
    return I[-1]+inv[-1]/HL(x)-I
def Wpatch(delay=5., **kw):
    r = []
    for x in XS:
        t, s, a, y = hist(x, **kw)
        T = delay*Gyr+np.geomspace(t[0], max(60/HL(x), 3*delay*Gyr), 2000)
        r.append(np.trapezoid(np.interp(T-delay*Gyr, t, s, right=0)*patch(x, T)**3, T))
    return spread(r)
# ---------- checks against print
def msw_P():
    """P(<beta) from their eq. 9 with s = 1, by direct integration; beta = rho/<rho>"""
    x = np.geomspace(1e-12, 400, 5000); W = []
    for z in x:
        d0 = z**(1/3); d = d0+np.linspace(0, 9, 4001)
        W.append(np.trapezoid(d*np.exp(-d*d/2)/(d0+d), d))
    W = np.array(W); C = ct(W, x, initial=0)+W[0]*x[0]; Z = C[-1]; mean = np.trapezoid(W*x, x)/Z
    return x/mean, C/Z, mean
b_, P_, mean_ = msw_P()
P = lambda q: np.interp(q, b_, P_)
tab = [(0, .01, .0282), (0, .1, .1809), (0, .5, .5035), (.5, 1, .18691), (1, 1.5, .10271), (2, 2.5, .04097)]
mine = [P(b)-(P(a) if a else 0) for a, b, _ in tab]
chk("MSW Table 1 (mine, theirs)", [(round(float(m), 4), q[2]) for m, q in zip(mine, tab)], all(abs(m/q[2]-1) < .012 for m, q in zip(mine, tab)))
med_b = float(np.interp(.5, P_, b_)); chk("MSW median 0.493 of the mean", round(med_b, 4), abs(med_b-.493) < .004)
def msw_ratio(hh, RG):  # BBKS + COBE (Bunn-White), Gaussian window: rho_v/rho_m of a region that sits on the median
    ob = .015/hh**2
    def f(O):
        q = k/(O*hh*hh)*np.exp(ob+ob/O)
        T = np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
        dH = 1.94e-5*O**(-.785-.05*np.log(O)); cH = 2997.92/hh
        s2 = np.trapezoid(dH**2*(cH*k)**4*T**2*np.exp(-(k*RG)**2), lk)
        r = (1-O)/O; si = np.sqrt(s2)/hyp2f1(1/3, 1, 11/6, -r)
        return np.log((729/500*r)/si**3/mean_/med_b)
    O = brentq(f, .03, .95)
    return (1-O)/O
r_ = [(hh, R, round(msw_ratio(hh, R), 2), p) for hh, R, p in [(.5, 1, 3.4248), (.5, 2, 2.73), (.7, 1, 6.0922), (.7, 2, 4.7904)]]
chk("MSW Table 3 (h, R, mine, theirs)", r_, all(abs(a[2]/a[3]-1) < .15 for a in r_))
t, s, a, y = hist(1.); sfrd = s*rhom*fb*Gyr/1e9; zp = 1/a[np.argmax(sfrd)]-1
s0 = float(np.interp(1, a, sfrd)); st = float(np.interp(1, a, ct(s*fb*rhom, t, initial=0)))*.6
chk("star formation: peak z, rate at z 0, at z 2, stars today per Mpc3", (round(float(zp), 2), round(s0, 4), round(float(np.interp(1/3, a, sfrd)), 4), f"{st:.3g}"),
    1 < zp < 3 and .0075 < s0 < .03)
# ---------- the distributions
def q_of(W, prior=0.):
    w = W*X**(1+prior); C = ct(w, np.log(X), initial=0)+w[0]/(1+prior)
    return C/C[-1]
def summ(name, W, k0=.456, prior=0.):
    C = q_of(W, prior); u, i = np.unique(C, return_index=True)
    xq = lambda p: float(np.exp(np.interp(p, u, np.log(X[i])))); K = lambda p: k0*xq(1-p)**-.5
    Px = lambda q: float(np.interp(np.log(q), np.log(X), C))
    win = lambda lo, hi: 100*(Px((k0/lo)**2)-Px((k0/hi)**2))
    print(f"{name:24s} med {K(.5):.3f} 68 {K(.16):.3f}-{K(.84):.3f} 95 {K(.025):.3f}-{K(.975):.3f} | x_med {xq(.5):8.2f} P(k>=meas) {100*Px(1.):.2f}% LCK3 1s {win(.403,.509):.2f}% 2s {win(.350,.562):.2f}% SHO15 1s {win(.446,.620):.2f}% .45-.55 {win(.45,.55):.2f}%")
    return xq(.5)
def alt(name, kw=None, Mm=None, pt=False, delay=5., kap0=.377):
    ks = []; ws = []
    for x in XS:
        if Mm:
            a, y, t, D = grid(x, 400)
            F = F_gt(dc(np.maximum(y, np.exp(LY[0])))/(D*lnsig(Mm))); s = np.maximum(np.gradient(F, t), 0)
        else: t, s, a, y = hist(x, **(kw or {}))
        T = t+delay*Gyr; rt = x*OL/np.tanh(1.5*HL(x)*T)**2
        dw = s*np.gradient(t)*x
        if pt:
            TT = np.geomspace(T[0], max(60/HL(x), 3*T[0]), 2000); dw = dw*np.interp(T, TT, patch(x, TT), right=0)**3
        ks.append(kap0/np.sqrt(rt)); ws.append(dw)
    K = np.concatenate(ks); w = np.concatenate(ws); o = np.argsort(K); K = K[o]; C = np.cumsum(w[o]); C /= C[-1]
    q = lambda p: float(np.interp(p, C, K)); P = lambda v: float(np.interp(v, K, C)); win = lambda a, b: 100*(P(b)-P(a))
    print(f"{name:24s} med {q(.5):.3f} 68 {q(.16):.3f}-{q(.84):.3f} 95 {q(.025):.3f}-{q(.975):.3f} | P(k>=meas) {100*(1-P(kap0)):.2f}% LCK3 1s {win(.333,.421):.2f}% 2s {win(.289,.465):.2f}% SHO15 1s {win(.369,.513):.2f}% .45-.55 {win(.45,.55):.2f}%")
if __name__ == '__main__':
    t, a, ba, R, Vv, Vf, acc = hist(1., disc=1., out=True); j = [int(np.argmin(abs(M-m))) for m in (1e11, 1e12)]
    for zz in (0, 1, 2):
        i = int(np.argmin(abs(1/a-1-zz)))
        print("z", zz, "M 1e11, 1e12: disc pull/a0", ba[i, j].round(3), "law speed", (Vf[i, j]/1e3).round(0), "halo speed", (Vv[i, j]/1e3).round(0), "growth Msun/yr", (acc[i, j]*M[j]*3.156e7).round(1))
    print("\nCANONICAL: rho_vac varies, a0 = %.3g fixed" % A0)
    WS = {'C10': Wcoll(1e10), 'C11': Wcoll(1e11), 'C12': Wcoll(1e12), 'C11PS': Wcoll(1e11, True), 'C12PS': Wcoll(1e12, True),
          'S-law': Wstar(), 'S-usual': Wstar(wells='u'), 'D1': Wstar(disc=1.), 'D2': Wstar(disc=.15), 'PATCH': Wpatch()}
    for RG in (1., 2.):  # their weight, our ripples
        sg = NRM*np.sqrt(np.trapezoid(k**3*Pk*np.exp(-(k*RG)**2), lk))/D1; W = []
        for d0 in (729/500*r0*X)**(1/3)/sg:
            d = d0+np.linspace(0, 9, 3001); W.append(np.trapezoid(d*np.exp(-d*d/2)/(d0+d), d))
        WS[f'MSW R{RG:.0f}'] = np.array(W)
    R_ = {n: summ(n, W) for n, W in WS.items()}
    cut = np.where((X > .01) & (X < 300), 1., 1e-30)  # their range
    print("the same with Barnes's range, 0.01 to 300:"); m1 = summ("S-law, cut", WS['S-law']*cut); m2 = summ("PATCH, cut", WS['PATCH']*cut)
    chk("Barnes medians in their range: per mass 59, patch 0.34, within 3", (round(m1, 1), round(m2, 3)), 59/3 < m1 < 177 and .34/3 < m2 < 1.02)
    print("weight relative to x = 1, at x = .01 .1 1 10 100 1e3 1e4")
    for n, W in WS.items(): print(f"{n:8s}", (np.interp(np.log([.01, .1, 1, 10, 100, 1e3, 1e4]), np.log(X), W)/np.interp(0, np.log(X), W)).round(4))
    if not MUT:
        print("\nSENSITIVITY (canonical)")
        for n in ('C12', 'S-law', 'D1'):
            for p in (-.5, .5): summ(f"{n} prior x^{p}", WS[n], prior=p)
        for k0 in (.403, .509): summ(f"C12 a0 as kappa {k0}", WS['C12'], k0)
        summ("D1 disc mass x2", Wstar(disc=1., md=2)); summ("D1 disc mass x0.5", Wstar(disc=1., md=.5))
        summ("D1 spin 0.05", Wstar(disc=1., spin=.05)); summ("D1 M1 11.4", Wstar(disc=1., M1=10**11.4)); summ("D1 M1 12.2", Wstar(disc=1., M1=10**12.2))
        summ("S-law M1 12.2", Wstar(M1=10**12.2)); summ("PATCH + D1", Wpatch(disc=1.)); summ("PATCH delay 3", Wpatch(3.)); summ("PATCH delay 8", Wpatch(8.))
        summ("S-law, halos > 1e12", Wstar(mmin=1e12)); summ("D1, halos > 1e12", Wstar(disc=1., mmin=1e12))
        print("\nALT: critical density when the observer looks, 5 Gyr after the stars (or the halo)")
        for m in (1e10, 1e11, 1e12): alt(f"C{np.log10(m):.0f}", Mm=m)
        alt("S-law"); alt("S-usual", dict(wells='u')); alt("D1", dict(disc=1.)); alt("D2", dict(disc=.15)); alt("PATCH", pt=True); alt("PATCH + D1", dict(disc=1.), pt=True)
        for d in (3., 8.): alt(f"PATCH delay {d:.0f}", pt=True, delay=d)
        alt("C12 delay 10", Mm=1e12, delay=10.)
        print("\nVACUUM FIXED, a0 varies: weight per matter against a0/a0(measured)")
        A = np.geomspace(1e-4, 1e4, 33)
        for n, kw in (('S', {}), ('S+D1', dict(disc=1.))):
            w = []
            for q in A:
                t, s, a, y = hist(1., a0=A0*q, **kw); w.append(np.trapezoid(s*t, np.log(t)))
            w = np.array(w); print(n, [(float(f"{q:.1e}"), round(float(v), 4)) for q, v in zip(A[::4], (w/w[16])[::4])])
            for pn, p in (('ln a0', 0), ('a0', 1), ('a0^2', 2)):
                g = w*A**p; C = ct(g, np.log(A), initial=0); C /= C[-1]
                print("   prior flat in", pn, ": median kappa (canonical) in the scan", round(float(.456*np.exp(np.interp(.5, C, np.log(A)))), 3), " share in top decade", round(1-float(np.interp(1e3, A, C)), 3), " bottom decade", round(float(np.interp(1e-3, A, C)), 3))
    print("FAILS", fails); sys.exit(1 if fails else 0)
