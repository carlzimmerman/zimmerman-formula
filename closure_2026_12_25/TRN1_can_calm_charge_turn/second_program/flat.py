"""TRN1B flat.py: the galaxy law's own field for a flat disc, with the calm charge at rest or turning.
Balance of a calm bit: pull + push + turning = 0. With H = the pull less the turning, Om^2 R, the push is a0 E(D), D = H/(a0+H) (+eps H/a0),
and div[ mu(H) H ] = -4 pi G rho_ordinary + (1/R) d(Om^2 R^2)/dR,  mu = H/(a0+H) - eps.
Even round the axis and mirror-like in the plane. Units kpc, km/s, Msun. Information only; kappa = 1/2 FITTED."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
G = 4.30092e-6; EPS = .003; FOOT = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; A = {k: v/3.24078e-14 for k, v in FOOT.items()}  # (km/s)^2/kpc
mu = lambda x: x/(1+x)-EPS
def lawg(gN, a0):
    x = gN/a0; y = .5*(x+np.sqrt(x*x+4*x))
    for _ in range(60): y = y-(y*y/(1+y)-EPS*y-x)/((y*y+2*y)/(1+y)**2-EPS)
    return y*a0
def round_g(gN, b, a0):
    """the task's round formula, with eps: g_N = g - a0 D(x), x = g(1-b^2)"""
    g = lawg(gN, a0)
    for _ in range(200):
        x = g*(1-b*b)/a0; F = g-a0*(x/(1+x)+EPS*x)-gN; d = 1-(1-b*b)*(1/(1+x)**2+EPS); g = np.maximum(g-F/d, 1e-9*a0)
    return g
class Disc:
    """Ms, Mg: stars and gas; Rd: length of the stars; RH: gas size (hydrogen at 1 Msun/pc^2); RL: last ring"""
    def __init__(s, M, q, RLx=1.0, RH=None):
        s.M, s.q = M, q; s.Mg = M*q/(1+q); s.Ms = M-s.Mg; mh = s.Mg/1.33; s.RH = .5*10**(.506*np.log10(mh)-3.293); s.Rd = 2.5*(max(s.Ms, 1)/1e10)**.3; s.RL = RLx*s.RH; rs = .22*s.RH
        # hydrogen: A exp(-R/rs)/(1+B exp(-1.6 R/rs)), 1 Msun/pc^2 at RH and the right mass
        R = np.linspace(0, 6*s.RH, 6001); f = lambda B: np.exp(-R/rs)/(1+B*np.exp(-1.6*R/rs)); n = lambda B: 1e6/(np.exp(-s.RH/rs)/(1+B*np.exp(-1.6*s.RH/rs)))
        lo, hi = 0, 1e4; mass = lambda B: n(B)*np.trapz(2*np.pi*R*f(B), R)
        for _ in range(80):
            B = .5*(lo+hi); lo, hi = (B, hi) if mass(B) > mh else (lo, B)
        s.B = B; s.An = n(B); s.gasmass = mass(B)*1.33/s.Mg; s.rs = rs; k = mh/mass(B); s.An *= k
    def sg(s, R): return 1.33*s.An*np.exp(-R/s.rs)/(1+s.B*np.exp(-1.6*R/s.rs))          # Msun/kpc^2
    def ss(s, R): return s.Ms/(2*np.pi*s.Rd**2)*np.exp(-R/s.Rd)
def axis(h, L, gr):
    x = [0.]; d = h
    while x[-1] < L: x.append(x[-1]+d); d *= gr
    return np.array(x)
def solve(d, foot, vrot=None, nh=.02, far=25, tol=1e-9, full=False, ball=None):
    """faces Re, ze; cells between. vrot(R): turning speed of the calm charge on cylinders. ball: a round test body (mass, size) in place of the disc"""
    a0 = A[foot]; L = d.RL; Re = axis(nh*L, far*L, 1.06); ze = axis(.35*nh*L, far*L, 1.08); R = .5*(Re[1:]+Re[:-1]); z = .5*(ze[1:]+ze[:-1]); nR, nz = len(R), len(z); Ar = np.pi*(Re[1:]**2-Re[:-1]**2); dz = np.diff(ze)
    if ball: r_ = np.hypot(R[:, None], z[None]); m = ball[0]*ball[1]/(2*np.pi*r_*(r_+ball[1])**3)*Ar[:, None]*dz[None]; Mt = ball[0]
    else:
        hs, hg = .15*d.Rd, .5; e = lambda h: np.exp(-ze[:-1]/h)-np.exp(-ze[1:]/h)
        m = (d.ss(R)*Ar)[:, None]*(.5*e(hs))[None]+(d.sg(R)*Ar)[:, None]*(.5*e(hg))[None]; m *= .5*d.M/m.sum(); Mt = d.M    # half space
    C = np.zeros_like(Re) if vrot is None else vrot(Re)**2*np.where(Re > 0, 1, 0)                                # Om^2 R^2 at faces
    src = 4*np.pi*G*m-(2*np.pi*(C[1:]-C[:-1]))[:, None]*dz[None]
    aR = 2*np.pi*Re[1:-1, None]*dz[None]/np.diff(R)[:, None]; aZ = Ar[:, None]/np.diff(z)[None]
    rr = np.hypot(R[:, None], z[None]); q = np.geomspace(.01*L, 3*far*L, 4000); gq = lawg(G*Mt/q**2, a0); cum = np.r_[0, np.cumsum(.5*(gq[1:]+gq[:-1])*np.diff(q))]; psi = np.interp(rr, q, cum)
    fix = np.zeros((nR, nz), bool); fix[-1] = fix[:, -1] = True; idx = np.arange(nR*nz).reshape(nR, nz)
    def grads(p):
        gR = np.diff(p, axis=0)/np.diff(R)[:, None]; gz = np.diff(p, axis=1)/np.diff(z)[None]
        cR = np.zeros_like(p); cR[1:-1] = .5*(gR[1:]+gR[:-1]); cR[0] = .5*gR[0]; cR[-1] = gR[-1]; cz = np.zeros_like(p); cz[:, 1:-1] = .5*(gz[:, 1:]+gz[:, :-1]); cz[:, 0] = .5*gz[:, 0]; cz[:, -1] = gz[:, -1]
        HR = np.hypot(gR, .5*(cz[1:]+cz[:-1])); Hz = np.hypot(gz, .5*(cR[:, 1:]+cR[:, :-1])); return gR, gz, HR, Hz
    for it in range(200):
        gR, gz, HR, Hz = grads(psi); kR = aR*np.maximum(mu(HR/a0), 1e-4); kz = aZ*np.maximum(mu(Hz/a0), 1e-4)
        i = np.r_[idx[:-1].ravel(), idx[:, :-1].ravel()]; j = np.r_[idx[1:].ravel(), idx[:, 1:].ravel()]; w = np.r_[kR.ravel(), kz.ravel()]; M_ = sp.coo_matrix((np.r_[w, w, -w, -w], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(nR*nz,)*2).tocsr()
        f = fix.ravel(); x = psi.ravel().copy(); b = -src.ravel()[~f]-M_[~f][:, f]@x[f]; new = x.copy(); new[~f] = sl.spsolve(M_[~f][:, ~f].tocsc(), b); dlt = new.reshape(nR, nz)-psi; psi = psi+.6*dlt
        if np.abs(dlt).max() < tol*np.ptp(psi)+1e-7*a0*L: break
    gR, gz, HR, Hz = grads(psi); DR = a0*(HR/(a0+HR)+EPS*HR/a0)/HR*gR*aR*np.diff(R)[:, None]; DZ = a0*(Hz/(a0+Hz)+EPS*Hz/a0)/Hz*gz*aZ*np.diff(z)[None]
    mc = np.zeros_like(psi); mc[:-1] += DR; mc[1:] -= DR; mc[:, :-1] += DZ; mc[:, 1:] -= DZ; mc /= 4*np.pi*G; mc[fix] = 0       # calm charge in each cell (half space)
    Rf = Re[1:-1]; gp = gR[:, 0]+(vrot(Rf)**2/Rf if vrot else 0); V = np.sqrt(np.maximum(Rf*gp, 0))
    return dict(R=R, z=z, Re=Re, ze=ze, mc=mc, m=m, Rf=Rf, V=V, g=gp, it=it, V_L=np.interp(d.RL, Rf, V), psi=psi)
def zone(o, L, h, a=.7, b=1.3):
    """calm charge (both sides) with R in a L .. b L and height up to h, cells shared out by their size"""
    fr = np.clip((np.minimum(o['Re'][1:], b*L)-np.maximum(o['Re'][:-1], a*L))/np.diff(o['Re']), 0, 1); fz = np.clip((h-o['ze'][:-1])/np.diff(o['ze']), 0, 1); return 2*(o['mc']*fr[:, None]*fz[None]).sum()
if __name__ == '__main__':
    print('known answers'); d = Disc(1e10, 1.)
    for f in A:
        a0 = A[f]; o = solve(d, f, ball=(1e10, 3.)); r = o['Rf']; k = (r > .1*d.RL) & (r < 3*d.RL); gN = G*1e10/(r+3.)**2; want = np.sqrt(r*lawg(gN, a0)); print(f, 'round body: speed over the law, worst of %d rings: %.4f; steps %d' % (k.sum(), np.abs(o['V'][k]/want[k]-1).max(), o['it']))
        for b in (.1, .2, .3):   # a turning ball: the same share of the circle's speed everywhere is not on cylinders, so this only tests size against the round formula
            V0 = o['V_L']; vr = lambda R: b*V0*np.minimum(R/d.RL, 1); p = solve(d, f, vrot=vr, ball=(1e10, 3.)); bb = b*V0/p['V_L']; gN = G*1e10/(d.RL+3)**2; print('  ball, b %.3f at the last ring: dex of speed lost, field %.4f, round formula %.4f; least charge in a cell inside 1.3 RL %.2e' % (bb, np.log10(p['V_L']/V0), .5*np.log10(round_g(gN, bb, a0)/lawg(gN, a0)), p['mc'][(np.hypot(p['R'][:, None], p['z'][None]) < 1.3*d.RL)].min()))
    for f in A:
        for M, q in ((3e9, 1.), (3e10, 1.), (1e10, .1), (1e10, 10.)):
            d = Disc(M, q); o = solve(d, f); o2 = solve(d, f, nh=.03); L = d.RL; print('%s M %.0e gas/stars %.1f: RL %.1f kpc V %.1f (coarse %.1f) km/s, gas mass kept %.3f, pull/a0 %.3f; calm charge in ring zone to RL high %.2e, to RL/4 %.2e, to 1 kpc %.2e; gas there %.2e' % (f, M, q, L, o['V_L'], o2['V_L'], d.gasmass, o['V_L']**2/L/A[f], zone(o, L, L), zone(o, L, L/4), zone(o, L, 1.), np.trapz(2*np.pi*np.linspace(.7*L, 1.3*L, 200)*d.sg(np.linspace(.7*L, 1.3*L, 200)), np.linspace(.7*L, 1.3*L, 200))))
