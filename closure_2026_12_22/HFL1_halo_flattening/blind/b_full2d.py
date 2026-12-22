"""How good is the linear l=2 step? Full (non-perturbative) quasi-linear law for an oblate n=4 galaxy seen edge-on."""
import numpy as np, b_law as L
from scipy.special import eval_legendre as Pl
from scipy.interpolate import PchipInterpolator
r0, r2 = L.light(4); x, s, ds = L.x, L.s, L.ds
c, w = np.polynomial.legendre.leggauss(48); ls = range(0, 13, 2)
lr = PchipInterpolator(s, np.log(r0+1e-300))
def run(q, eta, R):
    k = np.sqrt(q)                                    # projected circular radius = 1: a = 1/k, b = k (axis c = cos theta is the short one)
    m = x[:, None]*np.sqrt((1-c**2)*q+c**2/q); rho = np.exp(lr(np.clip(np.log(m), s[0], s[-1])))/k   # depth 1/k so that mass and projection are right
    rho = rho/(2*np.pi*(L.cum((rho*w).sum(1)*x**3)[-1]))
    gr = 0; gt = 0
    for l in ls:
        rl = (2*l+1)/2*(rho*Pl(l, c)*w).sum(1); a = L.cum(rl*x**(l+3)); b = L.cum(rl*x**(2-l)); b = b[-1]-b
        ph = -4*np.pi/(2*l+1)*(a/x**(l+1)+x**l*b); dp = -4*np.pi/(2*l+1)*(-(l+1)*a/x**(l+2)+l*x**(l-1)*b)
        dP = l*(c*Pl(l, c)-Pl(l-1, c))/(c*c-1) if l else 0*c   # dP/dc
        gr = gr+dp[:, None]*Pl(l, c); gt = gt-(ph/x)[:, None]*dP*np.sqrt(1-c*c)
    n = L.nu(eta*np.hypot(gr, gt))-1; Fr, Ft = n*gr, n*gt
    out = []
    for l in ls:                                      # div F projected on P_l; theta part by parts
        dPt = -np.sqrt(1-c*c)*(l*(c*Pl(l, c)-Pl(l-1, c))/(c*c-1) if l else 0*c)
        A = (2*l+1)/2*(Fr*Pl(l, c)*w).sum(1); Bq = -(2*l+1)/2*(Ft*dPt*w).sum(1)
        out.append(((L.d(x**2*A)/x+x*Bq)/x**2/(4*np.pi))+(2*l+1)/2*(rho*Pl(l, c)*w).sum(1))
    # sky m=2 part, minor axis on the sky: cos(theta)=R cos(phi)/r ; major axis at phi=90
    f = np.linspace(0, np.pi, 65)[:-1]; u = np.linspace(0, 14, 400); ch = np.cosh(u)
    g = np.linspace(np.log(3e-3), np.log(max(R)*1.01), 200); rr = np.exp(g); a = np.minimum(g[:, None]+np.log(ch), s[-1]); S2 = 0
    for l, rl in zip(ls, out):
        i = PchipInterpolator(s, rl*x**2)(a); ang = np.array([(Pl(l, np.cos(f)/q_)*np.cos(2*f)).mean()*2 for q_ in ch])
        S2 = S2-2*np.trapz(i/ch*ang, u, axis=1)/rr
    dg = g[1]-g[0]; I = np.concatenate([[0], np.cumsum((S2[1:]*rr[1:]**4+S2[:-1]*rr[:-1]**4)/2)*dg])/rr**4
    return np.interp(np.log(R), g, 6*I-S2)
R = np.array([5., 8., 15., 30.])
for q in (.9, .68, .4):
    e = (1-q)/(1+q)
    for eta in (.3, 3., 30.):
        a, b = L.solve(r0, r2, eta, 'Q'); lin = L.project(a, b, R)[2]*e/(1-e*e); print(f'q={q} eta={eta}: full/linear at R/Rc=5,8,15,30:', np.round(run(q, eta, R)/lin, 3))
