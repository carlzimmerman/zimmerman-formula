"""OPR7: the action of FROZEN_CRITERIA.md section 2 and its equations. sympy, then differences of the action itself at random fields.
phi: lap phi = 4 pi G (rho_b + rho_c);  4 pi G rho_c = div[(1 - H_u/u) grad Xi] - sgn(Xi) a0 mu eta_S  (Xi < 0 where the clock is held)
chi: d_t rho_c + div(rho_c grad chi) = (a0^2/4 pi G c^2) eta_S (|Xi|/a0) mu'(tau)
energy: d_t E = - (a0^2/4 pi G) int eta_S (|Xi|/a0) mu'(tau) tau_t, so N c^2 + E is kept."""
import os, sys, numpy as np, sympy as sp
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); L = []; bad = 0
def ck(ok, s):
    global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s); print(L[-1], flush=True)
def P(s): L.append(s); print(s, flush=True)
t, x, th, a0, c, g4 = sp.symbols("t x theta a0 c g4", positive=True)                      # g4 = 4 pi G
ph, ch, rb = [sp.Function(n)(t, x) for n in ("phi", "chi", "rhob")]; mu = sp.Function("mu"); J = lambda u: u ** 2 / 2 - u + sp.log(1 + u)
Xi = ph + ch.diff(t) + ch.diff(x) ** 2 / 2; tau = t - ch / c ** 2; e = sp.Symbol("e", real=True); w_ = sp.Function("w")
u, S = sp.symbols("u S", positive=True)
# the two branches of eta: 1) u < X = w^2/(1+w); 2) X < u < w(S), with theta Th(w) = S^2/2
eta1 = S ** 2 / 2 - th * (u - sp.log(1 + u)); w = w_(S); JpW = w ** 2 / (1 + w); eta2 = th * (JpW * (w - u) - (J(w) - J(u)))
dw = S / (th * (w - JpW) * (1 - 1 / (1 + w) ** 2)); f2 = sp.simplify(sp.diff(eta2, S).subs(sp.Derivative(w, S), dw) - S * (w - u) / (w - JpW)); ck(f2 == 0, "second branch: eta_S = S (w - u)/(w - X), the dependence on w(S) taken from theta Th(w) = S^2/2")
ck(sp.simplify(sp.diff(eta1, u) + th * u / (1 + u)) == 0 and sp.diff(eta1, S) == S and sp.diff(eta1, u, S) == 0, "first branch: eta = S^2/2 - theta (u - ln(1+u)); eta_uS = 0, eta_SS = 1")
def lag(eta, sgu=1):                                                                          # one space dimension; Xi < 0, Xi_x > 0
    U = Xi.diff(x) / a0; SS = -mu(tau) * Xi / a0; return -ph.diff(x) ** 2 / (2 * g4) - rb * ph + a0 ** 2 / g4 * (U ** 2 / 2 - J(U) + eta(U, SS))
E1 = lambda U, SS: SS ** 2 / 2 - th * (U - sp.log(1 + U)); Lg = lag(E1)
def EL(Lg, q):
    r = Lg.diff(q); qt, qx = q.diff(t), q.diff(x); qxx, qtx = q.diff(x, 2), q.diff(t, x)
    r = Lg.diff(q) - Lg.diff(qt).diff(t) - Lg.diff(qx).diff(x) + Lg.diff(qxx).diff(x, 2) + Lg.diff(qtx).diff(t, x); return r
U = Xi.diff(x) / a0; Hu = U ** 2 / (1 + U) + th * U / (1 + U); SS = -mu(tau) * Xi / a0
rho = (((1 - Hu / U) * Xi.diff(x)).diff(x) + a0 * mu(tau) * SS) / g4
r1 = sp.simplify(EL(Lg, ph) - (ph.diff(x, 2) / g4 - rb - rho)); ck(r1 == 0, "phi equation (first branch): lap phi = 4 pi G (rho_b + rho_c)")
mup = sp.Subs(mu(e).diff(e), e, tau).doit(); src = a0 ** 2 / (g4 * c ** 2) * SS * (-Xi / a0) * mup
r2 = EL(Lg, ch) - (rho.diff(t) + (rho * ch.diff(x)).diff(x) - src)
fld = {ph: -3 + sp.Rational(7, 10) * x + sp.sin(2 * x + t) / 9, ch: sp.cos(3 * x - 2 * t) / 11 + x * t / 13, rb: 1 + x}; mus = lambda q: 2 + sp.sin(q)
def at(ex, pt): return complex(ex.subs(sp.Function("rhob")(t, x), fld[rb]).subs(ch, fld[ch]).subs(ph, fld[ph]).replace(mu, mus).doit().subs({th: sp.Rational(4, 5), a0: 1, c: 3, g4: sp.Rational(17, 10)}).subs(pt).evalf(40)).real
pts = [{t: sp.Rational(i, 7), x: sp.Rational(3 * i + 1, 11)} for i in range(1, 5)]; q = [(at(r2, p), at(src, p), at(rho.diff(t), p)) for p in pts]; m = max(abs(a) / min(abs(b), abs(d)) for a, b, d in q)
ck(m < 1e-20, f"clock equation (first branch), sympy at 4 random points, 40 digits: charge is kept but for the term with mu'(tau); largest residual over the smallest term {m:.1e}")
# numerical: every branch, action differenced directly
rng = np.random.default_rng(7); A0, C, TH, G4 = 1.0, 3.0, 0.8, 1.7
def F1(w): v = w * w / (1 + w); Jn = lambda q: q * q / 2 - q + np.log1p(q); return v - np.log1p(v) + v * (w - v) - (Jn(w) - Jn(v))
_g = np.geomspace(1e-5, 1e3, 40001); _T = np.log(F1(_g))
from scipy.interpolate import CubicSpline
_inv = CubicSpline(_T, np.log(_g)); w1 = lambda S: np.exp(_inv(np.log(S * S / 2 / TH)))
def parts(u, S):
    w = w1(S); X = w * w / (1 + w); J_ = lambda q: q * q / 2 - q + np.log1p(q); Jp = lambda q: q * q / (1 + q)
    e1 = S * S / 2 - TH * (u - np.log1p(u)); e2 = TH * (X * (w - u) - (J_(w) - J_(u))); eta = np.where(u < X, e1, np.where(u < w, e2, 0)); s = np.where(u < X, TH * u / (1 + u), np.where(u < w, TH * (X - Jp(u)), 0)); eS = np.where(u < X, S, np.where(u < w, S * (w - u) / (w - X), 0)); return u * u / 2 - J_(u) + eta, u - Jp(u) - s, eS, np.where(u < X, 1, np.where(u < w, 2, 3))
n = 1201; xs = np.linspace(0, 1, n); ts = np.linspace(0, 1, n); T_, X_ = np.meshgrid(ts, xs, indexing="ij"); dx = xs[1]; mun = lambda q, m0: m0 * np.exp(-0.8 * np.tanh((q - 0.5) / 0.3)); mpn = lambda q, m0: mun(q, m0) * (-0.8 / 0.3) / np.cosh((q - 0.5) / 0.3) ** 2
B = lambda f, tc, xc, s: np.exp(-((T_ - tc) ** 2 + (X_ - xc) ** 2) / s ** 2)
seen = set(); worst = 0
for trial, (sl, dep, m0) in enumerate([(0.03, 1.0, 2.0), (0.5, 1.0, 2.0), (3.0, 4.0, 0.3), (0.01, 2.0, 3.0), (1.0, 2.0, 1.2)]):
    k = rng.uniform(1, 3, 4); f = rng.uniform(0, 6, 4); ph_ = -dep + sl * X_ + 0.05 * sl * np.sin(k[0] * X_ + k[1] * T_ + f[0]); ch_ = 0.04 * sl * np.sin(k[2] * X_ + k[3] * T_ + f[1])
    D = lambda q, ax: np.gradient(q, dx, axis=ax, edge_order=2)
    def act(ph_, ch_): Z = ph_ + D(ch_, 0) + D(ch_, 1) ** 2 / 2; return A0 ** 2 / G4 * parts(D(Z, 1) / A0, mun(T_ - ch_ / C ** 2, m0) * -Z / A0)[0] - D(ph_, 1) ** 2 / (2 * G4)
    Z = ph_ + D(ch_, 0) + D(ch_, 1) ** 2 / 2; ta = T_ - ch_ / C ** 2; u_ = D(Z, 1) / A0; _, F_, eS, br = parts(u_, mun(ta, m0) * -Z / A0); seen |= set(np.unique(br[300:900, 300:900]).tolist())
    g = B(0, *rng.uniform(0.42, 0.58, 2), 0.09); h = 1e-5; I = lambda q: float(q.sum() * dx * dx)
    # weak form: rho_c enters through -int rho_c g; F is the flux, eS the stiffness charge
    w_ph = I(D(ph_, 1) * -D(g, 1) / G4 + (A0 * F_ * D(g, 1) - A0 * mun(ta, m0) * eS * g) / G4); d_ph = (I(act(ph_ + h * g, ch_)) - I(act(ph_ - h * g, ch_))) / (2 * h)
    dZ = D(g, 0) + D(ch_, 1) * D(g, 1); w_ch = I((A0 * F_ * D(dZ, 1) - A0 * mun(ta, m0) * eS * dZ) / G4 + A0 ** 2 / G4 * eS * (-Z / A0) * mpn(ta, m0) * (-g / C ** 2)); d_ch = (I(act(ph_, ch_ + h * g)) - I(act(ph_, ch_ - h * g))) / (2 * h)
    r = max(abs(d_ph / w_ph - 1), abs(d_ch / w_ch - 1)); worst = max(worst, r); P(f"     field {trial}: branches met {sorted(set(np.unique(br[300:900,300:900]).tolist()))}; difference of the action against the equations: phi {d_ph:+.6e} / {w_ph:+.6e}, chi {d_ch:+.6e} / {w_ch:+.6e}")
ck(worst < 1e-3 and seen == {1, 2, 3}, f"both equations hold in all three branches (stiff, stiff near the edge, soft), largest relative difference {worst:.1e}")
P("ALL PASS" if not bad else f"{bad} FAIL"); open(os.path.join(HERE, "opr7_action.out"), "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
