"""Second method: closed forms and an independent library. MUTATE=1 drops the freeze-out factor from the closed form."""
import os, sys, contextlib, io
import numpy as np
mut = os.environ.pop('MUTATE', None) == '1'
with contextlib.redirect_stdout(io.StringIO()): import obs as o
from scipy.special import erfc
bad = 0
def chk(n, v, ok):
    global bad; bad += not ok; print('PASS' if ok else 'FAIL', n, v)
# Press-Schechter: weight erfc(q x^(1/3)); integral of 3u^2 erfc(u) = u^3 erfc(u) + [1-(1+u^2)exp(-u^2)]/sqrt(pi)
for m in (1e11, 1e12):
    q = o.DCI*o.D1/(o.lnsig(m)*o.Dinf(1.))/np.sqrt(2)*(1.3 if mut else 1)
    C = lambda x: (lambda u: np.sqrt(np.pi)*u**3*erfc(u)+1-(1+u*u)*np.exp(-u*u))(q*x**(1/3))
    num = float(np.interp(0, np.log(o.X), o.q_of(o.Wcoll(m, True))))
    chk(f"P(rho <= measured), {m:.0e}: closed form, program", (round(float(C(1.)), 5), round(num, 5)), abs(C(1.)/num-1) < .01)
    # random draws: x from the flat prior, a point of the density field, does it ever collapse above m?
    r = np.random.default_rng(1); N = 4_000_000; top = (4.5/q)**3
    x = r.random(N)*top; keep = np.abs(r.standard_normal(N))/np.sqrt(2) > q*x**(1/3)
    k = .456/np.sqrt(x[keep]); med = np.exp(np.interp(.5, o.q_of(o.Wcoll(m, True)), np.log(o.X)))
    chk("  median kappa: random draws, program", (round(float(np.median(k)), 4), round(float(.456/np.sqrt(med)), 4)), abs(np.median(k)/(.456/np.sqrt(med))-1) < .02)
from colossus.cosmology import cosmology
co = cosmology.setCosmology('t', params=dict(flat=True, H0=67.4, Om0=.315, Ob0=o.OB, sigma8=.811, ns=.965), persistence='')
from colossus.lss import mass_function as mf, peaks
R = peaks.lagrangianR(np.array([1e10, 1e11, 1e12, 1e13])*.674)
s = co.sigma(R, 0.); mine = o.lnsig(np.array([1e10, 1e11, 1e12, 1e13]))
chk("sigma(M) against colossus (its own transfer function)", (s.round(3), mine.round(3)), np.all(abs(s/mine-1) < .04))
D = [co.growthFactor(z) for z in (1, 3)]; Dm = [float(o.Da(1/(1+z), 1.)/o.D1) for z in (1, 3)]
chk("growth against colossus", (np.round(D, 4), np.round(Dm, 4)), np.allclose(D, Dm, rtol=.01))
sys.exit(1 if bad else 0)
