"""CGS1, after the word, not frozen: is the trend made by the places gas-poor discs live in (near groups), not by the discs? python3 -W ignore -B cgs1_after_place.py -> cgs1_after_place.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1 import *; from concurrent.futures import ProcessPoolExecutor as PP
def crowd(s, rmax=5000., rmin=500., dv=1000., lim=10.8):
    """big galaxies (log stars above lim) between rmin and rmax kpc across and within dv of each host"""
    N = neighbours(); g = N["lm"] > lim; t = cKDTree(N["u"][g]); c = N["cz"][g]; H = s.H; u = xyz(H["ra"], H["dec"])[s.u]; D = H["Dm"][s.u]; f = lambda r: t.query_ball_point(u, 2 * np.sin(np.minimum(r / 1e3 / D, .6) / 2)); a = f(rmax); b = f(rmin); return np.array([(abs(c[p] - H["cz"][k]) < dv).sum() - (abs(c[q] - H["cz"][k]) < dv).sum() for p, q, k in zip(a, b, s.u)])
JOBS = [("lone 500 kpc", dict()), ("lone 700", dict(iso=700.)), ("lone 1000", dict(iso=1000.)), ("lone 1400", dict(iso=1400.)), ("beyond 1.5 arcmin, lone 500", dict(beam=90.)), ("beyond 1.5 arcmin, lone 700", dict(beam=90., iso=700.)), ("beyond 1.5 arcmin, lone 1000", dict(beam=90., iso=1000.)), ("beyond 1.5 arcmin, lone 1400", dict(beam=90., iso=1400.)), ("beyond 1.5 arcmin, lone 1000 at margin 0.8", dict(beam=90., iso=1000., small=.8))]
def job(n):
    name, o = JOBS[n]; s = Sky(**o); rg = np.random.default_rng(1); nh = len(s.u); W = [np.bincount(rg.integers(0, nh, nh), minlength=nh)[s.inv] + 1e-9 for _ in range(80)]; b = s.b(); e = np.std([s.b(w=w) for w in W]); c = np.log10(1 + crowd(s))[s.inv]; X = np.c_[s.steps, c, s.x]; b2 = s.b(X=X); e2 = np.std([s.b(X=X, w=w) for w in W]); th = fitx(s.dv, s.s0, X, s.ce, s.W)[-2]; r = np.corrcoef(c, s.x)[0, 1]; return "%-46s hosts %5d companions %5d  b %+.3f +- %.3f | crowding in the fit as well: %+.3f +- %.3f (speed on log crowding %+.3f; crowding and gas share go together by %+.2f)" % (name, nh, len(s.i), b, e, b2, e2, th, r), (b, e, b2, e2)
if __name__ == "__main__":
    P("crowding = galaxies above log star mass 10.8 between 0.5 and 5 Mpc across, within 1,000 km/s")
    with PP(4) as p: R = list(p.map(job, range(len(JOBS))))
    for q in R: P(q[0])
    save("cgs1_after_place")
