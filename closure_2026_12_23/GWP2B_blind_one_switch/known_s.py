"""GWP2B: is the random speed s measured right? Planted populations. python3 known_s.py -> known_s.out"""
from model import *
out = open(os.path.join(HERE, 'known_s.out'), 'w'); rng = np.random.default_rng(3); n = 20000
def say(x): print(x); out.write(x + '\n')
def meas(r, vr, vt, nmin=4, sline=0, m=None):
    p = P(); p.sc, p.swin, p.nmin, p.sline = 250 * VK, .05, nmin, sline; m = np.ones(n) if m is None else m; s = np.zeros(n); L = vt * r
    lib.test_s.restype = C.c_double; lib.test_s(C.byref(p), n, ptr(r), ptr(vr), ptr(m), ptr(L), ptr(s)); return s[(np.argsort(np.argsort(r)) > 200) & (np.argsort(np.argsort(r)) < n - 200)] / VK
r = 10 * 300 ** rng.random(n); g = lambda s: rng.normal(0, s * VK, n); ok = True
def line(nm, s, want, tol):
    global ok; q = np.sqrt((s ** 2).mean()); good = abs(q - want) <= tol; ok &= good; say(f'{nm}: s {q:.1f} km/s (5 to 95 per cent {np.percentile(s, 5):.0f} to {np.percentile(s, 95):.0f}), asked {want:.1f}: {"PASS" if good else "FAIL"}')
for s0 in (50., 250., 800.): line(f'alike in all directions, {s0:.0f} in each', meas(r, g(s0), np.hypot(g(s0), g(s0))), s0, .02 * s0)
line('the same with a common inward speed of 1000', meas(r, g(250) - 1000 * VK, np.hypot(g(250), g(250))), 250, 5)
line('unequal weights', meas(r, g(250), np.hypot(g(250), g(250)), m=rng.random(n) + .1), 250, 5)
line('radial only, 250', meas(r, g(250), np.zeros(n)), 250 / 3 ** .5, 4)
line('two streams passing at +-800, no other motion', meas(r, np.where(rng.random(n) < .5, 800., -800.) * VK, np.zeros(n)), 800 / 3 ** .5, 8)
line('one cold stream falling as r^-1/2, 1000 at 100 kpc', meas(r, -1000 * VK * (100 / r) ** .5, np.zeros(n)), 0, 10)
line('the same, spread about a line', meas(r, -1000 * VK * (100 / r) ** .5, np.zeros(n), sline=1), 0, 2)
line('one cold stream, 1000 falling, with sideways motion 350', meas(r, np.full(n, -1000 * VK), np.full(n, 350 * VK)), 350 / 3 ** .5, 2)
say('KNOWN ANSWER s: ' + ('PASS' if ok else 'FAIL'))
