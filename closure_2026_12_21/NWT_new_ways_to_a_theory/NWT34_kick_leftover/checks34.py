"""NWT34 section 3: C1 single shell, C2 Plummer sphere, C3 energy, C4 convergence, C5 no-kick lump.  exit 0 if all pass."""
import sys, json
from lib34 import *
import grid34 as g; from lib34 import _p
CAL = json.load(open(os.path.join(HERE, "cal34.json"))); bad = []
def say(n, ok, s): print(f"{n} {'PASS' if ok else 'FAIL'}: {s}", flush=True); bad.append(n) if not ok else None
# C1 collapse time of single shells: exact radial motion of the start (turnaround) against D(z_c)
M = np.full(4, 1e12); zc = np.array([5., 2., 1., .3]); d0 = DC * D0 / D(1 / (1 + zc)); r, v, tta, rta = start(M, d0, float(t_of_a(1 / 61))); q = 2 * tta / t_of_a(1 / (1 + zc))
say("C1", np.all(abs(q - 1) < .012), f"collapse time over set time at z 5, 2, 1, 0.3: {np.round(q,4)}")
# C2 Plummer
def plummer(n=6000, b=50., MT=1e12, rng=np.random.default_rng(5)):
    r = b / np.sqrt(((np.arange(n) + .5) / n) ** (-2 / 3) - 1); q = []
    while len(q) < n: x, y = rng.random(2); q += [x] if 0.1 * y < x * x * (1 - x * x) ** 3.5 else []
    v = np.array(q) * np.sqrt(2 * G * MT) * (r * r + b * b) ** -.25; mu = 2 * rng.random(n) - 1; return r, v * mu, v * np.sqrt(1 - mu ** 2), np.full(n, MT / n)
r, vr, vt, m = plummer(); n = len(r); L = Lump.__new__(Lump); ng = 800; tt = np.linspace(0, 10 / GYR, 801); l0 = math.log(.05); dl = (math.log(2e4) - l0) / (ng - 1); pr = Par(G, 1e-9, 0., 0., .1, 0., .05, l0, dl, 1e9, 0., n, ng, 800, 0, 0, 1, 0, 0)
z = np.zeros(n); x = r.copy(); y = z.copy(); vx = vr.copy(); vy = vt.copy(); inf = np.full(n, 1e30); Ma = np.empty((1, ng)); rs = np.empty((1, n)); Et = np.zeros(1600); i0 = np.zeros(n, np.int32); ze = np.zeros(801); led = np.zeros(3); ns = ct.c_int64()
LIB.run34(ct.byref(pr), _p(tt), _p(x), _p(y), _p(vx), _p(vy), _p(m), _p(inf), _p(inf), _p(z), _p(z), _p(inf), _p(z), _p(i0), ct.c_double(0), ct.c_double(0), _p(z), _p(z), None, _p(ze), _p(ze), _p(np.array([9.5 / GYR])), _p(np.array([10. / GYR])), _p(Ma), _p(rs), None, _p(np.zeros(n, np.int32)), _p(z.copy()), _p(z.copy() - 1), _p(z.copy()), _p(led), _p(Et), ct.byref(ns))
rg = np.exp(l0 + dl * np.arange(ng)); R = np.array([20., 50., 100., 200.]); f = np.interp(R, rg, Ma[0]) / 1e12 * (1 + (50 / R) ** 2) ** 1.5; Es = Et.reshape(-1, 2).sum(1)
say("C2", np.all(abs(f - 1) < .03) and abs(Es[-1] / Es[1] - 1) < .01, f"Plummer after 10 Gyr, mass over start at 20, 50, 100, 200 kpc {np.round(f,3)}; energy change {Es[-1]/Es[1]-1:+.4f}")
# C3 energy
c = CAL["1e+13"]; L = Lump(1e13, N=6000, k0=c["k0"], p=c["p"], q=c["q"]); e = (L0 := L.run(energy=True))["E"].reshape(-1, 2); dE = e[-1].sum() - e[0].sum() - (L0["led"][0] + L0["led"][2]) * (1 + QB) * 0 - L0["led"][0] - L0["led"][2]
say("C3", abs(dE / e[-1, 1]) < .01, f"no-kick energy change after what turnaround speeds and the wall add, over the potential energy: {dE/e[-1,1]:+.4f}")
# C5
wr = 0
for k, c in CAL.items():
    M0 = float(k); w = []; 
    for sd in (11, 12):                                             # seeds not used in the calibration
        L = Lump(M0, seed=sd, N=6000, k0=c["k0"], p=c["p"], q=c["q"]); L.Mb = None; ru = L.run(); ro = []
        for o, zz in enumerate(ZOUT):
            tot = ru["M"][o] * (1 + QB); r2, m2 = L.so(tot, zz, 200.); cc = ctarget(m2, zz); rs_ = r200(float(Mz(M0, zz)), zz); rr = [x for x in RADII if .02 * rs_ <= x <= .97 * rs_] + [L.so(tot, zz, D_)[0] for D_ in (2500., 500., 200.)]; ro.append([m2 / float(Mz(M0, zz))] + [L.cum(tot, x) / (m2 * mnfw(cc * x / r2) / mnfw(cc)) for x in rr])
        w.append(ro)
    a = [np.mean([x[o] for x in w], 0) for o in range(3)]; d = float(np.max(np.abs(a[0] - 1))); wr = max(wr, d); print(f"   {k}: z0 M200/standard {a[0][0]:.2f} mass/NFW {np.round(a[0][1:],2)} worst {d:.2f} | z1 {np.round(a[1],2)} | z2 {np.round(a[2],2)}", flush=True)
say("C5", wr <= .20, f"no-kick lump today: worst distance from standard mass or NFW {wr:.2f}")
# C4
K = [("K1", 1e11, 300.), ("K1", 1e12, 550.), ("K2", 1., 500.), ("K3", 15., 400.)]; w4 = 0
for M0 in (1e12, 1e14):
    b = g.main(M0, K=K, N=5000, seeds=(1, 2, 3, 4))["keep"]; s0 = b.std(1, ddof=1).max(axis=(1, 2)) / 2; b = b.mean(1)
    for nm, kw in (("N x2", dict(N=10000)), ("half step", dict(dtmax=.0125, dlnt=.004, eta=.025)), ("grid x2", dict(ng=1600)), ("box x2", dict(box=60., N=6000))):
        a = dict(N=5000); a.update(kw); q = g.main(M0, K=K, seeds=(1, 2, 3, 4), **a)["keep"].mean(1); d = np.abs(q - b)[:, 0]; sl = slice(1, None) if M0 > 5e13 else slice(0, None); w = d[:, sl].max(); w4 = max(w4, w); print(f"   {M0:.0e} {nm}: largest move of the kept share today {w:.3f} (10 kpc: {d[:,0].max():.3f}); seed error {s0.max():.3f}", flush=True)
say("C4", w4 <= .03, f"largest move {w4:.3f}")
print("ALL PASS" if not bad else "FAILED: " + " ".join(bad)); sys.exit(len(bad))
