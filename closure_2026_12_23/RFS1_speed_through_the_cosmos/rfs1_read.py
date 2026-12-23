"""RFS1: the reading by the frozen rules. python3 -B -W ignore rfs1_read.py canonical|alt -> rfs1_read_<footing>.out, .json"""
from rfs1_lib import *; ft = sys.argv[1]; rng = np.random.default_rng(77); O = {}; Q = sets(ft)
def turn(rng):
    while True:
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        if 2 * np.degrees(np.arccos(abs(q[0]))) > 30: break
    a, b, c, d = q; return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
TR = [turn(rng) for _ in range(200)]
def read(Q, regs, use=None, turns=0, xi=(0,)):
    f4, f8 = fit(Q, regs, use=use, side=40.), fit(Q, regs, use=use, side=80., seed=4); T = []
    for R in TR[:turns]:
        for q in Q: q.v = vel(q.u @ R.T, q.D) @ R; q.x = (q.v ** 2).sum(1) / W0 ** 2
        T.append(solve(*table_(Q, regs, use=use)[:2]))
    for q in Q: q.v = vel(q.u, q.D); q.x = (q.v ** 2).sum(1) / W0 ** 2
    t = np.std(T, 0) if turns else np.zeros_like(f4["b"]); return dict(b=f4["b"], c40=f4["cubes"], c80=f8["cubes"], sh=f4["shuffle"], turn=t, tmean=np.mean(T, 0) if turns else t, es=np.max([f4["cubes"], f8["cubes"], f4["shuffle"], t], 0), n=f4["n"], T=np.array(T))
def word(b, es): e = np.hypot(es, .007); lo, hi = beta((b - 2 * e) / .8), beta((b + 2 * e) / .8); return e, lo, hi, "KNOWS ITS SPEED" if abs(b) >= 3 * e else "DOES NOT, BELOW 10 PER CENT" if abs(b) <= 2 * e and lo > -.1 and hi < .1 else "CANNOT TELL"
def line(lab, r, i=0, star=False): b, es = r["b"][i], r["es"][i]; e, lo, hi, w = word(b, es); say(f"{lab:44s} b {b:+.4f} +- {es:.4f} (cubes 40 {r['c40'][i]:.4f}, 80 {r['c80'][i]:.4f}, dealt again {r['sh'][i]:.4f}, turned {r['turn'][i]:.4f})  total {e:.4f}  beta {beta(b):+.3f}, limits {lo:+.3f} to {hi:+.3f}  n {r['n']}  {w}"); O[lab] = dict(b=float(b), es=float(es), e=float(e), lo=float(lo), hi=float(hi), word=w, n=int(r["n"]), star=star); return r
say(ft); r = line("MAIN", read(Q, main, turns=200)); say(f"   crowding beside it: q {r['b'][1]:+.4f} +- {max(r['c40'][1], r['c80'][1], r['sh'][1]):.4f};  turned maps: mean b {r['tmean'][0]:+.4f}"); b, e = r["b"][0], O["MAIN"]["e"]; up = beta((b + 3 * e) / .8); say(f"   clock window of KM1 (+0.11 to +0.27): upper end at 3 errors {up:+.3f}:", "SHUT" if up < .11 else "OPEN"); O["clock"] = float(up)
pl = [q.e + np.log10(1.11) * q.x * q.S / q.sp for q in Q]; say(f"   +11 per cent planted in the real misses: b moves by {solve(*table_(Q, main, pl)[:2])[0] - b:+.4f} (planted {np.log10(1.11):+.4f})")
F_, OLD = ("one", "edge", "cf4"), ("oldF", "oldA"); line("* crowding not held", read(Q, lambda q: [q.x]), star=True)
for lab, s in (("* old sets only", OLD), ("* fresh sets only", F_)): line(lab, read([q for q in Q if q.tag in s], main), star=True)
for t in F_ + OLD: line(f"without {t}", read([q for q in Q if q.tag != t], main))
x9 = np.quantile(np.concatenate([q.x for q in Q]), .9)
for q in Q: q.lone = lone(q.P); q.rat = np.log10(q.D / (np.asarray(cmb(q.d.ra, q.d.dec, q.d.cz)) / 70)); q.los = (q.v * q.u).sum(1)
for lab, u in (("* nearer than 60 Mpc", lambda q: q.D < 60), ("* beyond 60 Mpc", lambda q: q.D >= 60), ("* fastest tenth out", lambda q: q.x < x9), ("* lone discs only", lambda q: q.lone)): line(lab, read(Q, main, use=u), star=True)
line("* map's own shift of distance beside it", read(Q, lambda q: [q.x, q.y, q.rat]), star=True); line("* three sky directions beside it", read(Q, lambda q: [q.x, q.y] + list(q.u.T)), star=True)
two = read(Q, lambda q: [q.los ** 2 / W0 ** 2, q.x - q.los ** 2 / W0 ** 2, q.y], turns=0); line("along the line of sight, own b", two, 0); line("across the line of sight, own b", two, 1)
ed = np.quantile(np.concatenate([q.x for q in Q]), [0, .2, .4, .6, .8, 1]); ed[-1] += 1; st = read(Q, lambda q: [((q.x >= ed[i]) & (q.x < ed[i + 1])) * 1. for i in range(1, 5)] + [q.y]); say("log a0 in steps of speed, slowest fifth = 0; edges km/s " + " / ".join(f"{600 * np.sqrt(v):.0f}" for v in ed[1:-1]) + ":  " + "  ".join(f"{st['b'][i]:+.4f} +- {st['es'][i]:.4f}" for i in range(4)))
fr = lambda q: [q.x, q.y] + [q.v[:, i] / W0 for i in range(3)]; f = read(Q, fr, turns=200); C = np.linalg.inv(np.cov(f["T"][:, 2:].T)); m = f["T"][:, 2:].mean(0); c2 = lambda v: float((v - m) @ C @ (v - m)); s = c2(f["b"][2:]); say(f"another frame? three parts of the velocity added: {np.round(f['b'][2:], 4)} per 600 km/s, chi-square {s:.1f} for 3, reached by {np.mean([c2(v) >= s for v in f['T'][:, 2:]]):.2f} of the turned maps; b(x) then {f['b'][0]:+.4f} +- {f['es'][0]:.4f}")
for R in (4., 16.):
    for q in Q: q.y2 = crowd(q.d.ra, q.d.dec, np.asarray(cmb(q.d.ra, q.d.dec, q.d.cz)) / 70, q.d.cz.values, R=R, arcmin=1., dv=300.)
    line(f"attack: crowding within {R:.0f} Mpc held too", read(Q, lambda q: [q.x, q.y, q.y2]))
for lab, kw, star in (("width W50", dict(how="W50"), False), ("* line shape and disc size out", dict(extra=("shape", "size")), True), ("* plain cz / 70 distances", dict(mode="cz"), True)): line(lab, read(sets(ft, **kw), main), star=star)
save(f"rfs1_read_{ft}.out"); json.dump(O, open(HERE + f"/rfs1_read_{ft}.json", "w"), indent=1)
