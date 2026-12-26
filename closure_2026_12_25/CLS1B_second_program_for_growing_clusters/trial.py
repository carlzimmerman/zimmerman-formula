"""CLS1B: does the program run through, and how long does a step take? LGR1B's group start 122 with gas alone (no cluster, no vote), under the set, coarse points, to a given age. python3 trial.py AGE [N|J] -> trial.out"""
from grow import *
B = dict(body(1), z=.02); lib.ZOBS = .02; x, v, m, nc, t0, info = begin(122, B); link = .4 * box(B) / NG; rd = sys.argv[2] if len(sys.argv) > 2 else 'N'
S = Halos(x, v, m, nc, t0, B, 'canonical', reading=rd, link=link, eps=10., seed=1); T = time.time(); L = []; body_ = False; out = open(os.path.join(ME, 'trial.out'), 'a')
def say(s): print(s, flush=True); out.write(s + '\n'); out.flush()
say(f'group start 122, {len(x)} points, reading {rd}'); p0 = (S.m[:, None] * S.v).sum(0)
for q in np.arange(1., float(sys.argv[1]) + .01, 1.):
    while S.t < q - 1e-9:
        if not body_ and S.t >= age(2.) - 1e-9: S.startbody(link / 3); body_ = True
        S.step(min(q, age(2.) if not body_ else q))
    c = S.calm > 0; e = S.info; isl = S.hlead; ow = S.own[c]
    say(f"  t {S.t:.1f}: {time.time() - T:.0f} s, {S.n} large steps, active {S.nact / S.n / len(S.x):.2f}; halos {e['led']}, inside others {e['inside']}, new {e['new']}, escaped {e['escaped']}; of the calm: settled {S.sett.sum() / c.sum():.2f}, loose with a halo {((ow > 0) & ~S.sett[c]).mean():.2f}; broken {1 - c.mean():.4f}; pushed {(np.sqrt((S.p[:nc][c] ** 2).sum(1)) > 0).mean():.2f}; touches {S.led[0]:.0f}, between halos {S.ex[2]:.0f}, barred {S.ex[3]:.0f}, settled spared {S.ex[1]:.0f}; looking {S.tl[0] / S.tl[2]:.2f} + {S.tl[1] / S.tl[2]:.2f} s; great {S.great}, M {S.hM[S.great]:.2f}; marks used {S.nh}; heaviest halos' M {np.sort(S.hM[np.unique(ow[ow > 0])])[::-1][:5].round(2)}; mlx cache {mx.get_cache_memory() / 2 ** 20:.0f} active {mx.get_active_memory() / 2 ** 20:.0f} MB")
O = {k: [] for k in ('dens', 'body', 'mb', 'off', 't', 'cen', 'xb', 'small', 'net')}; snap(S, O); snap(S, O); ck = os.path.join(DATA, 'trial.ck'); S.save(ck, ([('snap', 99.)], O)); w = S.x.copy(); st, O2 = S.load(ck); S.step(S.t + .02); S.step(S.t + .02); keepall(os.path.join(DATA, 'trial.npz'), S, {k: np.array(v) for k, v in O2.items()}, tries=1, clean=True); o = np.load(os.path.join(DATA, 'trial.npz'))
say(f"  readings, stored state and end file work: {o['dens'].shape}, {len(o.files)} entries, stops {st}, heavy {heavy(o):.3f}, k is a number {np.isfinite(kval(o, 'canonical'))}, places moved after going on {np.abs(S.x - w[:len(S.x)]).max() > 0 if len(S.x) == len(w) else 'yes, ordinary points joined'}"); say(END)
