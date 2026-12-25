"""GFL2B choice of starts, section 3 of GFL2's page, from runs without a push only. No pull against the law is worked out here. pick.py -> pick.out"""
from run import *
LG = []
def say(x): print(x, flush=True); LG.append(x)
def look(s):
    o = np.load(fn(s, 'main', 'none', 1)); W = o['m200'][-1][0]; q = quiet(o); nl, m = int(o['nl']), float(o['m'][0]); r = np.sqrt(((o['x'] - o['xe']) ** 2).sum(1)); d1 = BOX / 128
    z2 = [(M, float(np.median(r[a]))) for a, M in lumps(o['x2'], m, .2 * d1 / 3) if M >= .09]; mine = [M for M, d in z2 if d < 225]
    near = np.where(r[:nl] < 1200)[0]; L = [(M, float(np.median(r[near[a]]))) for a, M in lumps(o['x'][near], m, .2 * d1)]; own = min(range(len(L)), key=lambda k: L[k][1] if L[k][0] > .1 * W else 1e9); oth = max([M for k, (M, d) in enumerate(L) if k != own and d < 500], default=0.); hv = o['M'][-1, 2, np.searchsorted(RAD, 200.)] / o['M'][-1, :2, np.searchsorted(RAD, 200.)].sum()
    t = [35 <= W * 10 <= 100, max(q) <= .15, len(mine) >= 3 and max(mine) < .5 * W, oth <= .25 * W, float(o['off']) < 10, hv < .02]
    say(f"{s}: M200 {W * 10:.1f} times the ordinary mass (R200 {o['m200'][-1][1]:.0f} kpc) | strays {q[0]:.3f} {q[1]:.3f} | lumps of 9e10 Msun or more at redshift 2 that end inside: {len(mine)} ({' '.join('%.2f' % (M / W) for M in mine[:8])} of M200) | largest other lump within 500 kpc {oth / W:.3f} of M200 | densest place {float(o['off']):.1f} kpc off | heavy points {hv:.4f} | {'TAKEN' if all(t) else 'left out by rule ' + ', '.join(str(k + 1) for k, y in enumerate(t) if not y)}"); return all(t)
def starts():
    got = []
    for s in range(1001, 1061):
        if os.path.exists(fn(s, 'main', 'none', 1)) and look(s): got.append(s)
    return got
if __name__ == '__main__':
    for s in range(1001, 1061):
        if os.path.exists(fn('coarse', s)): o = np.load(fn('coarse', s)); q = quiet(o); W = o['m200'][-1][0] * 10; say(f"coarse {s}: M200 {W:.1f}, strays {q[0]:.2f} {q[1]:.2f} | {'stays in' if 28 <= W <= 110 and max(q) <= .35 else 'left out'}")
    g = starts(); say(f'taken, in order: {g[:3]}'); say(END); open(os.path.join(HERE, 'pick.out'), 'w').write('\n'.join(LG) + '\n')
    def settled(s):                                                             # left out by the coarse run, or its last clean fine run is whole
        if os.path.exists(fn(s, 'main', 'none', 1)): return True
        if not os.path.exists(fn('coarse', s)): return False
        o = np.load(fn('coarse', s)); W = o['m200'][-1][0] * 10; return not (28 <= W <= 110 and max(quiet(o)) <= .35)
    wait = [s for s in range(1001, g[2]) if not settled(s)] if len(g) >= 3 else []; print('earlier seeds not yet settled:', wait)
    if len(g) >= 3 and not wait: open(os.path.join(HERE, 'starts.txt'), 'w').write(' '.join(map(str, g[:3])) + '\n')
