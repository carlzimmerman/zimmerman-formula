"""LGR2B, beside the vote: when the charge broke, the weight against the control, and how far the body ends from its place in the run without a push. python3 look.py -> look.out"""
from law import *
out = open(os.path.join(HERE, 'look.out'), 'w')
def say(x): print(x); out.write(x + '\n')
def near(o, c, R=5000.):                           # the middle of the cold matter within R of c in the control, and where the same matter's neighbourhood stands in o
    x, m = o['x'][:int(o['nc'])], o['m'][:int(o['nc'])]; q = ((x - c) ** 2).sum(1) < R * R; return (m[q, None] * x[q]).sum(0) / m[q].sum()
D = lambda a: np.sqrt((a ** 2).sum())
for f in A0:
    say(f)
    for s in (122, 131):
        for st in (1, 2):
            o, c = np.load(fnew(s, st, f, 1, 'vote')), np.load(fold('full', s, st, 'nopush', 1, 'main')); g = np.load(fold('full', s, st, f, 1, 'main')); b = o['brk']; r = b[b[:, 1] < 500]; z = zof(np.quantile(r[:, 0], [.1, .5, .9])); a, k = [q['body'][:, :2].sum(1).mean(0) for q in (o, c)]
            w0, w1 = near(o, c['xb']), near(c, c['xb'])
            say(f"  {s} body {st}: breakings inside 500 kpc, a tenth, half, nine tenths done at z {z[0]:.2f} {z[1]:.2f} {z[2]:.2f} | cold matter over the control's at 50 100 200 500 1000 kpc: {' '.join('%.2f' % q for q in (a / k)[[0, 1, 3, 5, 7]])} | ordinary matter in the body, push and control: {o['share']:.2f} {c['share']:.2f} | net push over the sum of its sizes: mean {o['net'].mean():.4f}, largest {o['net'].max():.4f} | body ends {D(o['xb'] - c['xb']):.0f} kpc from its place in the control (LGR1B's run with the older law: {D(g['xb'] - c['xb']):.0f}); the cold matter within 5 Mpc of that place has moved {D(w0 - w1):.0f}")
say(END)
