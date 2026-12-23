"""EDG: the same medium at five fillings; apply the table of ADDENDUM_A2 (written before any filling was looked at). numpy only."""
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); MUT = os.environ.get('EDG_MUTATE') == '1'
d = np.loadtxt(os.path.join(H, 'fillings.dat'))       # filling N seed y history sweeps sign P Pside energy mean(1/h) share rises
if MUT: d[:, 0] = np.array([.3, .2, .1, .05, 0])[np.argmin(np.abs(d[:, :1] - np.array([0, .05, .1, .2, .3])), 1)]   # altered: order of the fillings turned round (the first control, all answers shuffled, was only noise and read FLAT too)
F = sorted(set(d[:, 0])); s = {}
print('b/g, the share of the matter pull that is left (form B: 0.091, 0.231, 0.500)\n filling  boxes   at 0.1 a0          at 0.3 a0          at 1 a0')
for f in F:
    for y in (.1, .3, 1):
        p = 1 - d[(d[:, 0] == f) & np.isclose(d[:, 3], y), 7]/y; s[f, y] = (p.mean(), p.std(ddof=1)/len(p)**.5); n = len(p)
    print(f'  {f:5g}   {n:3d}   ' + '   '.join(f'{s[f, y][0]:+.3f} +- {s[f, y][1]:.3f}' for y in (.1, .3, 1)))
low = lambda f: s[f, .1][0] - 2*s[f, .1][1] < .05 and s[f, .1][0] + 2*s[f, .1][1] > 0                  # near zero, not clearly negative
grow = lambda f: s[f, .3][0] >= 2*s[f, .1][0] and s[f, .3][0] > .05
flat = lambda f: s[f, .1][0] < 2*s[f, .1][1] and s[f, .3][0] < 2*s[f, .3][1]
a, b = s[F[0], .1], s[F[-1], .1]; word = 'NONE OF THE NAMED WORDS'
if any(all(low(f) and grow(f) for f in F[i:i + 3]) for i in range(3)): word = 'EDGE BY ITSELF'
elif flat(F[-1]): word = 'FLAT'
elif all(abs(s[f, .1][0] - a[0]) < 2*np.hypot(s[f, .1][1], a[1]) for f in F): word = 'NO EFFECT'
elif b[0] - a[0] > 2*np.hypot(a[1], b[1]): word = 'FURTHER UNDER'
i = F.index(.05); lb = [(y, *s[.05, y]) for y in (.3, 1)]; pw = np.log(lb[1][1]/(lb[0][1]*.3))/np.log(1/.3); er = np.hypot(lb[0][2]/lb[0][1], lb[1][2]/lb[1][1])/np.log(1/.3)
print(f'power of b in g between 0.3 and 1 a0 at filling 0.05: {pw:.2f} +- {er:.2f} (form B over the same pulls {np.log(.5/(.3*.3/1.3))/np.log(1/.3):.2f})')
print('energy, V in a0^2/(8 pi G) = 2 E: ' + ', '.join(f'{f:g}: {2*d[(d[:, 0] == f) & np.isclose(d[:, 3], .1), 9].mean():.2f}' for f in F))
print('reading:', word); ok = d[:, 12].sum() == 0; print('  PASS' if ok else '  FAIL', ' energy never rose in a stop')
W = os.path.join(H, 'word.txt')
if MUT: same = open(W).read().strip() == word; print('  PASS' if same else '  FAIL', ' same reading as the real order (must FAIL here)'); ok = ok and same
else: open(W, 'w').write(word + '\n')
sys.exit(0 if ok else 1)
