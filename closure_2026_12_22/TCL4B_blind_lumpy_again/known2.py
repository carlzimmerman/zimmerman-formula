"""TCL4 blind: known answer (2) again. The first try (known.out) missed its line of 1 per cent at two places by 1.2 and 1.5 per cent, but only 1.3 per cent of
its random points fell into the ball: its own sampling error was 0.5 to 0.6 per cent. The formula is not changed. Here every random point lies in the part
of the body that can reach the ball (inside d + 100 kpc), other random numbers, and the line stays 1 per cent. -> known2.out"""
from lib import *
OUT = open(os.path.join(ME, 'known2.out'), 'w'); rng = np.random.default_rng(77); n = 6000000; ok = True
def say(s): print(s); OUT.write(s + '\n')
for Rb in (2000., 1500.):
    for d in (0., 50., 100., 300.):
        top_ = np.interp((d + 100) * 2000 / Rb, UU, FU); u = np.interp(rng.random(n) * top_, FU, UU) * Rb / 2000; c = rng.uniform(-1, 1, n)
        k = (u * u + d * d - 2 * u * d * c < 1e4).mean(); e = np.sqrt(k * (1 - k) / n) * top_; k *= top_; q = bodymass(100., d, Rb, 1.)[0]; ok &= abs(q / k - 1) < .01
        say(f'(2) {d:.0f} kpc off, R_b {Rb:.0f}: formula {q:.6f}, sampled {k:.6f} +- {e:.6f}, {100 * (q / k - 1):+.2f} per cent')
say(f"(2) {'PASS' if ok else 'FAIL'} (line 1 per cent)"); say('TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled')
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
