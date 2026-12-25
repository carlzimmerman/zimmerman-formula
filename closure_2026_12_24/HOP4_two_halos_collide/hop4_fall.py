"""HOP4 D29, a sum beside: how fast can a real pair have fallen? Two point masses fly apart from one point at time 0, turn round at D and fall back to touching, d = R1 + R2 (radial, total mass as today, no dark energy).
Which D, and which share of the speed of escape at d, for a pair that touches at time t? python3 -B hop4_fall.py -> hop4_fall.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import math, os
G = 4.49852e-6; OUT = []
def say(s): print(s); OUT.append(s)
def when(D, d, M): x = d / D; return math.sqrt(D ** 3 / (2 * G * M)) * (math.pi / 2 + math.sqrt(x * (1 - x)) + math.acos(math.sqrt(x)))
def turn(t, d, M):
    a, b = d * (1 + 1e-9), 1e5
    if when(a, d, M) > t: return None
    for _ in range(200): c = .5 * (a + b); a, b = (c, b) if when(c, d, M) < t else (a, c)
    return a
for f, a0, R in (('canonical', 9.3603e-11, 155.2), ('alt', 1.1312e-10, 140.9)):
    A = a0 * 3.24078e-20 * (3.15576e16) ** 2
    for name, m, s in (('equal', 1e11, .5), ('one to three', 1e11, .25), ('Andromeda, share 0.15', 1e11, .15)):
        tot = lambda mb, r: math.sqrt(G * mb * A) * r / G   # what the law asks inside R, the ordinary matter with it
        r = [R * math.sqrt(q * m / 1e11) for q in (s, 1 - s)]; d = sum(r); M = tot(s * m, r[0]) + tot((1 - s) * m, r[1])
        say('%s, %s: touch at %.0f kpc, %.2e Msun in all, speed of escape there %.0f km/s; 0.88 of it is from rest at %.0f kpc, 0.75 at %.0f' % (f, name, d, M, math.sqrt(2 * G * M / d) / 1.02271, d / (1 - .88 ** 2), d / (1 - .75 ** 2)))
        for t in (3, 6, 9, 11.8, 13.8):
            D = turn(t, d, M); say('    touches at %4.1f billion years: %s' % (t, 'too early, the pair is not yet apart' if D is None else 'turned round at %.0f kpc, falls with %.2f of the speed of escape' % (D, math.sqrt(1 - d / D))))
say('HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(os.path.dirname(os.path.abspath(__file__)) + '/hop4_fall.out', 'w').write('\n'.join(OUT) + '\n')
