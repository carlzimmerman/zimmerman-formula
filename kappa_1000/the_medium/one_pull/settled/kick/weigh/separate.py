"""Why the push sits in thin shells. By hand, after the first runs, no vote. In LINE_WEIGH.md the clock's energy e at a place hangs on how dense the matter is there, through the tide: M = m/(1 - a/3)^2, a = 4 pi r^3 rho/m. So a bit of matter carries a price w = d(energy)/d(rho) = e' s' 2 r^3/((3 - a) G m), s' = ds/dlnM.
e' (the change of e with h) has a STEP at h = 1/2, where the cold pull is fully counted and the law has not begun: 2 A g_c below, -2 a0 A above. So w jumps there, down as the density grows: a place just denser draws matter in, a place just thinner pushes it off. Matter of about that density parts into dense dark layers and thin lit ones, as steam and water do. The jump, as a speed sqrt(2 dw), against the speed the matter has.
The density at which it happens: where M reads the middle of the step (h = 1/2), as a share of the mean density inside. python3 -W ignore separate.py > separate.out"""
import math
G, KMS = 4.49850e-6, .977792; ACC = 3.0857e19 / 3.15576e16**2; MID, SL = (12.5 + 13.28) / 2 * math.log(10), 1.5 / (.78 * math.log(10))
for f, a0 in (('canonical', 9.3603e-11 / ACC), ('alt', 1.1312e-10 / ACC)):
    print(f'== {f}: ordinary mass, radius, cold matter inside over ordinary')
    for lm, r, cold in ((10., 40., 1.5), (10., 100., 7.), (10.5, 100., 3.8), (11., 100., 1.3), (11., 200., 4.7), (11., 300., 10.), (11.5, 100., .3), (11.5, 200., 1.5), (11.5, 300., 5.)):
        m = 10**lm * (1 + cold); a = 3 * (1 - math.exp((math.log(m) - MID) / 2)); gb, gc = G * 10**lm / r**2, G * cold * 10**lm / r**2; A = (gb + math.sqrt(gb * gb + 4 * a0 * gb)) / 2; dw = 2 * A * (gc + a0) * SL * 2 * r**3 / ((3 - a) * G * m)
        print(f'   10^{lm:g} Msun, {r:.0f} kpc, {cold:g}: at {a / 3:.2f} of the mean density inside; jump worth {math.sqrt(2 * dw) * KMS:.0f} km/s; matter circles there at {math.sqrt(A * r) * KMS:.0f} km/s')
