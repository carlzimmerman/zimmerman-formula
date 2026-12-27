"""Why no switch is quick enough, by hand (LINE_SWITCH.md). A place lights if the kick pays A.g_c - g_c^2/2.
Far from any galaxy that is (1/2 + 1/5.41) g_c^2: the kick pays up to a cold pull of sqrt(eps/0.685). In a cluster the cold pull is far above that. So a place lights only where A.g_c is about zero or below: where the galaxy's pull g, turned against the cluster's pull A_c, beats it: g cos(angle) > A_c, the angle taken from the way ahead.
Straight ahead this ends where g = A_c. Far out in the law g goes as 1/r, so sideways the lit front reaches r sin(angle) = r_front sin cos, at most HALF of r_front. The galaxy flies down the middle of a lit tube of that radius. No switch time enters. python3 by_hand.py"""
import sys; sys.argv = ['x']
import numpy as np, rest_one as O
for f in O.A0:
    c = O.cluster(f, 14.25); a = O.A0[f]; eps = 1.5 * O.MARK * (300 / O.KMS)**2; print(f'{f}: a kick of 300 pays for a cold pull of {(eps / (.5 + 1 / 5.41))**.5 / a:.3f} a0 far from any galaxy')
    for D in (3000., 2000., 1500., 1000.):
        gb, gc = [float(c.g(np.array(D), k)) for k in (0, 1)]; r = np.geomspace(1, 600, 3000); o = []
        for x in O.RE: y = O.Galaxy(f, x, 'path').at(None).g(r, 0); w = y / 2 + np.sqrt(y * y / 4 + a * y); b = r[np.argmax(w < gb + gc)]; o.append(f'10^{x:g} {b:.0f} / {b / 2:.0f}')
        print(f'   {D:.0f} kpc from the centre: cold pull {gc / a:.2f}, whole pull {(gb + gc) / a:.2f} a0; lit straight ahead / radius of the lit tube, kpc: ' + ', '.join(o))
