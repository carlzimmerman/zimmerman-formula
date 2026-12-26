"""GRH1, sum on paper: a push that fades with speed (FROZEN_CRITERIA.md section 1). One more charge of momentum p in a halo at rest has energy p^2/2 + Phi + Y G(p), G(0) = 1.
Rest is the lowest state at the deepest place of the biggest halo that is at rest only if G(p) >= 1 - p^2/(2 Yd). How much of the host's push must then be left on the measured satellites, for the G that fades as fast as is allowed?
Satellites: nearest and farthest point of their orbits in SDR1's sdr1_list.out (host 6.6e10 Msun on the law). Information only; footings never pooled."""
import os, re, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); G = 4.30092e-6; KPC = 3.0856776e16; S = open(HERE + '/../../closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_list.out').read().split('\n'); out = open(HERE + '/paper_speed_gate.out', 'w')
def say(x): print(x); out.write(x + '\n')
sat = [(m[1], float(m[2]), float(m[3]), float(m[4])) for m in (re.match(r'(\S+).*now at (\d+) kpc, orbit without drag (\d+) to (\d+)', s) for s in S) if m]
r = np.geomspace(.5, 3000, 40000)
def host(a0, Mb, a):
    """depth of the calm charge's push Y(r), and the pull's potential, law out to where the own pull is 0.0741 a0, no cold charge beyond (kind to a fast satellite)"""
    b = G * Mb * (r / (r + a)) ** 2 / r ** 2; g = .5 * (b + np.sqrt(b * b + 4 * a0 * b)); c = g - b; i = np.argmax((c < .0741 * a0) & (r > 5)); N = c[i] * r[i] ** 2 / G; c = np.where(r <= r[i], c, G * N / r ** 2); h = np.where(r <= r[i], g, 0)
    I = lambda y: np.concatenate([np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(r))[::-1])[::-1], [0]]); return I(h), -I(b + c) - G * (Mb + N) / r[-1], r[i]
for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    a0 = a * 1e-6 * KPC * 1e3   # km^2/s^2 per kpc
    Y, P, R = host(a0, 6.6e10, 2.5); Yb = host(a0, 3e11, 11 / (1 + 2 ** .5))[0]; at = lambda y, x: float(np.interp(x, r, y))
    for name, Yd in (('the Galaxy itself, at 2 kpc', at(Y, 2.)), ('a galaxy of 3e11 Msun, at 2 kpc', at(Yb, 2.))):
        L = []
        for n, now, lo, hi in sat:
            lo, hi = min(lo, now), max(hi, now * 1.001)
            if now > R: continue
            a_, b_ = at(P, lo), at(P, hi); J2 = 2 * (b_ - a_) / (1 / lo ** 2 - 1 / hi ** 2); E = a_ + J2 / 2 / lo ** 2; v = (2 * (E - at(P, now))) ** .5; p = v / (1 - at(Y, now) / Yd); L.append((max(0, 1 - p * p / 2 / Yd), n, v, p))
        x = np.array([q[0] for q in L]); say(f'{f}: deepest charge at rest: {name}, (2 Y)^(1/2) {(2 * Yd) ** .5:.0f} km/s. {len(L)} satellites inside R = {R:.0f} kpc, speeds {min(q[2] for q in L):.0f} to {max(q[2] for q in L):.0f}: share of the push left at least {x.min():.2f} ({L[int(x.argmin())][1]}), middle {np.median(x):.2f}; below 0.2: {(x < .2).sum()}, below 0.5: {(x < .5).sum()}')
say('HPS1: about 0.1 of the push can be borne; at 0.2 a third to a half of the satellites run are broken, at 0.5 nearly all.'); say('GRH1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled')
