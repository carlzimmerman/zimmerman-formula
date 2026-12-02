"""Periodic Einstein-de Sitter cold sheets and complex matter wave, k0=Hcross=across=1."""
import math

import numpy as np
from scipy import fft
from scipy.special import ndtr

PI = math.pi
BOX = 2 * PI


def growing(q, a):
    return q - a * np.sin(q), -a**1.5 * np.sin(q)


def steps(start, stop, dlog):
    n = math.ceil(math.log(stop / start) / dlog)
    grid = np.geomspace(start, stop, n + 1)
    for a, b in zip(grid, grid[1:]):
        # Exact time integrals for gravity and free streaming in EdS.
        mid = math.sqrt(a * b)
        yield (3 * (math.sqrt(mid) - math.sqrt(a)),
               2 * (1 / math.sqrt(a) - 1 / math.sqrt(b)),
               3 * (math.sqrt(b) - math.sqrt(mid)))


class Sheet:
    def __init__(self, n, ai, gravity=True, continuous=True):
        self.q = (np.arange(n) + 0.5) * BOX / n - PI
        self.x, self.p = growing(self.q, ai)
        self.gravity = gravity
        self.continuous = continuous
        self.force = self.acceleration()

    def acceleration(self):
        if not self.gravity:
            return 0.
        if self.continuous:
            # Push forward each linear q segment. Its spatial density is
            # constant between its two endpoints in either orientation.
            x = np.r_[-PI,self.x,PI]
            label_width = np.full(len(x)-1, BOX / len(self.x))
            label_width[[0,-1]] *= 0.5
            slopes = label_width / np.diff(x)
            slopes = np.asarray(slopes, dtype=np.longdouble)
            delta = np.r_[slopes[0], np.diff(slopes), -slopes[-1]]
            order = np.argsort(x, kind="stable")
            density = np.cumsum(delta[order])[:-1]
            mass = np.cumsum(density * np.diff(x[order]))
            force = np.empty_like(x)
            force[order] = x[order] + PI - np.r_[0,mass]
            # This isolated sine mode has exact reflection symmetry.
            return (force[1:-1] - force[-2:0:-1]) / 2
        rank = np.argsort(self.x, kind="stable")
        force = self.x.copy()
        force[rank] -= self.q
        return force

    def step(self, left, drift, right):
        self.p += left * self.force
        self.x += drift * self.p
        self.force = self.acceleration()
        self.p += right * self.force

    def segments(self):
        assert np.max(abs(self.x)) < PI
        return np.r_[-PI,self.x], np.r_[self.x,PI]

    def count(self, radius):
        left, right = self.segments()
        return int(np.count_nonzero((left < radius) != (right < radius)))

    def fraction(self, radius, sigma=0.):
        if sigma:
            # Label-midpoint quadrature of the Gaussian-smoothed top-hat.
            return float(np.mean(ndtr((radius-self.x)/sigma) - ndtr((-radius-self.x)/sigma)))
        left, right = self.segments()
        lo, hi = np.minimum(left,right), np.maximum(left,right)
        overlap = np.maximum(0, np.minimum(hi,radius) - np.maximum(lo,-radius))
        fraction = overlap/(hi-lo)
        fraction[[0,-1]] *= 0.5  # half a material-label interval at each boundary
        return float(np.sum(fraction)/len(self.x))

    def momenta(self, radius):
        left, right = self.segments()
        lp = np.r_[0., self.p]
        rp = np.r_[self.p, 0.]
        mask = (left < radius) != (right < radius)
        weight = (radius-left[mask])/(right[mask]-left[mask])
        return sorted((lp[mask]+weight*(rp[mask]-lp[mask])).tolist())

    def folds(self):
        pos = self.x
        maxima = np.flatnonzero((pos[1:-1]>pos[:-2]) & (pos[1:-1]>pos[2:]))+1
        minima = np.flatnonzero((pos[1:-1]<pos[:-2]) & (pos[1:-1]<pos[2:]))+1
        events = sorted([(pos[k], k, "max") for k in maxima if pos[k]>0] +
                        [(pos[k], k, "min") for k in minima if pos[k]>0], reverse=True)
        rows = []
        for i, (r,k,kind) in enumerate(events[:4]):
            outside = (r+(events[i-1][0] if i else PI))/2
            inside = (r+(events[i+1][0] if i+1 < len(events) else 0))/2
            curvature = pos[k-1]-2*pos[k]+pos[k+1]
            refined = r - (pos[k+1]-pos[k-1])**2/(8*curvature)
            rows.append(dict(radius=float(r), refined_radius=float(refined),
                             q=float(self.q[k]), p=float(self.p[k]), kind=kind,
                             outside=self.count(outside), inside=self.count(inside),
                             fraction=self.fraction(r)))
        return rows


class Wave:
    def __init__(self, n, ai, epsilon, gravity=True):
        self.eps = epsilon
        self.gravity = gravity
        self.x = BOX * np.arange(n)/n
        centered = (self.x + PI) % BOX - PI
        q = centered.copy()
        for _ in range(8):
            q -= (q-ai*np.sin(q)-centered)/(1-ai*np.cos(q))
        phase = ai**1.5 * (np.cos(q) - 0.5*ai*np.cos(q)**2)
        self.psi = np.exp(1j * phase / epsilon) / np.sqrt(1-ai*np.cos(q))
        self.k = fft.fftfreq(n, 1/n)
        self.kr = fft.rfftfreq(n, 1/n)
        self.inv_lap = np.zeros_like(self.kr)
        self.inv_lap[1:] = -1/self.kr[1:]**2
        self.V = self.potential()

    def potential(self):
        if not self.gravity:
            return 0.
        return fft.irfft(fft.rfft(abs(self.psi)**2)*self.inv_lap)

    def step(self, left, drift, right):
        self.psi *= np.exp(-1j*left*self.V/self.eps)
        self.psi = fft.ifft(fft.fft(self.psi)*np.exp(-0.5j*self.eps*drift*self.k**2))
        self.V = self.potential()
        self.psi *= np.exp(-1j*right*self.V/self.eps)

    def fraction(self, radius, sigma=0.):
        coeff = fft.rfft(abs(self.psi)**2).real / len(self.x)
        kernel = np.sinc(self.kr*radius/PI)*np.exp(-0.5*(self.kr*sigma)**2)
        return float(radius/PI*(2*np.dot(coeff,kernel)-coeff[0]-coeff[-1]*kernel[-1]))

    def local_moments(self, radius, sigma):
        offset = (self.x-radius+PI) % BOX - PI
        # |window|² has spatial variance sigma² and momentum variance eps²/(4 sigma²).
        localized = self.psi * np.exp(-0.25*(offset/sigma)**2)
        power = abs(fft.fft(localized))**2
        total = power.sum()
        return dict(negative_p_fraction=float(power[self.k<0].sum()/total),
                    positive_p_fraction=float(power[self.k>0].sum()/total),
                    zero_p_fraction=float(power[0]/total),
                    mean_p=float(self.eps*np.dot(self.k,power)/total))

    def diagnostics(self):
        power = abs(fft.fft(self.psi))**2
        phase = np.angle(np.roll(self.psi,-1) * np.conj(self.psi))
        return dict(mass=float(np.mean(abs(self.psi)**2)), rho_min=float(np.min(abs(self.psi)**2)),
                    tail_above_two_thirds_nyquist=float(np.sum(power[abs(self.k)>len(self.k)/3])/np.sum(power)),
                    winding_turns=float(phase.sum()/BOX),
                    phase_variation_turns=float(np.sum(abs(phase))/BOX),
                    max_neighbor_phase=float(max(abs(phase))))
