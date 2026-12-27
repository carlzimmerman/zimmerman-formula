# A cluster with speeds alike in all directions: density = (depth)^5, which is Plummer's cluster when the pull is round.
# Solved in the two uneven pulls on a grid, FFT with zero padding. No tide. How long are its contours along the outside pull?
import numpy as np
from scipy.interpolate import CubicSpline
N = 96; H = 16./N; x = (np.arange(2*N) - N)*H
X, Y, Z = np.meshgrid(x, x, x, indexing='ij', sparse=True)
def green(kind, p):
    e2 = (.35*H)**2
    if kind == 'BM': g = 1/np.sqrt(X**2 + (1+p)*(Y**2+Z**2) + e2)
    else:
        r2 = X**2 + Y**2 + Z**2 + e2; g = 1/np.sqrt(r2)*(1 + p/2*(Y**2+Z**2)/r2)
    return np.fft.rfftn(np.fft.ifftshift(g))
box = (abs(X) < N*H/2) & (abs(Y) < N*H/2) & (abs(Z) < N*H/2)
def solve(kind, p):
    g = green(kind, p); psi = 1/np.sqrt(1 + X**2 + Y**2 + Z**2)
    for i in range(60):
        rho = np.where(box, psi**5, 0)
        new = np.fft.irfftn(np.fft.rfftn(rho)*g, s=rho.shape)
        new = new/new[N, N, N]
        d = abs(new - psi).max(); psi = .5*psi + .5*new
        if d < 1e-6: break
    along = CubicSpline(x[N:], psi[N:, N, N]); across = CubicSpline(x[N:], psi[N, N:, N]); fine = np.linspace(0, 7, 70001)
    out = [round(float(np.interp(-across(r), -along(fine), fine)/r), 4) for r in (.5, 1, 2, 4)]
    return i, float(d), out
X0 = .0272**2*8178/2.888; L = 1/(1+X0); K = -1/(2+X0)
print('control, round pull', solve('BM', 0))
print('first theory: root(1+L) =', np.sqrt(1+L), solve('BM', L))
print('second theory: 1/(1+K/2) =', 1/(1+K/2), solve('QU', K))
