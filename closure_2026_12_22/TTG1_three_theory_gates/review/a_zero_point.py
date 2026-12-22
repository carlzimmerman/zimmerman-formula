"""a_zero_point.py : reviewer A, blind. Near a point where the filtered pull changes sign, v = g' x, W'' = 1/sqrt|v|, constant length l:
lambda_max = (1/2) mu/sqrt(g' l), mu = top eigenvalue of G |x|^-1/2 G, G = Gaussian filter of unit length. Three grids."""
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
for n, L in ((1024, 60.), (4096, 60.), (16384, 60.), (16384, 240.)):
    dx = L/n; e = np.linspace(-L/2, L/2, n+1); P = 2*np.sign(e)*np.sqrt(np.abs(e)); m = np.diff(P)/dx     # exact cell mean of |x|^-1/2
    g = np.exp(-0.5*(2*np.pi*np.fft.rfftfreq(n, dx))**2); G = lambda q: np.fft.irfft(np.fft.rfft(q)*g, n=n)
    w, V = eigsh(LinearOperator((n, n), matvec=lambda b: G(m*G(b.reshape(-1))), dtype=float), k=1, which='LA')
    print("cells %6d box %4.0f l: mu = %.6f" % (n, L, w[0]))
mu = w[0]
for gp, l, what in ((1/30, 0.034, "pull changing by 1 a0 over 30 pc, near length"), (1/30, 15., "the same, l 15 pc"), (120., 0.034, "Sun against the Galaxy's pull")):
    print("%-50s lambda_max = %.2f" % (what, 0.5*mu/np.sqrt(gp*l)))
