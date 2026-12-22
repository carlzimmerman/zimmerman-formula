"""Template of the paper: elliptical NFW. radii kpc/h (physical), masses Msun/h, DeltaSigma h Msun/pc^2."""
import numpy as np
from scipy.optimize import minimize_scalar
from colossus.cosmology import cosmology
from colossus.halo import concentration
cosmology.setCosmology('b', params=dict(flat=True, H0=67.0, Om0=0.31, Ob0=0.05, sigma8=0.81, ns=0.965))
Z = [0.3, 0.5, 0.7]
RHOC = lambda z: 277.5*(0.31*(1+z)**3+0.69)          # Msun/h /(kpc/h)^3
def pars(M, z):
    c = float(concentration.concentration(M, '200c', z, model='diemer19'))
    r2 = (3*M/(800*np.pi*RHOC(z)))**(1/3.); rs = r2/c
    return r2, rs, M/(4*np.pi*rs**3*(np.log(1+c)-c/(1+c)))
def sig(R, rs, rhos):                                # Sigma, mean Sigma inside
    x = np.asarray(R)/rs; x = np.where(abs(x-1) < 1e-6, 1+1e-6, x)
    w = np.sqrt(abs((x-1)/(x+1)))
    F = np.where(x < 1, 2*np.arctanh(np.where(x < 1, w, 0)), 2*np.arctan(w))/np.sqrt(abs(x*x-1))
    return 2*rs*rhos*(1-F)/(x*x-1)/1e6, 4*rs*rhos*(F+np.log(x/2))/x**2/1e6
def dS(R, M, z):
    r2, rs, h = pars(M, z); a, b = sig(R, rs, h); return b-a
def T(R, M, z):                                       # (6 I3 - S2)/4 with S2 = -R dSigma/dR
    r2, rs, h = pars(M, z); R = np.atleast_1d(R).astype(float)
    a, b = sig(R, rs, h); D = b-a
    e = 1e-4; S2 = -(sig(R*(1+e), rs, h)[0]-sig(R*(1-e), rs, h)[0])/(2*e)
    g = np.linspace(-9, 0, 1801)
    K = np.array([np.trapz(np.exp(4*g)*sig(r*np.exp(g), rs, h)[0], g) for r in R])
    return (6*(4*K-a)-S2)/4
def fitM(R, D, w, z):
    f = lambda lm: (w*(D-dS(R, 10**lm, z))**2).sum()
    return 10**minimize_scalar(f, bounds=(10.3, 14), method='bounded', options=dict(xatol=1e-4)).x
