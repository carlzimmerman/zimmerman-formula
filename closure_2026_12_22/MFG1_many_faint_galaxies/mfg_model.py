#!/usr/bin/env python3
"""MFG1: SSC1's model and fast code for a galaxy of any stellar mass, effective radius and Sersic index. Units kpc, km/s, Msun. kappa = 1/2 FITTED. Adopts nothing."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "SSC1_sinking_star_clusters"))
import ssc1_model as sm, ssc1_fast as sf
from scipy.integrate import cumulative_trapezoid as ct
r, G, A0, nu = sm.r, sm.G, sm.A0, sm.nu
_shape = {}
def shape(Re, n):
    """number density of a Sersic profile, total 1; computed once per index at Re = 1 and scaled"""
    if n not in _shape: _shape[n] = sm.sersic3d(1.0, n)
    return np.exp(np.interp(np.log(r / Re), np.log(r), np.log(np.maximum(_shape[n], 1e-300)))) / Re ** 3
class Dwarf(sm.Model):
    def __init__(s, foot, ms, Re, ns, gas=0.0, gasre=2.0):
        s.foot, s.a0, s.Re, s.M, s.ns = foot, A0[foot], Re, ms, ns; s.rho = ms * shape(Re, ns) + (gas * shape(gasre * Re, 1.0) if gas else 0)
        s.m = ct(4 * np.pi * r ** 2 * s.rho, r, initial=0) + 4 / 3 * np.pi * s.rho[0] * r[0] ** 3; s.gN = G * s.m / r ** 2; s.g = nu(s.gN, s.a0) * s.gN; s.mh = (s.g - s.gN) * r ** 2 / G; s.rhoh = np.maximum(np.gradient(s.mh, r) / (4 * np.pi * r ** 2), 0)
def fast(world, foot, ms, Re, ns, C, stop=0.0, gas=0.0, **kw):
    """SSC1's fast model on this galaxy"""
    old = sf.Model; sf.Model = lambda *a: Dwarf(foot, ms, Re, ns, gas)
    try: return sf.Fast(world, foot, C, stop, **kw)
    finally: sf.Model = old
