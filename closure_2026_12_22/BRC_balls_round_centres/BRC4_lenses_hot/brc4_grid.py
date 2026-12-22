#!/usr/bin/env python3
"""BRC4: is the alt miss on Li et al. (32.0 against 30.58) a matter of the grid? The frozen energy at sigma 0.05 with finer steps in lens mass, radius, ball radius and halo shells, and Li et al. read at their lenses' own redshift, 0.19 (NWT31R). -> brc4_grid.out. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import brc4_lib as B, brc4_grade as Gd
from brc4_grade import *
P = Out("brc4_grid"); P("BRC4 grid check, frozen energy at sigma 0.05: KRR | Li. Lines 73.68, 30.58")
def grid(step, nr, dR):
    Gd.LGG = np.arange(8.4, 12.61, step); Gd.RL = np.r_[np.geomspace(1.5, 3000, nr), np.geomspace(3600, 40000, max(nr // 5, 12))]; B.R_ = np.exp(np.arange(math.log(LCUT), math.log(4e5), dR)); B.DR = B.R_ * dR; B.S_ = B.R_ ** 2 / F_; B.N0 = (2 * math.pi * B.S_) ** -1.5
def F_of(t):
    lR = np.log(Gd.RL); LG = Gd.LGG; st = LG[1] - LG[0]
    def F(Mb, r): x = np.clip((np.log10(Mb) - LG[0]) / st, 0, len(LG) - 1.0001); i = int(x); g = x - i; return Mb * np.interp(np.log(np.maximum(r, 1e-6)), lR, t[i] * (1 - g) + t[i + 1] * g)
    return F
Gd.F_of = F_of; V = {}
for n, a in (("as used", (.15, 56, .04)), ("finer lens masses and radii", (.075, 110, .04)), ("finer ball radii too", (.075, 110, .02))):
    grid(*a)
    for f in FEET: t = Gd.table(f, Opt()); V[n, f] = krr(t, f), li(t); P(f"[{f}] {n:30s} {V[n, f][0]:6.1f} | {V[n, f][1]:5.1f}{ok(V[n, f][1], 'li')}")
grid(.15, 56, .04)
for f in FEET: P(f"[{f}] halos and mean at z 0.19 (Li et al.'s own distance): Li {li(Gd.table(f, Opt(), z=.19)):.1f}; no law {li(Gd.table(f, None, z=.19)):.1f}")
P.check("steady", all(abs(V["finer ball radii too", f][k] / V["as used", f][k] - 1) < .03 for f in FEET for k in (0, 1)), "finer grids move both rows by less than 3 per cent")
P.end()
