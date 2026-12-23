#!/usr/bin/env python3
"""HEQ5 known answers 1 to 3, side F. python3 -B heq5_form_check.py -> .out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from heq5_form import *

out = []
P = lambda ok, s: (out.append(f"{'PASS' if ok else 'FAIL'} {s}"), print(out[-1]))
d = []
for k, *_ in jobs("same"):
    a = read(k, 1e9)[3]["S"].mean(0)[3]
    b = np.load(os.path.join(EXT4, f"{k[0]}_{k[1]:.0e}_{k[2]}_{k[3]:02d}_RM_j0.35.npz"))["S"].mean(0)[3]
    d.append(abs(a / b - 1).max())
P(max(d) < .01, f"1. no loss against HEQ4's stored passing runs, six: mean pull differs by at most {max(d):.1e}")
for tau in (.5, 2.):
    n = 2000
    R = np.linspace(1e5, 1.02e5, n)
    v = np.where(np.arange(n) % 2, 1., -1.)
    s = slowed(Run("canonical", 1., R, np.full(n, 1e-6), lambda t: 1e9, lambda t: 0., streams=True, v=v), tau)
    s.go(0., 1. / TU)
    w = np.polyfit(np.where(np.arange(n) % 2, 1., -1.), s.v, 1)
    P(abs(w[0] / np.exp(-1 / tau) - 1) < .01 and abs(w[1]) < 1e-3, f"2. two streams through each other for 1 Gyr, tau {tau}: relative speed {w[0]:.5f}, exp(-t/tau) {np.exp(-1 / tau):.5f}, common speed {w[1]:.1e}")
for z in (2., .5):
    tt = []
    for tau in (1e9, .5):
        s, t = grown("canonical", 1e10, lambda t: 1e12, REAL[3], spread=0, streams=True, j=0.)
        s = slowed(s, tau)
        s.Tw[:] = 0
        i = int(np.searchsorted(s.q, REAL[3][0] * 1e10 * math.exp(-REAL[3][1] * z)))
        w = t_of_z(z) / 2
        for x in np.linspace(.8 * w, 1.3 * w, 1500):
            s.go(t, x)
            t = x
            if s.v[i] <= 0:
                break
        tt.append(t * TU)
    P(abs(tt[1] / tt[0] - 1) < .005, f"3. shell that collapses at redshift {z:g} turns at {tt[1]:.3f} Gyr with tau 0.5, {tt[0]:.3f} without loss")
open(os.path.join(HERE5, "heq5_form_check.out"), "w").write("\n".join(out) + "\n")
