"""WDS1, small satellites on paper: does the host's tide reach into a small satellite's calm halo? Own pull (stars and calm charge) at the halo's edge against the host's stretch there, at the nearest approach. Where the own pull is the stronger one, every way down ends at the satellite's own stars. Halos as in LBL1's test C: five half-light radii or the law's edge. Alt. python3 -B satellites_tide.py"""
import sys, io, os, contextlib
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "LBL1_the_label_from_fields")); sys.argv = ["x"]
with contextlib.redirect_stdout(io.StringIO()): import test_c as T
import numpy as np
V7 = T.V7; H = T.H; w = 0; lo = 1e9
print("Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41, L* FITTED. Cold dark energy, never a particle\n name               near kpc  edge kpc | own pull at the edge, a0 | host's stretch there, a0 | ratio | limit radius over edge")
for i, nm in enumerate(V7.name):
    a = V7.Rh[i]/1.8153; r = np.geomspace(1e-3*V7.Rh[i], 300*V7.Rh[i], 8000); ms = V7.Ms[i]*(r/(r+a))**2; S = T.Halo(r, ms, 5*V7.Rh[i]); e = S.edge; R = V7.near[i]
    own = T.G*(np.interp(e, r, ms)+S.N)/e**2/T.A0; st = 2*T.G*(H.at("mc", R)+6.6e10)/R**3*e/T.A0; q = (own/(1.5*st))**(1/3); w = max(w, st/own); lo = min(lo, q)
    print(f" {nm:17s} {R:6.0f} {e:9.2f} | {own:10.4f} | {st:10.5f} | {st/own:7.3f} | {q:6.2f}")
print(f"largest ratio {w:.3f}; smallest limit radius over edge {lo:.2f}; satellites: {len(V7.name)}")
