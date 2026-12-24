#!/usr/bin/env python3
"""WBJ6, afterwards: the step in the pull at 1 kAU read from close pairs with hidden stars of the published kind instead of free kicks (the page
quoted 0.96 near and 0.95 far without a stored output).   python3 -B wbj6_after.py DIR   -> wbj6_after.out   Information only; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
import wbj6 as Y
for s in ("cU", "cR"):
    d = sys.argv[1]; mx = Y.mix(s, d, ("published",)); D = np.load(os.path.join(d, "real_%s.npz" % s)); n = mx.data(D["vt"], D["gN"], D["sk"], 6.0); b = Y.X.fit(mx, n); e = Y.X.error(mx, n, b, .05)
    print("%s  step at 1 kAU, published hidden stars: F %.3f +- %.3f  share %.3f  alpha %.2f  speed scale %.3f  %s" % (s, b["x"], e, sum(b["shares"]), b["al"], b["scale"], Y.say(b["x"], e)))
