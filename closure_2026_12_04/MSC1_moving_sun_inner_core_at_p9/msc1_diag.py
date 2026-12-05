import sys, glob, numpy as np
for tag in sys.argv[1:]:
    for f in sorted(glob.glob(f"work/parts/{tag}/snap_*.npz")):
        s = np.load(f); q, u, v, re, te = s["q"], s["u"], s["v"], s["re"], s["te"]
        rc = 0.75*(re[1:]**4-re[:-1]**4)/(re[1:]**3-re[:-1]**3); tc = 0.5*(te[1:]+te[:-1])
        dV = 2*np.pi*((re[1:]**3-re[:-1]**3)/3)[:,None]*(np.cos(te[:-1])-np.cos(te[1:]))[None,:]
        m = q*dV; P1 = np.cos(tc)[None,:]; r2 = rc[:,None]**2
        core = q > 1e-6
        a_core = (m*P1/r2)[core].sum(); a_out = (m*P1/r2)[~core].sum()
        zc = (m*rc[:,None]*P1)[core].sum()/m[core].sum()
        # mirror asymmetry of q about theta = pi/2
        asym = np.abs(q - q[:, ::-1]).max() / q.max()
        print(tag, f"t {float(s['t']):.1f} a_core {a_core:.3e} a_out {a_out:.3e} zcm {zc:.3e} asym {asym:.2e} umax_core {np.abs(u[core]).max():.2e} vmax_core {np.abs(v[core]).max():.2e}")
