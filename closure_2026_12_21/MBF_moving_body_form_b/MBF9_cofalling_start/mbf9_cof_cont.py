"""MBF9 DEPARTURES D1 (information): continuation of the S-COF construction in the external field x_e at fixed R
(argv[3], r_M; moved to the nearest face), each solution the next Newton guess; prints the largest |grad Xi| and hold
flux in the two rows on D's surface. Usage: mbf9_cof_cont.py <lane dir> x1,x2,... R. kappa = 1/2, 5.41 and L* FITTED."""
import sys, math, numpy as np
sys.path.insert(0, sys.argv[1])
import mbf9_core as C
g = C.Grid(0.3, 2000.0, 0.12, 24)
guess = None
for xe in [float(x) for x in sys.argv[2].split(",")]:
    m = C.Model(g, C.PointBody(1.0), g_ext=-xe)
    he = m.static_held(); hi = m.static_held(isolated=True)
    R = math.sqrt(1 + xe) / xe
    jR = int(np.argmin(np.abs(g.rf - float(sys.argv[3]))))
    inside = np.zeros((g.nr, g.nt), bool); inside[:jR] = True
    s_amp = -3 * xe / (1 + xe) / C.FOURPIG
    lay = s_amp * 2 * math.pi * g.rf[jR] ** 2 * 0.5 * (np.sin(g.tf[1:]) ** 2 - np.sin(g.tf[:-1]) ** 2)
    layer = np.zeros((g.nr, g.nt)); layer[jR - 1] += 0.5 * lay / g.V[jR - 1]; layer[jR] += 0.5 * lay / g.V[jR]
    m0 = np.where(inside, hi["m_held"], 0) + layer + np.where(inside, 0, he["m_held"])
    F_in = g.Ar[0] * hi["M_in0"] / g.rf[0] ** 2
    u_out = m.outer_value()
    g0 = guess if guess is not None else he["psi"].copy()
    try:
        u, rn, it = m.hold.solve(g0, C.FOURPIG * m0 * g.V, F_in, u_out, tol=1e-10, maxit=200)
        gr, gt = g.cell_grad(u, u_out)
        x = np.hypot(gr, gt)
        print(f"x_e {xe:.3f} (R_law {R:.3f}, R_eff {g.rf[jR]:.4f}): SOLVED {rn:.1e} in {it}; max |grad Xi| in the two "
              f"edge rows {x[jR-1:jR+1].max():.3f} (flux {x[jR-1:jR+1].max()/(1+x[jR-1:jR+1].max()):.4f}); "
              f"max |grad Xi| anywhere outside r_in*2 {x[3:].max():.3f}", flush=True)
        guess = u
    except RuntimeError as e:
        print(f"x_e {xe:.3f}: NO SOLUTION from the previous solution as guess: {e}", flush=True)
        break
