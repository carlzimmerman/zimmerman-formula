"""MBF9 DEPARTURES D1 (information): can the S-COF start of A2 be built at a given external field x_e and radius R?
Point mass, MBF5's xlo grid, the isolated held charge inside D, MBF4's linear layer on D's surface, the static EFE
charge outside; one hold solve with up to 200 Newton steps from the EFE state. Usage: mbf9_cof_scan.py <lane dir>
x_e:R ... with R = law (r_t,law), rt, or a number in r_M. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, math, numpy as np
sys.path.insert(0, sys.argv[1])
import mbf9_core as C
out = []
g = C.Grid(0.3, 2000.0, 0.12, 24)
cases = [(float(a.split(":")[0]), a.split(":")[1]) for a in sys.argv[2:]]
for xe, Rs in cases:
    m = C.Model(g, C.PointBody(1.0), g_ext=-xe)
    he = m.static_held(); hi = m.static_held(isolated=True)
    R = math.sqrt(1 + xe) / xe if Rs == "law" else (1 / math.sqrt(xe) if Rs == "rt" else float(Rs))
    jR = int(np.argmin(np.abs(g.rf - R)))
    inside = np.zeros((g.nr, g.nt), bool); inside[:jR] = True
    mu_e = xe / (1 + xe)
    s_amp = -3 * (1 - mu_e) * xe / C.FOURPIG
    lay = s_amp * 2 * math.pi * g.rf[jR] ** 2 * 0.5 * (np.sin(g.tf[1:]) ** 2 - np.sin(g.tf[:-1]) ** 2)
    layer = np.zeros((g.nr, g.nt)); layer[jR - 1] += 0.5 * lay / g.V[jR - 1]; layer[jR] += 0.5 * lay / g.V[jR]
    m0 = np.where(inside, hi["m_held"], 0) + layer + np.where(inside, 0, he["m_held"])
    F_in = g.Ar[0] * hi["M_in0"] / g.rf[0] ** 2
    try:
        _, rn, it = m.hold.solve(he["psi"].copy(), C.FOURPIG * m0 * g.V, F_in, m.outer_value(), tol=1e-10, maxit=200)
        w = f"SOLVED rel residual {rn:.2e} in {it} Newton steps"
    except RuntimeError as e:
        w = "NO SOLUTION: " + str(e)
    print(f"x_e {xe:.4f} R {Rs} = {R:.4f} (R_eff {g.rf[jR]:.4f}): {w}", flush=True)
