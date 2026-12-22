"""NWT4R, after opening NWT4: checks of single statements. HSX3's SPARC grader and spectrum are exec'd read-only, as nwt4.py does."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import contextlib, io, json, math, sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erfc
HERE = os.path.dirname(os.path.abspath(__file__)); H3 = os.path.join(HERE, "..", "..", "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3.py")
T = open(H3).read(); N = {"__file__": os.path.abspath(H3), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(T[:T.index("# =========================================================================================== 3. C-a")], H3, "exec"), N)
    exec(compile(T[T.index("H0s = H0h * 1e5 / MPC"):T.index("for f in FEET:\n    zS, cr = ")], H3, "exec"), N)
    exec(compile(T[T.index("kv = np.geomspace"):T.index("for f in FEET:\n    zS = CB[f]")], H3, "exec"), N)
FEET, A0, G, MSUN, KPC, MPC, X, RC = (N[k] for k in ("FEET", "A0", "G", "MSUN", "KPC", "MPC", "X", "RHOC0"))
nb0 = N["NBAR"](0) / RC; H = lambda z: 67.4e3 / MPC * math.sqrt(0.315 * (1 + z)**3 + 0.685)
UDE = 0.685 * RC * 299792458.0**2
h3 = json.load(open(os.path.join(os.path.dirname(H3), "hsx3.json")))
W = {f: h3["C-b"][f]["dPhi_median"] for f in FEET}
print("1. Soft halos kept from before the crossing (Press-Schechter above the floor), added to the ball in SPARC; line 0.0660")
for f in FEET:
    for lab, mu in (("median SPARC well", W[f]), ("cluster well 9e11", 9e11)):
        for w in (3, 10, 30, 100):
            z = (w / nb0)**(1 / 3) - 1; M = mu**1.5 / (10 * G * H(z)) / MSUN
            fk = float(erfc(1.686 / (math.sqrt(2) * N["sig"]((3 * M / (4 * math.pi * N["rhom"]))**(1 / 3)) * N["Dz"](z))))

            def gd(i, q, fk=fk):
                Rm = q["Rm"][:, None]
                return np.minimum(4 * math.pi * G / 3 * w * RC * Rm, G * X * N["Mb_nodes"](q)[None, :] * MSUN / Rm**2) + N["gd_P"](q, fk)
            print("  %-9s |mu_B| = %-17s wall %4d (z %.1f): floor %.1e Msun, kept share %.1e, rms with it %.4f" % (f, lab, w, z, M, fk, N["pooled"](gd, A0[f])))
print("2. One dV for both rows at a wall of 30 rho_crit0: dV/DE for the median SPARC well %.1e / %.1e, for a cluster well (9e11) %.1e; energy released %.0f times larger / %.0f"
      % (30 * RC * W["canonical"] / UDE, 30 * RC * W["alt"] / UDE, 30 * RC * 9e11 / UDE, 9e11 / W["canonical"], 9e11 / W["alt"]))
print("3. Between the grid's walls (ball; stored values, linear in ln rho_w): |Z| <= 2 window in both h cells, and G11a there")
J = os.path.join(HERE, "..", "NWT4_density_band"); g11 = json.load(open(J + "/nwt4_g11a.json"))["arms"]; g13 = json.load(open(J + "/nwt4_g13a.json"))
ws = (3, 10, 30, 100, 300, 665, 2000); u = np.linspace(math.log(3), math.log(2000), 20001)
for f in FEET:
    ok = np.ones_like(u, bool)
    for h in g13["ball3"][f]:
        ok &= np.abs(np.interp(u, np.log(ws), [g13["ball%d" % w][f][h] for w in ws])) <= 2
    c = np.interp(u, np.log(ws), [g11["ball%d" % w][f]for w in ws])
    print("  %-9s window %.0f to %.0f rho_crit0, least G11a chi2 in it %.0f; chi2 rises at every step: %s; no share at all gives %.1f"
          % (f, math.exp(u[ok][0]), math.exp(u[ok][-1]), c[ok].min(), all(np.diff([g11["ball%d" % w][f] for w in ws]) > 0), g11["LAW"][f]))
