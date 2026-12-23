"""Known answers of the law and the Jeans step, against closed forms and against the older independent program's table."""
from core import *
P = Log("t_core"); a0 = A0["canonical"]
M, r = 10**11.5, 80.; g = lawg(M, r, a0); P("law: g^2/(a0+g)/gN - 1 = %.1e" % (g*g/(a0 + g)/(G*M*MSUN/(r*KPC)**2) - 1))
# far limit: g = sqrt(G M a0)/r, so sig_1D^2 = v0^2/gamma for any power law, at every R
T = table((2.2,), a0); lo = np.exp(2*T[-1, 0]); v2 = np.sqrt(G*10**LM[0]*MSUN*a0)/1e6; P("far limit, mass 10^8.6 at 320 kpc: sig^2 / (v0^2/gamma) = %.4f" % (lo/(v2/2.2)))
# near limit: Newton point mass, sig_r^2 = GM/r/(gamma+1); line of sight by quadrature
gam = 2.6; T = table((gam,), 1e-20); from scipy.integrate import quad
R = RG[10]; num = quad(lambda t: (R*np.cosh(t))**(1 - gam)/(np.cosh(t)*R), 0, 12)[0]; den = quad(lambda t: (R*np.cosh(t))**(1 - gam), 0, 12)[0]; P("Newton limit: ratio %.5f" % (np.exp(2*T[10, 60])/(G*10**LM[60]*MSUN/KPC/1e6/(gam + 1)*num/den)))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "LDR2_central_speed_fresh_sky", "second_program")); src = open(os.path.join(sys.path[0], "core.py")).read(); src = src[:src.index("WQ = ")] + "\n"; ns = {"__file__": os.path.join(sys.path[0], "core.py")}; exec(src, ns)
T = table((2.1,), a0); y = ns["s2_law"](10**LM[50], RG, 2.1, a0); P("against LDR2's second program, gamma 2.1, mass 10^%.2f: ratio of sig^2 from %.4f to %.4f" % (LM[50], *np.percentile(np.exp(2*T[:, 50])/y, [0, 100])))
T2 = table((2.1,), a0, beta=1e-9); P("anisotropic branch at beta 0: ratio %.4f to %.4f" % tuple(np.percentile(np.exp(2*(T2 - T))[:, 20:110], [0, 100])))
# drawn speeds: second moment
rng = np.random.default_rng(1); R = np.full(60000, 120.); v = sr_draw((2.4,), R, np.full(60000, 10**11.7), a0, rng); T = table((2.4,), a0); P("drawn speeds at 120 kpc: rms %.1f, table %.1f km/s" % (v.std(), np.exp(np.interp(11.7, LM, rows(T, R[:1])[0]))))
