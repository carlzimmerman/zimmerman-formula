"""Can the test say FORMS? The law's own halo at rest, left alone for 1 Gyr, goes through the same sampling and the same verdict as the voting runs. python3 -B hsf1b_canform.py [fine] > hsf1b_canform[_fine].out"""
import sys; FIN = "fine" in sys.argv; sys.argv = ["x", "0"]
from hsf1b_run import *
src = open(os.path.join(HERE, "hsf1b_check.py")).read(); exec(src[src.index("def rest("):src.index("if part in")])
KW = dict(n=360, fine=100.0) if FIN else {}; ok = True
for f in A0:
    for M in (1e9, 1e10, 1e11):
        for mu in (4.0, 6.3, 10.0):
            for share in (0.99, 0.6):
                Re, Qe = edge(M, f, mu)
                s, R0, Q = rest(M, f, mu, share, ah(M), **KW); s.go(0.0, 0.5 / TU); rr = np.geomspace(2.0, Re, 40); S = []; t = 0.5 / TU
                for tt in np.linspace(0.5, 1.0, 26) / TU: s.go(t, max(tt, t + 1e-9)); t = max(tt, t + 1e-9); S.append(sample(s, rr, t))
                z = dict(S=np.array(S), rr=rr, Re=Re, Qe=Qe); rh, F_, A = verdict(z); m = z["S"].mean(0); ok &= bool(F_); print(f"{f} {M:.0e} mu {mu:g}, filled to {share:g} of the edge: held to {rh:.1f} of {Re:.0f} kpc, forms {F_}, A {A:.3f}; at 2 kpc u/u1 {m[0][0]:.3g}, speed {m[1][0]:.4f}, push over pull {m[2][0]:.3f}", flush=True)
print("ALL FORM" if ok else "THE TEST CANNOT SAY FORMS EVERYWHERE")
