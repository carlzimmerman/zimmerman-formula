"""GQS1 information (not graded, run after the grade): the density window in which a 10 K sheet (slab interior,
H = 4 pi G rho diag(1,0,0), g0 = 2.32e-10) has c*^2 > c_s^2, and the temperature that would stabilise the frozen M1 sheet.
    python3 -I -B gqs1_info.py   -> gqs1_info.out"""
import math, os
SRC = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gqs1.py")).read()
L = {"__file__": os.path.join(os.path.dirname(os.path.abspath(__file__)), "gqs1.py")}
exec(SRC.split('if MODE in ("main", "mutate"):')[0], L)   # gqs1.py's definitions only, unchanged
G, MH, PC, A0, TS, GEXT, Nclosed, W_Q, jet_q, cs_iso, T_HOST = (L[k] for k in ("G", "MH", "PC", "A0", "TSTARS", "GEXT", "Nclosed", "W_Q", "jet_q", "cs_iso", "T_HOST"))
out = []
for f in ("canonical", "alt"):
    for Ts in TS[f]:
        W = W_Q(GEXT, A0[f]); cs = cs_iso(10, 2.33); win = []
        for i in range(-300, 201):
            rho = Ts / (4 * math.pi * G) * 10 ** (i / 100); lam = 4 * math.pi * G * rho
            qmax, qmin, TF, tr = jet_q([lam, 0, 0]); c2 = tr * max(Nclosed(W, qmax, TF, Ts), Nclosed(W, qmin, TF, Ts))
            if c2 > cs * cs: win.append(rho)
        lam = Ts; qmax, qmin, TF, tr = jet_q([lam, 0, 0]); c2 = tr * Nclosed(W, qmax, TF, Ts)
        Tk = 10 * c2 / cs ** 2
        s = (f"{f} T* {Ts:.3g}: 10 K sheet has c* > c_s for rho/(T*/4piG) in [{min(win) / (Ts / (4 * math.pi * G)):.3g}, {max(win) / (Ts / (4 * math.pi * G)):.3g}]"
             f" (n_H2 {min(win) / (2.8 * MH) * 1e-6:.3g} to {max(win) / (2.8 * MH) * 1e-6:.3g} cm^-3); frozen M1 sheet stabilised by thermal pressure alone above T_K = {Tk:.1f} K") if win else f"{f} {Ts}: no window"
        print(s); out.append(s)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gqs1_info.out"), "w").write("\n".join(out) + "\n")
