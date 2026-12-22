"""CLF4: this lane's numbers at the blind reader's set points, written before the reader's report. python3 -B clf4_setpoints.py"""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from clf4_move import *
O = open(HERE + "/clf4_setpoints.out", "w"); x = np.array([0.5, 1, 2, 3, 5, 8, 12])
for nm, M, q, foot, mu in (("S1", 1e10, 1.0, "canonical", 0.0), ("S2", 3e10, 0.3, "canonical", 3.5), ("S3", 1e10, 3.0, "alt", 0.0)):
    L, tu = units(M, foot); a = q ** -0.5; g = Galaxy(Disc(a), R3(M) / L, mu * L / 1e3, h=0.01)
    for T in (0, 0.25, 0.5, 1.0, 2.0, 1e3):
        if T: p, al, _ = g.grow(T=T / tu); fall = 1 + float(al)
        else: p, _ = g.pinned(); fall = None
        l = f"{nm} M_b {M:.0e} R_d {a*L:.3f} kpc {foot} mu_K {mu:g}/Mpc edge {R3(M):.2f} kpc held/ordinary {g.mt:.3f} | T {T:g} Gyr: ring push over p at 0.5, 1, 2, 3, 5, 8, 12 R_d {np.round((p(x*a)) - (1 if T == 0 else 0), 4).tolist()} (T 0: stars pinned, push less the mean pull)" + (f"; stars' fall over g {fall:.4f}" if T else ""); print(l); O.write(l + "\n")
