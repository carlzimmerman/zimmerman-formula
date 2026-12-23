"""WFI5, post hoc, sets no word: how strong would a galaxy with an ordinary pull look at equal company, only because companions are missing against the simulation?
Speed squared goes as company to a power read from the simulation's own classes; the shortfall is D over 30 to 500 kpc. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import os
import numpy as np, wfi5_lib as L, wfi5_main as M, wfi5_speeds as V
OUT = []


def say(t): print(t, flush=True); OUT.append(t)


if __name__ == "__main__":
    W = L.cached("world", L.world); M.W, M.CNT = W, {}; M.SKY = {s: L.cached("sky_" + s, None) for s in L.SM}; U = L.cached("um", L.um); M.SIM = dict(um=U); B = M.simsum(M.BASE)
    for si, s in enumerate(L.SM):
        lm, _ = L.remap(U["lm"], U["V"], L.number(W, s, 2720.)); t = V.table(U, lm, s, 0); y = []
        for i in range(3): k = t[6] & (t[0] == i); y.append(2 * V.width(np.bincount(t[2][k], minlength=V.NBIN).astype(float)))
        x = np.log(B[0, 3 * si:3 * si + 3, 0].sum(1)); p = np.polyfit(x, y, 1)[0]; r = []
        for c in (1, 0): A, N = M.skysum(M.BASE, True if c else None); d = np.log(A[3 * si:3 * si + 3].sum(2) / N[3 * si:3 * si + 3] / B[c, 3 * si:3 * si + 3, :1].sum(2)); r.append((d[:, 0], d[:, 1:].std(1)))
        say(f"{s}: pull goes as company to the power {p:.2f}; ln company sky less simulation, 30 to 500 kpc, red " + " ".join(f"{a:+.2f}({b:.2f})" for a, b in zip(*r[0])) + "; all " + " ".join(f"{a:+.2f}({b:.2f})" for a, b in zip(*r[1])) + "; pull an ordinary red galaxy would seem to have at equal company " + " ".join(f"{np.exp(-p * a):.2f}" for a in r[0][0]) + f", mean {np.exp(-p * r[0][0].mean()):.2f}")
    open(os.path.join(L.HERE, "wfi5_equal_company.out"), "w").write("\n".join(OUT) + "\n")
