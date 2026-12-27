"""TID4: is the squeeze out of a galaxy's plane 4 pi G rho PLUS or MINUS 2(A^2-B^2)? Asked of three galaxies whose pull is known exactly, by differences alone. No data. python3 -B sign_test.py > sign_test.out"""
import numpy as np
G, A0, B0 = 4.30091e-3, 15.3e-3, -11.9e-3
def test(name, Phi, R0, h=1e-3):
    d1 = lambda f, x: (f(x + h) - f(x - h)) / (2 * h); d2 = lambda f, x: (f(x + h) - 2 * f(x) + f(x - h)) / h ** 2
    pull = lambda R: d1(lambda r: Phi(r, 0.), R); V = lambda R: np.sqrt(R * pull(R)); Vp = d1(V, R0); W = V(R0) / R0; A, B = .5 * (W - Vp), -.5 * (W + Vp)
    nu2 = d2(lambda z: Phi(R0, z), 0.); rho4 = d2(lambda r: Phi(r, 0.), R0) + pull(R0) / R0 + nu2; stretch = W ** 2 - d2(lambda r: Phi(r, 0.), R0)
    print(f"{name:28s} squeeze {nu2:9.5f} | 4 pi G rho {rho4:9.5f} | plus 2(A2-B2) {rho4 + 2 * (A * A - B * B):9.5f} | minus {rho4 - 2 * (A * A - B * B):9.5f} | stretch {stretch:8.5f}, 4A(A-B) {4 * A * (A - B):8.5f}"); return abs(nu2 - rho4 - 2 * (A * A - B * B)) < 1e-4 * abs(nu2) and abs(stretch / (4 * A * (A - B)) - 1) < 1e-4
ok = [test("a point of mass", lambda R, z: -1 / np.sqrt(R * R + z * z), 1.), test("a disc (Miyamoto, Nagai)", lambda R, z: -1 / np.sqrt(R * R + (.5 + np.sqrt(z * z + .04 ** 2)) ** 2), 1.3), test("a flat curve, flattened", lambda R, z: .5 * np.log(R * R + (z / .3) ** 2), 1.)]
T = 4 * A0 * (A0 - B0); D = 2 * (A0 ** 2 - B0 ** 2)
print(f"PLUS is right in {sum(ok)} of 3. Near the Sun (A 15.3, B -11.9 km/s/kpc, 0.1 suns per cubic parsec): squeeze over stretch {(4 * np.pi * G * .1 + D) / T:.3f} with plus, {(4 * np.pi * G * .1 - D) / T:.3f} with minus; every real cluster's squeeze was {2 * D / T:.3f} stretches too low"); raise SystemExit(0 if all(ok) else 1)
