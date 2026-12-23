"""MELT step 1: what does the push read in a stirred region? Random crossing waves on a grid; health of a push that fades with the ripple speed.
python3 -B melt_waves.py [mutate] -> melt_waves.out, melt_waves.npz (mutate: a single wave in place of many, must fail, exit 1)
Units: hbar/m = 1, speed spread sigma per direction = SG grid units. Information only; adopts nothing."""
import sys, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); MU = "mutate" in sys.argv; LG = []; BAD = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
N = 96; k = np.fft.fftfreq(N, 1 / N); K = np.meshgrid(k, k, k, indexing="ij"); K2 = sum(q * q for q in K); SG = 5.; rng = np.random.default_rng(3); R2, U2, WT, VV = [], [], [], []
for s in range(4):
    a = np.exp(-K2 / (4 * SG ** 2)) * (rng.normal(size=(N,) * 3) + 1j * rng.normal(size=(N,) * 3))      # power exp(-k^2/2 sigma^2): streams with a Maxwell spread
    if MU: a[:] = 0; a[3, 2, 1] = 1.
    f = np.fft.ifftn(a); r = abs(f) ** 2; r0 = r.mean(); d = [np.fft.ifftn(1j * q * a) for q in K]; u2 = sum((np.conj(f) * g).real ** 2 for g in d) / r ** 2; v2 = sum((np.conj(f) * g).imag ** 2 for g in d) / r ** 2      # u = |grad|psi||/|psi|, v = phase gradient, hbar/m = 1
    R2.append((r * r).mean() / r0 ** 2); U2.append((r * u2).mean() / r0); VV.append((r * v2).mean() / r0); WT.append((r.ravel() / r0, u2.ravel()))
P("A. Many crossing waves with speed spread sigma per direction (4 fields of 96^3)")
P(f"   mean of |psi|^4 over the square of the mean of |psi|^2: {np.mean(R2):.3f} (one calm wave: 1; expected 2)")
P(f"   ripple energy: mean of |psi|^2 u^2 over the mean of |psi|^2 = {np.mean(U2) / SG ** 2:.3f} sigma^2; the flow's part {np.mean(VV) / SG ** 2:.3f} sigma^2 (expected 1.5 each)")
ck(abs(np.mean(R2) - 2) < .05, "a push of short reach reads stirred charge TWICE")
ck(abs(np.mean(U2) / SG ** 2 - 1.5) < .06, "half of the motion's energy sits in the ripples")
P("   A push of long reach (longer than a ripple) reads the mean of |psi|^2: weight 1, by linearity of its source. So the weight of stirred charge is between 1 and 2, never 0.")
if not MU:
    P("\nB. A push that fades with the ripple speed: energy per charge E(u) = u^2/2 + y f(u^2/w^2), y = depth of the push; short waves have omega^2 = (hbar k^2/2m)^2 E''(u)")
    s = np.linspace(0, 40, 400001); u = np.sqrt(s)
    for nm, f in (("f = 1/(1 + s)", lambda s: 1 / (1 + s)), ("f = exp(-s)", lambda s: np.exp(-s)), ("f = 1/(1 + s^4), flat at the start", lambda s: 1 / (1 + s ** 4))):
        U = np.linspace(0, 8, 80001); F = f(U ** 2); E2 = np.gradient(np.gradient(F, U), U)[2:-2]; m = -E2.min(); P(f"   {nm}: healthy only if w^2 is at least {m:.2f} y")       # E'' = 1 + (y/w^2) f_UU
        for yw in (1e2, 1e4): P(f"      at w^2 = y/{yw:g}: least E'' = {1 - yw * m:.3g}")
    P("   Bound for every f: E is convex and even in u, so E(u) >= E(0) = y, so the push energy left is at least y - u^2/2: stirring must pay for what it switches off.")
    P("   Numbers: hbar/m = %.3g kpc km/s at 2e-20 eV. Calm halo, density falling over 10 kpc: u = %.2g km/s. Fading at w = 1 km/s with sqrt(y) = 280 km/s: growth time at the ripple length hbar/(m w) about %.2g Myr" % ((h := 1.0546e-34 / (2e-20 * 1.602e-19 / 2.998e8 ** 2) / 3.0857e19 / 1e3), h / 2 / 10, 1 / (1 * 280 / 2 ** .5 / h) * 977.8))
    P("\nC. The healthy family E = (y^n + (u^2/2)^n)^(1/n): charge weight in the push = dE/dy = (y/E)^(n-1). Convex in u for n >= 1; n = 1 is the plain wave (weight 1)")
    yy = np.geomspace(1e-3, 1e2, 121); out = {}
    for n in (2, 4, 8):
        e = np.zeros((len(yy), 2))
        for i, y in enumerate(yy):
            q = [((w * (y / (y ** n + (v / SG ** 2 / 2) ** n) ** (1 / n)) ** (n - 1)).mean()) for w, v in WT]; e[i] = np.mean(q), 0
        U = np.linspace(1e-4, 5, 50001); E = (1 + (U ** 2 / 2) ** n) ** (1 / n); c = np.gradient(np.gradient(E, U), U)[3:-3].min(); y1 = np.geomspace(1e-3, 1e3, 40001); ey = (y1 ** n + 1) ** (1 / n); s1 = np.gradient(np.gradient(ey, y1), y1); ck(c > -1e-6, f"n = {n}: least E'' {c:.2e}"); out[n] = e[:, 0]
        P(f"   n = {n}: half of the push gone at y = {np.interp(.5, e[:, 0], yy):.3f} sigma^2, nine tenths gone at {np.interp(.1, e[:, 0], yy):.3f}, one tenth gone at {np.interp(.9, e[:, 0], yy):.2f}; largest y d(weight)/dy {(y1 * s1)[5:-5].max():.2f}")
    np.savez(os.path.join(H, "melt_waves.npz"), y=yy, w=np.array([out[n] for n in (2, 4, 8)]), n=[2, 4, 8])
P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(os.path.join(H, "melt_waves" + ("_MUTATE" if MU else "") + ".out"), "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
