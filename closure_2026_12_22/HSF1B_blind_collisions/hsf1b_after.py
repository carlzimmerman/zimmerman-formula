"""After both words, no vote. (1) X = 3 runs with HSF1's choice for ordinary matter that does not gather; (2) is there a shell at rest outside the core? python3 -B hsf1b_after.py > hsf1b_after.out"""
import sys; sys.argv = ["x", "0"]
src = open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "hsf1b_compare.py")).read().split('print(f"{len(A1)}')[0]; exec(src)
SP = os.path.join(EXT, "spread")
def shell(z, f, M, spread, X=3.0, n1=360):
    """core: held from 2 kpc out to; lump: the shortest stretch in ln r (at most a factor 1.6) with most charge outside the core, today; its charge, middle radius, speed over circular, push over pull (charge-weighted)"""
    rh = verdict(z)[0]; R, v, m, u = z["R"], z["v"], z["m"], z["u"]; q = np.cumsum(m); lo = max(rh, 2.0) * 1.05; best = (0, 0, 0)
    for i in np.where((R > lo) & (R < 200))[0][::2]:
        j = np.searchsorted(R, R[i] * 1.6) - 1; c = q[j] - q[i]
        if c > best[0]: best = (c, i, j)
    c, i, j = best
    if c <= 0: return rh, 0, 0, 0, 0, 0
    fb = M * (R / (R + ah(M))) ** 2; xR = (3 * X * M / (4 * math.pi * RHO0 / (1 + RAT))) ** (1 / 3); ob = fb + (4 * math.pi / 3 * RHO0 / (1 + RAT) * R ** 3 - M * np.minimum(1, R / xR) ** 3 if spread else (q - np.minimum(q, q[n1 - 1]) / X) / RAT); k = slice(i, j + 1); rr = R[k]; g = G * (q[k] - 0.5 * m[k] + ob[k]) / rr ** 2; w = m[k]; mid = np.interp(q[i] + c / 2, q, R); core = np.interp(max(rh, 2.0), R, q) / M
    return rh, core, c / M, mid, math.sqrt(np.sum(w * v[k] ** 2 / (g * rr)) / w.sum()), np.sum(w * A0[f] * u[k] / g) / w.sum()
print("X = 3, STEP and POWER: A in HSF1 / HSF1B / HSF1B with HSF1's choice; FORMS in the same order"); D1, D2, FF = [], [], {}
for f in A0:
    for mu in ("STEP", "POWER"):
        for M in MS:
            o = []
            for i in (2, 5, 8, 11):
                p = os.path.join(SP, name(f, M, mu, i) + ".npz")
                if not os.path.exists(p): o.append("missing"); continue
                x = A1[(f, M, mu, i)]; b = verdict(np.load(os.path.join(FI, name(f, M, mu, i) + ".npz"))); c = verdict(np.load(p)); D1.append(math.log10(x["A"] / b[2])); D2.append(math.log10(x["A"] / c[2])); o.append(f"{x['A']:.2f}/{b[2]:.2f}/{c[2]:.2f} {'x' if x['forms'] else '.'}{'x' if b[1] else '.'}{'x' if c[1] else '.'}"); FF[(f, mu, M)] = FF.get((f, mu, M), 0) + int(c[1])
            print(f"{f} {mu} {M:.0e}: " + "   ".join(o))
D1, D2 = np.abs(D1), np.abs(D2); print(f"difference of log A from HSF1, median: {np.median(D1):.2f} dex before, {np.median(D2):.2f} with its choice; within a factor 1.5: {np.mean(D1 < math.log10(1.5)):.2f} before, {np.mean(D2 < math.log10(1.5)):.2f} after ({len(D1)} runs)")
print("words with these runs in place of the X = 3 ones:")
for f in A0:
    for mu in ("STEP", "POWER"):
        n = [FF.get((f, mu, M), 0) + sum(verdict(np.load(os.path.join(FI, name(f, M, mu, i) + ".npz")))[1] for i in (0, 1, 3, 4, 6, 7, 9, 10)) for M in MS]; print(f"  {f} {mu}: form {n}, {'DOES NOT FORM' if sum(x < 6 for x in n) >= 2 else 'CHANGES'}")
for f in A0:
    p = os.path.join(SP, name(f, 1e10, "POWER", 1) + ".npz")
    if os.path.exists(p): print(f"X = 1 check, {f} POWER 1e10 h1: A {verdict(np.load(os.path.join(FI, name(f, 1e10, 'POWER', 1) + '.npz')))[2]:.3f} here, {verdict(np.load(p))[2]:.3f} with HSF1's choice")
print("\nA shell at rest outside the core, early overdense X = 3 (gathering at 1.5 Gyr, 0.3 long), today: own choice | HSF1's choice")
for f in A0:
    for mu in ("STEP", "POWER"):
        for M in MS:
            t = lambda d: (lambda q: f"core to {q[0]:.0f} kpc with {q[1]:.1f} M_b, lump {q[2]:.1f} M_b at {q[3]:.0f} kpc, speed {q[4]:.2f} of circular, push over pull {q[5]:.2f}")(shell(np.load(os.path.join(d, name(f, M, mu, 2) + ".npz")), f, M, d == SP)) if os.path.exists(os.path.join(d, name(f, M, mu, 2) + ".npz")) else "missing"
            print(f"{f} {mu} {M:.0e} (R_s {edge(M, f, 6.3)[0]:.0f}): {t(FI)} | {t(SP)}")
