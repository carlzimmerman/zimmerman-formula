#!/usr/bin/env python3
"""PKW2 part 4b: when does a lone lump fall in, with the law against without? Cold and ordinary matter on the mesh, mean matter round it. collapse.py ONE shape M zc footing law -> one line; collapse.py table -> collapse.out"""
from mesh import *
import glob
def one(shape, M, zc, f, law, n=64):
    rL = (3 * M * MS / (4 * math.pi * RHOB / fb)) ** (1 / 3) / MPC; box = 5 * rL; cell = box / n; ax = np.arange(n) - n / 2; R = cell * np.sqrt(ax[:, None, None] ** 2 + ax[None, :, None] ** 2 + ax[None, None, :] ** 2); ai = 1 / 50
    d = .5 * (1 - np.tanh((R - rL) / (.7 * cell))) if shape == "ball" else np.exp(-R ** 2 / (2 * (.6 * rL) ** 2)); sel = (R < rL).ravel(); d *= 1.686 * growthD(ai)[0] / growthD(1 / (1 + zc))[0] / d.ravel()[sel].mean(); H = []
    if shape == "lump": sel = (R < .5 * rL).ravel()      # a lump's outer half never shrinks to half size as a whole: follow its inner half radius (see DEPARTURES)
    def hook(a, xb, xc):
        x = (xb.reshape(-1, 3)[sel] - n / 2) * cell; r = a * math.sqrt(float((x ** 2).sum(1).mean())); H.append((a, r)); m = max(q[1] for q in H); return r < .5 * m
    run(box, n, 1., f, law, ns=48, quiet=True, delta=d, hook=hook, zouts=(0,)); (a0_, r0), (a1, r1) = H[-2:]; m = max(q[1] for q in H); ok = r1 < .5 * m; a = a0_ + (a1 - a0_) * (r0 - .5 * m) / (r0 - r1) if ok else 1.
    return {"z": 1 / a - 1, "fell": bool(ok), "zturn": 1 / max(H, key=lambda q: q[1])[0] - 1}
if __name__ == "__main__":
    if sys.argv[1] == "ONE": s, M, zc, f, law = sys.argv[2:7]; json.dump(one(s, float(M), float(zc), f, law), open(f"{HERE}/runs/C_{s}_{float(M):.0e}_z{zc}_{f}_{law}.json", "w"))
    else:
        from scipy.integrate import quad
        O = ["PKW2 collapse: redshift at which the ordinary matter of a lone lump has shrunk to half its largest physical size (ball: all of it; peaked lump: the part inside half its radius); in brackets the cosmic time of it over the standard one. Mass = all matter in the lump. J1, J2: information"]; age = lambda z: quad(lambda x: 1 / (x * math.sqrt(E2(x))), 1e-6, 1 / (1 + z))[0]; g = lambda *k: json.load(open(HERE + "/runs/C_%s_%s_z%s_%s_%s.json" % k)) if os.path.exists(HERE + "/runs/C_%s_%s_z%s_%s_%s.json" % k) else None
        for f in FOOT:
            for s in ("ball", "lump"):
                for zc in ("2", "5", "10"):
                    for M in ("1e+09", "1e+12", "1e+14"):
                        b = g(s, "1e+12", zc, "canonical", "none"); L = []
                        for l in ("m3", "m4", "m3J1", "m3J2"):
                            r = g(s, M, zc, f, l)
                            if r: L.append(f"{l} z {r['z']:.2f} ({age(r['z'])/age(b['z']):.2f})" if r["fell"] and b["fell"] else f"{l} not reached")
                        if L: O.append(f"[{f:9s}] {s} standard z {b['z']:.2f}, {M} Msun: " + ", ".join(L))
        print("\n".join(O)); open(os.path.join(HERE, "collapse.out"), "w").write("\n".join(O) + "\n")
