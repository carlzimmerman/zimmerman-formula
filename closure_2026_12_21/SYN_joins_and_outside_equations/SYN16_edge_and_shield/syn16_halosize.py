"""SYN16 B, added after the size scan was seen (post hoc): the falling part is the galaxy's whole standing halo, R_s = R_3 of rule 6 (and half of it). python3 -B syn16_halosize.py <foot> . Footings never pooled."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); foot = sys.argv[1]; src = open(HERE + "/syn16_lawsize.py").read().split("\nfor n in (0, 8):")[0].replace("syn16_lawsize_{foot}.out", "syn16_halosize_{foot}.out"); exec(compile(src, "size", "exec"))
S = np.load(os.path.join(HERE, *[".."] * 3, "_external_data", "syn14_warps", "sources.npz")); M = S["Mb"][S["own"]]; Rd = np.sqrt(6.6743e-11 * 1.98892e30 * M / (A0 * q)) / 3.0857e19; R3 = 52.7 * (M / 1e10) ** (1 / 3); P(f"{foot}: disc length [kpc] (16, 50, 84) {np.percentile(Rd, [16, 50, 84]).round(1)}; R_3 [kpc] {np.percentile(R3, [16, 50, 84]).round(0)}; R_3 in disc lengths {np.percentile(R3/Rd, [16, 50, 84]).round(1)}")
for n in (0, 8):
    a = G["dA"](G["RUN"][n], n); g = np.maximum(np.linalg.norm(a, axis=2) / A0, 1e-7); k = G["ok"][n]; x = np.clip(np.log(q), lq[0], lq[-1])[:, None] * np.ones_like(g); F0 = G["fc"](n, 0.2)[0]
    for nm, c in (("R_3", 1.0), ("half R_3", 0.5)):
        R = c * (R3 / Rd)[:, None] * np.ones_like(g); p = np.stack([x, np.clip(np.log(R), lr[0], lr[-1])], -1)
        for un, u in (("u 1", 1.0), ("u mu_e", g / (1 + g))):
            D = a[:, :, 0] * (f0(p) + u * f1(p)) / A0 * ob[:, None]; F, sd = D.mean(1), D.std(1); A, E = one(F, sd, k, f"{foot}, reach {n or 'none'}, {nm}, {un}: rms bend over the unshielded one {np.sqrt(np.mean(F[k]**2)/np.mean(F0[k]**2)):.3f}"); P(f"      word {W1(A, E)}")
