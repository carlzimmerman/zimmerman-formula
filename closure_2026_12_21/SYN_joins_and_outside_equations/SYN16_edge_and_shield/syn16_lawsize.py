"""SYN16 B, added after the size scan was seen (post hoc): the falling part at MBF's own two sizes. python3 -B syn16_lawsize.py <foot> . r_t = sqrt(G M_b/g_out), s = 1; r_t,law: the body's isolated law field equals g_out, R = sqrt(G M_b (a0 + g_out))/g_out, s = sqrt((a0 + g_out)/g_out). Also half of r_t,law. Same discs, fit and words. Footings never pooled."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); foot = sys.argv[1]; src = open(HERE + "/syn16_fit.py").read().split('\nif mode == "shield":')[0].replace('open(f"{HERE}/syn16_fit_{mode}_{foot}_{rd}.out", "w")', 'open(f"{HERE}/syn16_lawsize_{foot}.out", "w")'); sys.argv = ["syn16_fit.py", "size", foot]; exec(compile(src, "fit", "exec"))
from scipy.interpolate import RegularGridInterpolator as RI
Z = np.load(HERE + "/shield.npz"); lq, lr, T = np.log(Z["QG"]), np.log(Z["RS"]), Z["T"]; f0, f1 = (RI((lq, lr), T[:, :, j], bounds_error=False, fill_value=None) for j in (0, 1))
for n in (0, 8):
    a = G["dA"](G["RUN"][n], n); g = np.maximum(np.linalg.norm(a, axis=2) / A0, 1e-7); k = G["ok"][n]; x = np.clip(np.log(q), lq[0], lq[-1])[:, None] * np.ones_like(g); F0 = G["fc"](n, 0.2)[0]
    for nm, s in (("r_t", np.ones_like(g)), ("half r_t,law", 0.5 * np.sqrt(1 + 1 / g)), ("r_t,law", np.sqrt(1 + 1 / g))):
        R = s * np.sqrt(q[:, None] / g); p = np.stack([x, np.clip(np.log(R), lr[0], lr[-1])], -1)
        for un, u in (("u 1", 1.0), ("u mu_e", g / (1 + g))):
            D = a[:, :, 0] * (f0(p) + u * f1(p)) / A0 * ob[:, None]; F, sd = D.mean(1), D.std(1); A, E = one(F, sd, k, f"{foot}, reach {n or 'none'}, {nm}, {un}: s (16, 50, 84) {np.percentile(s[k], [16, 50, 84]).round(1)}, R in disc lengths {np.percentile(R[k], [16, 50, 84]).round(1)}, rms bend over the unshielded one {np.sqrt(np.mean(F[k]**2)/np.mean(F0[k]**2)):.3f}"); P(f"      word {W1(A, E)}")
