# CLA4 pre-freeze check (no physics run): the IC block of cla4_nbody.py vs CLA3's, and the identical-field property of the mode mask.
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def ic(path, argv):
    src = open(path).read(); src = src[:src.index('elif kind == "R":')]
    src = src.replace('if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)', "")
    old = sys.argv; sys.argv = ["x"] + argv; g = {"__file__": path, "__name__": "ic"}
    try: exec(src + "\n    pass\n", g)
    finally: sys.argv = old
    return g
c3 = ic(os.path.join(HERE, "..", "CLA3_clumpy_dwarf_delivery", "cla3_nbody.py"), ["H", "9.4", "999", "58", "0.444444", "9.224"])
c4 = ic(os.path.join(HERE, "cla4_nbody.py"), ["H", "9.4", "999", "58", "0.444444", "9.224", "58", "0"])
print("own modes: max |pos diff|", np.abs(c3["pos"] - c4["pos"]).max(), "N", len(c3["pos"]), len(c4["pos"]), "dR", c3["dRrand"], c4["dRrand"])
for Ng in (73, 92):
    g = ic(os.path.join(HERE, "cla4_nbody.py"), ["H", "9.4", "999", str(Ng), "0.444444", "9.224", "58", "0"])
    # evaluate the displacement at the base lattice points nearest: compare via smoothed statistics
    print(f"Ng {Ng} modes 58: N {len(g['pos'])} (x{len(g['pos'])/len(c4['pos']):.2f}), sigma_R {g['info']['sigma_R']:.6f} vs {c4['info']['sigma_R']:.6f}, dR_rand {g['dRrand']:.6f} vs {c4['dRrand']:.6f}, "
          f"particle mass ratio {g['mass'][0]/c4['mass'][0]:.4f}")
    # psi at q: interpolate base psi (periodic grid) with trilinear? Use exact mode sum on 200 random fine-lattice points
    rng = np.random.default_rng(0); idx = rng.choice(len(g["q"]), 200, replace=False); qq = g["q"][idx]
    def psi_at(G, qq):
        Ngr = G["Ng"]; kf = 2 * np.pi * np.fft.fftfreq(Ngr, d=G["d"]); out = []
        for Kc_i in range(3):
            Kc = (G["KX"], G["KY"], G["KZ"])[Kc_i]; A = 1j * Kc / np.where(G["K2"] > 0, G["K2"], 1.0) * G["Fc"]
            ph = np.exp(1j * (np.einsum("i,jkl->ijkl", qq[:, 0], G["KX"]) + np.einsum("i,jkl->ijkl", qq[:, 1], G["KY"]) + np.einsum("i,jkl->ijkl", qq[:, 2], G["KZ"])))
            out.append(np.real((A[None] * ph).sum((1, 2, 3))) / Ngr ** 3)
        return np.stack(out, 1)
    p_fine = g["ps"][idx]; p_base = psi_at(c4, qq[:20]); 
    print("   psi at 20 fine-lattice points: fine-grid value vs base-mode sum: rms diff / rms", np.sqrt(np.mean((p_fine[:20] - p_base) ** 2)) / np.sqrt(np.mean(p_base ** 2)))
