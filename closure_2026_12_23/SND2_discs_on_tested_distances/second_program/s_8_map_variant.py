"""AFTER THE FACT: the same map with one more step of Carrick and others: bright galaxies crowd more, so the
contrast is divided by 0.73 + 0.24 x mean light of what is seen there (in L*). Then supernovae and discs again."""
import subprocess, sys
s = open('s_1_map.py').read()
s = s.replace("N2 = 2 * NG;", """skyd = np.zeros(NG ** 3, bool); iv = rr.ravel() < 200
skyd[iv] = deep[cKDTree(n).query(un[iv], k=1, workers=3)[1]]; ml = np.where(skyd.reshape(rr.shape), 12.5, 11.5); rc = np.clip(rr, 3, 200)
xc = 10 ** (-0.4 * (absmag(ml, rc) - MS)); BF = 0.73 + 0.24 * (AL + 2) * gammaincc(AL + 3, xc) / np.maximum(gammaincc(AL + 2, xc), 1e-9)
print('bias factor at 10, 60, 120 Mpc/h', [round(float(BF[80 + int(q / CELL), 80, 80]), 2) for q in (10, 60, 120)])
N2 = 2 * NG;""", 1)
s = s.replace("np.where(vol, g / rho - 1, 0), rho", "np.where(vol, (g / rho - 1) / BF, 0), rho").replace("'map.npz'", "'map_bias.npz'")
exec(compile(s, 'variant', 'exec'))
