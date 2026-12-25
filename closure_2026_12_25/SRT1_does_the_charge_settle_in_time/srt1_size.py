"""SRT1 on paper: how long does calm charge need to come to rest at the edge of each disc, by the theory's own law of meetings? No measured speed is read here.
The law of meetings (GWP14): a calm bit meets other charge with odds K v0 rho per second, whatever the speed (K = 500 cm^2/g, v0 = 200 km/s); each meeting takes q = 0.15 of the motion the two have against each other.
Two streams of equal weight that meet at w lose (1/4) w^2 (1 - (1 - q)^2) per pair and unit mass of one; with <w^2> = 2 <v^2> the warmth of motion (1/2) <v^2> falls at the rate  K v0 rho (1 - (1 - q)^2) / 2 = 0.139 K v0 rho.
Density of the charge at rest on the law: rho = g_c / (4 pi G r) x (2 + slope of g_c), g_c = g - g_N; the bracket is 1 where the curve is flat and is set to 1 (the program shows what the bracket would change).
Two clocks:  MEET = the time above, proportional to r / g_c.   TURN = r / V, the only time the push alone can give (idea 876: motion carried off as sound takes some number of these).
python3 -W ignore -B srt1_size.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "OSW1_outer_stars_weighed"))
import osw1_size as Z; S, L10, A0 = Z.S, Z.L10, Z.A0; import numpy as np; OUT = []
KPC, GYR, GN = 3.0857e21, 3.1557e16, 6.674e-8; K, V0, Q = 500., 2e7, .15; AGE, DEEP = 4., .58      # the time (Gyr) a charge has had, and the part of its pull that is lost where nothing has settled: both set on the theory's own halos (srt1_halo_check.py), never on discs
COOL = K * V0 * (1 - (1 - Q) ** 2) / 2          # cm^3 / g / s
def P(s=""): print(s, flush=True); OUT.append(s)
def clocks(b, r, a0):
    """times in Gyr at rings r (kpc) with ordinary matter's pull b = r g_N (km/s)^2, on the law: MEET, TURN; and the charge's share of the whole pull"""
    V2 = S.law(np.maximum(b, 1.), r, a0); V2 = 10 ** (2 * V2); gc = np.maximum(V2 - b, 1e-6 * V2) * 1e10 / (r * KPC); rho = gc / (4 * math.pi * GN * r * KPC); return dict(MEET=1 / (COOL * rho) / GYR, TURN=r * KPC / np.sqrt(V2 * 1e10) / GYR), 1 - b / V2, rho
def main():
    D = S.get(); D = S.sub(D, S.sets(D)["ALL"]); D.pop("V"); D.pop("eV"); m, x = Z.mx(D); e, _ = Z.ends(D); src, rd = D["src"], L10(D["last"] / D["Rd"]); third = np.percentile(x, (33.3, 66.7)); lo, hi = x < third[0], x > third[1]; q3 = lambda v: " / ".join(f"{q:.3g}" for q in np.percentile(v, (2.5, 50, 97.5)))
    P(f"{len(m)} discs. Warmth of motion falls at {COOL:.3g} rho per second (rho in g/cm^3). The rule gives the charge {AGE:g} Gyr and takes {DEEP:g} of its pull where nothing has settled (set on the theory's own halos).")
    for ft, a0 in A0.items():
        T, sh, rho = clocks(D["st"] + D["gs"], D["r"], a0); P(f"\n== {ft}. At the last ring: density {q3(rho[e])} g/cm^3; the charge makes {q3(sh[e])} of the pull (2.5 / 50 / 97.5 per cent of discs)")
        for t in T:
            y = L10(T[t][e]); X = S.design(m, x, x, src, False); c = S.robust(X, y)[0]; cr = S.robust(np.c_[X, rd - np.median(rd)], y)[0]
            P(f"   {t}: {q3(T[t][e])} Gyr at the edge; gas-poor third {np.median(T[t][e][lo]):.3g}, gas-rich third {np.median(T[t][e][hi]):.3g}; log time against gas share {c[-1]:+.3f}, beside reach {cr[-2]:+.3f}, against reach {cr[-1]:+.3f}")
        g = T["MEET"][e]; P(f"   own rate: time had over settling time at the edge {q3(AGE / g)}; motion left if it falls off by e in each time {q3(np.exp(-AGE / g))}; slowest disc {D['name'][np.argmax(g)]} {g.max():.2f} Gyr; discs with less than three times: {(AGE / g < 3).sum()}")
        M = 10 ** m; rr = np.geomspace(1, 1000, 400); R = []
        for j in range(len(M)):
            b = 4.30091e-6 * M[j] / rr; w = rr > D["last"][j]; tt = clocks(b, rr, a0)[0]["MEET"]; k = np.flatnonzero(w & (tt > AGE)); R.append(rr[k[0]] if len(k) else np.nan)
        R = np.array(R); P(f"   idea 726, the shell that is just settling now (settling time = {AGE:g} Gyr): at {q3(R)} kpc, {q3(R / D['last'])} times the last radius")
        for t, XS in (("MEET", (1, 2, 3, 5, 7, 10, 15, 30)), ("TURN", (1, 3, 10, 20, 30, 50, 100))):
            for k in XS:
                E = np.exp(-AGE / (k * T[t])); d = .5 * L10(1 - DEEP * sh * E); y = d[e]; X = S.design(m, x, x, src, False); c = S.robust(X, y)[0]; cr = S.robust(np.c_[X, rd - np.median(rd)], y)[0]; P(f"   {t} taken {k:>3} times as long, edges {np.median(y):+.4f} dex, gas-poor third {np.median(y[lo]):+.4f}, gas-rich {np.median(y[hi]):+.4f}; slope on gas {c[-1]:+.4f}, on reach {cr[-1]:+.3f}")
    P("SRT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "srt1_size.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
