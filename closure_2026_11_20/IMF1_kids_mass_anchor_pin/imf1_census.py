"""IMF1: AMW1's census Q = f_gal Y / R recomputed with the KiDS mass anchor pinned (reported; changes no frozen label).
Anchor = LePhare MASS_MED (Chabrier 2003, BC03; Bilicki+2021 sec. 4, Brouwer+2021 sec. 3.3) + 0.15 dex. Measured
fluxscale of the isolated lenses (imf1_fluxscale.out): median 0.170, mass-weighted 0.183 dex. KiDS AUTO-total masses sit
below GAMA totals by 0.056 (Brouwer+2021) to 0.09 dex (Bilicki+2021). Cosmic stellar fraction f_star = 0.045 +- 0.012
(Chabrier, total masses; Connor+2025 via AMW1), cold gas 0.011. On the anchor: f_gal = f_star 10^(0.15 - fs - dG) + 0.011.
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import itertools
R, LINE, FS, SFS, FC = 5.41, 0.9085, 0.045, 0.012, 0.011
Y = {"canonical": (59.49, 74.2), "alt": (59.50, 70.2)}          # form B AMT1 count, LCDM NFW fit (AMW1 primary)
rows = []
for fs, dG in itertools.product((0.170, 0.183), (0.056, 0.09)):
    off = 0.15 - fs - dG
    for s, tag in ((0, "central"), (+1, "+1 sigma")):
        fg = (FS + s * SFS) * 10**off + FC
        for foot, (yb, yl) in Y.items():
            qb, ql = fg * yb / R, fg * yl / R
            rows.append((fs, dG, off, tag, foot, fg, qb, ql, qb <= LINE, ql <= LINE))
print(f"{'fs':>5} {'dG':>5} {'offset':>7} {'f_star':>9} {'footing':>9} {'f_gal':>7} {'Q_B':>6} {'Q_L':>6}  allowed B / L")
for r in rows:
    print(f"{r[0]:5.3f} {r[1]:5.3f} {r[2]:+7.3f} {r[3]:>9} {r[4]:>9} {r[5]:7.4f} {r[6]:6.3f} {r[7]:6.3f}  {r[8]} / {r[9]}")
both = all(r[8] and r[9] for r in rows)
print(f"\ncensus allows both sides in every pinned row (central and +1 sigma, both footings): {both}")
print(f"AMW1's frozen primary used f_gal = 0.0746 (MASS_MED + 0.15 read as an offset on top of Chabrier totals);")
print(f"the pin shows the +0.15 IS the total-flux correction, so that factor double-counted it.")
