"""EXS1 on paper: can exploding stars break calm charge, how much, and would that make gas-rich discs lag at the edge? No measured speed is read here.
Broken charge neither pushes nor is pushed; its weight counts beside ordinary matter's in the law (RFM3: g_N + g_b = g^2 / (a0 + g)). B = beta x the mass of living stars: one number for all galaxies.
Where it is broken it stands still, loses the push and falls. In a well with a flat curve a shell let go at r0 spends the share erfc(sqrt(ln(r0/r))) of its time inside r. Four places:
  NEAR  broken where the stars were born (exponential disc), then falls
  R5, R10  broken evenly in radius out to 5 or 10 star-disc lengths (calm charge has equal mass per length), then falls
  PUSH  the same out to where the push lets go (g_c = 0.0741 a0), about 100 kpc: winds that cross the whole calm halo (idea 235)
python3 -W ignore -B exs1_size.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "OSW1_outer_stars_weighed"))
import osw1 as O, numpy as np; from scipy.special import erfc; Z, S, L10, A0, EXT = O.Z, O.S, O.L10, O.A0, O.EXT; OUT = []
PLACES = ("NEAR", "R5", "R10", "PUSH"); G = 4.30091e-6; D0 = .0741; WB = 900.       # G in kpc (km/s)^2 / Msun; WB: breaking speed, km/s
def P(s=""): print(s, flush=True); OUT.append(s)
def ball(y):
    """share inside y = r / R of charge let go evenly in radius out to R and fallen"""
    y = np.clip(y, 1e-9, 1.); s = np.sqrt(np.log(1 / y)); return erfc(s) + 2 / math.sqrt(math.pi) * y * s
_u = np.linspace(0, 20, 4001)[1:]; _m = _u * np.exp(-_u); _m /= _m.sum(); _x = np.geomspace(.005, 60, 300); _near = np.array([(_m * np.where(_u <= x, 1., erfc(np.sqrt(np.log(np.maximum(_u / x, 1.)))))).sum() for x in _x])
def reach(M, a0): return np.sqrt(G * M / (a0 * (D0 / (1 - D0)) ** 2 / (1 + D0 / (1 - D0))))        # kpc, where the pull of calm charge falls to D0 a0
def inside(D, t, a0, fall=True):
    """share of the broken charge inside each ring; fall = False: it stays where it was broken"""
    i, r = D["id"], D["r"]; Rd = D["Rd"][i]; ball_ = ball if fall else (lambda y: np.minimum(y, 1.))
    return (np.interp(r / Rd, _x, _near) if fall else 1 - (1 + r / Rd) * np.exp(-r / Rd)) if t == "NEAR" else ball_(r / (reach(10 ** D["ms"] + 10 ** D["mg"], a0)[i] if t == "PUSH" else float(t[1:]) * Rd))
def broken(D, t, beta, a0, fall=True, listed=False):
    """the store with broken charge put beside the stars; it goes with each disc's own star factor (listed: with the star mass of the tables)"""
    k = "gs" if listed else "st"; return dict(D, **{k: D[k] + np.asarray(beta) * G * 10 ** D["ms"][D["id"]] * inside(D, t, a0, fall) / D["r"]})
MSUN, PC, YR = 1.989e33, 3.0857e18, 3.156e7
def swept():
    """gas mass (Msun) a blast of 1e51 erg has gathered when its front has slowed to 900 km/s (Sedov, 1.15), and explosions per Msun of living stars (0.0106 of heavy stars and 0.0013 of white dwarfs per Msun born, 0.41 given back)"""
    return 4 / 3 * math.pi * 1.15 ** 5 * .16 * 1e51 / (WB * 1e5) ** 2 / MSUN, (.0106 + .0013) / .59
def main():
    D = O.get(); V = D.pop("V"); del V; m, x = Z.mx(D); third = np.percentile(x, (33.3, 66.7)); lo, hi = x < third[0], x > third[1]; e = np.cumsum(np.bincount(D["id"], minlength=len(m))) - 1; q = lambda v: " / ".join(f"{a:.3g}" for a in np.percentile(v, (2.5, 50, 97.5))); fr = O.frame(D); ms = 10 ** D["ms"]
    P(f"{len(m)} discs. Share of ordinary mass in stars, gas-poor and gas-rich third: {np.median((ms / 10 ** m)[lo]):.2f}, {np.median((ms / 10 ** m)[hi]):.2f}")
    P("\n1. The theory as written: only charge breaks charge, at 900 km/s or more against each other. Ordinary matter acts on it by its pull alone.")
    v, rho, K = 200e5, 1e-24, 500 * 200e5; rb = 2 * 1.327e26 / (.5 * WB * 1e5) ** 2; ve = .5 * WB * 1e5; fl = math.pi * rb ** 2 * (1 + (ve / v) ** 2) * rho * v * 1e10 * YR; tau = K * rho * (ve / v) * 2 * rb / ve
    P(f"   A star of one sun: streams from opposite sides meet at 900 km/s inside {rb / 6.957e10:.1f} solar radii. In 10 Gyr {fl / MSUN:.1e} Msun of charge pass there (density 1e-24 g/cm^3, 200 km/s), and {tau:.0e} of it meets other charge there. Broken per star: {fl * tau / MSUN:.0e} Msun. The same per sun of mass for white dwarfs, neutron stars and black holes")
    sw, sn = swept(); P(f"   The pull of a shell of {sw:.0f} Msun that passes at 1 pc with 900 km/s moves the charge by {2 * G * 1e3 * sw / WB:.0e} km/s (900 are needed)")
    P(f"\n2. A new rule, a blast wave breaks the calm charge it runs over while faster than 900 km/s. Gas gathered by then {sw:.0f} Msun per explosion, whatever the gas density; {sn:.4f} explosions per Msun of living stars; so beta = {sw * sn:.2f} x (density of calm charge / density of gas) where stars are born")
    for ft, a0 in A0.items():
        r = 1.68 * D["Rd"]; b = G * 10 ** m / r; g = b / r; gg = g / 2 + np.sqrt(g * g / 4 + a0 * g); gc = gg - g; rnd = gc / (4 * math.pi * G * r) / 1e9; sh = gc / (2 * math.pi * G) / 1e6        # Msun / pc^3 for a round halo; Msun / pc^2 if the cold part lies on the disc
        for lab, rc in (("round halo", rnd), ("cold part on the disc, 600 pc thick", sh / 600)): be = sw * sn * rc / .034; H = broken(D, "NEAR", be[D["id"]], a0); y = miss(D, H, a0, fr); P(f"   {ft}, {lab}: calm charge {q(rc)} Msun/pc^3, gas 0.034 (one atom per cm^3): beta {q(be)}; gas-poor third {np.median(be[lo]):.2f}, gas-rich {np.median(be[hi]):.2f}; edge slope this makes {y[1]:+.4f}, level {y[0]:+.4f}, stars look heavier inside by {y[7]:+.2f} dex")
    P(f"\n3. The same touch in the hot young universe. A blast's column at that moment is about {sw * MSUN / (4 * math.pi * (3 * sw / (4 * math.pi * .034)) ** (2 / 3) * PC ** 2):.1e} g/cm^2, so to break most of what it passes the touch needs"); col = sw * MSUN / (4 * math.pi * (3 * sw / (4 * math.pi * .034)) ** (2 / 3) * PC ** 2); kb = 1 / col
    T = 1.6726e-24 * (WB * 1e5) ** 2 / 3 / 1.38e-16; z = T / 2.7255; t = 2.42e19 / z ** 2; rb_ = .0224 * 1.878e-29 * z ** 3; P(f"   at least {kb:.0e} cm^2/g. Protons move at 900 km/s on average when T = {T:.1e} K, redshift {z:.1e}, age {t:.0e} s; a charge then has {kb * rb_ * WB * 1e5 * t:.0e} such meetings per age of the universe. To have fewer than one the touch must be below {1 / (rb_ * WB * 1e5 * t):.0e} cm^2/g, where a blast breaks {col / (rb_ * WB * 1e5 * t):.0e} of what it runs over. If electrons count too, the same holds from redshift {z / 1836:.0e} on")
    P("\n4. How much is needed? The law on ordinary matter and broken charge true, read by the law on ordinary matter alone; no errors. First with stars as listed: slope on gas share at the edge (seen -0.054 / -0.056) and inside (seen about +0.01). Then with stars weighed by each disc's inner rings: seen at the edge -0.038 / -0.041, level -0.017 / -0.028")
    _, I_ = Z.ends(D)
    def plain(H, a0):
        y = S.law(np.maximum(H["st"] + H["gs"], 1.), D["r"], a0) - S.law(np.maximum(D["st"] + D["gs"], 1.), D["r"], a0); E = y[e]; In = np.array([np.median(y[k]) if len(k) else np.nan for k in I_]); g = np.isfinite(In); sl = lambda y, g: S.robust(S.design(m[g], x[g], x[g], D["src"][g], False), y[g])[0][-1]; return sl(E, np.ones(len(E), bool)), sl(In, g)
    for ft, a0 in A0.items():
        P(f"  {ft}: the push lets go at {q(reach(10 ** m, a0))} kpc, {q(reach(10 ** m, a0) / D['last'])} last radii")
        for t in PLACES:
            I = inside(D, t, a0); P(f"   {t}: share of B inside the last ring {q(I[e])}")
            for be in dict(NEAR=(.3, 1, 3), R5=(.3, .6, 1, 2, 4), R10=(.3, .6, 1, 2, 4, 8), PUSH=(1, 3, 6, 12, 25, 50))[t]:
                H = broken(D, t, be, a0); y, W = miss(D, H, a0, fr, True); P("      beta %-4s: stars as listed, edge gas %+.3f, inside %+.3f; stars weighed inside: " % (be, *plain(H, a0)) + f"edge level {y[0]:+.3f}, gas {y[1]:+.3f}, mass {y[2]:+.3f}, reach {y[3]:+.3f}; 0.7 ring {y[4]:+.3f}, {y[5]:+.3f}; stars {y[7]:+.3f}, {y[8]:+.3f} | edges gas-poor {np.nanmedian(W[lo, 0]):+.3f}, gas-rich {np.nanmedian(W[hi, 0]):+.3f}; B over ordinary mass, all / inside the last ring {np.median(be * ms / 10 ** m):.2f} / {np.median(be * ms / 10 ** m * I[e]):.2f}")
    P("EXS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "exs1_size.out"), "w").write("\n".join(OUT) + "\n")
def miss(D, H, a0, fr, full=False):
    """the ten numbers when speeds follow H and are read with D; no errors"""
    T = dict(D, V=10 ** S.law(np.maximum(H["st"] + H["gs"], 1.), D["r"], a0)); o = O.forecast(T, a0, np.zeros(len(D["r"])), fr); f = O.features(D, o[None])[0]; z = O.features(D, O.forecast(dict(D, V=10 ** S.law(np.maximum(D["st"] + D["gs"], 1.), D["r"], a0)), a0, np.zeros(len(D["r"])), fr)[None])[0]; return (f - z, o) if full else f - z
if __name__ == "__main__": main()
