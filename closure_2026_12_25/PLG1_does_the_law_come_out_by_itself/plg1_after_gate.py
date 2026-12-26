"""PLG1, after the reading, no vote: halos weighed by bent light on the project's own gate for rotation curves, G10a (line 0.0660 dex)
    python3 -B -W ignore plg1_after_gate.py            (PLG1_LIGHT=_both in front: three times the light)
The gate's own program is used read-only (DCS1's grader, as NWT28 and HEQ1 load it): all its galaxies, each with its own best star mass inside the gate's range. Star masses go to DESI's scale by D9's relation.
Way 1: the halo belongs to the star mass at half a sun per sun of light. Way 2: the halo goes with the star mass that the gate fits to the curve, as HEQ1's halos do, so there speeds enter through that one number per galaxy, for the law as for the halos.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import sys; sys.argv = [sys.argv[0], "none"]; sys.dont_write_bytecode = True
import plg1 as p; from plg1 import *
SRC = os.path.join(TOP, "closure_2026_12_10", "DCS1_decoupled_cold_sector", "dcs1_gal.py"); s = open(SRC).read(); N = {"__file__": SRC, "__name__": "dcs1_gal_exec"}; exec(compile(s[:s.index('P("G10a: PD1 / QX8 SPARC grader')], SRC, "exec"), N)
GA, f_law, UPS, MSUN, KPC, GSI = N["GALS"], N["f_law"], np.asarray(N["N"]["UPS"] if "N" in N and isinstance(N["N"], dict) else N["UPS"], float), N["MSUN"], N["KPC"], N["G"]
OUT.clear(); LINE = .0660; L36 = np.array([q["meta"]["L36"] * 1e9 for q in GA]); own_ = np.log10(.5 * L36)
def rms(pull, sel=None, per=False):
    """the gate's measure: each galaxy at its own best star mass, all points weighed as the gate does"""
    a = b = 0.; one = []
    for i, q in enumerate(GA):
        if sel is not None and not sel[i]: continue
        g = pull(i, q); r = np.where(q["OK"], np.log10(q["GO"])[:, None] - np.log10(np.maximum(g, 1e-300)), 0.); W = np.where(q["OK"], q["W"][:, None], 0.); x, y = (W * r * r).sum(0), W.sum(0); k = int(np.argmin(x / np.maximum(y, 1e-300))); a += x[k]; b += y[k]; one.append((x[k], y[k], UPS[k]))
    return (math.sqrt(a / b), np.array(one)) if per else math.sqrt(a / b)
GBP = lambda q: np.maximum(q["GB"], 0)
law = lambda a0: lambda i, q: f_law(q["GB"], a0)
k = LMS > 9.3; L_ = [np.polyfit(LMS[k & q] - 10.4, LMD[k & q], 1) for q in (RAD, ~RAD)]; desi = lambda x: np.mean([np.polyval(v, x - 10.4) for v in L_], 0)
h = weigh(STD); LMASS = lambda x, up=0.: h["A"] + h["B"] * (desi(x) - 10.4) + up
def part(lM, r, vb, squeeze, share):
    """plg1.py's halo with only a share of it pulling; the squeeze is reckoned from the part that pulls"""
    v = share * halo(lM, r, vb, 0., False); return v * (.45 + .38 * (FB * vb / v + 1.16) ** .53) if squeeze else v
def light(squeeze, way, up=0., share=1.):
    def f(i, q):
        x = own_[i] if way == 1 else np.log10(UPS * L36[i])[None]; r = q["R"][:, None]; vb = GBP(q) * q["Rm"][:, None] / 1e6; v2 = part(LMASS(x, up) * np.ones((1, len(UPS))), r, vb, squeeze, share); return GBP(q) + v2 * 1e6 / q["Rm"][:, None]
    return f
good = 0
for n, a, w in (("canonical", A0["canonical"], .0541), ("alt", A0["alt"], .0537)): v = rms(law(a)); ok = abs(v - w) < 6e-5; good += ok; P(f"{'PASS' if ok else 'FAIL'} known answer, the law on ordinary matter, {n}: {v:.4f} (gate's {w})")
# a third known answer: HEQ1's halos after star mass (Moster et al. 2013, its concentration, 5.41/6.41 of the pull) tied as in way 2, bare 0.0783; then squeezed, which HEQ1 did not run
_x = lambda l: 10 ** (l - 11.590); _ms = lambda l: l + np.log10(2 * .0351 / (_x(l) ** -1.376 + _x(l) ** .608)); LH = np.linspace(8, 16, 3201); mn = lambda x: np.log1p(x) - x / (1 + x)
def heq1(squeeze):
    def f(i, q):
        M = 10 ** np.interp(np.log10(np.maximum(UPS * L36[i], 1e4)), _ms(LH), LH)[None]; c = 5.71 * (M / (2e12 / .7)) ** -.084; R2 = (3 * M / (800 * math.pi * N["rhoc_kpc"](0.))) ** (1 / 3); r = q["R"][:, None]; v = FB / (1 + FB) * GSI * M * MSUN * mn(np.minimum(r, R2) * c / R2) / mn(c) / q["Rm"][:, None]; vb = GBP(q) * q["Rm"][:, None]
        return GBP(q) + (v * (.45 + .38 * (FB * vb / v + 1.16) ** .53) if squeeze else v) / q["Rm"][:, None]
    return f
v = [rms(heq1(sq)) for sq in (False, True)]; ok = abs(v[0] - .0783) < 6e-5; good += ok; P(f"{'PASS' if ok else 'FAIL'} known answer, HEQ1's halos after star mass, bare: {v[0]:.4f} (HEQ1's 0.0783); squeezed {v[1]:.4f} {'MET' if v[1] <= LINE else 'not met'}")
assert good == 3
rng_ = (desi(own_) >= EF[0]) & (desi(own_) <= EF[-1]); P(f"{len(GA)} galaxies, {int(sum(q['OK'].sum() for q in GA))} points; {int(rng_.sum())} galaxies inside the range of star masses that the light covers. Halos by light: log M200 = {h['A']:.2f} + {h['B']:.2f} (log star mass, DESI's scale, - 10.4)")
T = {"HEQ1 star-mass halos, bare, squeezed": v}; g = np.arange(-10.6, -9.6, .01); y = [rms(law(10 ** a)) for a in g]; j = int(np.argmin(y)); P(f"the law with a0 fitted by this measure: {10 ** g[j]:.2e}, {y[j]:.4f}; ordinary matter alone {rms(lambda i, q: GBP(q)):.4f}"); T["law fitted"] = [10 ** g[j], y[j]]
for way in (1, 2):
    for sq in (False, True):
        a, b = rms(light(sq, way)), rms(light(sq, way), rng_); T[f"way {way} {'squeezed' if sq else 'bare'}"] = [a, b]; P(f"halos by light, way {way}, {'squeezed' if sq else 'bare    '}: all galaxies {a:.4f} {'MET' if a <= LINE else 'not met'} | in the light's range {b:.4f} (the law there, canonical / alt {rms(law(A0['canonical']), rng_):.4f} / {rms(law(A0['alt']), rng_):.4f})")
# light weighs a halo with its hot gas. The disc's own matter is taken off already (plg1.py, heavy), so of what is left 0.9 to 1 is cold; HEQ1 takes 5.41/6.41
for sh in (.9, FB / (1 + FB)):
    v = [rms(light(sq, 2, 0., sh)) for sq in (False, True)]; T[f"way 2, share {sh:.3f}"] = v; P(f"way 2 again, {sh:.3f} of the halo's pull felt in the disc: bare {v[0]:.4f} {'MET' if v[0] <= LINE else 'not met'}, squeezed {v[1]:.4f} {'MET' if v[1] <= LINE else 'not met'}")
# the looser halos that HEQ1 takes (Duffy et al. 2008, simulations with an older cosmology) in the place of Dutton and Maccio 2014, in the light and in the disc alike
keep = p.cmr, h; p.cmr = lambda lM, dc=0.: 5.71 * (10 ** np.asarray(lM, float) / (2e12 / .7)) ** -.084 * 10 ** dc; p._T.clear(); h = weigh(STD)
for sh in (1., .9): v = [rms(light(sq, 2, 0., sh)) for sq in (False, True)]; T[f"way 2, looser halos, share {sh:.3f}"] = v; P(f"way 2 again, looser halos (HEQ1's shape; log M200 = {h['A']:.2f} + {h['B']:.2f} x), {sh:.1f} of the pull: bare {v[0]:.4f} {'MET' if v[0] <= LINE else 'not met'}, squeezed {v[1]:.4f} {'MET' if v[1] <= LINE else 'not met'}")
p.cmr, h = keep; p._T.clear()
ups = np.arange(-.6, .61, .05)
for sq in (False, True): z = [rms(light(sq, 2, u)) for u in ups]; m = int(np.argmin(z)); w = ups[np.array(z) <= LINE]; T[f"shift {'squeezed' if sq else 'bare'}"] = [float(ups[m]), z[m]]; P(f"halo masses moved by one factor for all, way 2, {'squeezed' if sq else 'bare'}: best at {ups[m]:+.2f} dex, {z[m]:.4f}; the line is met " + (f"from {w[0]:+.2f} to {w[-1]:+.2f} dex" if len(w) else "nowhere"))
x = rms(light(False, 2, math.log10(3)));  P(f"sabotage, halos three times as heavy: {x:.4f} {'(seen)' if x > LINE else '(NOT SEEN)'}"); T["sabotage"] = x
o = {n: rms(f, per=True)[1] for n, f in (("light", light(False, 2)), ("law", law(A0["canonical"])))}; P("star mass per light that the gate picks, middle of the galaxies: " + ", ".join(f"{n} {np.median(v[:, 2]):.2f} (quarters {np.quantile(v[:, 2], .25):.2f} to {np.quantile(v[:, 2], .75):.2f})" for n, v in o.items()))
third = np.digitize(own_, np.quantile(own_, [1 / 3, 2 / 3])); P("three groups by star mass, small to large: light, bare " + " ".join(f"{rms(light(False, 2), third == i):.4f}" for i in range(3)) + "; squeezed " + " ".join(f"{rms(light(True, 2), third == i):.4f}" for i in range(3)) + "; law, canonical " + " ".join(f"{rms(law(A0['canonical']), third == i):.4f}" for i in range(3)))
save("plg1_after_gate", T)
