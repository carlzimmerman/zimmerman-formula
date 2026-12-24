"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23 sums on paper: what the particle must be (page, section 5) and the hidden atom's own numbers. Natural units, GeV. python3 sheet.py -> sheet.out"""
import math as M, os
HERE = os.path.dirname(os.path.abspath(__file__)); L = ["PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."]
def say(s=''): print(s); L.append(s)
CG = 1.78266192e-24 / 3.893794e-28          # 1 cm^2/g in GeV^-3
C = 299792.458; CM = 1.97327e-14                  # GeV^-1 in cm
assert abs(CG / 4578.2 - 1) < 1e-3   # known answer: 1 barn/GeV is 0.5610 cm^2/g
assert abs(1e-24 / 1.78266192e-24 - .5610) < 1e-3
say(f'1 cm^2/g = {CG:.1f} GeV^-3')
say('\n(a) If the meeting is one wave (a small contact), the largest mass that can be 500 cm^2/g at 200 km/s and 111 at 900:')
for w, s in ((200., 500.), (900., 500 * 200 / 900)):
    v = w / C; say(f'   at {w:.0f} km/s: losing meetings up to pi/k^2: {(4 * M.pi / v ** 2 / (s * CG)) ** (1 / 3):.2f} GeV; any meeting up to 4 pi/k^2: {(16 * M.pi / v ** 2 / (s * CG)) ** (1 / 3):.2f} GeV')
say('\n(b) A pair of equal halves that comes apart at w_0, energy m w_0^2/4: its halves meet with the size 4 pi/(1/a^2 + k^2) that their own bond fixes. Least mass for 0.5 cm^2/g:')
for w0 in (700., 900.):
    for w in (1000., 3000.):
        a2 = 1 / (.5 * (w0 / C) ** 2 / 4); say(f'   w_0 {w0:.0f}, halves at {w:.0f} km/s: {(2 * 4 * M.pi / (1 / a2 + (w / C / 4) ** 2) / (.5 * CG)) ** (1 / 3):.0f} GeV, against at most {(4 * M.pi / (900. / C) ** 2 / (500 * 200 / 900 * CG)) ** (1 / 3):.1f} GeV from (a): shut')
say('\n(c) The way back, if broken is only another inner state: share free in clusters 0.998 asks for at least %.0f times as many broken states as calm ones (e^%.1f); if light pieces fly off there is no way back but meeting one again (below).' % (.998 / .002, M.log(.998 / .002)))
say('\n(d) The spark: w_0^2/8 = %.2e (km/s)^2 per unit mass at 900 km/s = %.2e of the rest energy.' % (900 ** 2 / 8, 900 ** 2 / 8 / C ** 2))
say('\n(f) THE HIDDEN ATOM: core of mass m, one light piece of mass me, hidden charge strength al. Light piece circles at al c.')
xi = 8 * M.pi / 2 ** 1.5                           # Lindhard and Scharff 1961, equal atoms with one light piece: force / density = 8 pi a0 w / 2^(3/2)
def atom(m, vorb):
    al = vorb / C; need = .5 * 75 * CG * 200 / C   # the drag of the law: dw/dt per body = .5 q K 200 km/s rho w
    a0 = need * m * m / xi; me = 1 / (al * a0); I = al * al * me / 2; el = lambda w: 16 * M.pi * al ** 2 * M.log(max(3., m * (w / C) ** 2 * a0 / (2 * al))) / (m * m * (w / C) ** 4) / m / CG
    rho = .3; n = rho / m; rec = 10 * al ** 3 / me ** 2 * 1.17e-17 * n * 4.1e17
    nc = 1e-2 / m * (CM) ** 3; wp = M.sqrt(4 * M.pi * al * nc / me); return al, a0, me, I, el, rec, 1 / wp * CM
say('   K q = 75 cm^2/g fixes the size of the atom for each mass; the stripping speed fixes the hidden charge.')
say('   core GeV | circling speed | hidden charge al (ours 0.0073) | light piece MeV | size cm | energy to strip eV | true bounce, cm^2/g at 50, 100, 200, 1000 km/s (friction 75 x 200/w) | chance to find a new light piece in 13 Gyr at 0.3 GeV/cm^3 | plasma length in a cluster cm')
for v in (900., 1000., 1300., 1500., 2000.):
    for m in (10., 30., 100., 300., 1000., 1e4):
        al, a0, me, I, el, rec, wp = atom(m, v); say(f'   {m:7.0f} | {v:5.0f} km/s | {al:.4f} | {me * 1e3:9.3g} | {a0 * CM:.2e} | {I * 1e9:9.3g} | ' + ', '.join(f'{el(w):.2g}' for w in (50, 100, 200, 1000)) + f' | {rec:.1e} | {wp:.1e}')
say('   so the core must be heavy, or bounces win over friction in small galaxies and broken cores are not silent; and the hidden force must reach farther than the atom and less far than the plasma length, or broken cores of two clusters would feel each other as a plasma.')
say('\n(g) the push energy at a breaking: per unit mass up to about 1e6 (km/s)^2 = 1.1e-5 of the rest energy. A light piece that carries it off gives the core a recoil of about 1.1e-5 c = 3 km/s: no kick, as GWP14 needs.')
say('\n(h) colder than us: one kind of hidden light with a temperature x times ours counts as 4.40 x^4 extra neutrinos; at most 0.3 asks x <= %.2f.' % ((.3 / (8 / 7 * (11 / 4) ** (4 / 3))) ** .25))
g = 6.6743e-11 * (100 + 122.3) * 1.78266192e-27 / 2.3e5 ** 2
say('\n(e) not seen because it feels only gravity from us: a 100 GeV one turns a xenon nucleus aside with a size of %.0e cm^2.' % (M.pi * g * g * 1e4))
def edge(ok, lo, hi):   # ok(lo) != ok(hi); returns the crossing
    s = ok(lo)
    for _ in range(60):
        c = M.sqrt(lo * hi)
        if ok(c) == s: lo = c
        else: hi = c
    return M.sqrt(lo * hi)
say('\n(i) The window for the core, one light piece each:')
WIN = {}
for v in (900., 1000., 1300., 1500., 2000.):
    a = edge(lambda m: atom(m, v)[4](100.) <= 150., 1., 1e5); b = edge(lambda m: atom(m, v)[4](1000.) <= .5, 1., 1e5); c = edge(lambda m: atom(m, v)[5] <= .1, 1., 1e5); lo = max(a, b); WIN[v] = lo, c
    say(f'   circling {v:.0f} km/s: friction beats bounces at 100 km/s from {a:.0f} GeV; broken cores silent (0.5 cm^2/g at 1000 km/s) from {b:.0f} GeV; fewer than 1 in 10 finds a new light piece up to {c:.0f} GeV: window {lo:.0f} to {c:.0f} GeV; light piece {atom(lo, v)[2] * 1e3:.2f} to {atom(c, v)[2] * 1e3:.3f} MeV; energy to strip {atom(lo, v)[3] * 1e9:.0f} to {atom(c, v)[3] * 1e9:.1f} eV')
say('\n(j) The young universe. Before the atoms form, hidden light holds the hidden plasma up and washes out small clumps up to the distance sound can cross. x = hidden over our temperature; atoms form at about I/25.')
H0 = 67.4 / C; OG = 2.47e-5 / .674 ** 2; OR = OG * 1.68; OC = .120 / .674 ** 2; OM = .1424 / .674 ** 2
def sound(x, I):
    zr = max(I / 25 / (x * 2.349e-4) - 1, 1.); n, s = 4000, 0.; la = M.log(1e-10); lb = -M.log(1 + zr); h = (lb - la) / n
    for i in range(n):
        a = M.exp(la + (i + .5) * h); R = .75 * OC * a / (OG * x ** 4); s += h * M.sqrt(1 / 3 / (1 + R)) / (a * H0 * M.sqrt(OR / a ** 4 + OM / a ** 3 + 1 - OM))
    return zr, s
for m, v in ((100., 900.), (300., 900.), (100., 1000.), (200., 1000.), (200., 1300.), (200., 1500.), (100., 2000.), (150., 2000.)):
    I = atom(m, v)[3] * 1e9; say(f'   core {m:.0f} GeV, {I:.1f} eV: ' + '; '.join('x %.2g: atoms at redshift %.0f, sound crosses %.3g Mpc' % ((x,) + sound(x, I)) for x in (.5, .1, .05, .02)) + '; at most 0.05 Mpc (hydrogen clouds still see clumps of that size) asks x <= %.3f' % edge(lambda x: sound(x, I)[1] <= .05, 1e-3, .6))
say('\n(l) Do the stripped pieces in a cluster cool and sink? Time for them to shine their heat away by braking on each other, 1/(al s_T n c), s_T = 8 pi al^2/(3 me^2), at 1 GeV/cm^3 (deep in a cluster), circling 2000 km/s: ' + '; '.join('core %.0f GeV %.0e yr' % (m, (lambda al, a0, me, *_: 1 / (al * 8 * M.pi * al ** 2 / (3 * me ** 2) * CM ** 2 * (1 / m) * C * 1e5) / 3.156e7)(*atom(m, 2000.))) for m in (110., 130., 147.)) + '. Against 1.4e10 yr: they stay hot.')
assert abs(8 * M.pi * (1 / 137.036) ** 2 / (3 * .000510999 ** 2) * CM ** 2 / 6.652e-25 - 1) < 1e-3   # known answer: our own light piece gives Thomson's size
say('\n(k) The weakest link. Friction in step with speed needs levels close together: at speed w a level at height dE is reached easily only if dE < about 2 w/v of the strip energy. At 50 km/s that is %.2f of it for 900 km/s. One light piece has its first level at 0.75. So the atom needs several light pieces with close levels, or small galaxies do not settle.' % (100 / 900) + ' For 1300 km/s: %.2f.' % (100 / 1300))
say('\n(m) Stripping speed against circling speed. A heavy core passing at w can hand a light piece at rest at most 2 me w^2 (known: a wall meeting a ball sends it off at 2w), and it takes me v^2/2 to free it: so nothing is freed below w = v/2, a sharp onset. Stripping at 1000 km/s then means circling at up to 2000 km/s, hidden charge %.4f against our 0.0073; circling at 1000 km/s, %.4f, if the stripping sets in at the circling speed itself.' % (2000 / C, 1000 / C))
hi = edge(lambda v: edge(lambda m: atom(m, v)[4](100.) <= 150., 1., 1e5) < edge(lambda m: atom(m, v)[5] <= .1, 1., 1e5), 900., 6000.)
say('   the window for the core closes when the light pieces circle faster than %.0f km/s.' % hi)
v = C / 137.036; m = edge(lambda m: atom(m, v)[2] >= .000510999, 1., 1e4); al, a0, me, I, el, rec, wp = atom(m, v)
assert abs(a0 * CM / 5.29177e-9 - 1) < 1e-3 and abs(I * 1e9 / 13.6057 - 1) < 1e-3   # known answer: our own hydrogen
say('\n(n) A curiosity, not evidence. Take a hidden copy of our own electric charge and our own electron. Then nothing is stripped below %.0f km/s, and K q = 75 cm^2/g asks a core of %.0f GeV (%.0f proton masses); true bounce %.0f cm^2/g at 100 km/s and %.2f at 1000; chance to find a new light piece %.2f. The runs that hold ask 1000 to 1100 km/s. One number met, within the factor two or so that the sums leave open.' % (v / 2, m, m / .938272, el(100.), el(1000.), rec))
open(os.path.join(HERE, 'sheet.out'), 'w').write('\n'.join(L) + '\n')
