"""TWA1 d5: numbers for G0a(ii) (keys under measured Galactic gravitational-wave sources), G4 (local |c_T - 1| at the
shell for C3 and C5), and G9 (is S = 0 at every planet's orbit?).

Literature inputs, not refetched (as frozen): HM Cnc P_orb 321.5 s, 0.55 + 0.27 Msun, d 5 kpc, RA 121.52 Dec +15.55;
ZTF J1539+5027 P_orb 414.8 s, 0.61 + 0.21 Msun, d 2.34 kpc, RA 234.88 Dec +50.46. h0 = 4 (G Mc)^(5/3) (pi f)^(2/3)/(c^4 d).
Tidal tensor of a wave T_ij = -(1/2) d_t^2 h_ij; magnetic part TB_ij = eps_ikl n_k T_lj. Keys in s^-2:
C2 / C4: sqrt((2/3) T.T); C1: sqrt((2/3) |T.T - TB.TB|) (a single wave gives 0); C3 / C5: c^2 x O(k h A).
Monte Carlo (seed 20261208): inclination, polarisation angle, phases; rms over time and orientation.
Writes twa1_d5_numbers.out / .json. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}
G, c, MS, KPC, AU = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0857e19, 1.495978707e11
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
TLOW = {'canonical': 2.244e-26, 'alt': 2.982e-26}           # TWR1 window floor (frozen from cq1.json)
TIN = {'canonical': 3.65e-26, 'alt': 2.982e-26}             # TWR1 RESULT in-band points
THIGH = {'canonical': 5.451e-25, 'alt': 4.784e-25}
SRC = {'HM Cnc': dict(P=321.5, m1=0.55, m2=0.27, d=5.0, ra=121.52, dec=15.55),
       'ZTF J1539+5027': dict(P=414.8, m1=0.61, m2=0.21, d=2.34, ra=234.88, dec=50.46)}

def unit(ra, dec):
    ra, dec = math.radians(ra), math.radians(dec)
    return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])

def basis(n, psi):
    a = np.cross(n, [0, 0, 1.0]); a /= np.linalg.norm(a); b = np.cross(n, a)
    p = math.cos(psi) * a + math.sin(psi) * b; q = -math.sin(psi) * a + math.cos(psi) * b
    return np.outer(p, p) - np.outer(q, q), np.outer(p, q) + np.outer(q, p)

EPS3 = np.zeros((3, 3, 3))
for i, j, kk, s in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)):
    EPS3[i, j, kk] = s
def magnetic(n, T):
    return np.einsum('ikl,k,lj->ij', EPS3, n, T)

waves = {}
for name, s in SRC.items():
    Mc = (s['m1'] * s['m2']) ** 0.6 / (s['m1'] + s['m2']) ** 0.2 * MS
    f = 2.0 / s['P']; om = 2 * math.pi * f
    h0 = 4 * (G * Mc) ** (5 / 3) * (math.pi * f) ** (2 / 3) / (c**4 * s['d'] * KPC)
    waves[name] = dict(n=unit(s['ra'], s['dec']), om=om, h0=h0, f=f)
    P(f"{name}: f_GW {f*1e3:.3f} mHz, h0 {h0:.3e}, omega^2 h0 {om**2*h0:.3e} s^-2")
rng = np.random.default_rng(20261208)
NMC = 20000
names = list(waves)
kE, kC, kE2 = [], [], []
for _ in range(NMC):
    Ts = []
    for nm in names:
        wv = waves[nm]
        ci = rng.uniform(-1, 1); psi = rng.uniform(0, math.pi); ph = rng.uniform(0, 2 * math.pi)
        ep, ex = basis(wv['n'], psi)
        hpl = wv['h0'] * (1 + ci**2) / 2 * math.cos(ph); hcr = wv['h0'] * ci * math.sin(ph)
        T = 0.5 * wv['om']**2 * (hpl * ep + hcr * ex)        # -(1/2) d_t^2 h = (1/2) omega^2 h
        Ts.append(T)
    T1, T2 = Ts
    kE.append(math.sqrt(2 / 3 * np.sum(T1 * T1)))
    kE2.append(math.sqrt(2 / 3 * np.sum((T1 + T2) * (T1 + T2))))
    cr = np.sum(T1 * T2) - np.sum(magnetic(waves[names[0]]['n'], T1) * magnetic(waves[names[1]]['n'], T2))
    kC.append(math.sqrt(2 / 3 * abs(2 * cr)))
rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
K = {'C2_HMCnc_alone': rms(kE), 'C2_both': rms(kE2), 'C1_two_wave_cross': rms(kC)}
K['C4_both'] = K['C2_both']              # the difference connection's gradient sees the wave's (omega/c)^2 h, same order
# C3 / C5: c^2 k h A with A = g/c^2, g ~ 2.32e-10 m/s^2 (the Milky Way's field at the Sun, CQ1), k = omega/c
gMW = 2.32e-10
K['C3_C5_both'] = float(sum(w['om'] / c * w['h0'] * gMW for w in waves.values()))
for kk, v in K.items():
    P(f"K_rad {kk}: {v:.3e} s^-2")
words = {}
for cand, key in (('C1', 'C1_two_wave_cross'), ('C2', 'C2_both'), ('C3', 'C3_C5_both'), ('C4', 'C4_both'), ('C5', 'C3_C5_both')):
    v = K[key]; wd = {}
    for f in ('canonical', 'alt'):
        wd[f] = 'PASSES' if v < 0.1 * TLOW[f] else ('FAILS' if v >= TLOW[f] else 'NOT DECIDED')
    word = 'FAILS' if 'FAILS' in wd.values() else ('PASSES' if all(x == 'PASSES' for x in wd.values()) else 'NOT DECIDED')
    words[cand] = dict(K_rad=v, per_footing=wd, word=word,
                       surviving_subwindow={f: [max(TLOW[f], v), THIGH[f]] for f in ('canonical', 'alt')},
                       inband_point_survives={f: bool(v < TIN[f]) for f in ('canonical', 'alt')})
    P(f"G0a(ii) {cand}: K_rad {v:.3e} vs T*_low {TLOW['canonical']:.3e} / {TLOW['alt']:.3e} -> {wd} -> {word};"
      f" TWR1's in-band point survives: {words[cand]['inband_point_survives']}")
res['G0a_ii'] = words
# information: LVK-rate astrophysical background, Omega_GW = 1e-9 at 25 Hz
H0 = 2.2e-18; fb = 25.0
hc = math.sqrt(3 * H0**2 * 1e-9 / (2 * math.pi**2 * fb**2))
P(f"information: LVK-rate background at 25 Hz (Omega 1e-9): h_c {hc:.2e}, omega^2 h_c {(2*math.pi*fb)**2*hc:.2e} s^-2")
res['LVK_info'] = dict(h_c=hc, tidal=(2 * math.pi * fb)**2 * hc)

# ---- G4: local |c_T - 1| at the shell, C3 and C5 ----
us = np.linspace(1e-3, 1 - 1e-3, 999)
def s1(uu, hh=1e-6): return (TG.s_num(uu + hh) - TG.s_num(uu - hh)) / (2 * hh)
def s2(uu, hh=1e-4): return (TG.s_num(uu + hh) - 2 * TG.s_num(uu) + TG.s_num(uu - hh)) / hh**2
S1 = np.array([s1(q) for q in us]); S2 = np.array([s2(q) for q in us])
zhat = np.array([0, 0, 1.0])
Kij = (np.eye(3) - 3 * np.outer(zhat, zhat)) / 3            # dK/dX_ij for the trace-free norm key (point mass)
Xh = (np.eye(3) - 3 * np.outer(zhat, zhat)) / math.sqrt(6)
def PTF(Y): return Y - np.trace(Y) * np.eye(3) / 3
dirs = []
for th in np.linspace(0.01, math.pi - 0.01, 25):
    for phd in np.linspace(0, math.pi, 13):
        n = np.array([math.sin(th) * math.cos(phd), math.sin(th) * math.sin(phd), math.cos(th)])
        for psi in np.linspace(0, math.pi / 2, 5):
            dirs.append(basis(n, psi)[0:1] + (n,))
eps = 0.1
def NUf(yv): return 0.5 + math.sqrt(0.25 + 1 / yv)
g4 = {}
for f in ('canonical', 'alt'):
    a0 = A0[f]; Ts = TIN[f]
    rs = (2 * G * MS / Ts) ** (1 / 3); yN = G * MS / (a0 * rs**2)
    gphys = a0 * yN * NUf(yN); xph = gphys / a0
    Jt = a0**2 * (xph - math.log(1 + xph))
    WQ = a0**2 * np.trapz([(NUf(max(q, 1e-12)) - 1) * 2 * q for q in np.linspace(1e-6, math.sqrt(yN**2), 2001)],
                          np.linspace(1e-6, math.sqrt(yN**2), 2001))
    worst = {'C3': 0.0, 'C5': 0.0}
    for (e, n) in dirs:
        for cand, Abg, pref in (('C3', gphys / c**2, 8 * Jt), ('C5', yN * a0, 4 * WQ / c**4)):
            Avec = Abg * zhat
            d = 0.5 * (np.einsum('i,lj,l->ij', n, e, Avec) + np.einsum('j,li,l->ij', n, e, Avec) - np.einsum('l,ij,l->ij', n, e, Avec))
            Kd = np.sum(Kij * d)
            dd = np.sum(d * PTF(d)) - np.sum(Xh * d) ** 2
            Spp = S2 / (eps * Ts) ** 2; Sp = S1 / (eps * Ts)
            Kv = Ts * (1 + eps * us)
            scale = 1.0   # c^4 cancels against GR's c^4/(64 pi G) for C3; C5's c^-4 is in pref
            val = pref * np.abs(Spp * (scale * Kd) ** 2 + Sp * (2 / 3) * scale**2 * dd / Kv) / np.sum(e * e)
            worst[cand] = max(worst[cand], float(np.max(val)) / 2)
    g4[f] = worst
    P(f"G4 [{f}] at T* {Ts:.3e}: local max |c_T - 1| C3 {worst['C3']:.2e}, C5 {worst['C5']:.2e} (line 7e-16)")
# path fraction (information): shells fill n_* 4 pi r_s^2 (eps r_s / 3) of a galaxy's volume; galaxies ~1e-3 of a 40 Mpc path
PC = 3.0857e16
rs_pc = (2 * G * MS / TIN['canonical']) ** (1 / 3) / PC
fill = 0.1 * 4 * math.pi * rs_pc**2 * (eps * rs_pc / 3)
P(f"G4 path (information): shell filling fraction in a galaxy {fill:.1e}; x 1e-3 (galaxies along 40 Mpc) -> path weight {fill*1e-3:.1e}")
res['G4_local'] = g4
res['G4_word'] = {cand: ('PASSES' if all(g4[f][cand] <= 7e-16 for f in g4) else 'FAILS LOCALLY') for cand in ('C3', 'C5')}
P("G4 words (C3, C5):", res['G4_word'])

# ---- G9: S = 0 at every planet (key at 50 AU vs T*(1 + eps)); radius where S reaches 0 ----
k50 = 2 * G * MS / (50 * AU) ** 3
rin = {f: (2 * G * MS / (THIGH[f] * (1 + eps))) ** (1 / 3) / AU for f in THIGH}
P(f"G9: Sun's key at 50 AU {k50:.2e} s^-2 >> T*(1+eps) <= {THIGH['canonical']*1.1:.2e}; S = 0 inside {rin['canonical']:.0f} / {rin['alt']:.0f} AU"
  " at the window's top (smallest screen)")
res['G9_S_zero_at_planets'] = bool(k50 > THIGH['canonical'] * 1.1 and k50 > THIGH['alt'] * 1.1)
res['G9_rin_AU'] = rin
json.dump(res, open(os.path.join(HERE, 'twa1_d5_numbers.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d5_numbers.out'), 'w').write("\n".join(out) + "\n")
