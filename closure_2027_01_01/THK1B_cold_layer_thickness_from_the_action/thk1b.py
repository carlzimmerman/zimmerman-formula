#!/usr/bin/env python3
"""THK1B: what sets the thickness of the cold layer near the Sun, and one postulated addition (a stiffness length l of
calm charge: (1 - l^2 lap) rho_s = rho_ph) scanned against the potential at 400 pc and K_z at 0.35 kpc
(FROZEN_CRITERIA.md, 136b1836be).

    python3 -I -B thk1b.py all                         full run -> thk1b.out, thk1b_results.json
    THK1B_SAB=S1|S2|S3|S4 python3 -I -B thk1b.py checks  sabotage runs (known answers only) -> thk1b_checks_SABOTAGE_*.out

Units inside: kpc, km/s, Msun. Potentials km^2/s^2, K_z/(2 pi G) in Msun/pc^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODFDIR = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
MPDDIR = os.path.join(ROOT, "closure_2027_01_01", "MPD2_potential_at_400_pc_across_censuses")
SPARC = os.path.join(ROOT, "real_research", "data")
SAB = os.environ.get("THK1B_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


sys.path.insert(0, ODFDIR)
S = load("odf1_solver", os.path.join(ODFDIR, "odf1_solver.py"))
os.environ.pop("MPD2_SAB", None)
M2 = load("mpd2_ro", os.path.join(MPDDIR, "mpd2.py"))          # read-only: rows, counts, rescaling

G = S.G; R0 = S.R0; FOOT = ("canonical", "alt")
TWO_PI_G_PC2 = 2 * math.pi * G * 1e6                          # (km/s)^2/kpc per Msun/pc^2 (27.023)
ZTOP = 0.04 if SAB == "S2" else 0.4
A0F = {f: S.A0[f] * (2.0 if SAB == "S3" else 1.0) for f in FOOT}   # (km/s)^2/kpc, as ODF1
LSCAN = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0]
PLINE = (301.8 - 2 * 6.0, 301.8 + 2 * 6.0)
KLINE = (44.2 - 2 * 2.9, 44.2 + 2 * 2.3)
NEED = 13

# ---------------------------------------------------------------- step 1 numbers (page section 1)
MSUN_PC3_CGS = 1.98847e33 / (3.0856775814913673e18) ** 3      # g/cm^3 per Msun/pc^3


def step1():
    say("\nStep 1: what in the action holds calm charge off the rest shape (numbers for (c)):")
    K, q, vref = 500.0, 0.15, 2.0e7                           # cm^2/g, share, 200 km/s in cm/s
    out = {}
    for rho in (0.058, 0.010):
        gam = K * vref * rho * MSUN_PC3_CGS                   # touches per second
        loss = 1 - (1 - q) ** 2                               # share of the pair's relative energy lost per touch
        t_touch = 1 / gam / 3.15576e13                        # Myr
        t_damp = t_touch / (loss / 2)                         # e-fold of one bit's random energy (half the pair's loss)
        out[rho] = dict(t_touch_Myr=t_touch, t_damp_Myr=t_damp)
        say(f"   rho_c {rho:.3f} Msun/pc^3: one touch every {t_touch:.2f} Myr; random energy e-fold by touches {t_damp:.2f} Myr")
    Sig = 70.0                                                # Msun/pc^2 within ~1 kpc (MPD4 scale), for the scale
    for z0 in (0.5, 1.0, 2.0):
        s2 = 2 * math.pi * G * 1e6 * Sig * z0                 # (km/s)^2: sech^2 layer z0 = sigma^2/(2 pi G Sigma)
        ratio = (s2 / out[0.058]["t_damp_Myr"]) / (20.0 ** 2 / 1000.0)
        out[f"z0_{z0}"] = dict(sigma_kms=math.sqrt(s2), heating_vs_stellar_disc=ratio)
        say(f"   a layer of half-thickness z0 {z0:.1f} kpc needs sigma {math.sqrt(s2):.0f} km/s; pumping it against touches needs "
            f"{ratio:.0f} times the stellar disc's heating per unit mass ((20 km/s)^2 per Gyr)")
    return out


# ---------------------------------------------------------------- grid, operators
GR = S.SphGrid(1)
A1 = GR.matrix(np.ones_like(GR.Ar), np.ones(GR.nl), np.ones_like(GR.Al))   # Newton face matrix (= integral of lap dV per 2 pi)
LU_N = splu(A1.tocsc())
LU_H = {}
VOL = GR.V


def helm(l):
    if l not in LU_H:
        LU_H[l] = splu((sparse.diags(VOL.ravel()) - l * l * A1).tocsc())
    return LU_H[l]


def cold_mass(P, Mb):
    """cold mass per cell (per 2 pi) left over by the solved field: Newton divergence of the total minus baryons."""
    return (A1 @ P.ravel()).reshape(GR.nr, GR.nl) / (4 * math.pi * G) - Mb


def smooth(Mc, l):
    """(1 - l^2 lap) rho_s = rho_ph on the grid; returns smoothed cell masses."""
    if l <= 0:
        Ms = Mc.copy()
    else:
        rs = helm(l).solve(Mc.ravel()).reshape(GR.nr, GR.nl)   # (V - l^2 A) rho_s = V rho_ph = Mc
        Ms = rs * VOL
    if SAB == "S1":
        Ms = 2 * Ms
    return Ms


def newton_field(M):
    P = LU_N.solve(4 * math.pi * G * M.ravel()).reshape(GR.nr, GR.nl)
    return S.Field(GR, P), P


def phi400(F, n=801):
    zs = np.linspace(0.0, ZTOP, n)
    return float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))


def kz(F, Z):
    return abs(float(np.asarray(F(np.array([R0]), np.array([Z]))[1])[0])) / TWO_PI_G_PC2


def vcirc(F, R):
    return math.sqrt(R * abs(float(np.asarray(F(np.array([R]), np.array([0.0]))[0])[0])))


def aqual(rho, foot):
    Mb = GR.cell_mass(rho); sol = S.solve(GR, Mb, A0F[foot])
    return Mb, sol["P"], sol["it"], sol["change"]


def models():
    out = {}
    for tag in M2.RHO:
        out[(tag, "C-own", "-")] = M2.RHO[tag]
        for c in M2.CENS:
            for way in ("glob", "loc"):
                out[(tag, c, way)] = M2.rescaled(tag, c, way)[0]
    return out


# ---------------------------------------------------------------- spherical smoother (SPARC, dwarfs)
def shell_enclosed(r, a, l):
    """enclosed mass within r of a unit shell at radius a smoothed by the Yukawa kernel of length l (exact)."""
    r = np.broadcast_to(np.asarray(r, float)[:, None], (len(r), len(a))); a = np.broadcast_to(np.asarray(a, float)[None, :], r.shape)
    F = np.empty(r.shape); i = r <= a; o = ~i
    ri, ai = r[i], a[i]                                       # exponents (r - a)/l <= 0: no overflow
    F[i] = (np.exp((ri - ai) / l) + np.exp(-(ri + ai) / l)) / 2 * (ri / ai) - (l / ai) * (np.exp((ri - ai) / l) - np.exp(-(ri + ai) / l)) / 2
    ro, ao = r[o], a[o]
    F[o] = 1 - (np.exp((ao - ro) / l) - np.exp(-(ao + ro) / l)) / 2 * (ro + l) / ao
    if SAB == "S4":
        F = 2 * F
    return F


def law_g(gN, a0k):
    return S.invert_law(np.atleast_1d(np.asarray(gN, float)) / a0k) * a0k


def smoothed_pull(r_data, Mc_fun, gN_data, l, rmax):
    """g_N + G M_s(<r)/r^2 with M_s the Yukawa-smoothed cold mass (spherical)."""
    if l <= 0:
        return gN_data + G * Mc_fun(r_data) / r_data ** 2
    patches = [np.linspace(max(rd - 10 * l, 0.0), rd + 10 * l, 201) for rd in r_data]   # steps l/10 around each data radius
    re = np.unique(np.concatenate([[0.0], np.geomspace(1e-3, rmax, 3000), r_data] + patches))   # shell edges; data radii are edges
    Mc = Mc_fun(np.maximum(re, 1e-12)); Mc[0] = 0.0
    m = np.diff(Mc); a = 0.5 * (re[1:] + re[:-1])             # each shell's mass at the middle of its step
    Ms = shell_enclosed(r_data, a, l) @ m
    return gN_data + G * Ms / r_data ** 2


def sparc_galaxies():
    gals = []; nsep = 0
    for line in open(os.path.join(SPARC, "SPARC_Lelli2016c.mrt")):
        if line.startswith("-----"):
            nsep += 1; continue
        if nsep < 4:
            continue
        p = line.split()
        if len(p) < 18:
            continue
        name, inc, Q = p[0], float(p[5]), int(p[17])
        fn = os.path.join(SPARC, "sparc_data", f"{name}_rotmod.dat")
        if not os.path.exists(fn) or Q > 2 or inc < 30:
            continue
        t = np.array([[float(x) for x in k.split()[:6]] for k in open(fn) if not k.startswith("#") and k.strip()])
        r, V, eV, vg, vd, vb = t.T
        gN = (vg * np.abs(vg) + 0.5 * vd * np.abs(vd) + 0.7 * vb * np.abs(vb)) / r
        ok = (gN > 0) & (r > 0) & (V > 0)
        if ok.sum() < 3:
            continue
        gals.append(dict(name=name, r=r[ok], gN=gN[ok], gobs=V[ok] ** 2 / r[ok]))
    return gals


ACC = S.ACC                                                   # (km/s)^2/kpc -> m/s^2


def cold_profile(r, gN, a0):
    """the law's cold mass inside r, as a function, from the data points (constant density inside, law beyond)."""
    a0k = a0
    Mc = (law_g(gN, a0k) - gN) * r ** 2 / G
    Mb_last = gN[-1] * r[-1] ** 2 / G
    lr = np.log(r)
    pc = PchipInterpolator(lr, np.log(Mc))                    # log-log, C1: continuous density between the points (D1)
    s0 = float(pc.derivative()(lr[0]))
    s0 = s0 if s0 > 0.0 else 3.0                              # inner power law with the same log slope at the first point

    def f(x):
        x = np.asarray(x, float); y = np.empty_like(x)
        inn = x < r[0]; mid = (x >= r[0]) & (x <= r[-1]); out = x > r[-1]
        y[inn] = Mc[0] * (x[inn] / r[0]) ** s0
        y[mid] = np.exp(pc(np.log(x[mid])))
        if out.any():
            gNo = G * Mb_last / x[out] ** 2
            y[out] = (law_g(gNo, a0k) - gNo) * x[out] ** 2 / G
        return y
    return f


def sparc_cost(gals, a0, l):
    a0k = a0; dev = []; res_law = []; res_s = []
    for g in gals:
        r, gN, go = g["r"], g["gN"], g["gobs"]
        f = cold_profile(r, gN, a0)
        gl = law_g(gN, a0k)
        gs = smoothed_pull(r, f, gN, l, max(30 * r[-1], r[-1] + 30 * max(l, 0.1)))
        gs = np.maximum(gs, 1e-30)
        dev.append(np.abs(np.log10(gs / gl))); res_law.append(np.log10(go / gl)); res_s.append(np.log10(go / gs))
    dev = np.concatenate(dev); rl = np.concatenate(res_law); rs = np.concatenate(res_s)
    return dict(n=len(dev), frac_01dex=float(np.mean(dev > 0.1)), max_dev=float(dev.max()),
                rms_law=float(np.sqrt(np.mean(rl ** 2))), rms_s=float(np.sqrt(np.mean(rs ** 2))),
                mean_s=float(np.mean(rs)), mean_law=float(np.mean(rl)))


DWARFS = [("Draco", 3e5, 0.22), ("Sculptor", 2e6, 0.28), ("Fornax", 2e7, 0.71), ("Crater 2", 3e5, 1.07),
          ("Antlia 2", 1e6, 2.9), ("DF44-like UDG", 3e8, 4.7), ("gas-rich UDG", 1e9, 3.0)]   # rounded literature sizes


def dwarf_loss(a0, l):
    a0k = a0; out = {}
    for name, M, Re in DWARFS:
        rr = np.geomspace(1e-3 * Re, 200 * Re, 400)
        gN = G * M * rr / (rr ** 2 + Re ** 2) ** 1.5
        f = cold_profile(rr, gN, a0)
        rw = np.array([4 / 3 * Re]); gNw = G * M * rw / (rw ** 2 + Re ** 2) ** 1.5
        gl = law_g(gNw, a0k)[0]
        gs = smoothed_pull(rw, f, gNw, l, 200 * Re + 30 * max(l, 0.1))[0]
        out[name] = gs / gl
    return out


# ---------------------------------------------------------------- known answers
def checks():
    ok = True

    def chk(good, msg):
        nonlocal ok
        ok &= bool(good); say(("PASS " if good else "FAIL ") + msg); return good
    mods = models()
    ref = {("mcm", "C-own", "-"): (460.0, 482.9), ("R_APO_L_Val", "C-McKee", "glob"): (376.1, 397.7)}
    cache = {}
    for foot in FOOT:
        for key, (rc, ra) in ref.items():
            Mb, P, it, ch = aqual(mods[key], foot); cache[(foot, key)] = (Mb, P)
            F, _ = newton_field(Mb + smooth(cold_mass(P, Mb), 0.0)); p = phi400(F); r = rc if foot == "canonical" else ra
            chk(abs(p / r - 1) <= 2e-3, f"K1 {foot} {M2.LABEL[key[0]]} {key[1]} {key[2]} l = 0 Phi400 {p:.2f} vs MPD2 {r} ({p / r - 1:+.4f}, line 2e-3)")
        key = ("R_Lian_F_Val", "C-McKee", "glob"); Mb, P, it, ch = aqual(mods[key], foot)
        F, _ = newton_field(Mb + smooth(cold_mass(P, Mb), 0.0)); k = kz(F, 0.35); r = 51.9 if foot == "canonical" else 55.0
        chk(abs(k / r - 1) <= 5e-3, f"K1 {foot} middle1 McKee glob l = 0 KZ0.35 {k:.2f} vs MPD4 {r} ({k / r - 1:+.4f}, line 5e-3)")
    F, _ = newton_field(GR.cell_mass(mods[("mcm", "C-own", "-")])); p = phi400(F)
    chk(abs(p / 308.0 - 1) <= 2e-3, f"K2 Newton McMillan Phi400 {p:.2f} vs 308.0 ({p / 308.0 - 1:+.4f}, line 2e-3)")
    # K3 point-like Plummer at l = 1
    Mp = GR.cell_mass(lambda R, z: 1e10 * 3 / (4 * math.pi * 0.01 ** 3) * (1 + (R * R + z * z) / 0.01 ** 2) ** -2.5)
    Ms = smooth(Mp, 1.0); tot = Ms.sum() / Mp.sum()
    good = abs(tot - 1) <= 1e-3; msgs = [f"total {tot:.6f}"]
    for r in (1.0, 2.0, 5.0):
        i = int(np.argmin(np.abs(GR.re - r))); re = GR.re[i]
        num = Ms[:i].sum() / Mp.sum(); ana = 1 - (1 + re / 1.0) * math.exp(-re / 1.0)
        good &= abs(num / ana - 1) <= 0.01; msgs.append(f"r {re:.3f}: {num:.5f} vs {ana:.5f}")
    chk(good, "K3 Yukawa smoothing of a point-like Plummer at l = 1: " + "; ".join(msgs) + " (1 %, total 1e-3)")
    # K4
    Mb, P = cache[("canonical", ("mcm", "C-own", "-"))]; Mc = cold_mass(P, Mb); Ms = smooth(Mc, 2.0)
    i30 = GR.rc < 30.0; frac = Ms[i30].sum() / Mc[i30].sum()
    chk(abs(frac - 1) <= 0.02, f"K4 cold mass inside 30 kpc kept at l = 2 (McMillan, canonical): {frac:.4f} (2 %)")
    # K5
    gals = sparc_galaxies()
    for foot in FOOT:
        c = sparc_cost(gals, A0F[foot], 1e-3)
        chk(c["max_dev"] <= 1e-3, f"K5 {foot} spherical smoother at l = 1e-3 kpc: max |dev| from the law {c['max_dev']:.2e} dex over {c['n']} points (1e-3)")
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if ok else 'SOME FAIL'}")
    return ok


# ---------------------------------------------------------------- main
def main():
    say(f"THK1B full run; frozen page 136b1836be; sabotage {SAB or 'none'}; grid {GR.desc()}")
    R = dict(step1=step1(), K={}, scan={}, words={}, cost={}, mw={}, dwarfs={})
    say("\nKnown answers:"); R["K"]["all"] = checks()
    mods = models(); gals = sparc_galaxies()
    newton = {}
    for key, rho in mods.items():
        F, _ = newton_field(GR.cell_mass(rho)); newton[key] = phi400(F)
    for foot in FOOT:
        say(f"\n==================== {foot} (a0 = {A0F[foot] * ACC:.4e} m/s^2)")
        tab = {l: [] for l in LSCAN}
        for key, rho in mods.items():
            t = time.time(); Mb, P, it, ch = aqual(rho, foot); Mc = cold_mass(P, Mb)
            for l in LSCAN:
                F, _ = newton_field(Mb + smooth(Mc, l))
                e = dict(case="|".join(key), Phi400=phi400(F), KZ035=kz(F, 0.35), KZ11=kz(F, 1.1), newton=newton[key])
                if key == ("mcm", "C-own", "-"):
                    e["vc"] = {str(Rr): vcirc(F, Rr) for Rr in (4.0, 8.0, 12.0, 16.0)}
                tab[l].append(e)
            say(f"   solved {M2.LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} (it {it}, change {ch:.1e}, {time.time() - t:.0f} s)")
        R["scan"][foot] = {str(l): v for l, v in tab.items()}
        say(f"   l (kpc) | P-line passes | K-line passes | Phi400 min..max | KZ0.35 min..max | McMillan own: Phi400, KZ0.35, KZ1.1, v_c(8)")
        works = []
        for l in LSCAN:
            v = tab[l]; npass = sum(PLINE[0] <= e["Phi400"] <= PLINE[1] for e in v); kpass = sum(KLINE[0] <= e["KZ035"] <= KLINE[1] for e in v)
            m = [e for e in v if e["case"] == "mcm|C-own|-"][0]
            say(f"   {l:5.2f} | {npass:2d}/25 | {kpass:2d}/25 | {min(e['Phi400'] for e in v):6.1f}..{max(e['Phi400'] for e in v):6.1f} | "
                f"{min(e['KZ035'] for e in v):5.1f}..{max(e['KZ035'] for e in v):5.1f} | {m['Phi400']:6.1f} {m['KZ035']:5.1f} {m['KZ11']:5.1f} {m['vc']['8.0']:6.1f}")
            if npass >= NEED and kpass >= NEED:
                works.append(l)
        R["words"][foot] = dict(working_l=works)
        say(f"   per count at each l (Phi400 / KZ0.35):")
        for i, e0 in enumerate(tab[0.0]):
            say("   " + f"{e0['case']:26s} N {e0['newton']:6.1f} | " + " ".join(f"{tab[l][i]['Phi400']:5.0f}/{tab[l][i]['KZ035']:4.1f}" for l in LSCAN))
        m0 = [e for e in tab[0.0] if e["case"] == "mcm|C-own|-"][0]
        R["mw"][foot] = {str(l): [e for e in tab[l] if e["case"] == "mcm|C-own|-"][0]["vc"] for l in LSCAN}
        say("   Milky Way v_c (McMillan own) at R = 4, 8, 12, 16 kpc, change from l = 0 (km/s):")
        for l in LSCAN:
            vc = R["mw"][foot][str(l)]
            say(f"   l {l:5.2f}: " + " ".join(f"{vc[k]:6.1f} ({vc[k] - m0['vc'][k]:+5.1f})" for k in ("4.0", "8.0", "12.0", "16.0")))
        say("   SPARC cost (spherical ESTIMATE): frac of points > 0.1 dex from the law | rms vs g_obs (law -> smoothed) | mean residual")
        R["cost"][foot] = {}
        for l in LSCAN:
            c = sparc_cost(gals, A0F[foot], max(l, 1e-3)); R["cost"][foot][str(l)] = c
            say(f"   l {l:5.2f}: {c['frac_01dex']:.3f} of {c['n']} | {c['rms_law']:.4f} -> {c['rms_s']:.4f} (+{c['rms_s'] - c['rms_law']:.4f}) | {c['mean_law']:+.3f} -> {c['mean_s']:+.3f}")
        say("   small galaxies, isolated: pull at 4/3 R_e with smoothing over the law's:")
        R["dwarfs"][foot] = {}
        for l in LSCAN[1:]:
            d = dwarf_loss(A0F[foot], l); R["dwarfs"][foot][str(l)] = d
            say(f"   l {l:5.2f}: " + "; ".join(f"{k} {v:.2f}" for k, v in d.items()))
    say("\nWords (page section 4):")
    for foot in FOOT:
        w = R["words"][foot]["working_l"]
        if not R["K"]["all"]:
            word = "NOT EVALUABLE"
        elif w:
            word = f"WORKS WITH ONE ADDITION (stiffness length l = {w[0]} kpc, POSTULATED, l FITTED)"
            c = R["cost"][foot][str(w[0])]
            keeps = c["frac_01dex"] <= 0.10 and (c["rms_s"] - c["rms_law"]) <= 0.02
            word += "; cost: " + ("KEEPS GALAXIES" if keeps else "BREAKS GALAXIES") + \
                f" (frac {c['frac_01dex']:.3f}, rms +{c['rms_s'] - c['rms_law']:.4f})"
        else:
            word = "DOES NOT WORK"
        R["words"][foot]["word"] = word
        say(f"   {foot}: {word}; l meeting the target: {w}")
    say(f"\nrun time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "thk1b_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "thk1b.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        checks()
        open(os.path.join(HERE, f"thk1b_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()
