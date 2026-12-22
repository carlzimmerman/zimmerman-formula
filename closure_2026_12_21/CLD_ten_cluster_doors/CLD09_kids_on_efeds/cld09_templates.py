#!/usr/bin/env python3
"""CLD09 step 2: predicted shear (Delta Sigma, M_sun/pc^2, the eight radial bins) of every eFEDS cluster. Reads no measured shear.
    python3 -I cld09_templates.py hsc      the paper's own HSC-calibrated model (Chiu et al. 2022) and its variants, plus a check against the paper's stacked curve (figure 11)
    python3 -I cld09_templates.py formb    form B from the measured gas, both h, both footings, brackets, plus the check that the eFEDS rows of the record come back
    python3 -I cld09_templates.py lcdm     standard cosmology from the same baryons, both h (JCF1's rule and function), and the neighbours' term
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, time; sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else "."); from cld09_lib import *; sys.path.pop(0)
from colossus.halo import concentration, profile_nfw, mass_defs
import warnings; warnings.filterwarnings("ignore")
T0 = time.time(); part = sys.argv[1]; CL = clusters(); SUB = np.array([np.linspace(EDGES[b], EDGES[b + 1], 9) for b in range(8)]); O = {}; LOG = []
def P(s): print(s, flush=True); LOG.append(s)
binned = lambda v: (np.asarray(v).reshape(8, 9) * SUB).sum(1) / SUB.sum(1)
bwl = lambda M, z, c=(.903, -.057, -.474): c[0] * np.exp(c[1] * np.log(M * .7 / 2e14) + c[2] * np.log((1 + z) / 1.6))      # eq. 45 (R > 0.5 h^-1 Mpc)
# ---------------- NFW in scale radii: centred and miscentred by the paper's Rayleigh law (0.61 scale radii)
def S_(x): x = np.maximum(np.asarray(x, float), 1e-6); a = np.sqrt(np.abs(x * x - 1)) + 1e-12; g = np.where(x < 1, np.arctanh(np.minimum(a / (1 + x) * 1., .999999999)) * 2 / a, 2 * np.arctan(a / (1 + x)) / a); return np.where(np.abs(x - 1) < 1e-4, 1 / 3, (1 - g) / (x * x - 1 + 1e-15))
X = np.logspace(-3, 2, 400); y = .61 * np.sqrt(-2 * np.log(1 - (np.arange(300) + .5) / 300)); ph = (np.arange(240) + .5) / 240 * np.pi; Sm = np.array([S_(np.sqrt(x * x + y[:, None] ** 2 - 2 * x * y[:, None] * np.cos(ph))).mean() for x in X]); Sc = S_(X)
def dS(S): c = np.r_[.5 * S[0] * X[0] ** 2, .5 * S[0] * X[0] ** 2 + np.cumsum(.5 * (S[1:] * X[1:] + S[:-1] * X[:-1]) * np.diff(X))]; return 2 * c / X ** 2 - S
RAT = (dS(Sm) / dS(Sc), Sm / Sc); rat = lambda x, i: np.interp(np.log(x), np.log(X), RAT[i])
from scipy.interpolate import RectBivariateSpline
gM, gz = np.arange(12., 15.81, .1), np.arange(0., 1.41, .05); CT = {}
def conc(lnM, z, cm="diemer15"):
    """concentration (500c) from a table of colossus values: M in M_sun, h 0.7"""
    if cm not in CT: CT[cm] = RectBivariateSpline(gM, gz, np.log(np.array([[float(concentration.concentration(10 ** m * .7, "500c", q, model=cm)) for q in gz] for m in gM])))
    return float(np.exp(CT[cm](lnM / math.log(10), z)[0, 0]))
def dSc(x): x = np.asarray(x, float); a = np.sqrt(np.abs(x * x - 1)) + 1e-12; g = np.where(x < 1, np.arctanh(np.minimum(a / (1 + x), .999999999)) * 2 / a, 2 * np.arctan(a / (1 + x)) / a); g = np.where(np.abs(x - 1) < 1e-4, 1., g); return 2 * (g + np.log(x / 2)) / x ** 2 - S_(x)      # closed form, units 2 rho_s r_s
def nfw(Mw, z, R, mis=.54, cm="diemer15"):
    """Delta Sigma and Sigma at physical R (Mpc) of an NFW of M500 = Mw, a share `mis` of it miscentred. Closed form"""
    c = conc(math.log(Mw), z, cm); r5 = (3 * Mw / (4 * math.pi * 500 * float(C7.rho_c(z)) * 1e9 * .49)) ** (1 / 3); rs = r5 / c; k = 2 * Mw / (4 * math.pi * rs ** 2 * (math.log(1 + c) - c / (1 + c))) * 1e-12; x = np.asarray(R) / rs
    return k * dSc(x) * (1 - mis + mis * rat(x, 0)), k * S_(x) * (1 - mis + mis * rat(x, 1)), c
def nfw_check():
    """closed form and table against colossus itself, away from the table's nodes; the miscentred profile against a direct ring average"""
    w = [0., 0., 0.]
    for lm, z in ((13.43, .137), (13.97, .312), (14.26, .468), (14.83, .771)):
        M = 10 ** lm; c = concentration.concentration(M * .7, "500c", z, model="diemer15"); p = profile_nfw.NFWProfile(M=M * .7, c=c, z=z, mdef="500c"); r = np.array([.17, .33, .52, .9, 1.7, 2.9]); d, s_, c1 = nfw(M, z, r, 0.); w[0] = max(w[0], abs(c1 / c - 1)); w[1] = max(w[1], np.max(np.abs(d / (p.deltaSigma(r * 700.) * .7e-6) - 1)), np.max(np.abs(s_ / (p.surfaceDensity(r * 700.) * .7e-6) - 1)))
    rng = np.random.default_rng(1); u = .61 * np.sqrt(-2 * np.log(rng.random(400000))); t = rng.random(400000) * 2 * np.pi
    for x in (.5, 1.5, 4.): w[2] = max(w[2], abs(S_(np.sqrt(x * x + u * u - 2 * x * u * np.cos(t))).mean() / (float(S_(np.array([x]))[0]) * float(rat(x, 1))) - 1))
    return w
GH = np.polynomial.hermite_e.hermegauss(7); GW = GH[1] / GH[1].sum()
if part == "hsc":
    cal = kids_cal(); d = np.load(os.path.join(SC, "LEGACY.npz")); zb, w = d["zb"][::20].astype(float), d["w"][::20].astype(float); g = np.arange(.05, .81, .05); LZ = []
    for zl in g: k = (zb > zl + .2) & (zb <= 1.2); Dl = float(FLAT(zl)) / (1 + zl); i = 4 * np.pi * G / C ** 2 * Dl * MPC * (1 - float(FLAT(zl)) / FLAT(zb[k])); LZ.append((w[k] * i * cal(zl, zb[k], Dl)).sum() / (w[k] * i).sum() * KG_PC2)
    LZ = np.array(LZ); O["Lz"] = np.interp([c["z"] for c in CL], g, LZ); P("mean 1 / Sigma_crit of the KiDS sources (pc^2/M_sun): " + ", ".join(f"z {a:.2f} {b:.2e}" for a, b in zip(g[::3], LZ[::3])))
    def model(c, col="lM", mis=.54, scat=True, R=SUB.ravel(), Lz=0., extra=None):
        M = 10 ** c[col]; ln = math.log(M * float(bwl(M, c["z"]))); s = math.hypot(c["elM"] * math.log(10), .238) if scat else 0.; o = 0.
        for t, u in (zip(GH[0], GW) if scat else ((0., 1.),)): a, b, _ = nfw(math.exp(ln + s * t), c["z"], R, mis); a = a if extra is None else a + extra; o = o + u * a / (1 - Lz * b)
        return o
    w = nfw_check(); P(f"formula checks: eq. 45 at its pivot {float(bwl(2e14 / .7, .6)):.3f} (0.903); concentration table against colossus {w[0]:.1e}; closed-form NFW against colossus {w[1]:.1e}; miscentred surface density against a direct random average {w[2]:.1e}: {'PASS' if w[0] < 5e-3 and w[1] < 1e-2 and w[2] < 1e-2 else 'FAIL'}")
    for v, kw in dict(base={}, nomis=dict(mis=0.), noscat=dict(scat=False), M02=dict(col="lM02"), Mens=dict(col="lM_ens"), plain=dict(mis=0., scat=False)).items(): O[v] = np.array([binned(model(c, Lz=q, **kw)) for c, q in zip(CL, O["Lz"])]); P(f"  {v}: done [{time.time() - T0:.0f} s]")
    # the paper's stacked reduced shear, figure 11: HSC sources z^2 exp(-(z / 0.6)^1.5) with z > z_l + 0.2 (ESH1), weight per bin proportional to the number of sources
    zs = np.linspace(.01, 4, 400); nz = zs ** 2 * np.exp(-(zs / .6) ** 1.5); Rf = np.array([.233, .310, .413, .550, .732, .975, 1.298, 1.728, 2.301]) / .7; use = [c for c in CL if not c["star"] and c["z"] > .02]; N = np.zeros((2, len(Rf))); W = 0.
    for c in use:
        k = zs > c["z"] + .2; n = nz[k].sum(); Dl = float(FLAT(c["z"])) / (1 + c["z"]); chs = C7.comovingDistance(0., zs[k], transverse=True) / .7; Lz = (nz[k] * 4 * np.pi * G / C ** 2 * Dl * MPC * (1 - float(FLAT(c["z"])) / chs)).sum() / n * KG_PC2; wt = n / Dl ** 2; W += wt
        for j, m in enumerate((.54, 0.)): N[j] += wt * Lz * model(c, mis=m, R=Rf, Lz=Lz)
    pc = np.array([.02433, .02178, .01866, .01502, .01145, .00833, .00591, .00415, .00287]); pd = np.array([.02433, .02425, .01988, .01553, .01166, .00922, .00603, .00379, .00233]); r = N[0] / W; P("paper's best-fit stacked curve (figure 11) against this model of the same clusters, R in Mpc: " + ", ".join(f"{a:.2f}: {b / q:.2f}" for a, b, q in zip(Rf, r, pc)) + f"; mean over 0.79 to 2.5 Mpc {np.mean(r[3:8] / pc[3:8]):.3f}"); P("  the paper's points over this model: " + ", ".join(f"{b / a:.2f}" for a, b in zip(r, pd)) + "; without miscentring over with it: " + ", ".join(f"{q:.2f}" for q in N[1] / N[0]))
if part in ("formb", "lcdm"):
    def ro(path, cut, name): src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
    E = ro(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro"); sys.path.insert(0, os.path.join(UP, "SBC1_cluster_stellar_budget")); import sbc1_stars as ST; sys.path.pop(0); star = lambda M, z: ST.mstar_a22(M, z, .07, 1.0); from scipy.stats import norm
    mgrel = lambda M, z: 1.08e13 * np.exp((1.190 + .40 * np.log((1 + z) / 1.35)) * np.log(M * .7 / 1.4e14) + .32 * np.log((1 + z) / 1.35))             # eq. 70
    P(f"star shares at the rows' masses: {star(2e14, .35) / mgrel(2e14, .35):.4f} and {star(5e13, .35) / mgrel(5e13, .35):.4f} (JCF1 0.3716, 0.5953)"); s = .30
    tr = getattr(np, "trapezoid", None) or np.trapz; dc = lambda z, h, om: (lambda x: tr(1 / np.sqrt(om * (1 + x) ** 3 + 1 - om), x) / h)(np.linspace(0, z, 400)); conv = [(dc(c["z"], .70, .30) / dc(c["z"], .6774, .3089)) ** 2.5 for c in CL]      # Bahar et al. publish the gas for H0 67.74, matter 0.3089; everything here is at 70 and 0.30, gas goes as distance^2.5
    for c, q in zip(CL, conv): c["Mg"] *= q
    P(f"Bahar et al.'s gas brought from H0 67.74 to 70: x {np.median(conv):.3f} (median)")
    for c in CL: M = 10 ** c["lM"]; m0 = mgrel(M, c["z"]); c["ms"] = float(star(M, c["z"])); c["mrel"] = float(m0); u = (math.log(c["Mg"] / m0) - s * s) / s; v = math.log(c["Mg"] / m0) / s; c["mg"] = float(m0 * math.exp(s * s / 2) * norm.cdf(u) / max(norm.cdf(v), 1e-12)) if c["lim"] else c["Mg"]
    k = [c for c in CL if not c["lim"] and not c["star"]]; q = np.array([math.log10(c["Mg"] / c["mrel"]) for c in k]); P(f"measured gas over the paper's relation (eq. 70) at each cluster's mass, {len(k)} secure clusters: median {np.median(q):+.3f}, mean of the ratio in dex {math.log10(np.mean(10 ** q)):+.3f}, scatter {np.std(q):.3f} dex"); q = np.array([c["mg"] / c["Mg"] for c in CL if c["lim"] and not c["star"]]); P(f"clusters with a gas limit only: {len(q)} secure; expected gas over the limit, median {np.median(q):.2f}")
    O["mg"] = np.array([c["mg"] for c in CL]); O["ms"] = np.array([c["ms"] for c in CL]); O["mrel"] = np.array([c["mrel"] for c in CL]); use = [i for i, c in enumerate(CL) if 128.3 < c["ra"] < 142 and -2.2 < c["dec"] < 3.2 and .05 <= c["z"] <= .8]
if part == "formb":
    sys.path.insert(0, os.path.join(UP, "GLC3_where_the_gas_went")); import glc3_gas as GG; sys.path.pop(0); AN = json.load(open(os.path.join(UP, "GLC3_where_the_gas_went", "glc3_anchors.json")))["anchors"]["primary"]; GG.install(E["NS"], dict(mode="M1", anch=AN)); F_ = E["F"]; full, il = E["formb_full"], E["interp_log"]
    B1 = np.logspace(np.log10(.5 / .7), np.log10(3.05), 40); r5 = lambda M, z: (3 * M / (4 * math.pi * 500 * C7.rho_c(z) * 1e9 * .49)) ** (1 / 3)
    for h, want in ((.672, (.2726, .389)), (.686, (.2841, .399))):      # the record's rows from this script's functions: NFW(M_WL) over form B at the relation's gas
        o = []
        for M in (2e14, 5e13): z = .35; q = F_.qd(z, h); mg = mgrel(M, z); Rp, y_ = full(mg * q ** 2.5, r5(M, z) * q, z, star(M, z) / mg); o.append(math.log10(np.mean(nfw(M * float(bwl(M, z)), z, B1, 0.)[0]) / np.mean(q * il(Rp, y_["B"][0], q * B1))))
        P(f"eFEDS rows rebuilt here, h {h}: {o[0]:+.4f} and {o[1]:+.4f} (record {want[0]:+.4f}, {want[1]:+.3f}): {'PASS' if max(abs(a - b) for a, b in zip(o, want)) < .002 else 'FAIL'}")
    Lz = np.load(os.path.join(SC, "T_hsc.npz"))["Lz"]
    def fb(c, i, h, foot="canonical", mg=None):
        z = c["z"]; q = F_.qd(z, h); R5 = c["R500am"] / 60 * math.pi / 180 * float(FLAT(z)) / (1 + z); m = c["mg"] if mg is None else mg; Rp, o = full(m * q ** 2.5, R5 * q, z, c["ms"] / m, False, foot); return binned(il(Rp, o["B"][0], SUB.ravel()) / (1 - Lz[i] * il(Rp, o["B"][1], SUB.ravel())))
    cells = [("672", .672, "canonical", 1), ("686", .686, "canonical", 1), ("672alt", .672, "alt", 1), ("686alt", .686, "alt", 1)]
    for lab, h, ft, _ in cells: O[lab] = np.zeros((len(CL), 8)); O[lab][use] = [fb(CL[i], i, h, ft) for i in use]; P(f"  form B {lab}: {len(use)} clusters [{time.time() - T0:.0f} s]")
    O["672lim"] = O["672"].copy()
    for i in use:
        if CL[i]["lim"]: O["672lim"][i] = fb(CL[i], i, .672, mg=CL[i]["Mg"])
    O["672rel"] = np.zeros((len(CL), 8)); O["672rel"][use] = [fb(CL[i], i, .672, mg=CL[i]["mrel"]) for i in use]; P(f"largest difference between the footings: {np.max(np.abs(O['672alt'][use] / O['672'][use] - 1)):.1e}")
if part == "lcdm":
    J = open(os.path.join(D21, "JCF1_joint_cluster_fit", "jcf1_rival.py")).read(); ns = dict(np=np, math=math, cosmology=cosmology); exec("from colossus.halo import profile_nfw, concentration, mass_defs\nfrom colossus.lss import bias as hbias\n" + J[J.index("def shear("):J.index("def own(")], ns); Lz = np.load(os.path.join(SC, "T_hsc.npz"))["Lz"]; z_ = np.array([c["z"] for c in CL])
    for h in (.672, .686):
        E["cosmo"] = cosmology.setCosmology(f"cld09_{h}", dict(flat=True, H0=100 * h, Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); E["_LIN"].clear(); q = .7 / h; k = str(int(round(h * 1000))); O[k] = np.zeros((len(CL), 8))
        for i in use: c = CL[i]; O[k][i] = binned(ns["shear"](E, (c["mg"] + c["ms"]) * q ** 2.5 / (.90 * .157), c["z"], SUB.ravel(), Lz[i], q))
        P(f"  standard cosmology h {h}: {len(use)} clusters [{time.time() - T0:.0f} s]")
    E["cosmo"] = c7 = cosmology.setCosmology("cld09b", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); E["_LIN"].clear(); O["twoh"] = np.zeros((len(CL), 8)); from colossus.lss import bias as hbias      # neighbours' term at the HSC mass
    for i in use: c = CL[i]; M = 10 ** c["lM"] * .7; cc = concentration.concentration(M, "500c", c["z"], model="diemer15"); O["twoh"][i] = binned(hbias.haloBias(mass_defs.changeMassDefinition(M, cc, c["z"], "500c", "200m")[0], c["z"], "200m", model="tinker10") * E["ds_lin"](SUB.ravel(), c["z"]))
O["name"] = np.array([c["name"] for c in CL]); np.savez(os.path.join(SC, f"T_{part}.npz"), **O); open(os.path.join(HERE, f"cld09_templates_{part}.out"), "w").write("\n".join(LOG) + "\n"); print(f"[{time.time() - T0:.0f} s]")
