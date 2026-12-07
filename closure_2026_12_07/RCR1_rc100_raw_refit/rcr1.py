"""RCR1: RC100 read with halo-free baryons (SED M* + Tacconi 2020 gas) and the standing law, no NFW halo.

Run:  python3 -I -B rcr1.py controls   (K0-K4 only; reads inputs.csv, never outcome.csv; writes controls.out)
      python3 -I -B rcr1.py score      (reads outcome.csv once; writes score.out, rcr1.json; refuses a 2nd run)
      python3 -I -B rcr1.py mutate     (planted rise x 10^0.06 at z >= 1.5; writes rcr1_MUTATE.out / .json)
Criteria: RCR1_CRITERIA.md (ffbdb1734b). Data: Nestor Shachar et al. 2023, ApJ 944, 78, Table B1.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import csv, importlib.util, json, math, os, sys
import numpy as np
from scipy.special import i0, i1, k0, k1

HERE = os.path.dirname(os.path.abspath(__file__))
G = 6.67430e-11; MSUN = 1.98892e30; KPC = 3.085678e19; C = 2.99792458e8
OL = 0.6847; OM = 1.0 - OL                       # law E(z), as RCZ1
H0P = 70e3 / (1e3 * KPC); OMP = 0.3; HP = 0.7     # the paper's cosmology (LCDM halo)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A_BUL = 1.0 / 1.8153
ZCUT = 1.5; NMC = 2000; NBOOT = 5000; NMOCK = 200
TAC = dict(A=0.06, B=-3.33, F=0.65, C=0.51, D=-0.41)
FB = 0.0484 / 0.308
MOS_Z = np.array([0.5, 1.0, 2.0, 4.0])
MOS = np.array([[11.86, 0.18, 1.67, 0.58], [11.98, 0.19, 1.53, 0.59],
                [11.99, 0.19, 1.46, 0.59], [12.07, 0.20, 1.36, 0.60]])
RISE = 0.06
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); OUT.append(s)


def read(name):
    rows = list(csv.reader(open(os.path.join(HERE, name))))
    hdr = rows[1]; body = rows[2:]
    return {h: [r[i] for r in body] for i, h in enumerate(hdr)}


def E(z):
    return np.sqrt(OM * (1 + z) ** 3 + OL)


def nu_law(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def nu_rar(y):
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def log_mu(z, dms, lms, dA=0.0, dB=0.0):
    return (TAC["A"] + dA) + (TAC["B"] + dB) * (np.log10(1 + z) - TAC["F"]) ** 2 + TAC["C"] * dms + TAC["D"] * (lms - 10.7)


def g_bar(Mbar, BT, Re, geom="thin"):
    Mbul = BT * Mbar; Md = Mbar - Mbul
    R = Re * KPC; a = A_BUL * KPC
    if geom == "thin":
        Rd = R / 1.678; u = R / (2 * Rd)
        S0 = Md * MSUN / (2 * np.pi * Rd ** 2)
        vd2 = 4 * np.pi * G * S0 * Rd * u ** 2 * (i0(u) * k0(u) - i1(u) * k1(u))
        return vd2 / R + G * Mbul * MSUN / (R + a) ** 2
    return G * (0.5 * Md + Mbul * (R / (R + a)) ** 2) * MSUN / R ** 2


def mos_par(z):
    return [np.interp(z, MOS_Z, MOS[:, k]) for k in range(4)]


def mstar_of_M(lM, z):
    lM1, N, b, gm = mos_par(z)
    x = 10.0 ** (lM - lM1)
    return np.log10(2 * N * FB * 10.0 ** lM / (x ** -b + x ** gm))


def M_of_mstar(lms, z):
    lo = np.full(np.broadcast(lms, z).shape, 10.0); hi = np.full_like(lo, 15.0)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f = mstar_of_M(mid, z) - lms
        hi = np.where(f > 0, mid, hi); lo = np.where(f > 0, lo, mid)
    return 0.5 * (lo + hi)


def Hz(z):
    return H0P * np.sqrt(OMP * (1 + z) ** 3 + 1 - OMP)


def vdm2(lM200, z, R):
    M = 10.0 ** lM200 * MSUN
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21); b = -0.101 + 0.026 * z
    c = 10.0 ** (a + b * (lM200 + np.log10(HP) - 12.0))
    rc = 3 * Hz(z) ** 2 / (8 * np.pi * G)
    R200 = (3 * M / (4 * np.pi * 200 * rc)) ** (1 / 3)
    x = R / R200; mu = lambda t: np.log(1 + t) - t / (1 + t)
    return G * M / R200 * mu(c * x) / (x * mu(c)), c, R200


class Data:
    def __init__(self):
        d = read("inputs.csv")
        self.id = d["id"]; self.z = np.array(d["z"], float); self.dms = np.array(d["dlogSFR_MS"], float)
        self.lms = np.array(d["logMstar_SED"], float)
        self.Re = np.array(d["Re_kpc"], float); self.Ree = np.array(d["Re_err_kpc"], float)
        self.lMbk = np.array(d["logMbar_kin"], float)
        self.BT = np.minimum(10.0 ** (np.array(d["logMbul_kin"], float) - self.lMbk), 1.0)
        self.n = len(self.z); self.hi = self.z >= ZCUT
        rng = np.random.default_rng(20261207)
        self.mc = dict(dms_=self.lms[None] + 0.15 * rng.standard_normal((NMC, self.n)),
                       dmu=0.25 * rng.standard_normal((NMC, self.n)),
                       Re=np.maximum(self.Re[None] + self.Ree[None] * rng.standard_normal((NMC, self.n)), 0.1))

    def logV(self, model, foot=None, p=0, dlms=0.0, dA=0.0, dB=0.0, geom="thin", BT=None, nu=nu_law,
             lms=None, dmu=0.0, Re=None, lMbar=None, dist=1.0):
        z = self.z
        lms = (self.lms if lms is None else lms) + dlms
        Re = (self.Re if Re is None else Re) * dist
        lms = lms - 2 * np.log10(dist) if dist != 1.0 else lms
        BT = self.BT if BT is None else BT
        Mbar = 10.0 ** lms * (1 + 10.0 ** (log_mu(z, self.dms, lms, dA, dB) + dmu)) if lMbar is None else 10.0 ** lMbar
        gb = g_bar(Mbar, BT, Re, geom); R = Re * KPC
        if model == "law":
            a0z = A0[foot] * E(z) ** p
            v2 = gb * nu(gb / a0z) * R
        else:
            lMh = M_of_mstar(lms, z) + (np.log10(0.85) if model == "lcdm85" else 0.0)
            v2 = gb * R + vdm2(lMh, z, R)[0]
        return 0.5 * np.log10(v2) - 3.0  # log10 km/s

    def sig_pred(self, model, foot=None, p=0):
        mc = self.mc
        lv = self.logV(model, foot, p, lms=mc["dms_"], dmu=mc["dmu"], Re=mc["Re"])
        return np.std(lv, axis=0)


def wmean(x, w):
    return np.sum(w * x, axis=-1) / np.sum(w, axis=-1)


def stats(res, w, hi):
    Dabs = wmean(res, w)
    h = hi.astype(float); lo = 1.0 - h
    Dd = np.sum(w * res * h, -1) / np.sum(w * h, -1) - np.sum(w * res * lo, -1) / np.sum(w * lo, -1)
    return Dabs, Dd


def boot_sig(res, w, hi, seed):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(res), (NBOOT, len(res)))
    a, d = stats(res[idx], w[idx], hi[idx])
    return float(np.std(a)), float(np.std(d))


MODELS = [("law", 0), ("law", 1), ("lcdm", None)]


def mname(m, p):
    return "law_p%d" % p if m == "law" else "lcdm"


def sys_sig(D, lvo, w, m, foot, p):
    def S(**kw):
        return stats(lvo - D.logV(m, foot, p or 0, **kw), w, D.hi)
    sa = math.sqrt(sum(((S(**a)[0] - S(**b)[0]) / 2) ** 2 for a, b in
                       [(dict(dlms=0.10), dict(dlms=-0.10)), (dict(dA=0.20), dict(dA=-0.20)),
                        (dict(geom="thin"), dict(geom="sph"))]))
    hiS = np.where(D.hi, 0.10, 0.0)
    sd = math.sqrt(sum(((S(**a)[1] - S(**b)[1]) / 2) ** 2 for a, b in
                       [(dict(dlms=hiS), dict(dlms=-hiS)), (dict(dB=0.40), dict(dB=-0.40))]))
    return sa, sd


def read_model(D, lvo, slo, m, foot, p, seed):
    lvp = D.logV(m, foot, p or 0)
    sp = D.sig_pred(m, foot, p or 0)
    w = 1.0 / (slo ** 2 + sp ** 2)
    res = lvo - lvp
    Da, Dd = stats(res, w, D.hi)
    ba, bd = boot_sig(res, w, D.hi, seed)
    sa, sd = sys_sig(D, lvo, w, m, foot, p)
    ta, td = math.hypot(ba, sa), math.hypot(bd, sd)
    chi2 = float(np.sum(res ** 2 * w) / D.n)
    return dict(Dabs=float(Da), Ddiff=float(Dd), boot_abs=ba, boot_diff=bd, sys_abs=sa, sys_diff=sd,
                tot_abs=ta, tot_diff=td, z_abs=float(Da) / ta, z_diff=float(Dd) / td, chi2N=chi2,
                lvp=lvp, w=w, sig=np.sqrt(1.0 / w))


def word_g2(z0, z1):
    if abs(z0) < 2 and abs(z1) >= 2:
        return "CONSTANT a0 STANDS, HUBBLE-TIED DOES NOT"
    if abs(z0) >= 2:
        return "CONSTANT a0 FAILS ON THIS FOOTING (" + ("|z_1| < 2" if abs(z1) < 2 else "|z_1| >= 2 too") + ")"
    return "NOT SEPARATED"


def word_g3(zl, zc):
    if abs(zl) < 2 and abs(zc) >= 2:
        return "LAW CLOSER"
    if abs(zl) >= 2 and abs(zc) < 2:
        return "LCDM CLOSER"
    if abs(zl) < 2:
        return "NOT SEPARATED"
    return "BOTH MISS"


def mocks(D, reads, foot):
    """200 mocks per planted model; z uses the real read's sigma_tot (fixed), weights from the real read."""
    rng = np.random.default_rng(777 + (foot == "alt"))
    out = {}
    for plant in ("law_p0", "law_p1", "lcdm"):
        zs = {k: [] for k in ("law_p0", "law_p1", "lcdm")}
        truth = reads[plant]["lvp"]; sig = reads[plant]["sig"]
        for _ in range(NMOCK):
            lvo = truth + sig * rng.standard_normal(D.n)
            for k in zs:
                r = reads[k]
                a, d = stats(lvo - r["lvp"], r["w"], D.hi)
                zs[k].append((a / r["tot_abs"], d / r["tot_diff"]))
        out[plant] = {k: [float(np.median(np.abs([t[0] for t in v]))), float(np.median(np.abs([t[1] for t in v])))]
                      for k, v in zs.items()}
    return out


def controls():
    P("== K0: RCZ1 point estimates on RCZ1 inputs (imported code, no score run)")
    rz = os.path.join(HERE, "..", "RCZ1_rc100_constant_a0_test")
    spec = importlib.util.spec_from_file_location("rcz1mod", os.path.join(rz, "rcz1.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    Dz = m.Data(); o = m.read("outcome.csv")
    f_obs = np.array(o["fDM_Re"], float); s_obs = np.maximum(np.array(o["fDM_Re_err"], float), 0.01)
    ok0 = True
    for foot, p, st, want in (("canonical", 0, 0, 0.0690), ("alt", 1, 1, -0.0961)):
        w = 1.0 / (s_obs ** 2 + Dz.sig_pred(foot, p) ** 2)
        got = m.stats(f_obs - Dz.fp(foot, p), w, Dz.hi)[st]
        ok = abs(got - want) <= 0.0005; ok0 &= ok
        P("  %s p=%d %s: %.4f (RCZ1 %.4f) %s" % (foot, p, ["D_abs", "D_diff"][st], got, want, "pass" if ok else "FAIL"))
    P("== K1: gas scaling by hand at z=1, log M*=10.7, dMS=0")
    hand = 0.06 - 3.33 * (math.log10(2.0) - 0.65) ** 2
    code = float(log_mu(np.array(1.0), np.array(0.0), np.array(10.7)))
    k1 = abs(hand - code) < 1e-6; P("  hand %.6f code %.6f mu_gas %.4f %s" % (hand, code, 10 ** code, "pass" if k1 else "FAIL"))
    P("== K2: NFW V_DM(R200) = V200, M200 = 1e12, z = 0")
    R200 = (3 * 1e12 * MSUN / (4 * np.pi * 200 * 3 * Hz(0.0) ** 2 / (8 * np.pi * G))) ** (1 / 3)
    v2, c, _ = vdm2(np.array(12.0), np.array(0.0), R200)
    v200 = math.sqrt(G * 1e12 * MSUN / R200)
    k2 = abs(math.sqrt(v2) / v200 - 1) < 1e-6
    P("  c %.3f R200 %.1f kpc V200 %.2f km/s V_DM(R200) %.2f %s" % (c, R200 / KPC, v200 / 1e3, math.sqrt(v2) / 1e3, "pass" if k2 else "FAIL"))
    P("== K3: SMHM inversion round trip")
    lm = np.array([9.8, 10.3, 10.8, 11.2, 11.6]); zz = np.array([0.7, 1.0, 1.5, 2.2, 2.5])
    back = mstar_of_M(M_of_mstar(lm, zz), zz); k3 = bool(np.all(np.abs(back - lm) < 1e-4))
    P("  log M_halo", np.round(M_of_mstar(lm, zz), 3).tolist(), "max |dlog M*| %.1e" % np.max(np.abs(back - lm)), "pass" if k3 else "FAIL")
    P("== K4: law limits")
    a = abs(nu_law(1e6) - 1); b = nu_law(1e-6) / 1e3
    k4 = a < 2e-6 and abs(b - 1) < 1e-3
    P("  |nu(1e6)-1| %.2e  nu(1e-6)/y^-1/2 %.6f %s" % (a, b, "pass" if k4 else "FAIL"))
    allok = ok0 and k1 and k2 and k3 and k4
    P("controls:", "ALL PASS" if allok else "FAILED -> lane stops")
    return allok


def run(mutate=False):
    tag = "_MUTATE" if mutate else ""
    lock = os.path.join(HERE, "score.lock")
    if not mutate:
        if os.path.exists(lock):
            sys.exit("score already run (score.lock exists); refusing a second read")
        open(lock, "w").write("read once\n")
    if not controls():
        sys.exit(1)
    D = Data(); o = read("outcome.csv")
    V = np.array(o["Vcirc_Re_kms"], float); Ve = np.array(o["Vcirc_err_kms"], float)
    lvo = np.log10(V); slo = Ve / (V * math.log(10))
    if mutate:
        lvo = lvo + np.where(D.hi, RISE, 0.0)
        P("MUTATE: planted rise +%.2f dex in V_obs at z >= %.1f (%d galaxies)" % (RISE, ZCUT, int(D.hi.sum())))
    P("N = %d (z >= 1.5: %d)" % (D.n, int(D.hi.sum())))
    res = {}
    for foot in ("canonical", "alt"):
        reads = {}
        for i, (m, p) in enumerate(MODELS):
            reads[mname(m, p)] = read_model(D, lvo, slo, m, foot, p, 100 + i + 10 * (foot == "alt"))
        P("\n==== footing %s (a0 = %.4e)" % (foot, A0[foot]))
        P("model    stat   D        boot    sys     tot     z      chi2/N")
        for k, r in reads.items():
            P("%-8s D_abs  %+.4f  %.4f  %.4f  %.4f  %+.2f  %.2f" % (k, r["Dabs"], r["boot_abs"], r["sys_abs"], r["tot_abs"], r["z_abs"], r["chi2N"]))
            P("%-8s D_diff %+.4f  %.4f  %.4f  %.4f  %+.2f" % (k, r["Ddiff"], r["boot_diff"], r["sys_diff"], r["tot_diff"], r["z_diff"]))
        mk = mocks(D, reads, foot)
        P("mock medians |z| (abs, diff): planted -> {model: [abs, diff]}")
        for k, v in mk.items():
            P("  planted", k, {kk: [round(x, 2) for x in vv] for kk, vv in v.items()})
        l0, l1, lc = reads["law_p0"], reads["law_p1"], reads["lcdm"]
        words = {}
        g1 = "LAW CONSISTENT AT R_e" if abs(l0["z_abs"]) < 2 else "LAW MISSES (%s)" % ("under-predicts V" if l0["z_abs"] > 0 else "over-predicts V")
        words["G1"] = g1
        for si, st in enumerate(("abs", "diff")):
            c1 = mk["law_p0"]["law_p0"][si] < 1 and mk["law_p0"]["law_p1"][si] >= 2
            c2 = mk["law_p1"]["law_p1"][si] < 1 and mk["law_p1"]["law_p0"][si] >= 2
            w = word_g2(l0["z_" + st], l1["z_" + st])
            words["G2_" + st] = w if (c1 and c2) else "NOT EVALUABLE (controls C1 %s, C2 %s; read would say: %s)" % (
                "pass" if c1 else "fail", "pass" if c2 else "fail", w)
        c3 = mk["lcdm"]["lcdm"][0] < 1 and mk["lcdm"]["law_p0"][0] >= 2 and mk["law_p0"]["lcdm"][0] >= 2
        w3 = word_g3(l0["z_abs"], lc["z_abs"])
        words["G3"] = w3 if c3 else "NOT EVALUABLE (control C3 fail; read would say: %s)" % w3
        for k, v in words.items():
            P("WORD %s %s: %s" % (foot, k, v))
        # information rows (no words)
        info = {}
        if not mutate:
            def irow(name, **kw):
                lv = D.logV("law", foot, 0, **kw); r = lvo - lv
                a, d = stats(r, l0["w"], D.hi); info[name] = [float(a), float(d)]
            irow("nu_RAR kernel", nu=nu_rar); irow("B/T = 0", BT=np.zeros(D.n)); irow("spherical", geom="sph")
            irow("Planck distances", dist=70 / 67.4); irow("kinematic M_baryon (table)", lMbar=D.lMbk)
            lvc = D.logV("lcdm85"); a, d = stats(lvo - lvc, lc["w"], D.hi); info["LCDM M200c = 0.85 M_vir"] = [float(a), float(d)]
            lmbf = D.lms + np.log10(1 + 10.0 ** log_mu(D.z, D.dms, D.lms))
            info["median log(M_bar_kin / M_bar_free)"] = [float(np.median(D.lMbk - lmbf)),
                                                          float(np.median((D.lMbk - lmbf)[D.hi]) - np.median((D.lMbk - lmbf)[~D.hi]))]
            P("information (D_abs, D_diff; law p=0 weights; no words):")
            for k, v in info.items():
                P("  %-38s %+.4f  %+.4f" % (k, v[0], v[1]))
        res[foot] = dict(reads={k: {kk: vv for kk, vv in r.items() if kk not in ("lvp", "w", "sig")} for k, r in reads.items()},
                         mocks=mk, words=words, info=info)
    P("\nkappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    base = "rcr1" + tag if mutate else "score"
    open(os.path.join(HERE, ("rcr1_MUTATE.out" if mutate else "score.out")), "w").write("\n".join(OUT) + "\n")
    json.dump(res, open(os.path.join(HERE, "rcr1%s.json" % tag), "w"), indent=1)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "controls":
        ok = controls()
        open(os.path.join(HERE, "controls.out"), "w").write("\n".join(OUT) + "\n")
        sys.exit(0 if ok else 1)
    elif cmd == "score":
        run(False)
    elif cmd == "mutate":
        run(True)
    else:
        sys.exit(__doc__)
